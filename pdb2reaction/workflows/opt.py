"""
Single-structure geometry optimization using LBFGS or RFO with an MLIP calculator.

Example:
    pdb2reaction opt -i input.pdb -q 0 -m 1 --opt-mode hess

For detailed documentation, see: docs/opt.md
"""

from __future__ import annotations

from pdb2reaction.cli.completion import completion_guard, record_completion

from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import logging
import sys

import click
from pdb2reaction.core.output import emit
import numpy as np
import torch
import time
from pysisyphus.helpers import geom_loader
from pysisyphus.optimizers.LBFGS import LBFGS
from pysisyphus.optimizers.RFOptimizer import RFOptimizer
from pysisyphus.optimizers.exceptions import OptimizationError, ZeroStepLength
from pysisyphus.intcoords.exceptions import RebuiltInternalsException
from pysisyphus.constants import ANG2BOHR, BOHR2ANG, AU2EV
from pysisyphus.tr_projection import normalize_tr_projection_mode
from pdb2reaction.workflows.restraints import HarmonicBiasCalculator

from pdb2reaction.core.defaults import (
    BIAS_KW,
    GEOM_KW_DEFAULT,
    OPT_BASE_KW,
    LBFGS_KW,
    RFO_KW,
    FREQ_KW,
    OPT_MODE_ALIASES,
    THRESH_CHOICES,
    UMA_CALC_KW,
    OUT_DIR_OPT,
    apply_backend_defaults,
)
from pdb2reaction.backends import create_calculator
from pdb2reaction.core.utils import (
    resolve_freeze_atoms,
    apply_yaml_overrides,
    yaml_section_has_key,
    pretty_block,
    strip_inherited_keys,
    resolve_shared_optimizer_keys,
    format_geom_for_echo,
    emit_dry_run_complete,
    format_elapsed,
    normalize_choice,
    prepared_cli_input,
    validate_charge_spin_for_prepared,
    set_convert_file_enabled,
    convert_xyz_like_outputs,
    cli_param_overridden,
    is_scan_spec_file,
    parse_dist_freeze_list,
    parse_dist_freeze_spec,
    load_pdb_atom_metadata,
    yaml_freeze_to_internal,
    _parse_freeze_atoms,
    merge_freeze_atom_indices,
    reject_altloc_integer_indices,
    echo_resolved_device,
    emit_optimizer_terminal_status,
    optimizer_cycle_count,
    optimizer_final_forces,
    optimizer_terminal_status,
    unbiased_energy_hartree,
    lossless_int,
    optional_positive_int,
)
from pdb2reaction.cli.common_options import (
    add_solvent_xtb_cmd_option,
    apply_solvent_xtb_cmd_override,
    add_ml_charge_spin_options,
    add_coord_type_option,
    add_print_every_option,
    add_precision_option, add_compile_option, add_backend_model_option,
    add_calc_file_option,
    add_deterministic_option, add_allow_charge_mult_mismatch_option,
    add_dft_calculator_options,
)
from pdb2reaction.cli.decorators import run_cli, load_merged_yaml_cfg
from pdb2reaction.workflows._hessian_device import (
    HessianDeviceCalculator,
    explicit_hessian_device,
    place_hessian,
)
from pdb2reaction.workflows.freq import (
    _torch_device,
    _safe_masses_amu,
    _calc_full_hessian_torch,
    _frequencies_cm_and_modes,
    _calc_energy,
)
from pysisyphus.normal_modes import (
    _expand_mw_mode,
    normalize_frequency_zero_cutoff_cm,
    resolved_imaginary_mask,
)

logger = logging.getLogger(__name__)

EV2AU = 1.0 / AU2EV  # eV → Hartree
H_EVAA_2_AU = EV2AU / (ANG2BOHR * ANG2BOHR)  # (eV/Å^2) → (Hartree/Bohr^2)
OPT_FLATTEN_AMP_ANG = 0.10
OPT_FLATTEN_MAX_ITER = 50


def _opt_result_provenance(calc_cfg: Dict[str, Any]) -> Dict[str, Any]:
    """Build legacy and canonical result fields from one resolved calculator."""

    from pdb2reaction.core.utils import calculator_provenance

    provenance = calculator_provenance(calc_cfg)
    return {
        "backend": provenance["mlip_backend"],
        "model": provenance["mlip_model"],
        **provenance,
    }


def _parse_dist_freeze_args(
    raw_args: Sequence[str],
    one_based: bool,
    atom_meta: Optional[Sequence[Dict[str, Any]]],
    *,
    forbid_int_indices: bool = False,
    altloc_source: Optional[Path] = None,
) -> List[Tuple[int, int, Optional[float]]]:
    """Parse all ``--distance-restraint`` arguments (inline literal or spec file).

    Accepts the same format as ``--scan-lists``: inline Python literal
    (e.g. ``'[(1,5,1.4)]'``) or a YAML/JSON spec file path.  String atom
    specs (e.g. ``'A:SER123:OG'``) are supported when *atom_meta* is
    available.  Target distance is optional — omit to freeze at the current
    distance.
    """
    all_pairs: List[Tuple[int, int, Optional[float]]] = []
    for raw in raw_args:
        if is_scan_spec_file(raw):
            all_pairs.extend(parse_dist_freeze_spec(
                Path(raw),
                one_based_default=one_based,
                atom_meta=atom_meta,
                forbid_int_indices=forbid_int_indices,
                altloc_source=altloc_source,
            ))
        else:
            all_pairs.extend(parse_dist_freeze_list(
                raw,
                one_based=one_based,
                atom_meta=atom_meta,
                forbid_int_indices=forbid_int_indices,
                altloc_source=altloc_source,
            ))
    return all_pairs


def _resolve_dist_freeze_targets(
    geometry,
    tuples: List[Tuple[int, int, Optional[float]]],
) -> List[Tuple[int, int, float]]:
    coords_bohr = np.array(geometry.coords3d, dtype=float).reshape(-1, 3)
    coords_ang = coords_bohr * BOHR2ANG
    n = coords_ang.shape[0]
    resolved: List[Tuple[int, int, float]] = []
    for (i, j, target) in tuples:
        if not (0 <= i < n and 0 <= j < n):
            raise click.BadParameter(
                f"--distance-restraint indices {(i, j)} are out of bounds for the loaded geometry (N={n})."
            )
        if target is None:
            vec = coords_ang[i] - coords_ang[j]
            dist = float(np.linalg.norm(vec))
        else:
            dist = float(target)
        resolved.append((i, j, dist))
    return resolved


class _OptOutputCollisionError(click.UsageError):
    """An OPT-owned destination aliases a consumed input."""


_OPT_OPTIONAL_OUTPUTS = (
    "final_geometry.pdb",
    "final_geometry.cif",
    "final_geometry.gjf",
    "optimization_trj.xyz",
    "optimization.pdb",
    "optimization.cif",
)


def _reject_opt_output_collisions(
    out_dir: Path,
    protected_inputs: Sequence[Optional[Path]],
    *,
    prefix: str,
    dump_restart: bool,
) -> None:
    normalized_prefix = f"{prefix}_" if prefix else ""
    destinations = [
        out_dir / name
        for name in ("final_geometry.xyz", "result.json", "summary.json", *_OPT_OPTIONAL_OUTPUTS)
    ]
    destinations.extend(
        out_dir / f"{normalized_prefix}{name}"
        for name in ("final_geometry.xyz", "current_geometry.xyz", "optimization_trj.xyz",
                     "cos_hei_trj.xyz", "rebuilt_primitives.xyz")
    )
    if dump_restart:
        destinations.extend(out_dir.glob("restart_*.yaml"))
    for destination in destinations:
        for protected in protected_inputs:
            if protected is None:
                continue
            if protected.resolve() == destination.resolve() or (
                protected.exists() and destination.exists() and protected.samefile(destination)
            ):
                raise _OptOutputCollisionError(
                    f"Input {protected} collides with reserved opt output {destination}."
                )


def _convert_outputs(
    prepared_input: "PreparedInputStructure",
    out_dir: Path,
    dump: bool,
    get_trj_fn,
    final_xyz_path: Path,
) -> None:
    """Convert outputs to PDB/CIF/GJF companions requested by the input type."""
    needs_pdb = prepared_input.source_path.suffix.lower() == ".pdb"
    needs_gjf = prepared_input.is_gjf
    if not (needs_pdb or needs_gjf):
        return

    ref_pdb = prepared_input.source_path.resolve() if needs_pdb else None

    # final_geometry.xyz → final_geometry.{pdb|gjf}
    if convert_xyz_like_outputs(
        final_xyz_path,
        prepared_input,
        ref_pdb_path=ref_pdb,
        out_pdb_path=out_dir / "final_geometry.pdb" if needs_pdb else None,
        out_gjf_path=out_dir / "final_geometry.gjf" if needs_gjf else None,
        context="final geometry",
    ):
        click.echo("[convert] Wrote 'final_geometry' outputs.")

    # optimization_trj.xyz → optimization.pdb (if dump)
    if dump and needs_pdb:
        trj_path = get_trj_fn("optimization_trj.xyz")
        if trj_path.exists():
            if convert_xyz_like_outputs(
                trj_path,
                prepared_input,
                ref_pdb_path=ref_pdb,
                out_pdb_path=out_dir / "optimization.pdb" if needs_pdb else None,
                context="optimization trajectory",
            ):
                click.echo("[convert] Wrote 'optimization' outputs.")
        else:
            click.echo("[convert] WARNING: 'optimization_trj.xyz' not found; skipping conversion.", err=True)


def _set_cartesian_flatten_coords(geom, cart_coords: np.ndarray) -> None:
    """Install a Cartesian trial while accepting an internal-basis rebuild."""

    try:
        geom.cart_coords = np.asarray(cart_coords, dtype=float).reshape(-1)
    except RebuiltInternalsException:
        # Geometry has already installed the Cartesian coordinates and rebuilt
        # its primitive set before signalling this control-flow exception.
        # Flatten probes evaluate directly through the active calculator, so a
        # state clear is sufficient; no optimizer reset is involved here.
        geom.clear()


def _flatten_all_imag_modes_for_geom(
    geom,
    masses_amu: np.ndarray,
    calc_kwargs: dict,
    freqs_cm: np.ndarray,
    modes: torch.Tensor,
    neg_freq_thresh_cm: float,
    flatten_amp_ang: float,
    calculator=None,
    *, active_atoms: Optional[Sequence[int]] = None,
) -> bool:
    """
    Flatten all imaginary modes for a geometry in a single pass.
    """
    neg_idx_all = np.where(freqs_cm < -abs(neg_freq_thresh_cm))[0]
    if len(neg_idx_all) == 0:
        return False

    order = np.argsort(freqs_cm[neg_idx_all])  # most negative first
    targets = [int(x) for x in neg_idx_all[order]]
    amp_bohr = float(flatten_amp_ang) / BOHR2ANG
    E_ref = _calc_energy(geom, calc_kwargs, calc=calculator)

    m3 = np.repeat(masses_amu, 3).reshape(-1, 3)
    for idx in targets:
        mode_mw = _expand_mw_mode(modes[idx], len(masses_amu), active_atoms)
        v_mw = mode_mw.detach().cpu().numpy().reshape(-1, 3)
        # A returned mode row is a mass-weighted eigenvector q of
        # M^(-1/2) H M^(-1/2).  The Cartesian normal-mode direction is
        # u = M^(-1/2) q / ||M^(-1/2) q||, computed once here (divide by
        # sqrt(m) then L2-normalize).  The flatten displacement is
        # amp_bohr * u so ||disp|| == amp_bohr.  A second per-atom mass
        # factor would rotate the direction toward M^(-1) q and change the
        # amplitude; there is no such factor.
        v_cart = v_mw / np.sqrt(m3)
        v_cart /= np.linalg.norm(v_cart)

        disp = amp_bohr * v_cart
        ref = geom.cart_coords.reshape(-1, 3)

        plus = ref + disp
        minus = ref - disp

        _set_cartesian_flatten_coords(geom, plus)
        E_plus = _calc_energy(geom, calc_kwargs, calc=calculator)

        _set_cartesian_flatten_coords(geom, minus)
        E_minus = _calc_energy(geom, calc_kwargs, calc=calculator)

        use_plus = E_plus <= E_minus
        _set_cartesian_flatten_coords(geom, plus if use_plus else minus)
        E_keep = E_plus if use_plus else E_minus
        delta_e = E_keep - E_ref
        click.echo(
            f"[Flatten] mode={idx} freq={freqs_cm[idx]:+.2f} cm^-1 "
            f"E_disp={E_keep:.8f} Ha ΔE={delta_e:+.8f} Ha"
        )

    if torch.cuda.is_available():
        torch.cuda.empty_cache()
    return True


def _seed_rfo_initial_hessian(
    geometry,
    calc_cfg: Dict[str, Any],
    calculator,
    *,
    restraints_active: bool,
    hess_device: Optional[torch.device] = None,
) -> Optional[str]:
    """Seed RFO without mixing a cached and active potential.

    Returns ``"restrained"`` or ``"irc_cache"`` when a seed was installed,
    otherwise ``None`` so the optimizer can obtain its normal initial Hessian.
    """

    if restraints_active:
        click.echo(
            "[opt] Distance restraints are active; calculating "
            "the initial RFO Hessian on the restrained PES."
        )
        hessian = _calc_full_hessian_torch(
            geometry,
            dict(calc_cfg),
            hess_device or _torch_device(calc_cfg.get("device", "auto")),
            calculator=calculator,
        )
        geometry.cart_hessian = hessian
        click.echo(
            f"[opt] Initial restrained Hessian seeded "
            f"(shape={hessian.shape[0]}x{hessian.shape[1]})."
        )
        return "restrained"

    from pdb2reaction.io.hessian_cache import (
        load_matching as hessian_cache_load_matching,
        identity_from_context as hessian_cache_identity,
    )

    # Reuse an IRC endpoint Hessian only when the full evaluation identity
    # matches this endpoint's run/system/evaluator/active space/potential.
    cached = hessian_cache_load_matching(
        "irc_endpoint",
        hessian_cache_identity(geometry, calc_cfg, role="irc_endpoint"),
    )
    if cached is None:
        return None

    click.echo("[opt] Reusing IRC endpoint Hessian for RFO seeding.")
    active_dofs = cached.get("active_dofs")
    raw_hessian = cached["hessian"]
    if isinstance(raw_hessian, torch.Tensor):
        initial_hessian = raw_hessian.clone()
    else:
        initial_hessian = torch.as_tensor(raw_hessian, dtype=torch.float64)
    if hess_device is not None:
        initial_hessian = place_hessian(initial_hessian, hess_device)
    if active_dofs is not None:
        geometry.within_partial_hessian = {
            "active_n_dof": len(active_dofs),
            "full_n_dof": geometry.cart_coords.size,
            "active_dofs": active_dofs,
            "active_atoms": sorted(set(dof // 3 for dof in active_dofs)),
        }
    geometry.cart_hessian = initial_hessian
    click.echo(
        f"[opt] Initial Hessian seeded "
        f"(shape={initial_hessian.shape[0]}x{initial_hessian.shape[1]})."
    )
    return "irc_cache"



@click.command(
    help="Single-structure geometry optimization using LBFGS or RFO.",
    context_settings={"help_option_names": ["-h", "--help"]},
)
@click.option(
    "-i", "--input",
    "input_path",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    required=True,
    help="Single-geometry input (.pdb, .cif, .mmcif, .xyz, or .gjf). Extract a trajectory frame to .xyz before use.",
)
@click.option(
    "--uma-workers",
    "--workers",
    "workers",
    type=int,
    default=UMA_CALC_KW["workers"],
    show_default=True,
    help="MLIP predictor workers; >1 spawns a parallel predictor (needs fairchem-core[ray]). With UMA, workers>1 plus an explicit Analytical Hessian request is an error; use workers=1 or FiniteDifference.",
)
@click.option(
    "--uma-workers-per-node",
    "--workers-per-node",
    "workers_per_node",
    type=int,
    default=UMA_CALC_KW["workers_per_node"],
    show_default=True,
    help="Workers per node when using a parallel MLIP predictor (workers>1).",
)
@click.option(
    "--distance-restraint",
    "--dist-freeze",
    "dist_freeze_raw",
    type=str,
    multiple=True,
    default=(),
    show_default=False,
    help="Distance restraints: inline Python literal (e.g. '[(1,5,1.4)]') or a YAML/JSON spec file path. "
         "Format: (i,j,target_A) triples. "
         "Target may be omitted to freeze at the current distance: (i,j).",
)
@click.option(
    "--one-based/--zero-based",
    "one_based",
    default=True,
    show_default=True,
    help="Interpret --distance-restraint indices as 1-based or 0-based.",
)
@click.option(
    "--restraint-k",
    "--bias-k",
    "bias_k",
    type=float,
    default=BIAS_KW["k"],
    show_default=True,
    help="Harmonic restraint strength k [eV/Å^2] for --distance-restraint.",
)
@click.option(
    "--freeze-links/--no-freeze-links",
    default=True,
    show_default=True,
    help="Freeze parent atoms of cap hydrogens (PDB/mmCIF input or XYZ/GJF with --ref-pdb).",
)
@click.option(
    "--freeze-atoms",
    "freeze_atoms_text",
    type=str,
    default=None,
    show_default=False,
    help="Comma-separated 1-based atom indices to freeze (e.g., '1,3,5').",
)
@click.option(
    "--convert-files/--no-convert-files",
    "convert_files",
    default=True,
    show_default=True,
    help="Convert XYZ/TRJ outputs into PDB/CIF/GJF companions based on the input format.",
)
@click.option(
    "--ref-pdb",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    default=None,
    help="Reference PDB/mmCIF topology to use when the input is XYZ/GJF (keeps XYZ coordinates).",
)
@click.option(
    "--max-cycles",
    type=click.IntRange(min=1),
    default=None,
    show_default="100000",
    help="Maximum number of optimization cycles.",
)
@click.option(
    "--opt-mode",
    type=click.Choice(["grad", "hess", "lbfgs", "rfo"], case_sensitive=False),
    default="grad",
    show_default=True,
    help="Optimization mode: grad (lbfgs) or hess (rfo). Aliases lbfgs/rfo are accepted.",
)
@click.option(
    "--hess-device",
    type=click.Choice(["auto", "cuda", "cpu"], case_sensitive=False),
    default="auto",
    show_default=True,
    help="Device for Hessian storage and matrix operations in RFO and "
         "--flatten. Does not change the calculator device.",
)
@click.option(
    "--reject-uphill/--no-reject-uphill",
    "reject_uphill",
    default=False,
    show_default=True,
    help=(
        "Reject uphill RFO steps in hess mode (tolerance: "
        "1e-4 Hartree) and shrink the trust radius; after repeated rejections "
        "at the smallest radius, keep the lower-energy geometry and stop after "
        "one convergence check. Ignored in grad/lbfgs mode."
    ),
)
@click.option(
    "--stop-plateau/--no-stop-plateau",
    "stop_plateau",
    default=False,
    show_default=True,
    help=(
        "Stop when the energy stops changing while the convergence criteria are "
        "still unmet, and report the run as stalled. It never signals "
        "convergence; --max-cycles remains the real bound."
    ),
)
@click.option(
    "--stop-plateau-thresh",
    "stop_plateau_thresh",
    type=float,
    default=None,
    show_default="1e-4",
    help="Energy range (hartree) below which --stop-plateau treats the window as flat.",
)
@click.option(
    "--stop-plateau-window",
    "stop_plateau_window",
    type=int,
    default=None,
    show_default="50",
    help="Number of consecutive cycles --stop-plateau inspects.",
)
@click.option(
    "--flatten/--no-flatten",
    "flatten",
    default=False,
    show_default=True,
    help="Enable/disable imaginary-mode flatten loop after optimization.",
)
@click.option(
    "--dump/--no-dump",
    default=False,
    show_default=True,
    help="Write optimization trajectory to 'optimization_trj.xyz'.",
)
@click.option(
    "-o", "--out-dir",
    type=str,
    default=OUT_DIR_OPT,
    show_default=True,
    help="Output directory.",
)
@click.option(
    "--thresh",
    type=click.Choice(THRESH_CHOICES, case_sensitive=False),
    default=None,
    show_default="gau",
    help="Convergence preset.",
)
@click.option(
    "--config",
    "config_yaml",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    default=None,
    help="Base YAML configuration file applied before explicit CLI options.",
)
@click.option(
    "--show-config/--no-show-config",
    "show_config",
    default=False,
    show_default=True,
    help="Print the loaded YAML file and its top-level keys, then continue.",
)
@click.option(
    "--out-json/--no-out-json",
    "out_json",
    default=False,
    show_default=True,
    help="Write result.json to the output directory.",
)
@click.option(
    "--dry-run/--no-dry-run",
    "dry_run",
    default=False,
    show_default=True,
    help="Validate options and inputs without running optimization.",
)
@click.option("-b", "--backend", type=click.Choice(["uma", "orb", "mace", "aimnet2", "dft"]), default="uma",
              show_default=True, help="Energy/force calculator backend.")
@click.option("--solvent", default="none", show_default=True,
              help="Optional xTB or AnySolv solvent correction for MLIP backends; dft uses native PySCF PCM/SMD. 'none' disables it. AnySolv MoE is recommended for accuracy-sensitive reaction calculations; see docs for model access and setup.")
@click.option("--solvent-model", "solvent_model", default="alpb", type=click.Choice(["alpb", "cpcmx", "anysolv", "pcm", "smd"]),
              show_default=True, help="Solvent model: ALPB or AnySolv for MLIP backends, or PCM/SMD for dft. CPCMx supports energy-only evaluation in trj2fig and is rejected here. For AnySolv, MoE is recommended; select its weights with calc.anysolv_checkpoint (see docs for model access).")
@add_solvent_xtb_cmd_option()
@add_coord_type_option()
@add_ml_charge_spin_options()
@add_print_every_option()
@add_precision_option()
@add_compile_option()
@add_backend_model_option()
@add_calc_file_option()
@add_deterministic_option()
@add_allow_charge_mult_mismatch_option()
@add_dft_calculator_options()
@click.pass_context
def cli(
    ctx: click.Context,
    input_path: Path,
    charge: Optional[int],
    ligand_charge: Optional[str],
    workers: int,
    workers_per_node: int,
    spin: Optional[int],
    dist_freeze_raw: Sequence[str],
    one_based: bool,
    bias_k: float,
    freeze_links: bool,
    freeze_atoms_text: Optional[str],
    convert_files: bool,
    ref_pdb: Optional[Path],
    max_cycles: Optional[int],
    opt_mode: str,
    reject_uphill: bool,
    stop_plateau: bool,
    stop_plateau_thresh: Optional[float],
    stop_plateau_window: Optional[int],
    flatten: bool,
    hess_device: str,
    dump: bool,
    out_dir: str,
    thresh: Optional[str],
    config_yaml: Optional[Path],
    show_config: bool,
    dry_run: bool,
    out_json: bool,
    backend: str,
    solvent: str,
    solvent_model: str,
    cli_coord_type: Optional[str],
    print_every: Optional[int],
    precision: Optional[str],
    compile_model: Optional[bool],
    backend_model: Optional[str],
    calc_file: Optional[str],
    calc_factory: Optional[str],
) -> None:
    time_start = time.perf_counter()

    merged_yaml_cfg, config_layer_cfg = load_merged_yaml_cfg(config_yaml)
    from pdb2reaction.core.utils import resolve_configured_charge_spin
    charge, spin = resolve_configured_charge_spin(
        merged_yaml_cfg, charge=charge, spin=spin, ligand_charge=ligand_charge,
    )
    error_opt_cfg = dict(OPT_BASE_KW)
    apply_yaml_overrides(
        config_layer_cfg,
        [(error_opt_cfg, (("opt",),))],
    )
    if cli_param_overridden(ctx, "out_dir"):
        error_opt_cfg["out_dir"] = out_dir
    error_out_dir = Path(error_opt_cfg["out_dir"]).resolve()

    set_convert_file_enabled(convert_files)

    def _run() -> None:
        with prepared_cli_input(
            input_path,
            ref_pdb=ref_pdb,
            charge=charge,
            spin=spin,
            ligand_charge=ligand_charge,
            prefix="[opt]",
        ) as (prepared_input, resolved_charge, resolved_spin):
            validate_charge_spin_for_prepared(prepared_input, resolved_charge, resolved_spin)
            geom_input_path = prepared_input.geom_path
            source_path = prepared_input.source_path

            pdb_atom_meta: List[Dict[str, Any]] = []
            if source_path.suffix.lower() == ".pdb":
                pdb_atom_meta = load_pdb_atom_metadata(source_path)

            dist_freeze = _parse_dist_freeze_args(
                dist_freeze_raw,
                one_based=bool(one_based),
                atom_meta=pdb_atom_meta,
                forbid_int_indices=bool(getattr(prepared_input, "has_altloc_removed", False)),
                altloc_source=prepared_input.display_path,
            )

            geom_cfg = dict(GEOM_KW_DEFAULT)
            calc_cfg = dict(UMA_CALC_KW)
            opt_cfg = dict(OPT_BASE_KW)
            lbfgs_cfg = dict(LBFGS_KW)
            rfo_cfg = dict(RFO_KW)
            frequency_cfg = {"zero_cutoff_cm": FREQ_KW["zero_cutoff_cm"]}

            apply_yaml_overrides(
                config_layer_cfg,
                [
                    (geom_cfg, (("geom",),)),
                    (calc_cfg, (("calc",),)),
                    (opt_cfg, (("opt",),)),
                    (lbfgs_cfg, (("lbfgs",), ("opt", "lbfgs"))),
                    (rfo_cfg, (("rfo",), ("opt", "rfo"))),
                    (frequency_cfg, (("freq",),)),
                ],
            )

            # CLI explicit overrides
            calc_cfg["charge"] = resolved_charge
            calc_cfg["spin"] = resolved_spin
            if cli_param_overridden(ctx, "workers"):
                calc_cfg["workers"] = int(workers)
            if cli_param_overridden(ctx, "workers_per_node"):
                calc_cfg["workers_per_node"] = int(workers_per_node)
            if cli_param_overridden(ctx, "backend"):
                calc_cfg["backend"] = backend
            if cli_param_overridden(ctx, "solvent"):
                calc_cfg["solvent"] = solvent
            if cli_param_overridden(ctx, "solvent_model"):
                calc_cfg["solvent_model"] = solvent_model
            apply_solvent_xtb_cmd_override(ctx, calc_cfg)
            from pdb2reaction.backends import apply_backend_model_to_calc_cfg
            # Unconditional: also pops a raw backend_model token from a --config YAML
            # (the helper no-ops when neither the CLI arg nor the YAML names one).
            apply_backend_model_to_calc_cfg(calc_cfg, backend_model)
            from pdb2reaction.backends import apply_calc_file_to_calc_cfg
            apply_calc_file_to_calc_cfg(calc_cfg, calc_file, calc_factory)
            from pdb2reaction.backends import apply_effective_precision
            apply_effective_precision(calc_cfg, precision)
            apply_backend_defaults(calc_cfg)
            from pdb2reaction.core.compile_policy import apply_compile_option
            apply_compile_option(calc_cfg, compile_model)
            if cli_param_overridden(ctx, "max_cycles") and max_cycles is not None:
                opt_cfg["max_cycles"] = int(max_cycles)
            if cli_param_overridden(ctx, "dump"):
                opt_cfg["dump"] = bool(dump)
            if cli_param_overridden(ctx, "out_dir"):
                opt_cfg["out_dir"] = out_dir
            if cli_param_overridden(ctx, "thresh") and thresh is not None:
                opt_cfg["thresh"] = str(thresh)
            if cli_param_overridden(ctx, "cli_coord_type") and cli_coord_type is not None:
                geom_cfg["coord_type"] = str(cli_coord_type).lower()
            if cli_param_overridden(ctx, "print_every") and print_every is not None:
                opt_cfg["print_every"] = int(print_every)
            if cli_param_overridden(ctx, "reject_uphill"):
                rfo_cfg["reject_uphill"] = bool(reject_uphill)
            if cli_param_overridden(ctx, "stop_plateau"):
                opt_cfg["energy_plateau"] = bool(stop_plateau)
            if stop_plateau_thresh is not None:
                opt_cfg["energy_plateau_thresh"] = float(stop_plateau_thresh)
            if stop_plateau_window is not None:
                opt_cfg["energy_plateau_window"] = int(stop_plateau_window)

            frequency_zero_cutoff_cm = normalize_frequency_zero_cutoff_cm(
                frequency_cfg["zero_cutoff_cm"]
            )
            opt_mode_effective = opt_cfg.pop("opt_mode", opt_mode)
            if cli_param_overridden(ctx, "opt_mode"):
                opt_mode_effective = opt_mode
            kind = normalize_choice(
                opt_mode_effective,
                param="--opt-mode",
                alias_groups=OPT_MODE_ALIASES,
                allowed_hint="grad|hess|lbfgs|rfo",
            )
            cli_shared = {
                "max_cycles": "max_cycles",
                "dump": "dump",
                "thresh": "thresh",
                "print_every": "print_every",
                "energy_plateau": "stop_plateau",
                "energy_plateau_thresh": "stop_plateau_thresh",
                "energy_plateau_window": "stop_plateau_window",
            }

            sopt_defaults = LBFGS_KW if kind == "lbfgs" else RFO_KW
            resolve_shared_optimizer_keys(
                opt_cfg,
                lbfgs_cfg if kind == "lbfgs" else rfo_cfg,
                sopt_defaults,
                downstream_section=kind,
                opt_explicit={
                    key for key in opt_cfg
                    if yaml_section_has_key(merged_yaml_cfg, (("opt",),), key)
                } | {
                    key for key, name in cli_shared.items()
                    if cli_param_overridden(ctx, name)
                },
                downstream_explicit={
                    key for key in sopt_defaults
                    if yaml_section_has_key(merged_yaml_cfg, ((kind,), ("opt", kind)), key)
                },
            )
            try:
                geom_cfg["tr_projection"] = normalize_tr_projection_mode(
                    geom_cfg.get("tr_projection")
                )
            except ValueError as exc:
                raise click.BadParameter(str(exc)) from exc
            effective_max_cycles = optional_positive_int(
                opt_cfg.get("max_cycles"), "opt.max_cycles"
            )
            opt_cfg["max_cycles"] = effective_max_cycles

            # Convert 1-based YAML freeze_atoms to 0-based internal
            if geom_cfg.get("freeze_atoms"):
                geom_cfg["freeze_atoms"] = yaml_freeze_to_internal(geom_cfg["freeze_atoms"])
            # Merge CLI --freeze-atoms (already 0-based)
            try:
                freeze_atoms_cli = _parse_freeze_atoms(freeze_atoms_text)
            except click.BadParameter:
                raise
            if freeze_atoms_cli:
                merge_freeze_atom_indices(geom_cfg, freeze_atoms_cli)
            reject_altloc_integer_indices(
                prepared_input,
                geom_cfg.get("freeze_atoms"),
                option_name="--freeze-atoms / geom.freeze_atoms",
            )
            # Normalize freeze_atoms and optionally add link-parent indices for PDB inputs
            resolve_freeze_atoms(geom_cfg, source_path, freeze_links)
            calc_cfg["freeze_atoms"] = list(geom_cfg.get("freeze_atoms", []))
            calc_cfg["return_partial_hessian"] = True
            from pdb2reaction.core.dft_settings import finalize_dft_calculator_config
            finalize_dft_calculator_config(
                ctx, calc_cfg, output_dir=opt_cfg["out_dir"]
            )

            main_kind = kind
            flatten_kind = kind
            hessian_device = explicit_hessian_device(hess_device)

            # Pretty-print the resolved configuration
            out_dir_path = Path(opt_cfg["out_dir"]).resolve()

            # Default-verbosity entry summary (skipped in child mode).
            from pdb2reaction.core.utils import calculator_run_label, echo_run_summary
            echo_run_summary({
                "input": str(input_path),
                "backend": calculator_run_label(calc_cfg),
                "opt": f"{kind}, max_cycles={opt_cfg.get('max_cycles', '?')}",
                "out": str(out_dir_path),
            })

            click.echo(pretty_block("geom", format_geom_for_echo(geom_cfg)))
            click.echo(pretty_block("calc", format_geom_for_echo(calc_cfg)))
            click.echo(pretty_block("opt", {**opt_cfg, "out_dir": str(out_dir_path)}))
            echo_sopt = dict(lbfgs_cfg if kind == "lbfgs" else rfo_cfg)
            echo_sopt = strip_inherited_keys(echo_sopt, opt_cfg)
            click.echo(pretty_block(kind, echo_sopt))
            if show_config:
                click.echo(
                    pretty_block(
                        "yaml_layers",
                        {
                            "config": None if config_yaml is None else str(config_yaml),
                            "merged_keys": sorted(merged_yaml_cfg.keys()),
                        },
                    force=True)
                )
            if dist_freeze:
                display_pairs = []
                for (i, j, target) in dist_freeze:
                    label = (f"{target:.4f}" if target is not None else "<current>")
                    display_pairs.append((int(i) + 1, int(j) + 1, label))
                click.echo(
                    pretty_block(
                        "dist_freeze (input)",
                        {
                            "k (eV/Å^2)": float(bias_k),
                            "pairs_1based": display_pairs,
                        },
                    )
                )

            coord_type = geom_cfg.get("coord_type", GEOM_KW_DEFAULT["coord_type"])
            from pdb2reaction.core.utils import validate_geometry_config
            validate_geometry_config(geom_cfg)
            coord_kwargs = dict(geom_cfg)
            coord_kwargs.pop("coord_type", None)
            geometry = geom_loader(
                geom_input_path,
                coord_type=coord_type,
                **coord_kwargs,
            )
            resolved_dist_freeze: List[Tuple[int, int, float]] = []
            if dist_freeze:
                try:
                    resolved_dist_freeze = _resolve_dist_freeze_targets(
                        geometry, dist_freeze
                    )
                except click.BadParameter:
                    raise

            if dry_run:
                click.echo(
                    pretty_block(
                        "dry_run_plan",
                        {
                            "input_geometry": str(geom_input_path),
                            "output_dir": str(out_dir_path),
                            "optimizer_mode": str(kind),
                            "flatten_optimizer_mode": str(flatten_kind) if bool(flatten) else None,
                            "flatten": bool(flatten),
                            "convert_files": bool(convert_files),
                            "freeze_links": bool(freeze_links),
                            "tr_projection": geom_cfg["tr_projection"],
                            "will_run_optimization": True,
                            "will_write_final_geometry": True,
                        },
                    )
                )
                emit_dry_run_complete()
                return

            _reject_opt_output_collisions(
                out_dir_path,
                (
                    input_path, prepared_input.original_path, prepared_input.source_path,
                    geom_input_path, ref_pdb, config_yaml,
                    Path(calc_cfg["calc_file"]) if calc_cfg.get("calc_file") else None,
                ),
                prefix=opt_cfg.get("prefix", ""),
                dump_restart=opt_cfg.get("dump_restart", False),
            )
            out_dir_path.mkdir(parents=True, exist_ok=True)
            for name in _OPT_OPTIONAL_OUTPUTS:
                (out_dir_path / name).unlink(missing_ok=True)
            if not out_json:
                for name in ("result.json", "summary.json"):
                    (out_dir_path / name).unlink(missing_ok=True)

            # Attach the configured MLIP calculator.
            base_calc = create_calculator(**calc_cfg)
            geometry.set_calculator(base_calc)
            echo_resolved_device()

            if resolved_dist_freeze:
                click.echo(
                    pretty_block(
                        "dist_freeze (active)",
                        {
                            "k (eV/Å^2)": float(bias_k),
                            "pairs_1based": [
                                (int(i) + 1, int(j) + 1, float(f"{t:.4f}"))
                                for (i, j, t) in resolved_dist_freeze
                            ],
                        },
                    )
                )
                bias_calc = HarmonicBiasCalculator(base_calc, k=float(bias_k))
                bias_calc.set_pairs(resolved_dist_freeze)
                geometry.set_calculator(bias_calc)

            opt_calc = geometry.calculator
            if hessian_device is not None and (main_kind == "rfo" or flatten):
                opt_calc = HessianDeviceCalculator(opt_calc, hessian_device)
                geometry.set_calculator(opt_calc)
            common_kwargs = dict(opt_cfg)
            # Ensure paths (strings) are OK; Optimizer expects str, not Path
            common_kwargs["out_dir"] = str(out_dir_path)

            def _build_optimizer(run_kind: str, max_cycles: Optional[int] = None):
                budget = {} if max_cycles is None else {"max_cycles": max_cycles}
                if run_kind == "lbfgs":
                    lbfgs_args = {**lbfgs_cfg, **common_kwargs, **budget}
                    return LBFGS(geometry, **lbfgs_args)
                if run_kind == "rfo":
                    rfo_args = {**rfo_cfg, **common_kwargs, **budget}
                    rfo_args["flatten_enabled"] = bool(flatten)
                    return RFOptimizer(geometry, **rfo_args)
                raise click.BadParameter(f"Unknown optimizer kind '{run_kind}'.")

            # Seed RFO from the active PES. A coordinate-only IRC cache cannot
            # represent a newly configured distance restraint, so restrained
            # runs evaluate the exact wrapper and bypass that cache entirely.
            if main_kind == "rfo":
                _seed_rfo_initial_hessian(
                    geometry,
                    calc_cfg,
                    opt_calc,
                    restraints_active=bool(resolved_dist_freeze),
                    hess_device=hessian_device,
                )

            main_label = "LBFGS" if main_kind == "lbfgs" else "RFO"
            optimizer = _build_optimizer(main_kind)
            emit(f"\n====== Optimization ({main_label}) ======\n", narrative=True)
            optimizer.run()
            emit_optimizer_terminal_status(
                "opt",
                converged=getattr(optimizer, "is_converged", None),
                cycles=optimizer_cycle_count(optimizer),
                max_cycles=opt_cfg.get("max_cycles"),
                stalled=getattr(optimizer, "is_stalled", False),
                stop_reason=getattr(optimizer, "stop_reason", None) or None,
            )
            last_optimizer = optimizer
            rigid_projection_info: Dict[str, Any] = {}
            # Command-level --max-cycles budget shared with the flatten retries.
            opt_cycle_limit = opt_cfg.get("max_cycles")
            opt_cycles_spent = int(optimizer_cycle_count(optimizer) or 0)

            def _opt_budget_left() -> bool:
                return (
                    opt_cycle_limit is None
                    or int(opt_cycle_limit) - opt_cycles_spent > 0
                )

            # Flatten also runs after an energy-plateau stop, since flattening
            # can still remove the remaining imaginary modes.
            if flatten and not _opt_budget_left():
                click.echo("[flatten] Reached --max-cycles budget; skipping flatten loop.")
            elif flatten:
                emit("\n====== Optimization (Flatten loop) ======\n", narrative=True)

                geometry.set_calculator(None)
                calc_kwargs_for_flatten = dict(calc_cfg)
                calc_kwargs_for_flatten["out_hess_torch"] = True
                device = hessian_device or _torch_device(calc_cfg.get("device", "auto"))
                freeze_idx = list(geom_cfg.get("freeze_atoms", [])) if len(geom_cfg.get("freeze_atoms", [])) > 0 else None
                masses_amu = _safe_masses_amu(geometry.atomic_numbers)

                def _attach_opt_calc() -> None:
                    geometry.set_calculator(opt_calc)

                def _calc_freqs_and_modes() -> Tuple[np.ndarray, torch.Tensor]:
                    H = _calc_full_hessian_torch(
                        geometry,
                        calc_kwargs_for_flatten,
                        device,
                        calculator=opt_calc,
                    )
                    freqs_local, modes_local = _frequencies_cm_and_modes(
                        H,
                        geometry.atomic_numbers,
                        geometry.cart_coords.reshape(-1, 3),
                        device,
                        freeze_idx=freeze_idx,
                        tr_projection=geom_cfg["tr_projection"],
                        projection_info=rigid_projection_info,
                        frequency_zero_cutoff_cm=frequency_zero_cutoff_cm,
                        expand_modes=False,
                    )
                    rigid_projection_info.update({
                        "hessian_space": (
                            "full" if H.shape[0] == 3 * len(geometry.atomic_numbers)
                            else "active"
                        ),
                        "raw_hessian_shape": list(H.shape),
                        "source": "opt_flatten",
                    })
                    del H
                    return freqs_local, modes_local

                freqs_cm, modes = _calc_freqs_and_modes()
                neg_mask = resolved_imaginary_mask(
                    freqs_cm, frequency_zero_cutoff_cm
                )
                n_imag = int(np.sum(neg_mask))
                ims = [float(x) for x in freqs_cm[neg_mask]]
                emit(f"[Imaginary modes] n={n_imag} ({ims})", narrative=True)

                for it in range(OPT_FLATTEN_MAX_ITER):
                    if n_imag == 0:
                        break
                    if not _opt_budget_left():
                        click.echo("[flatten] Reached --max-cycles budget; stopping flatten loop.")
                        break
                    click.echo(f"[flatten] iteration {it + 1}/{OPT_FLATTEN_MAX_ITER}")
                    did_flatten = _flatten_all_imag_modes_for_geom(
                        geometry,
                        masses_amu,
                        calc_kwargs_for_flatten,
                        freqs_cm,
                        modes,
                        frequency_zero_cutoff_cm,
                        OPT_FLATTEN_AMP_ANG,
                        calculator=opt_calc,
                        active_atoms=rigid_projection_info.get("active_atoms"),
                    )
                    if not did_flatten:
                        click.echo("[flatten] No eligible imaginary modes to flatten; stopping.")
                        break

                    _attach_opt_calc()
                    retry_max_cycles = (
                        None
                        if opt_cycle_limit is None
                        else int(opt_cycle_limit) - opt_cycles_spent
                    )
                    trj_path = last_optimizer.get_path_for_fn("optimization_trj.xyz")
                    prior_trj = (
                        trj_path.read_text(encoding="utf-8")
                        if bool(opt_cfg["dump"]) and trj_path.is_file()
                        else ""
                    )
                    optimizer = _build_optimizer(flatten_kind, max_cycles=retry_max_cycles)
                    restart_label = "LBFGS" if flatten_kind == "lbfgs" else "RFO"
                    emit(f"\n====== Optimization ({restart_label}, flatten retry) ======\n", narrative=True)
                    optimizer.run()
                    if bool(opt_cfg["dump"]) and prior_trj:
                        retry_trj = trj_path.read_text(encoding="utf-8") if trj_path.is_file() else ""
                        trj_path.write_text(prior_trj + retry_trj, encoding="utf-8")
                    emit_optimizer_terminal_status(
                        "opt",
                        converged=getattr(optimizer, "is_converged", None),
                        cycles=optimizer_cycle_count(optimizer),
                        max_cycles=retry_max_cycles,
                        stalled=getattr(optimizer, "is_stalled", False),
                        stop_reason=getattr(optimizer, "stop_reason", None) or None,
                    )
                    last_optimizer = optimizer
                    opt_cycles_spent += int(optimizer_cycle_count(optimizer) or 0)

                    geometry.set_calculator(None)
                    freqs_cm, modes = _calc_freqs_and_modes()
                    neg_mask = resolved_imaginary_mask(
                        freqs_cm, frequency_zero_cutoff_cm
                    )
                    n_imag = int(np.sum(neg_mask))
                    ims = [float(x) for x in freqs_cm[neg_mask]]
                    emit(f"[Imaginary modes] n={n_imag} ({ims})", narrative=True)

                if n_imag > 0:
                    click.echo(
                        f"[flatten] WARNING: Remaining imaginary modes after the flatten loop: {n_imag}",
                        err=True,
                    )
                if torch.cuda.is_available():
                    torch.cuda.empty_cache()
                projection_block = pretty_block(
                    "rigid_projection", rigid_projection_info
                )
                if projection_block:
                    click.echo(projection_block)

            # Final geometry location (Optimizer sets final_fn during run)
            final_xyz_path = (
                last_optimizer.final_fn
                if isinstance(last_optimizer.final_fn, Path)
                else Path(last_optimizer.final_fn)
            )
            _convert_outputs(
                prepared_input=prepared_input,
                out_dir=out_dir_path,
                dump=bool(opt_cfg["dump"]),
                get_trj_fn=last_optimizer.get_path_for_fn,
                final_xyz_path=final_xyz_path,
            )

            from pdb2reaction.core.utils import write_result_json
            final_energy_hartree = unbiased_energy_hartree(geometry, base_calc)
            result_data = {
                "status": optimizer_terminal_status(last_optimizer),
                "energy_hartree": final_energy_hartree,
                "n_opt_cycles": opt_cycles_spent,
                "opt_mode": str(opt_mode_effective),
                "charge": calc_cfg["charge"],
                "spin": calc_cfg["spin"],
                **_opt_result_provenance(calc_cfg),
                "n_atoms": len(geometry.atoms),
                "n_freeze_atoms": len(geom_cfg.get("freeze_atoms", [])),
                "solvent": calc_cfg.get("solvent", "none"),
                "thresh": opt_cfg.get("thresh", "gau"),
                "max_cycles": opt_cfg.get("max_cycles"),
                "input_file": str(prepared_input.display_path),
                "files": {
                    "final_geometry_xyz": str(final_xyz_path.name),
                },
            }
            # Additive stop_reason, present only for a non-converged stop
            # (stalled/stopped) so a genuinely converged run's JSON stays
            # byte-compatible.
            _opt_stop_reason = getattr(last_optimizer, "stop_reason", "") or ""
            if _opt_stop_reason:
                result_data["stop_reason"] = _opt_stop_reason
            if rigid_projection_info:
                result_data["rigid_projection"] = dict(rigid_projection_info)
            _final_forces = optimizer_final_forces(last_optimizer)
            if _final_forces is not None:
                result_data["final_max_force"], result_data["final_rms_force"] = _final_forces
            # Convergence thresholds (numeric values for the named preset)
            if hasattr(last_optimizer, 'convergence') and last_optimizer.convergence:
                result_data["convergence_thresholds"] = {k: float(v) for k, v in last_optimizer.convergence.items()}
            # Final step convergence values
            if hasattr(last_optimizer, 'max_steps') and last_optimizer.max_steps:
                result_data["final_max_step"] = float(last_optimizer.max_steps[-1])
                result_data["final_rms_step"] = float(last_optimizer.rms_steps[-1])
            # Add PDB/CIF/GJF companions if generated.
            for ext in (".pdb", ".cif", ".gjf"):
                f = out_dir_path / f"final_geometry{ext}"
                if f.exists():
                    result_data["files"][f"final_geometry_{ext[1:]}"] = f.name
            # Add trajectory files if they exist
            for name in ("optimization_trj.xyz", "optimization.pdb", "optimization.cif"):
                _tf = out_dir_path / name
                if _tf.exists():
                    key = name.replace(".", "_").replace("-", "_")
                    result_data["files"][key] = name
            record_completion(result_data, command='opt')
            if out_json:
                write_result_json(
                    out_dir_path, result_data,
                    command="opt",
                    elapsed_seconds=time.perf_counter() - time_start,
                )

            emit(
                format_elapsed("[time] Elapsed Time for Opt", time_start),
                narrative=True,
            )

    run_cli(
        _run,
        label="optimization",
        zero_step_exc=ZeroStepLength,
        zero_step_msg="ERROR: Step length fell below the minimum allowed (ZeroStepLength).",
        opt_exc=OptimizationError,
        opt_msg="ERROR: Optimization failed - {exc}",
        out_dir=error_out_dir,
        command="opt",
        time_start=time_start,
        unrecorded_exc=(_OptOutputCollisionError,),
    )

cli.callback = completion_guard(cli.callback)
