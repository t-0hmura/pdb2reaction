# pdb2reaction/workflows/freq.py

"""
Vibrational frequency analysis with PHVA support and thermochemistry output.

Example:
    pdb2reaction freq -i a.pdb -q 0 -m 1

For detailed documentation, see: docs/freq.md
"""

from __future__ import annotations

from pdb2reaction.cli.completion import completion_guard

import gc
import logging
import sys
import textwrap
from dataclasses import replace
from pathlib import Path
from typing import Any, Optional

import click
from pdb2reaction.core.output import emit
import numpy as np
import torch
import yaml
import time

# ---------------- pysisyphus / pdb2reaction imports ----------------
from pysisyphus.helpers import geom_loader
from pysisyphus.constants import BOHR2ANG, AMU2AU
from pdb2reaction.workflows._hessian_device import _resolve_hessian_device, place_hessian

# Compatibility re-exports from the dependency-free bundled-engine module.
from pysisyphus.normal_modes import (  # noqa: F401
    _safe_masses_amu,
    _mw_projected_hessian,
    _mass_weighted_hessian,
    _frequencies_cm_and_modes,
    _mw_mode_to_cart,
    DEFAULT_FREQUENCY_ZERO_CUTOFF_CM,
    frequency_criterion_info,
    normalize_frequency_zero_cutoff_cm,
    resolved_imaginary_mask,
)

# local helpers from pdb2reaction
from pdb2reaction.backends import create_calculator
from pdb2reaction.core.defaults import GEOM_KW_DEFAULT, FREQ_CALC_KW, FREQ_KW, THERMO_KW, apply_backend_defaults
from pdb2reaction.core.utils import (
    apply_yaml_overrides,
    convert_xyz_like_outputs,
    xyz_frames_as_read,
    pretty_block,
    format_geom_for_echo,
    emit_dry_run_complete,
    format_elapsed,
    PreparedInputStructure,
    prepare_input_structure,
    apply_ref_pdb_override,
    resolve_charge_spin,
    validate_charge_spin_for_prepared,
    set_convert_file_enabled,
    resolve_freeze_atoms,
    cli_param_overridden,
    yaml_freeze_to_internal,
    _parse_freeze_atoms,
    merge_freeze_atom_indices,
    reject_altloc_integer_indices,
    echo_resolved_device,
)
from pdb2reaction.cli.common_options import add_ml_charge_spin_options, add_precision_option, add_compile_option, add_backend_model_option, add_calc_file_option, add_deterministic_option, add_allow_charge_mult_mismatch_option, add_dft_calculator_options, add_solvent_xtb_cmd_option, apply_solvent_xtb_cmd_override
from pdb2reaction.cli.decorators import load_merged_yaml_cfg, render_cli_exception

logger = logging.getLogger(__name__)


def _format_mode_accounting(
    physical_mode_count: int,
    active_dof: int,
    projection_info: dict,
) -> str:
    """Return one compact, auditable mode-count equation for the console."""
    rigid_count = int(projection_info.get("effective_rank", 0))
    near_zero_count = int(projection_info.get("near_zero_mode_count", 0))
    cutoff = float(projection_info.get("frequency_zero_cutoff_cm", 0.0))
    return (
        f"{physical_mode_count} modes = {active_dof} active DOF - "
        f"{rigid_count} rigid; {near_zero_count} near-zero retained "
        f"(|ν|≤{cutoff:.1f} cm⁻¹)"
    )


def _torch_device(auto: str = "auto") -> torch.device:
    if auto == "auto":
        return torch.device("cuda" if torch.cuda.is_available() else "cpu")
    return torch.device(auto)


def _calc_full_hessian_torch(
    geom,
    calc_kwargs: dict,
    device: torch.device,
    *,
    refresh_geom_meta: bool = False,
    calculator=None,
    cache_geometry: bool = True,
    cache_on_device: bool = False,
    result_metadata: Optional[dict] = None,
) -> torch.Tensor:
    """
    Return Hessian as torch.Tensor in Hartree/Bohr^2 (3N or 3N_act square).

    Reuses Geometry-level Hessian cache when available so repeated requests on the
    same coordinates do not trigger extra calculator evaluations.

    Parameters
    ----------
    refresh_geom_meta : bool, default False
        Accepted for compatibility; currently a no-op here. When
        ``cache_geometry`` is true, ``geom.set_results(results)``
        refreshes ``geom.within_partial_hessian`` via ``Geometry.set_results``;
        standalone frequency analysis deliberately leaves that dense cache off.
    calculator : optional
        An already-resolved evaluator for the active PES. When supplied, the
        Geometry cache is intentionally bypassed because a coordinate-only
        cache cannot prove that it represents this evaluator's restraints.
    cache_geometry : bool, default True
        Store the result on ``geom`` and return a protective clone. Standalone
        frequency analysis sets this to false because it consumes the Hessian
        once and must not keep a second dense GPU copy alive.
    cache_on_device : bool, default False
        Also place the geometry's cached Hessian on the requested device.
    """
    def _to_torch(H_obj: Any, clone: bool = True) -> torch.Tensor:
        if isinstance(H_obj, torch.Tensor):
            t = H_obj.to(device=device)
            return t.clone() if clone else t
        return torch.as_tensor(H_obj, device=device)

    cached = getattr(geom, "_hessian", None) if calculator is None else None
    if cached is not None:
        return _to_torch(cached, clone=True)

    calc = calculator
    owns_calculator = calc is None
    if calc is None:
        kw = dict(calc_kwargs or {})
        kw["out_hess_torch"] = True
        calc = create_calculator(**kw)
        echo_resolved_device()
    try:
        results = calc.get_hessian(geom.atoms, geom.cart_coords)
    finally:
        if owns_calculator:
            close = getattr(calc, "close", None)
            if callable(close):
                close()
    if result_metadata is not None and results.get("energy") is not None:
        energy = float(results["energy"])
        if np.isfinite(energy):
            result_metadata["energy"] = energy

    # Keep Geometry cache in sync so optimizers/freq analysis can share one Hessian
    # evaluation on unchanged coordinates.
    if cache_geometry:
        if cache_on_device:
            results = {**results, "hessian": place_hessian(results["hessian"], device)}
        try:
            geom.set_results(results)
        except Exception:
            import logging
            logging.getLogger(__name__).warning(
                "Failed to set Hessian results on Geometry cache", exc_info=True
            )

    # Clone so downstream in-place mass-weighting / TR projection does not
    # poison the Hessian cached on the Geometry object.
    return _to_torch(results["hessian"], clone=cache_geometry)


def _calc_energy(geom, calc_kwargs: dict, calc=None) -> float:
    """
    Compute electronic energy (Hartree) from the configured calculator.
    """
    owns_calculator = calc is None
    if calc is None:
        calc = create_calculator(**calc_kwargs)
    geom.set_calculator(calc)
    try:
        E = float(geom.energy)
    finally:
        geom.set_calculator(None)
        if owns_calculator:
            close = getattr(calc, "close", None)
            if callable(close):
                close()
    if not np.isfinite(E):
        raise ValueError("Electronic energy must be finite for thermochemistry.")
    return E


def _dump_hessian_file(path, H, geom, active_dofs, *, label: str = "freq") -> Path:
    """Write a ``--dump-hess`` file holding the ``active_dofs`` block of ``H``."""
    from pdb2reaction.io.hessian_file import save_hessian_file

    hess = H.detach().cpu().numpy() if isinstance(H, torch.Tensor) else np.asarray(H)
    dofs = [int(d) for d in active_dofs]
    if hess.shape[0] == geom.cart_coords.size and len(dofs) != hess.shape[0]:
        hess = hess[np.ix_(dofs, dofs)]
    written = save_hessian_file(path, hess)
    emit(f"[{label}] Hessian saved → {written} (shape={hess.shape})", narrative=True)
    return written


def _fmt_ha(x: float) -> str:
    return f"{float(x): .6f} Ha"


def _fmt_cal(x: float) -> str:
    return f"{float(x): .2f} cal/mol"


def _fmt_calK(x: float) -> str:
    return f"{float(x): .2f} cal/(mol*K)"


def _write_mode_trj_and_pdb(geom,
                            mode_vec_3N: np.ndarray,
                            out_trj: Path,
                            amplitude_ang: float = 0.8,
                            n_frames: int = 20,
                            comment: str = "mode",
                            ref_pdb: Optional[Path] = None,
                            write_pdb: bool = True,
                            prepared_input: Optional["PreparedInputStructure"] = None,
                            out_pdb: Optional[Path] = None) -> None:
    """
    Write a single mode trajectory as _trj.xyz (XYZ-like) and optionally .pdb.

    If `ref_pdb` is provided and is a .pdb file, the .pdb is generated by
    converting the _trj.xyz using the input PDB as the template.
    Set `write_pdb=False` to skip PDB generation.
    """
    ref_ang = geom.cart_coords.reshape(-1, 3) * BOHR2ANG
    mode = mode_vec_3N.reshape(-1, 3).copy()
    mode /= np.linalg.norm(mode)

    # _trj.xyz (concatenated XYZ-like trajectory)
    try:
        from pysisyphus.xyzloader import make_trj_str  # type: ignore
        amp_ang = amplitude_ang
        steps = np.sin(2.0 * np.pi * np.arange(n_frames) / n_frames)[:, None, None] * (amp_ang * mode[None, :, :])
        traj_ang = ref_ang[None, :, :] + steps  # (T,N,3) in Å
        comments = [f"{comment}  frame={i+1}/{n_frames}" for i in range(n_frames)]
        trj_str = make_trj_str(geom.atoms, traj_ang, comments=comments)
        out_trj.write_text(trj_str, encoding="utf-8")
        written_ang = traj_ang
    except Exception:
        written_ang = None
        with out_trj.open("w", encoding="utf-8") as f:
            for i in range(n_frames):
                phase = np.sin(2.0 * np.pi * i / n_frames)
                coords = ref_ang + phase * amplitude_ang * mode
                f.write(f"{len(geom.atoms)}\n{comment} frame={i+1}/{n_frames}\n")
                for sym, (x, y, z) in zip(geom.atoms, coords):
                    f.write(f"{sym:2s} {x: .8f} {y: .8f} {z: .8f}\n")

    needs_pdb = write_pdb and out_pdb is not None

    if not needs_pdb:
        return

    ref_for_conv = ref_pdb if (ref_pdb and ref_pdb.suffix.lower() == ".pdb") else None
    try:
        # Pass the frames as the converter would read them back from out_trj.
        as_read = (
            xyz_frames_as_read(geom.atoms, written_ang)
            if written_ang is not None and ref_for_conv is not None
            else None
        )
        convert_xyz_like_outputs(
            out_trj,
            prepared_input,  # type: ignore[arg-type]
            ref_pdb_path=ref_for_conv,
            out_pdb_path=out_pdb if needs_pdb else None,
            xyz_frames=as_read,
        )
    except Exception as e:
        click.echo(
            f"[convert] WARNING: Failed to convert mode trajectory '{out_trj.name}' to PDB: {e}",
            err=True,
        )


# Geometry defaults (local copy for CLI)
GEOM_KW = dict(GEOM_KW_DEFAULT)

# Calc defaults for freq (from defaults.py)
CALC_KW = FREQ_CALC_KW


def _validated_symmetry_number(value: object) -> Optional[int]:
    """Return an external rotational symmetry number accepted by thermoanalysis."""
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, int) or value < 1:
        raise click.UsageError(
            "thermo.symmetry_number must be an integer greater than or equal to 1."
        )
    return int(value)


def _validated_thermo_condition(value: object, *, name: str) -> float:
    """Return a finite, strictly positive thermochemistry state variable."""
    if isinstance(value, bool):
        raise click.UsageError(
            f"thermo.{name} must be a finite number greater than zero."
        )
    try:
        resolved = float(value)
    except (TypeError, ValueError) as exc:
        raise click.UsageError(
            f"thermo.{name} must be a finite number greater than zero."
        ) from exc
    if not np.isfinite(resolved) or resolved <= 0.0:
        raise click.UsageError(
            f"thermo.{name} must be a finite number greater than zero."
        )
    return resolved


def _validate_freq_thermo_config(
    freq_cfg: Dict[str, Any], thermo_cfg: Dict[str, Any]
) -> None:
    """Validate and normalize the frequency/thermochemistry configuration."""

    thermo_cfg["symmetry_number"] = _validated_symmetry_number(
        thermo_cfg.get("symmetry_number")
    )
    thermo_cfg["temperature"] = _validated_thermo_condition(
        thermo_cfg.get("temperature"), name="temperature"
    )
    thermo_cfg["pressure_atm"] = _validated_thermo_condition(
        thermo_cfg.get("pressure_atm"), name="pressure_atm"
    )
    sort_value = str(freq_cfg.get("sort", FREQ_KW["sort"])).strip().lower()
    if sort_value not in {"value", "abs"}:
        raise click.BadParameter(
            "freq.sort must be one of: value, abs.", param_hint="--sort"
        )
    freq_cfg["sort"] = sort_value
    max_write_value = freq_cfg.get("max_write")
    n_frames_value = freq_cfg.get("n_frames")
    amplitude_value = freq_cfg.get("amplitude_ang")
    if (
        isinstance(max_write_value, bool)
        or not isinstance(max_write_value, (int, np.integer))
        or int(max_write_value) < 0
    ):
        raise click.BadParameter(
            f"freq.max_write must be a non-negative integer, got {max_write_value!r}."
        )
    if (
        isinstance(n_frames_value, bool)
        or not isinstance(n_frames_value, (int, np.integer))
        or int(n_frames_value) < 1
    ):
        raise click.BadParameter(
            f"freq.n_frames must be a positive integer, got {n_frames_value!r}."
        )
    try:
        amplitude_value = float(amplitude_value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise click.BadParameter(
            f"freq.amplitude_ang must be finite, got {amplitude_value!r}."
        ) from exc
    if not np.isfinite(amplitude_value):
        raise click.BadParameter(
            f"freq.amplitude_ang must be finite, got {amplitude_value!r}."
        )
    freq_cfg["max_write"] = int(max_write_value)
    freq_cfg["n_frames"] = int(n_frames_value)
    freq_cfg["amplitude_ang"] = amplitude_value
    try:
        freq_cfg["zero_cutoff_cm"] = normalize_frequency_zero_cutoff_cm(
            freq_cfg.get("zero_cutoff_cm", DEFAULT_FREQUENCY_ZERO_CUTOFF_CM)
        )
    except (TypeError, ValueError) as exc:
        raise click.BadParameter(
            f"freq.zero_cutoff_cm must be finite and non-negative, got "
            f"{freq_cfg.get('zero_cutoff_cm')!r}."
        ) from exc


def _prepare_thermo_output_paths(
    out_dir: Path,
    *,
    protected_inputs: tuple[Optional[Path], ...] = (),
) -> tuple[Path, Path]:
    """Invalidate a prior thermochemistry generation before real work starts."""
    thermo_yaml = Path(out_dir) / "thermoanalysis.yaml"
    thermo_yaml_tmp = Path(out_dir) / "thermoanalysis.yaml.tmp"
    reserved = {thermo_yaml.resolve(), thermo_yaml_tmp.resolve()}
    for protected in protected_inputs:
        if protected is not None and Path(protected).resolve() in reserved:
            raise click.UsageError(
                f"Configuration input {protected} collides with a reserved "
                f"frequency output path under {out_dir}."
            )
    thermo_yaml.unlink(missing_ok=True)
    thermo_yaml_tmp.unlink(missing_ok=True)
    return thermo_yaml, thermo_yaml_tmp


def _prepare_frequency_output_paths(
    out_dir: Path,
    *,
    protected_inputs: tuple[Optional[Path], ...] = (),
) -> tuple[Path, Path]:
    """Invalidate every public artifact owned by one real frequency run."""
    out_dir = Path(out_dir)
    owned = [
        out_dir / "frequencies_cm-1.txt",
        out_dir / "result.json",
        out_dir / "summary.json",
        *out_dir.glob("mode_*cm-1_trj.xyz"),
        *out_dir.glob("mode_*cm-1.pdb"),
        *out_dir.glob("mode_*cm-1.cif"),
    ]
    reserved = {path.resolve() for path in owned}
    for protected in protected_inputs:
        if protected is not None and Path(protected).resolve() in reserved:
            raise click.UsageError(
                f"Input {protected} collides with a reserved frequency output "
                f"path under {out_dir}."
            )
    thermo_paths = _prepare_thermo_output_paths(
        out_dir,
        protected_inputs=protected_inputs,
    )
    for path in owned:
        path.unlink(missing_ok=True)
    return thermo_paths



@click.command(
    help="Vibrational frequency analysis with mode trajectories and a thermochemistry summary.",
    context_settings={"help_option_names": ["-h", "--help"]},
)
# NOTE: the workers/workers_per_node help text below is intentionally explicit:
# freq DOES support workers>1 (FD Hessian path). Do not shorten the parenthetical
# when trimming docs — the verbose form is what disambiguates the supported case.
@click.option(
    "-i", "--input",
    "input_path",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    required=True,
    help="Input structure file (.pdb, .cif, .mmcif, .xyz, .gjf, ...).",
)
@click.option(
    "--uma-workers",
    "--workers",
    "workers",
    type=int,
    default=CALC_KW["workers"],
    show_default=True,
    help="MLIP predictor workers; >1 spawns a parallel predictor (needs fairchem-core[ray]). With UMA, workers>1 plus an explicit Analytical Hessian request is an error; use workers=1 or FiniteDifference.",
)
@click.option(
    "--uma-workers-per-node",
    "--workers-per-node",
    "workers_per_node",
    type=int,
    default=CALC_KW["workers_per_node"],
    show_default=True,
    help="Workers per node when using a parallel MLIP predictor (workers>1).",
)
@click.option(
    "--freeze-links/--no-freeze-links",
    "freeze_links",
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
    help="Convert XYZ/TRJ outputs into PDB companions when a PDB template is available.",
)
@click.option(
    "--ref-pdb",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    default=None,
    help="Reference PDB/mmCIF topology to use when the input is XYZ/GJF (keeps XYZ coordinates).",
)
@click.option("--max-write", type=int, default=FREQ_KW["max_write"], show_default=True,
              help="How many modes to export (after sorting by --sort).")
@click.option("--amplitude-ang", type=float, default=FREQ_KW["amplitude_ang"], show_default=True,
              help="Mode-trajectory amplitude (Å) used for both _trj.xyz and .pdb.")
@click.option("--n-frames", type=int, default=FREQ_KW["n_frames"], show_default=True,
              help="Number of frames per mode trajectory.")
@click.option("--sort", type=click.Choice(["value", "abs"]), default="value", show_default=True,
              help="Sort modes by 'value' (cm^-1) or by absolute value.")
@click.option("-o", "--out-dir", type=str, default=FREQ_KW["out_dir"], show_default=True, help="Output directory.")
@click.option(
    "--config",
    "config_yaml",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    default=None,
    help="Base YAML configuration file applied before explicit CLI options.",
)
# Thermochemistry options
@click.option("--temperature", type=float, default=THERMO_KW["temperature"], show_default=True,
              help="Temperature (K) for thermochemistry summary.")
@click.option("--pressure", "pressure_atm",
              type=float, default=THERMO_KW["pressure_atm"], show_default=True,
              help="Pressure (atm) for thermochemistry summary.")
@click.option(
    "--dump/--no-dump",
    "dump",
    default=THERMO_KW["dump"],
    show_default=True,
    help="Write 'thermoanalysis.yaml' under out-dir.",
)
@click.option(
    "--show-config/--no-show-config",
    "show_config",
    default=False,
    show_default=True,
    help="Print the loaded YAML file and its top-level keys, then continue.",
)
@click.option(
    "--dry-run/--no-dry-run",
    "dry_run",
    default=False,
    show_default=True,
    help="Validate options and inputs without running frequency analysis.",
)
@click.option(
    "--read-hess",
    "read_hess",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Use the Hessian in this .npy file (e.g. from freq or tsopt "
         "--dump-hess) instead of computing it: the Cartesian Hessian of the "
         "input geometry in Hartree/bohr^2, for all atoms or only the movable ones.",
)
@click.option(
    "--dump-hess",
    "dump_hess",
    type=click.Path(dir_okay=False),
    default=None,
    help="Save the Hessian as a NumPy .npy array (Cartesian, Hartree/bohr^2; "
         "movable atoms only when atoms are frozen) for '--read-hess' in freq, "
         "tsopt, or irc, or for other programs.",
)
@click.option(
    "--out-json/--no-out-json",
    "out_json",
    default=False,
    show_default=True,
    help="Write result.json to the output directory.",
)
# Hessian calculation mode
@click.option("--hessian-calc-mode",
              type=click.Choice(["FiniteDifference", "Analytical"], case_sensitive=False),
              default=None, show_default="FiniteDifference",
              help="How the backend computes the Hessian.")
@click.option(
    "--hess-device",
    "hess_device",
    type=click.Choice(["auto", "cuda", "cpu"], case_sensitive=False),
    default="auto",
    show_default=True,
    help=(
        "Device used to store and diagonalize the Hessian. Use 'cpu' to offload "
        "diagonalization from the GPU (does not affect the calculator device)."
    ),
)
@click.option("-b", "--backend", type=click.Choice(["uma", "orb", "mace", "aimnet2", "dft"]), default="uma",
              show_default=True, help="Energy/force calculator backend.")
@click.option("--solvent", default="none", show_default=True,
              help="Optional xTB or AnySolv solvent correction for MLIP backends; dft uses native PySCF PCM/SMD. 'none' disables it. AnySolv MoE is recommended for accuracy-sensitive reaction calculations; see docs for model access and setup.")
@click.option("--solvent-model", "solvent_model", default="alpb", type=click.Choice(["alpb", "cpcmx", "anysolv", "pcm", "smd"]),
              show_default=True, help="Solvent model: ALPB or AnySolv for MLIP backends, or PCM/SMD for dft. CPCMx supports energy-only evaluation in trj2fig and is rejected here. For AnySolv, MoE is recommended; select its weights with calc.anysolv_checkpoint (see docs for model access).")
@add_solvent_xtb_cmd_option()
@add_ml_charge_spin_options()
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
    freeze_links: bool,
    freeze_atoms_text: Optional[str],
    convert_files: bool,
    ref_pdb: Optional[Path],
    max_write: int,
    amplitude_ang: float,
    n_frames: int,
    sort: str,
    out_dir: str,
    config_yaml: Optional[Path],
    # thermo
    temperature: float,
    pressure_atm: float,
    dump: bool,
    show_config: bool,
    dry_run: bool,
    read_hess: Optional[str],
    dump_hess: Optional[str],
    out_json: bool,
    # hessian
    hessian_calc_mode: Optional[str],
    hess_device: str,
    # backend
    backend: str,
    solvent: str,
    solvent_model: str,
    precision: Optional[str],
    compile_model: Optional[bool],
    backend_model: Optional[str],
    calc_file: Optional[str],
    calc_factory: Optional[str],
) -> None:
    merged_yaml_cfg, config_layer_cfg = load_merged_yaml_cfg(config_yaml)
    from pdb2reaction.core.utils import resolve_configured_charge_spin
    charge, spin = resolve_configured_charge_spin(
        merged_yaml_cfg, charge=charge, spin=spin, ligand_charge=ligand_charge,
    )

    time_start = time.perf_counter()
    set_convert_file_enabled(convert_files)
    prepared_input = prepare_input_structure(input_path)
    # Click closes the context for normal returns, dry-run, UsageError/SystemExit,
    # and execution exceptions. Register ownership immediately so every path
    # after successful preparation has the same cleanup boundary.
    ctx.call_on_close(prepared_input.cleanup)
    apply_ref_pdb_override(prepared_input, ref_pdb)
    geom_input_path = prepared_input.geom_path
    source_path = prepared_input.source_path
    charge, spin = resolve_charge_spin(
        prepared_input,
        charge,
        spin,
        ligand_charge=ligand_charge,
        prefix="[freq]",
    )
    validate_charge_spin_for_prepared(prepared_input, charge, spin)

    geom_cfg = dict(GEOM_KW)
    calc_cfg = dict(CALC_KW)
    freq_cfg = dict(FREQ_KW)
    thermo_cfg = dict(THERMO_KW)
    thermo_paths = (("thermo",), ("freq", "thermo"))

    apply_yaml_overrides(
        config_layer_cfg,
        [
            (geom_cfg, (("geom",),)),
            (calc_cfg, (("calc",),)),
            (freq_cfg, (("freq",),)),
            (thermo_cfg, thermo_paths),
        ],
    )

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
    # Precision: the `--precision` CLI flag wins, else the config's calc.precision
    # (see apply_effective_precision — the `all` pipeline propagates precision via
    # the config, invoking children with --config and no --precision, so orb child
    # stages silently fell back to float32-high/TF32 before this).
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
    if cli_param_overridden(ctx, "hessian_calc_mode") and hessian_calc_mode is not None:
        calc_cfg["hessian_calc_mode"] = str(hessian_calc_mode)
    if cli_param_overridden(ctx, "max_write"):
        freq_cfg["max_write"] = int(max_write)
    if cli_param_overridden(ctx, "amplitude_ang"):
        freq_cfg["amplitude_ang"] = float(amplitude_ang)
    if cli_param_overridden(ctx, "n_frames"):
        freq_cfg["n_frames"] = int(n_frames)
    if cli_param_overridden(ctx, "sort"):
        freq_cfg["sort"] = str(sort)
    if cli_param_overridden(ctx, "out_dir"):
        freq_cfg["out_dir"] = str(out_dir)
    if cli_param_overridden(ctx, "temperature"):
        thermo_cfg["temperature"] = float(temperature)
    if cli_param_overridden(ctx, "pressure_atm"):
        thermo_cfg["pressure_atm"] = float(pressure_atm)
    if cli_param_overridden(ctx, "dump"):
        thermo_cfg["dump"] = bool(dump)

    # `charge` / `spin` were already resolved (CLI -q/-m, gjf metadata,
    # --ligand-charge derivation) at the top of cli via resolve_charge_spin
    # and validated via validate_charge_spin_for_prepared. Assign directly;
    # an earlier .get("charge", charge) idiom silently returned the
    # CALC_KW default 0 when -q was not passed.
    calc_cfg["charge"] = int(charge)
    calc_cfg["spin"] = int(spin)

    _validate_freq_thermo_config(freq_cfg, thermo_cfg)
    from pysisyphus.tr_projection import normalize_tr_projection_mode
    geom_cfg["tr_projection"] = normalize_tr_projection_mode(
        geom_cfg.get("tr_projection")
    )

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
    resolve_freeze_atoms(geom_cfg, source_path, freeze_links, on_error="warn")

    # Ensure calc config reflects the geometry freeze list used in the run.
    calc_cfg["freeze_atoms"] = list(geom_cfg.get("freeze_atoms", []))
    calc_cfg["return_partial_hessian"] = True
    from pdb2reaction.core.dft_settings import finalize_dft_calculator_config
    finalize_dft_calculator_config(
        ctx, calc_cfg, output_dir=freq_cfg.get("out_dir", out_dir)
    )

    out_dir_path = Path(freq_cfg.get("out_dir", out_dir)).resolve()

    if hess_device.lower() != "auto":
        # An explicit cuda request without CUDA fails here, also under --dry-run (as in irc).
        try:
            _resolve_hessian_device(hess_device, torch.cuda.is_available())
        except ValueError as exc:
            raise click.ClickException(str(exc)) from exc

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

    if dry_run:
        click.echo(
            pretty_block(
                "dry_run_plan",
                {
                    "input_geometry": str(geom_input_path),
                    "output_dir": str(out_dir_path),
                    "freeze_links": bool(freeze_links),
                    "convert_files": bool(convert_files),
                    "will_run_frequency_analysis": True,
                    "will_write_modes": int(freq_cfg["max_write"]) > 0,
                    "will_dump_thermo_yaml": bool(thermo_cfg.get("dump", False)),
                    "tr_projection": geom_cfg["tr_projection"],
                },
            )
        )
        emit_dry_run_complete()
        return

    out_dir_path.mkdir(parents=True, exist_ok=True)
    # A real invocation owns this exact output generation.  Invalidate both
    # published and staged thermochemistry before any calculator or Hessian
    # operation can fail, including under --no-dump.
    _thermo_yaml, _thermo_yaml_tmp = _prepare_frequency_output_paths(
        out_dir_path,
        protected_inputs=(
            input_path,
            geom_input_path,
            source_path,
            ref_pdb,
            config_yaml,
            Path(read_hess) if read_hess else None,
            Path(dump_hess) if dump_hess else None,
        ),
    )

    # Default-verbosity entry summary (skipped in child mode).
    from pdb2reaction.core.utils import calculator_run_label, echo_run_summary
    echo_run_summary({
        "input": str(input_path),
        "backend": calculator_run_label(calc_cfg),
        "out": str(out_dir_path),
    })

    # Pretty-print config summary
    click.echo(pretty_block("geom", format_geom_for_echo(geom_cfg)))
    click.echo(pretty_block("calc", format_geom_for_echo(calc_cfg)))
    click.echo(pretty_block("freq", {**freq_cfg, "out_dir": str(out_dir_path)}))
    thermo_block = {
        "temperature": thermo_cfg["temperature"],
        "pressure_atm": thermo_cfg["pressure_atm"],
        "symmetry_number": thermo_cfg["symmetry_number"],
        "dump": thermo_cfg["dump"],
    }
    click.echo(pretty_block("thermo", thermo_block))

    # freq builds a Cartesian Hessian, so it always loads Cartesian coordinates
    # (geom.coord_type from YAML, including the value written by `all`, is ignored).
    coord_type = "cart"
    from pdb2reaction.core.utils import validate_geometry_config
    validate_geometry_config(geom_cfg)
    coord_kwargs = dict(geom_cfg)
    coord_kwargs.pop("coord_type", None)
    geometry = geom_loader(geom_input_path, coord_type=coord_type, **coord_kwargs)

    # Masses (AU tensor for TR projection & MW->Cart conversion)
    masses_amu = _safe_masses_amu(geometry.atomic_numbers)
    masses_au_t = torch.as_tensor(masses_amu * AMU2AU, dtype=torch.float32)
    if hess_device.lower() == "auto":
        device = _torch_device(calc_cfg.get("device", "auto"))
    else:
        device = _torch_device(hess_device.lower())
    if device.type == "cpu":
        click.echo("[device] Hessian placement and diagonalization will run on CPU after evaluation.")
    masses_au_t = masses_au_t.to(device=device)

    try:
        freeze_list = list(calc_cfg.get("freeze_atoms", []))
        from pdb2reaction.io.hessian_cache import (
            load_matching as _hess_load_matching,
            identity_from_context as _hess_identity,
        )
        _ts_calc_cfg = dict(calc_cfg)
        _ts_calc_cfg.setdefault("freeze_atoms", freeze_list)
        # A cached TS Hessian is reused only when the full evaluation identity
        # (run/system/evaluator/active space/potential) matches; the
        # all-workflow may pass the TS through a three-decimal PDB, so the
        # coordinate field keeps the wider bohr tolerance.
        _frozen_atoms = {int(i) for i in freeze_list}
        _active_dofs = [
            3 * atom + axis
            for atom in range(len(geometry.atomic_numbers))
            if atom not in _frozen_atoms
            for axis in range(3)
        ]
        _fresh_hessian_result: Dict[str, float] = {}
        # The point group depends only on the structure: detect it during the Hessian.
        try:
            from thermoanalysis.QCData import PointGroupPrefetch

            _point_group_prefetch = PointGroupPrefetch(
                geometry.atomic_numbers,
                geometry.cart_coords.reshape(-1, 3) * BOHR2ANG,
            )
        except Exception:
            _point_group_prefetch = None
        # Priority: --read-hess file > Hessian from an earlier stage > fresh.
        _cached_ts = None
        _hessian_source = "fresh"
        _dump_hess_path = None
        if read_hess:
            from pdb2reaction.io.hessian_file import load_hessian_file

            try:
                _loaded = load_hessian_file(
                    read_hess,
                    n_atoms=len(geometry.atomic_numbers),
                    active_dofs=_active_dofs,
                )
            except ValueError as exc:
                raise click.ClickException(str(exc)) from exc
            emit(f"[freq] Hessian read from {read_hess}.", narrative=True)
            H = torch.as_tensor(_loaded, dtype=torch.float64, device=device)
            _hessian_source = "file"
            del _loaded
        else:
            _cached_ts = _hess_load_matching(
                "ts",
                _hess_identity(geometry, _ts_calc_cfg, role="ts"),
                atol=1.1e-3,
            )
            if _cached_ts is not None:
                _hessian_source = "cache"
                emit("[freq] Reusing cached TS Hessian.", detail=True)
                H = _cached_ts["hessian"]
                if isinstance(H, torch.Tensor):
                    H = H.to(device=device)
                else:
                    H = torch.as_tensor(H, device=device)
            else:
                H = _calc_full_hessian_torch(
                    geometry,
                    calc_cfg,
                    device,
                    cache_geometry=False,
                    result_metadata=_fresh_hessian_result,
                )
        if dump_hess:
            _dump_hess_path = _dump_hessian_file(dump_hess, H, geometry, _active_dofs)
        coords_bohr = geometry.cart_coords.reshape(-1, 3)

        # PHVA: use the freeze list to carve out the active subspace and apply TR projection there.
        _n_atoms = len(geometry.atomic_numbers)
        _n_frozen = len(set(int(i) for i in freeze_list))
        _n_active = max(_n_atoms - _n_frozen, 0)
        emit(
            f"[freq] Hessian ready: shape={tuple(H.shape)}, active_atoms={_n_active}/{_n_atoms}, "
            f"frozen_atoms={_n_frozen}, active_dof={3 * _n_active}",
            detail=True,
        )
        _rigid_projection = {}
        freqs_cm, modes_mw = _frequencies_cm_and_modes(
            H,
            geometry.atomic_numbers,
            coords_bohr,
            device,
            freeze_idx=freeze_list if len(freeze_list) > 0 else None,
            tr_projection=geom_cfg["tr_projection"],
            projection_info=_rigid_projection,
            frequency_zero_cutoff_cm=freq_cfg["zero_cutoff_cm"],
            expand_modes=False,
        )
        _rigid_projection.update(
            {
                "hessian_space": (
                    "full" if H.shape[0] == 3 * len(geometry.atomic_numbers)
                    else "active"
                ),
                "hessian_shape": list(H.shape),
                "hessian_source": _hessian_source,
                "hessian_representation": "cartesian-unweighted-unprojected",
            }
        )
        click.echo(
            "[freq] Rigid projection: "
            f"treatment={_rigid_projection['treatment']}, "
            f"rank={_rigid_projection['effective_rank']}, "
            f"full_rigid_rank={_rigid_projection['full_rigid_rank']}."
        )

        # Normal-mode data no longer needs the Cartesian Hessian. Geometry
        # also owns the evaluator result, so clear that cache before the
        # thermochemistry energy evaluation creates another model.
        geometry.clear()
        del H
        if torch.cuda.is_available():
            torch.cuda.empty_cache()

        if freq_cfg["sort"] == "abs":
            order = np.argsort(np.abs(freqs_cm))
        else:
            order = np.argsort(freqs_cm)

        n_write = int(min(freq_cfg["max_write"], len(order)))
        _imag_mask = resolved_imaginary_mask(freqs_cm, freq_cfg["zero_cutoff_cm"])
        _imag = freqs_cm[_imag_mask]
        _n_negative = int(np.count_nonzero(freqs_cm < 0.0))
        _preview_n = min(20, len(order))
        _freq_preview = ", ".join(f"{float(freqs_cm[j]):+.1f}" for j in order[:_preview_n])
        _suffix = ", ..." if len(order) > _preview_n else ""
        emit(
            f"[freq] {len(freqs_cm)} modes ({len(_imag)} resolved imaginary, "
            f"{_n_negative} negative in total); "
            f"first {_preview_n} by {freq_cfg['sort']}: [{_freq_preview}{_suffix}] cm⁻¹; "
            f"full list: {out_dir_path / 'frequencies_cm-1.txt'}",
            narrative=True,
        )
        emit(
            f"[freq] {_format_mode_accounting(len(freqs_cm), 3 * _n_active, _rigid_projection)}",
            narrative=True,
        )
        if len(order) > _preview_n:
            _freq_str = ", ".join(f"{float(freqs_cm[j]):+.1f}" for j in order)
            click.echo(f"[freq:all] [{_freq_str}] cm⁻¹")
        emit(f"[INFO] Writing first {n_write} modes ({freq_cfg['sort']} ascending).", detail=True)

        # Reference PDB (only when input is PDB)
        ref_pdb = source_path if source_path.suffix.lower() == ".pdb" else None
        write_pdb = ref_pdb is not None

        # Write modes and retain their authoritative relative paths for
        # result.json/Results consumers.
        _mode_output_files: list[str] = []
        active_dof_mask = None
        if n_write and modes_mw.shape[1] != 3 * _n_atoms:
            active_dof_mask = torch.as_tensor(
                np.repeat(~np.isin(np.arange(_n_atoms), freeze_list), 3),
                device=modes_mw.device,
            )
        for k, idx in enumerate(order[:n_write], start=1):
            freq = float(freqs_cm[idx])
            mode_cart_3N = _mw_mode_to_cart(
                modes_mw[idx], masses_au_t, active_dof_mask=active_dof_mask
            )
            out_trj = out_dir_path / f"mode_{k:04d}_{freq:+.2f}cm-1_trj.xyz"
            out_pdb = (
                out_dir_path / f"mode_{k:04d}_{freq:+.2f}cm-1.pdb"
                if write_pdb
                else None
            )
            _write_mode_trj_and_pdb(
                geometry,
                mode_cart_3N,
                out_trj,
                amplitude_ang=freq_cfg["amplitude_ang"],
                n_frames=freq_cfg["n_frames"],
                comment=f"mode {k}  {freq:+.2f} cm-1",
                ref_pdb=ref_pdb,
                write_pdb=write_pdb,
                prepared_input=prepared_input,
                out_pdb=out_pdb,
            )
            _mode_output_files.append(out_trj.name)
            if out_pdb is not None and out_pdb.is_file():
                _mode_output_files.append(out_pdb.name)
                out_cif = out_pdb.with_suffix(".cif")
                if out_cif.is_file():
                    _mode_output_files.append(out_cif.name)
        (out_dir_path / "frequencies_cm-1.txt").write_text(
            "\n".join(f"{i+1:4d}  {float(freqs_cm[j]):+12.4f}" for i, j in enumerate(order)),
            encoding="utf-8"
        )

        del modes_mw
        if torch.cuda.is_available():
            torch.cuda.empty_cache()

        _thermo_data = None  # populated below if thermoanalysis succeeds
        try:
            from thermoanalysis.QCData import (
                QCData,
                detect_point_group_and_symmetry_number,
            )
            from thermoanalysis.thermo import thermochemistry
            from thermoanalysis.constants import J2AU, NA, J2CAL
            from thermoanalysis.config import WORKFLOW_THERMO_POLICY

            scf_energy = (
                _fresh_hessian_result["energy"]
                if "energy" in _fresh_hessian_result
                else _calc_energy(geometry, calc_cfg)
            )
            qc_data = {
                "coords3d": geometry.cart_coords.reshape(-1, 3) * BOHR2ANG,  # Å
                "wavenumbers": freqs_cm,                                 # cm^-1
                "scf_energy": scf_energy,                                  # Hartree
                "masses": masses_amu,
                "mult": int(calc_cfg["spin"]),
            }
            point_group, detected_symmetry_number, point_group_source = (
                _point_group_prefetch.result(
                    geometry.atomic_numbers, qc_data["coords3d"]
                )
                if _point_group_prefetch is not None
                else detect_point_group_and_symmetry_number(
                    geometry.atomic_numbers,
                    qc_data["coords3d"],
                )
            )
            configured_symmetry_number = thermo_cfg["symmetry_number"]
            symmetry_number = (
                detected_symmetry_number
                if configured_symmetry_number is None
                else int(configured_symmetry_number)
            )
            symmetry_number_source = (
                point_group_source if configured_symmetry_number is None else "config"
            )
            qc = QCData(
                qc_data,
                point_group=point_group,
                mult=int(calc_cfg["spin"]),
            )
            qc.symmetry_number = symmetry_number

            T = float(thermo_cfg["temperature"])
            p_atm = float(thermo_cfg["pressure_atm"])
            p_pa = p_atm * 101325.0  # Pa

            # The same window decides which negative modes count as imaginary.
            _thermo_policy = replace(
                WORKFLOW_THERMO_POLICY, invert_imag_from_cm=0.0 - freq_cfg["zero_cutoff_cm"],
            )
            tr = thermochemistry(
                qc, T, pressure=p_pa, **_thermo_policy.thermochemistry_kwargs()
            )

            au2CalMol = (1.0 / J2AU) * NA * J2CAL
            to_cal_per_mol = lambda x: float(x) * au2CalMol
            J_per_Kmol_to_cal_per_Kmol = lambda j: float(j) * J2CAL

            n_imag = int(np.count_nonzero(_imag_mask))

            EE = float(tr.U_el)
            ZPE = float(tr.ZPE)
            dE_therm = float(tr.U_therm)
            dH_therm = float(tr.H - tr.U_el)
            dG_therm = float(tr.dG)

            sum_EE_ZPE = EE + ZPE
            sum_EE_thermal_E = float(tr.U_tot)
            sum_EE_thermal_H = float(tr.H)
            sum_EE_thermal_G = float(tr.G)

            E_thermal_cal = to_cal_per_mol(tr.U_therm)
            Cv_cal_per_Kmol = J_per_Kmol_to_cal_per_Kmol(tr.c_tot)
            S_cal_per_Kmol  = to_cal_per_mol(tr.S_tot)

            emit("\n====== Thermochemistry summary ======\n", narrative=True)
            click.echo(f"Structure               = {input_path}")
            click.echo(f"Temperature (K)         = {T:.2f}")
            click.echo(f"Pressure    (atm)       = {p_atm:.4f}")
            click.echo(
                f"Molecular point group   = {point_group} "
                f"({point_group_source})"
            )
            click.echo(
                f"Rotational symmetry no. = {symmetry_number:d} "
                f"({symmetry_number_source})"
            )
            if freeze_list:
                emit("[NOTE] Thermochemistry uses active DOF (PHVA) due to frozen atoms.", narrative=True)
            click.echo(f"Number of Imaginary Freq = {n_imag:d}")
            click.echo("")

            click.echo(f"Electronic Energy (E)                  = {_fmt_ha(EE)}")
            click.echo(f"Zero-point Energy Correction           = {_fmt_ha(ZPE)}")
            click.echo(f"Thermal Correction to Energy           = {_fmt_ha(dE_therm)}")
            click.echo(f"Thermal Correction to Enthalpy         = {_fmt_ha(dH_therm)}")
            click.echo(f"Gibbs Free Energy Correction (G_corr)  = {_fmt_ha(dG_therm)}")
            click.echo(f"EE + Zero-point Energy                 = {_fmt_ha(sum_EE_ZPE)}")
            click.echo(f"EE + Thermal Energy Correction         = {_fmt_ha(sum_EE_thermal_E)}")
            click.echo(f"EE + Thermal Enthalpy Correction       = {_fmt_ha(sum_EE_thermal_H)}")
            click.echo(f"Gibbs Free Energy (G = E + G_corr)      = {_fmt_ha(sum_EE_thermal_G)}")
            click.echo("")
            click.echo(f"E (Thermal)                            = {_fmt_cal(E_thermal_cal)}")
            click.echo(f"Heat Capacity (Cv)                     = {_fmt_calK(Cv_cal_per_Kmol)}")
            click.echo(f"Entropy (S)                            = {_fmt_calK(S_cal_per_Kmol)}")

            if bool(thermo_cfg["dump"]):
                payload = {
                    "structure": str(input_path),
                    "temperature_K": T,
                    "pressure_atm": p_atm,
                    "point_group": point_group,
                    "point_group_source": point_group_source,
                    "symmetry_number": symmetry_number,
                    "symmetry_number_source": symmetry_number_source,
                    "num_imag_freq": n_imag,
                    "n_negative_modes": _n_negative,
                    "n_freeze_atoms": len(freeze_list),
                    "thermo_policy": _thermo_policy.as_dict(),
                    "rigid_projection": _rigid_projection,
                    "electronic_energy_ha": EE,
                    "zpe_correction_ha": ZPE,
                    "thermal_correction_energy_ha": dE_therm,
                    "thermal_correction_enthalpy_ha": dH_therm,
                    "thermal_correction_free_energy_ha": dG_therm,
                    "sum_EE_and_ZPE_ha": sum_EE_ZPE,
                    "sum_EE_and_thermal_energy_ha": sum_EE_thermal_E,
                    "sum_EE_and_thermal_enthalpy_ha": sum_EE_thermal_H,
                    "sum_EE_and_thermal_free_energy_ha": sum_EE_thermal_G,
                    "E_thermal_cal_per_mol": E_thermal_cal,
                    "Cv_cal_per_mol_K": Cv_cal_per_Kmol,
                    "S_cal_per_mol_K": S_cal_per_Kmol,
                }
                try:
                    with _thermo_yaml_tmp.open("w", encoding="utf-8") as f:
                        yaml.safe_dump(
                            payload, f, sort_keys=False, allow_unicode=True
                        )
                    _thermo_yaml_tmp.replace(_thermo_yaml)
                finally:
                    _thermo_yaml_tmp.unlink(missing_ok=True)
                emit(
                    f"[dump] Wrote thermoanalysis summary → {_thermo_yaml}",
                    detail=True,
                )

            _thermo_data = {
                "thermo_policy": _thermo_policy.as_dict(),
                "point_group": point_group,
                "point_group_source": point_group_source,
                "symmetry_number": symmetry_number,
                "symmetry_number_source": symmetry_number_source,
                "electronic_energy_ha": EE,
                "zpe_correction_ha": ZPE,
                "thermal_correction_energy_ha": dE_therm,
                "thermal_correction_enthalpy_ha": dH_therm,
                "thermal_correction_free_energy_ha": dG_therm,
                "sum_EE_and_ZPE_ha": sum_EE_ZPE,
                "sum_EE_and_thermal_energy_ha": sum_EE_thermal_E,
                "sum_EE_and_thermal_enthalpy_ha": sum_EE_thermal_H,
                "sum_EE_and_thermal_free_energy_ha": sum_EE_thermal_G,
                "E_thermal_cal_per_mol": E_thermal_cal,
                "Cv_cal_per_mol_K": Cv_cal_per_Kmol,
                "S_cal_per_mol_K": S_cal_per_Kmol,
            }

        except ImportError as e:
            raise click.ClickException(
                "Thermochemistry failed because 'thermoanalysis' is unavailable."
            ) from e
        except Exception as e:
            raise click.ClickException(f"Thermochemistry failed: {e}") from e

        # summary.md and key_* outputs are disabled.
        emit(f"[DONE] Wrote modes and list → {out_dir_path}", detail=True)

        # result.json (if --out-json)
        if out_json:
            from pdb2reaction.core.utils import calculator_provenance, write_result_json
            _all_freqs = [float(f) for f in freqs_cm]
            _imag_freqs = [float(f) for f in _imag]
            result_data = {
                "status": "completed",
                "n_modes": len(_all_freqs),
                "n_imaginary": len(_imag_freqs),
                "n_negative_modes": _n_negative,
                "frequency_representation": "complete",
                **frequency_criterion_info(freq_cfg["zero_cutoff_cm"]),
                "frequency_zero_cutoff_cm": freq_cfg["zero_cutoff_cm"],
                "frequencies_cm": _all_freqs,
                "imaginary_frequencies_cm": _imag_freqs,
                "thermochemistry": _thermo_data,
                "rigid_projection": _rigid_projection,
                "backend": calc_cfg.get("backend", backend),
                "charge": calc_cfg["charge"],
                "spin": calc_cfg["spin"],
                "model": calc_cfg.get("model"),
                **calculator_provenance(calc_cfg),
                "n_atoms": len(geometry.atomic_numbers),
                "n_freeze_atoms": len(freeze_list) if 'freeze_list' in dir() else 0,
                "solvent": calc_cfg.get("solvent", "none"),
                "temperature_K": thermo_cfg.get("temperature", 298.15) if 'thermo_cfg' in dir() else 298.15,
                "pressure_atm": thermo_cfg.get("pressure_atm", 1.0) if 'thermo_cfg' in dir() else 1.0,
                "input_file": str(input_path),
                "files": {
                    "frequencies_txt": "frequencies_cm-1.txt",
                    "mode_files": _mode_output_files,
                },
            }
            if _thermo_data is not None and bool(thermo_cfg.get("dump", False)):
                result_data["files"]["thermoanalysis_yaml"] = "thermoanalysis.yaml"
            if _dump_hess_path is not None:
                result_data["files"]["hessian_npy"] = str(_dump_hess_path.resolve())
            write_result_json(
                out_dir_path, result_data,
                command="freq",
                elapsed_seconds=time.perf_counter() - time_start,
            )

        emit(
            format_elapsed("[time] Elapsed Time for Freq", time_start),
            narrative=True,
        )

    except KeyboardInterrupt:
        click.echo("Interrupted by user.", err=True)
        sys.exit(130)
    except click.ClickException:
        raise
    except Exception as e:
        render_cli_exception(e, label="frequency analysis", out_dir=out_dir_path, command="freq", time_start=time_start)
    finally:
        # Release GPU memory so subsequent pipeline stages don't OOM:
        # rebind to None first (decrements heavy torch.nn.Module refs),
        # then del to drop the local names; gc.collect breaks cycles.
        calc = geometry = H = H_analysis = modes = modes_mw = None
        del calc, geometry, H, H_analysis, modes, modes_mw
        gc.collect()
        if torch.cuda.is_available():
            torch.cuda.empty_cache()

cli.callback = completion_guard(cli.callback)
