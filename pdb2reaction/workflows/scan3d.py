# pdb2reaction/workflows/scan3d.py

"""
3D grid scan with harmonic restraints on three inter-atomic distances.

Example:
    pdb2reaction scan3d -i input.pdb -q 0 --scan-lists '[(12,45,1.30,3.10),(10,55,1.20,3.20),(15,60,1.10,3.00)]'

For detailed documentation, see: docs/scan3d.md
"""

from __future__ import annotations

from pdb2reaction.core.plotting import add_plot_option, plot_enabled

from pdb2reaction.cli.completion import completion_guard, record_completion

from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import logging
import sys
import textwrap
import traceback
import shutil
import tempfile
import time

import click
from pdb2reaction.core.output import emit
import numpy as np
import pandas as pd
from scipy.interpolate import Rbf
import plotly.graph_objects as go

from pysisyphus.helpers import geom_loader
from pysisyphus.optimizers.exceptions import OptimizationError, ZeroStepLength
from pysisyphus.constants import ANG2BOHR, AU2KCALPERMOL

from pdb2reaction.core.defaults import (
    GEOM_KW_DEFAULT,
    BIAS_KW,
    OPT_BASE_KW,
    LBFGS_KW,
    RFO_KW,
    UMA_CALC_KW,
    OUT_DIR_SCAN3D,
    apply_backend_defaults,
)
from pdb2reaction.backends import create_calculator
from pdb2reaction.workflows.restraints import HarmonicBiasCalculator
from pdb2reaction.workflows._outcomes import (
    attach_outcomes,
    is_preoptimization_record,
    make_scan_point,
    optimizer_converged_bit,
    scan_scientific_status,
    seed_eligible_mask,
)
from pdb2reaction.core.utils import (
    axis_label_csv,
    axis_label_html,
    make_sopt_optimizer,
    unbiased_energy_hartree,
    xyz_string_with_energy,
    values_from_bounds,
    pretty_block,
    emit_dry_run_complete,
    format_elapsed,
    prepared_cli_input,
    validate_charge_spin_for_prepared,
    set_convert_file_enabled,
    convert_xyz_like_outputs,
    load_pdb_atom_metadata,
    format_pdb_atom_metadata,
    format_pdb_atom_metadata_header,
    ensure_dir,
    make_snapshot_geometry,
    cli_param_overridden,
    distance_A_from_coords,
    distance_tag,
    claim_unique_scan_stem,
    set_freeze_atoms_or_warn,
    _parse_freeze_atoms,
    merge_freeze_atom_indices,
    reject_altloc_integer_indices,
    echo_resolved_device,
)
from pdb2reaction.workflows.scan_common import (
    GridScanRequest,
    add_scan_common_options,
    parse_grid_scan_request,
    scan_point_support,
)
from pdb2reaction.domain.scan_coordinates import (
    coordinate_atoms,
    coordinate_bounds,
    coordinate_delta,
    validate_scan_coordinate_mobility,
    coordinate_kind,
    coordinate_step_cap,
    coordinate_unit,
    coordinate_value,
    format_coordinate,
    is_dihedral_axis_series,
    unwrap_dihedral_plot_values,
)
from pdb2reaction.workflows.scan2d import _build_scan_context
from pdb2reaction.workflows.scan import _dry_run_freeze_atoms
from pdb2reaction.cli.decorators import (
    _write_error_json,
    load_merged_yaml_cfg,
)
from pdb2reaction.core.prerequisites import exit_if_missing_prerequisite
from pdb2reaction.cli.common_options import (
    add_solvent_xtb_cmd_option,
    apply_solvent_xtb_cmd_override,
    add_coord_type_option,
    add_print_every_option,
    add_precision_option, add_compile_option, add_backend_model_option,
    add_dft_calculator_options,
    add_calc_file_option,
    add_deterministic_option, add_allow_charge_mult_mismatch_option,
)

logger = logging.getLogger(__name__)

_VOLUME_GRID_N = 50  # 50×50×50 RBF interpolation grid
_RBF_EVAL_CHUNK_SIZE = 1024


_snapshot_geometry = make_snapshot_geometry(GEOM_KW_DEFAULT["coord_type"])


def _rbf_support_3d(
    points_x: np.ndarray,
    points_y: np.ndarray,
    points_z: np.ndarray,
) -> Tuple[int, int]:
    """Return the unique-point count and geometric rank for 3D interpolation."""
    return scan_point_support(
        np.column_stack(
            (
                np.asarray(points_x, dtype=float),
                np.asarray(points_y, dtype=float),
                np.asarray(points_z, dtype=float),
            )
        )
    )


def _extract_axis_label(df: pd.DataFrame, column: str, fallback: Optional[str]) -> Optional[str]:
    if column not in df.columns:
        return fallback
    values = df[column].dropna()
    if values.empty:
        return fallback
    return str(values.iloc[0])


def _result_calculator_fields(
    calc_cfg: Dict[str, Any],
    *,
    backend: Optional[str],
    charge: Optional[int],
    spin: Optional[int],
    plot_only: bool,
) -> Dict[str, Any]:
    """Return a stable fresh-run/CSV-only calculator provenance schema."""
    if plot_only:
        return {
            "charge": None,
            "spin": None,
            "backend": None,
            "model": None,
            "mlip_backend": None,
            "mlip_model": None,
            "mlip_model_label": None,
            "mlip_task": None,
            "mlip_precision": None,
            "mlip_compiled": None,
            "solvent": None,
        }

    from pdb2reaction.core.utils import calculator_provenance

    return {
        "charge": charge,
        "spin": spin,
        "backend": calc_cfg.get("backend", backend),
        "model": calc_cfg.get("model"),
        **calculator_provenance(calc_cfg),
        "solvent": calc_cfg.get("solvent", "none"),
    }


@click.command(
    help="3D internal-coordinate scan with harmonic restraints.",
    context_settings={"help_option_names": ["-h", "--help"]},
)
@click.option(
    "-i", "--input",
    "input_path",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    required=False,
    help="Input structure file (.pdb, .cif, .mmcif, .xyz, ...). Required unless --csv is provided.",
)
@click.option(
    "-s", "--scan-lists",
    "scan_list_raw",
    type=str,
    required=False,
    help=(
        "Three scan ranges as an inline literal or YAML/JSON file: distance "
        "(i,j,low,high), angle (i,j,k,low,high), or dihedral "
        "(i,j,k,l,low,high). "
        "Atom indices may also be strings like 'CE SAM 216'; use positional "
        "CHAIN:RESNAME:RESSEQ[ICODE]:ATOM when chain qualification is needed. "
        "Distances use Å; angles and dihedrals use degrees."
    ),
)
@click.option(
    "--csv",
    "csv_path",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    default=None,
    help=(
        "Skip the 3D scan and plot a precomputed surface.csv; "
        "-i/--input and --scan-lists are then optional."
    ),
)
@add_solvent_xtb_cmd_option()
@add_scan_common_options(
    workers_default=UMA_CALC_KW["workers"],
    workers_per_node_default=UMA_CALC_KW["workers_per_node"],
    out_dir_default=OUT_DIR_SCAN3D,
    baseline_help="Reference for relative energy (kcal/mol): 'min' or 'first' (i=0,j=0,k=0).",
    dump_help="Write the inner-loop (d3) trajectory for each (d1,d2) pair under <out-dir>/grid/.",
    max_step_help="Maximum scanned distance change per step [Å].",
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
    help=(
        "Resolve and validate options (input, charge/spin parity, "
        "--scan-lists) and print the planned scan, then exit "
        "without running any optimization."
    ),
)
@add_coord_type_option()
@add_print_every_option()
@add_precision_option()
@add_compile_option()
@add_backend_model_option()
@add_calc_file_option()
@add_deterministic_option()
@add_allow_charge_mult_mismatch_option()
@add_dft_calculator_options()
@add_plot_option()
@click.pass_context
def cli(
    ctx: click.Context,
    input_path: Optional[Path],
    charge: Optional[int],
    ligand_charge: Optional[str],
    workers: int,
    workers_per_node: int,
    spin: Optional[int],
    scan_list_raw: Optional[str],
    one_based: bool,
    max_step_size: float,
    max_angle_step_size: float,
    max_dihedral_step_size: float,
    bias_k: float,
    relax_max_cycles: int,
    opt_mode: str,
    freeze_links: bool,
    freeze_atoms_text: Optional[str],
    dump: bool,
    convert_files: bool,
    ref_pdb: Optional[Path],
    out_dir: str,
    csv_path: Optional[Path],
    thresh: Optional[str],
    config_yaml: Optional[Path],
    preopt: bool,
    baseline: str,
    zmin: Optional[float],
    zmax: Optional[float],
    out_json: bool,
    dry_run: bool,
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
    set_convert_file_enabled(convert_files)
    merged_yaml_cfg, _ = load_merged_yaml_cfg(config_yaml)
    from pdb2reaction.core.utils import resolve_configured_charge_spin
    charge, spin = resolve_configured_charge_spin(
        merged_yaml_cfg, charge=charge, spin=spin, ligand_charge=ligand_charge,
    )

    cycles_overridden = cli_param_overridden(ctx, "relax_max_cycles")
    thresh_overridden = cli_param_overridden(ctx, "thresh")
    _scan3d_tmp_root: Optional[Path] = None
    scan_request: Optional[GridScanRequest] = None
    scan_atom_meta: List[Dict[str, Any]] = []

    def _run_scan3d(
        prepared_input: Optional["PreparedInputStructure"],
        charge_val: Optional[int],
        spin_val: Optional[int],
        geom_input: Optional[Path],
        source: Optional[Path],
    ) -> None:
        yaml_cfg = merged_yaml_cfg
        (
            geom_cfg,
            calc_cfg,
            opt_cfg,
            lbfgs_cfg,
            rfo_cfg,
            bias_cfg,
            kind,
            freeze,
            out_dir_path,
        ) = _build_scan_context(
            yaml_cfg=yaml_cfg,
            geom_kw=dict(GEOM_KW_DEFAULT),
            calc_kw=dict(UMA_CALC_KW),
            opt_kw={**OPT_BASE_KW, "thresh": "baker"},
            lbfgs_kw={**LBFGS_KW, "thresh": "baker"},
            rfo_kw={**RFO_KW, "thresh": "baker"},
            bias_kw=dict(BIAS_KW),
            charge=charge_val,
            spin=spin_val,
            workers=workers,
            workers_per_node=workers_per_node,
            out_dir=out_dir,
            thresh=thresh if thresh_overridden else None,
            print_every=print_every if cli_param_overridden(ctx, "print_every") else None,
            # bias_k is None when neither CLI --bias-k nor YAML bias.k set
            # (the common-decorator default flipped to None to enable YAML
            # override). `build_scan_configs` handles None via
            # `if bias_k is not None: bias_cfg["k"] = float(bias_k)`.
            bias_k=bias_k,
            opt_mode=opt_mode,
            relax_max_cycles=relax_max_cycles,
            relax_max_cycles_overridden=cycles_overridden,
            max_step_size=max_step_size,
            source_path=source,
            freeze_links=freeze_links,
            set_charge_spin=(csv_path is None),
            workers_overridden=cli_param_overridden(ctx, "workers"),
            workers_per_node_overridden=cli_param_overridden(
                ctx, "workers_per_node"
            ),
        )

        # Merge CLI --freeze-atoms (already 0-based)
        try:
            freeze_atoms_cli = _parse_freeze_atoms(freeze_atoms_text)
        except click.BadParameter:
            raise
        yaml_freeze_raw = (merged_yaml_cfg.get("geom") or {}).get("freeze_atoms") if isinstance(merged_yaml_cfg, dict) else None
        reject_altloc_integer_indices(
            prepared_input,
            yaml_freeze_raw or freeze_atoms_cli,
            option_name="--freeze-atoms / geom.freeze_atoms",
        )
        if freeze_atoms_cli:
            merge_freeze_atom_indices(geom_cfg, freeze_atoms_cli)
            freeze = list(geom_cfg.get("freeze_atoms", []))
            calc_cfg["freeze_atoms"] = freeze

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
        if cli_param_overridden(ctx, "cli_coord_type") and cli_coord_type is not None:
            geom_cfg["coord_type"] = str(cli_coord_type).lower()
        apply_backend_defaults(calc_cfg)
        from pdb2reaction.core.compile_policy import apply_compile_option
        apply_compile_option(calc_cfg, compile_model)
        from pdb2reaction.core.dft_settings import finalize_dft_calculator_config
        finalize_dft_calculator_config(
            ctx, calc_cfg, output_dir=opt_cfg["out_dir"]
        )

        pdb_atom_meta: List[Dict[str, Any]] = list(scan_atom_meta)
        d1_label_csv = None
        d2_label_csv = None
        d3_label_csv = None
        if csv_path is None:
            if scan_request is None:
                raise RuntimeError("scan3d request was not prepared before execution")
            parsed = list(scan_request.pairs)
            validate_scan_coordinate_mobility(parsed, freeze, is_range=True)
            raw_pairs = list(scan_request.raw_pairs)
            scan_one_based = scan_request.one_based
            scan_source = scan_request.source
            axis1, axis2, axis3 = parsed
            kinds = [coordinate_kind(axis, is_range=True) for axis in parsed]
            units = ["Å" if kind == "distance" else "deg" for kind in kinds]
            atoms1, atoms2, atoms3 = [coordinate_atoms(axis, is_range=True) for axis in parsed]
            (low1, high1), (low2, high2), (low3, high3) = [coordinate_bounds(axis) for axis in parsed]
            labels = []
            for name, axis, kind_axis, atoms_axis, raw_axis in zip(
                ("d1", "d2", "d3"), parsed, kinds, (atoms1, atoms2, atoms3), raw_pairs
            ):
                if kind_axis == "distance":
                    labels.append(axis_label_csv(name, *atoms_axis, scan_one_based, pdb_atom_meta, raw_axis))
                else:
                    labels.append(f"{name}_{kind_axis}_{'_'.join(str(i + 1) for i in atoms_axis)}_deg")
            d1_label_csv, d2_label_csv, d3_label_csv = labels
            click.echo(
                pretty_block(
                    "scan-list (1-based)",
                    {
                        "d1": format_coordinate(axis1, is_range=True),
                        "d2": format_coordinate(axis2, is_range=True),
                        "d3": format_coordinate(axis3, is_range=True),
                    },
                )
            )

            if pdb_atom_meta:
                emit("[scan3d] PDB atom details for scanned pairs:", detail=True)
                legend = format_pdb_atom_metadata_header()
                emit(f"        legend: {legend}", detail=True)
                for label, atoms in zip(("d1", "d2", "d3"), (atoms1, atoms2, atoms3)):
                    for pos, atom in enumerate(atoms, start=1):
                        emit(f"  {label} atom {pos}: {format_pdb_atom_metadata(pdb_atom_meta, atom)}", detail=True)

        final_dir = out_dir_path
        if not out_json:
            for name in ("result.json", "summary.json"):
                (final_dir / name).unlink(missing_ok=True)

        ref_pdb_path = None
        if csv_path is None and source and source.suffix.lower() == ".pdb":
            ref_pdb_path = source

        # ==== Either load existing surface.csv, or run the full 3D scan ====
        if csv_path is not None:
            resolved_csv_path = Path(csv_path).resolve()
            try:
                df = pd.read_csv(resolved_csv_path)
            except Exception as e:
                click.echo(f"[read] Failed to read CSV '{resolved_csv_path}': {e}")
                sys.exit(1)
            click.echo(f"[read] Loaded precomputed grid from '{resolved_csv_path}'.")
        else:
            nonlocal _scan3d_tmp_root
            tmp_root = Path(tempfile.mkdtemp(prefix="scan3d_tmp_"))
            _scan3d_tmp_root = tmp_root
            grid_dir = out_dir_path / "grid"
            tmp_opt_dir = tmp_root / "opt"
            ensure_dir(grid_dir)
            ensure_dir(tmp_opt_dir)

            coord_type = geom_cfg.get("coord_type", GEOM_KW_DEFAULT["coord_type"])
            geom_outer = geom_loader(
                geom_input, coord_type=coord_type, freeze_atoms=freeze
            )
            set_freeze_atoms_or_warn(geom_outer, freeze, context="scan3d")

            base_calc = create_calculator(**calc_cfg)
            echo_resolved_device()
            biased = HarmonicBiasCalculator(base_calc, k=float(bias_cfg["k"]))

            # Optional pre-optimization of the starting structure
            _preopt_conv: Optional[bool] = None
            if preopt:
                click.echo("[preopt] Unbiased relaxation of the initial structure ...")
                preopt_start = _snapshot_geometry(geom_outer)
                geom_outer.set_calculator(base_calc)
                max_step_bohr_local = float(max_step_size) * ANG2BOHR
                optimizer0 = make_sopt_optimizer(
                    geom_outer,
                    kind,
                    lbfgs_cfg,
                    rfo_cfg,
                    opt_cfg,
                    max_step_bohr=max_step_bohr_local,
                    out_dir=tmp_opt_dir,
                    prefix="preopt",
                )
                try:
                    optimizer0.run()
                    _preopt_conv = optimizer_converged_bit(optimizer0)
                except ZeroStepLength:
                    click.echo("[preopt] ZeroStepLength — continuing.")
                    _preopt_conv = optimizer_converged_bit(optimizer0)
                except OptimizationError as e:
                    click.echo(f"[preopt] OptimizationError — {e}")
                    _preopt_conv = False

                if _preopt_conv is not True:
                    geom_outer = _snapshot_geometry(preopt_start)

            # Measure the three bias distances on the starting structure
            # (pre-optimized when --preopt, otherwise the input geometry)
            coords_outer = np.asarray(getattr(geom_outer, "coords3d"), dtype=float)
            d1_ref = coordinate_value(coords_outer, axis1, is_range=True)
            d2_ref = coordinate_value(coords_outer, axis2, is_range=True)
            d3_ref = coordinate_value(coords_outer, axis3, is_range=True)
            click.echo(
                pretty_block(
                    "preopt coordinate values",
                    {"d1_ref": d1_ref, "d2_ref": d2_ref, "d3_ref": d3_ref},
                )
            )

            # Save the starting structure (pre-optimized when requested) and prepare a record for plotting
            preopt_tag_i = distance_tag(d1_ref)
            preopt_tag_j = distance_tag(d2_ref)
            preopt_tag_k = distance_tag(d3_ref)
            E_pre_h = unbiased_energy_hartree(geom_outer, base_calc)
            preopt_xyz_path = grid_dir / f"preopt_i{preopt_tag_i}_j{preopt_tag_j}_k{preopt_tag_k}.xyz"
            preopt_artifact_written = False
            try:
                s_pre = xyz_string_with_energy(geom_outer, energy=E_pre_h)
                with open(preopt_xyz_path, "w") as f:
                    f.write(s_pre)
                preopt_artifact_written = True
                click.echo(f"[preopt] Wrote '{preopt_xyz_path}'.")
            except Exception as e:
                click.echo(f"[preopt] WARNING: failed to write '{preopt_xyz_path.name}': {e}", err=True)

            convert_xyz_like_outputs(
                preopt_xyz_path,
                prepared_input,
                ref_pdb_path=ref_pdb_path,
                out_pdb_path=grid_dir / f"preopt_i{preopt_tag_i}_j{preopt_tag_j}_k{preopt_tag_k}.pdb",
                out_gjf_path=grid_dir / f"preopt_i{preopt_tag_i}_j{preopt_tag_j}_k{preopt_tag_k}.gjf",
                context=f"'{preopt_xyz_path.name}' to PDB/CIF/GJF",
            )

            preopt_record = {
                "i": -1,
                "j": -1,
                "k": -1,
                "d1_A": float(d1_ref),
                "d2_A": float(d2_ref),
                "d3_A": float(d3_ref),
                "energy_hartree": float(E_pre_h),
                "bias_converged": _preopt_conv,
                "artifact_written": preopt_artifact_written,
                "is_preopt": True,
            }

            # Build and reorder the grids so that we scan from values closest to the reference distances
            d1_values = values_from_bounds(low1, high1, coordinate_step_cap(kinds[0], max_step_size, max_angle_step_size, max_dihedral_step_size))
            d2_values = values_from_bounds(low2, high2, coordinate_step_cap(kinds[1], max_step_size, max_angle_step_size, max_dihedral_step_size))
            d3_values = values_from_bounds(low3, high3, coordinate_step_cap(kinds[2], max_step_size, max_angle_step_size, max_dihedral_step_size))

            d1_values = np.array(
                sorted(d1_values, key=lambda v: abs(coordinate_delta(kinds[0], v, d1_ref))),
                dtype=float,
            )
            d2_values = np.array(
                sorted(d2_values, key=lambda v: abs(coordinate_delta(kinds[1], v, d2_ref))),
                dtype=float,
            )
            d3_values = np.array(
                sorted(d3_values, key=lambda v: abs(coordinate_delta(kinds[2], v, d3_ref))),
                dtype=float,
            )

            N1, N2, N3 = len(d1_values), len(d2_values), len(d3_values)
            emit(f"[grid] d1 steps = {N1}  values({units[0]})={list(map(lambda x: f'{x:.3f}', d1_values))}", narrative=True)
            emit(f"[grid] d2 steps = {N2}  values({units[1]})={list(map(lambda x: f'{x:.3f}', d2_values))}", narrative=True)
            emit(f"[grid] d3 steps = {N3}  values({units[2]})={list(map(lambda x: f'{x:.3f}', d3_values))}", narrative=True)
            emit(f"[grid] total grid points = {N1 * N2 * N3}", narrative=True)

            max_step_bohr = float(max_step_size) * ANG2BOHR

            records: List[Dict[str, Any]] = []

            # Store starting geometry snapshot for reuse
            geom_outer_initial = _snapshot_geometry(geom_outer)
            used_grid_stems: set[str] = set()

            # Caches for nearest-neighbor starting geometries
            d1_geoms: Dict[int, Any] = {}

            # ===== 3D nested scan: d1 (outer) → d2 (middle) → d3 (inner) =====
            for i_idx, d1_target in enumerate(d1_values):
                emit(f"[stage] d1 step {i_idx + 1}/{N1}: target = {d1_target:.3f} {units[0]}", narrative=True)

                # Choose initial geometry for this d1 from the previously scanned
                # structure with the closest d1 value (or the reference structure).
                if not d1_geoms:
                    geom_outer_i = _snapshot_geometry(geom_outer_initial)
                else:
                    nearest_i = min(
                        d1_geoms.keys(),
                        key=lambda p: abs(coordinate_delta(kinds[0], d1_values[p], d1_target)),
                    )
                    geom_outer_i = _snapshot_geometry(d1_geoms[nearest_i])

                biased.set_restraints([(*atoms1, float(d1_target))])
                geom_outer_i.set_calculator(biased)
                geom_outer_start = _snapshot_geometry(geom_outer_i)

                opt1 = make_sopt_optimizer(
                    geom_outer_i,
                    kind,
                    lbfgs_cfg,
                    rfo_cfg,
                    opt_cfg,
                    max_step_bohr=max_step_bohr,
                    out_dir=tmp_opt_dir,
                    prefix=f"d1_{i_idx:03d}",
                )
                d1_converged = None
                try:
                    opt1.run()
                    d1_converged = optimizer_converged_bit(opt1)
                except ZeroStepLength:
                    click.echo(f"[d1 {i_idx}] ZeroStepLength — continuing to d2/d3 scan.")
                    d1_converged = optimizer_converged_bit(opt1)
                except OptimizationError as e:
                    click.echo(f"[d1 {i_idx}] OptimizationError — {e}")
                    d1_converged = False

                # Snapshot after d1 relaxation for inner loops and cache
                if d1_converged is True and np.isfinite(
                    np.asarray(geom_outer_i.coords3d, dtype=float)
                ).all():
                    geom_after_d1 = _snapshot_geometry(geom_outer_i)
                    d1_geoms[i_idx] = geom_after_d1
                else:
                    geom_after_d1 = _snapshot_geometry(geom_outer_start)

                d2_store: Dict[int, Any] = {}

                for j_idx, d2_target in enumerate(d2_values):
                    click.echo(
                        f"[stage] d1/d2 step ({i_idx + 1}/{N1}, {j_idx + 1}/{N2}): "
                        f"targets = ({d1_target:.3f} {units[0]}, {d2_target:.3f} {units[1]})"
                    )

                    # Choose initial geometry for this (d1,d2) from the previously
                    # scanned structure with the closest d2 value at this d1
                    # (or the d1-relaxed structure).
                    if not d2_store:
                        geom_mid = _snapshot_geometry(geom_after_d1)
                    else:
                        nearest_j = min(
                            d2_store.keys(),
                            key=lambda p: abs(coordinate_delta(kinds[1], d2_values[p], d2_target)),
                        )
                        geom_mid = _snapshot_geometry(d2_store[nearest_j])

                    biased.set_restraints(
                        [
                            (*atoms1, float(d1_target)),
                            (*atoms2, float(d2_target)),
                        ]
                    )
                    geom_mid.set_calculator(biased)
                    geom_mid_start = _snapshot_geometry(geom_mid)

                    opt2 = make_sopt_optimizer(
                        geom_mid,
                        kind,
                        lbfgs_cfg,
                        rfo_cfg,
                        opt_cfg,
                        max_step_bohr=max_step_bohr,
                        out_dir=tmp_opt_dir,
                        prefix=f"d1_{i_idx:03d}_d2_{j_idx:03d}",
                    )
                    d2_converged = None
                    try:
                        opt2.run()
                        d2_converged = optimizer_converged_bit(opt2)
                    except ZeroStepLength:
                        click.echo(f"[d1 {i_idx}, d2 {j_idx}] ZeroStepLength — continuing to d3 scan.")
                        d2_converged = optimizer_converged_bit(opt2)
                    except OptimizationError as e:
                        click.echo(f"[d1 {i_idx}, d2 {j_idx}] OptimizationError — {e}")
                        d2_converged = False

                    if d2_converged is True and np.isfinite(
                        np.asarray(geom_mid.coords3d, dtype=float)
                    ).all():
                        geom_after_d2 = _snapshot_geometry(geom_mid)
                        d2_store[j_idx] = geom_after_d2
                    else:
                        geom_after_d2 = _snapshot_geometry(geom_mid_start)

                    d3_store: Dict[int, Any] = {}

                    trj_blocks = [] if dump else None

                    for k_idx, d3_target in enumerate(d3_values):
                        # Choose initial geometry for this (d1,d2,d3) from the
                        # previously scanned structure with the closest d3 value
                        # at this (d1,d2), or from the d1/d2-relaxed structure.
                        if not d3_store:
                            geom_inner = _snapshot_geometry(geom_after_d2)
                        else:
                            nearest_k = min(
                                d3_store.keys(),
                                key=lambda p: abs(coordinate_delta(kinds[2], d3_values[p], d3_target)),
                            )
                            geom_inner = _snapshot_geometry(d3_store[nearest_k])

                        biased.set_restraints(
                            [
                                (*atoms1, float(d1_target)),
                                (*atoms2, float(d2_target)),
                                (*atoms3, float(d3_target)),
                            ]
                        )
                        geom_inner.set_calculator(biased)

                        opt3 = make_sopt_optimizer(
                            geom_inner,
                            kind,
                            lbfgs_cfg,
                            rfo_cfg,
                            opt_cfg,
                            max_step_bohr=max_step_bohr,
                            out_dir=tmp_opt_dir,
                            prefix=f"d1_{i_idx:03d}_d2_{j_idx:03d}_d3_{k_idx:03d}",
                        )
                        converged: Optional[bool] = None
                        try:
                            opt3.run()
                            converged = optimizer_converged_bit(opt3)
                        except ZeroStepLength:
                            click.echo(
                                f"[d1 {i_idx}, d2 {j_idx}, d3 {k_idx}] ZeroStepLength — recorded anyway.",
                                err=True,
                            )
                            converged = optimizer_converged_bit(opt3)
                        except OptimizationError as e:
                            click.echo(
                                f"[d1 {i_idx}, d2 {j_idx}, d3 {k_idx}] OptimizationError — {e}",
                                err=True,
                            )
                            converged = False

                        # Cache final geometry for nearest-neighbor reuse ONLY when
                        # the point explicitly converged; a failed point must not
                        # seed the next d3 target.
                        if converged is True:
                            d3_store[k_idx] = _snapshot_geometry(geom_inner)

                        E_h = unbiased_energy_hartree(geom_inner, base_calc)

                        tag_i = distance_tag(d1_target)
                        tag_j = distance_tag(d2_target)
                        tag_k = distance_tag(d3_target)
                        point_stem = claim_unique_scan_stem(
                            f"point_i{tag_i}_j{tag_j}_k{tag_k}",
                            (i_idx, j_idx, k_idx),
                            used_grid_stems,
                        )
                        xyz_path = grid_dir / f"{point_stem}.xyz"
                        _artifact_written = False
                        xyz_block = xyz_string_with_energy(geom_inner, energy=E_h)
                        try:
                            with open(xyz_path, "w") as f:
                                f.write(xyz_block)
                            _artifact_written = True
                        except Exception as e:
                            click.echo(f"[write] WARNING: failed to write {xyz_path.name}: {e}", err=True)
                        else:
                            convert_xyz_like_outputs(
                                xyz_path,
                                prepared_input,
                                ref_pdb_path=ref_pdb_path,
                                out_pdb_path=grid_dir / f"{point_stem}.pdb",
                                out_gjf_path=grid_dir / f"{point_stem}.gjf",
                                context=f"'{xyz_path.name}' to PDB/CIF/GJF",
                            )

                        if dump and trj_blocks is not None:
                            trj_blocks.append(xyz_block)

                        coords_realized = np.asarray(geom_inner.coords3d, dtype=float)
                        d1_realized = coordinate_value(coords_realized, axis1, is_range=True)
                        d2_realized = coordinate_value(coords_realized, axis2, is_range=True)
                        d3_realized = coordinate_value(coords_realized, axis3, is_range=True)
                        records.append(
                            {
                                "i": int(i_idx),
                                "j": int(j_idx),
                                "k": int(k_idx),
                                "d1_A": float(d1_realized),
                                "d2_A": float(d2_realized),
                                "d3_A": float(d3_realized),
                                "target_d1_A": float(d1_target),
                                "target_d2_A": float(d2_target),
                                "target_d3_A": float(d3_target),
                                "energy_hartree": E_h,
                                "bias_converged": converged,
                                "artifact_written": bool(_artifact_written),
                                "geometry_file": (
                                    str(Path("grid") / f"{point_stem}.xyz")
                                    if _artifact_written
                                    else None
                                ),
                                "is_preopt": False,
                            }
                        )

                    d3_store.clear()
                    del geom_after_d2

                    if dump and trj_blocks:
                        trj_path = grid_dir / f"inner_path_d1_{i_idx:03d}_d2_{j_idx:03d}_trj.xyz"
                        try:
                            with open(trj_path, "w") as f:
                                f.write("".join(trj_blocks))
                            click.echo(f"[write] Wrote '{trj_path}'.")
                        except Exception as e:
                            click.echo(f"[write] WARNING: failed to write '{trj_path}': {e}", err=True)
                        else:
                            convert_xyz_like_outputs(
                                trj_path,
                                prepared_input,
                                ref_pdb_path=ref_pdb_path,
                                out_pdb_path=grid_dir / f"inner_path_d1_{i_idx:03d}_d2_{j_idx:03d}.pdb",
                                context=f"'{trj_path.name}' to PDB",
                            )

                d2_store.clear()

            # Add starting structure as an extra record for plotting
            records.append(preopt_record)

            # ===== surface.csv =====
            df = pd.DataFrame.from_records(records)

        # ===== surface.csv handling & baseline =====
        if df.empty:
            click.echo("No grid records produced; aborting.")
            sys.exit(1)

        d1_label_csv = _extract_axis_label(df, "d1_label", d1_label_csv)
        d2_label_csv = _extract_axis_label(df, "d2_label", d2_label_csv)
        d3_label_csv = _extract_axis_label(df, "d3_label", d3_label_csv)

        if d1_label_csv is None or d2_label_csv is None or d3_label_csv is None:
            click.echo(
                "[plot] WARNING: axis label metadata is missing in CSV; using generic labels.",
                err=True,
            )

        d1_label_html = axis_label_html(d1_label_csv) if d1_label_csv else "d1 (Å)"
        d2_label_html = axis_label_html(d2_label_csv) if d2_label_csv else "d2 (Å)"
        d3_label_html = axis_label_html(d3_label_csv) if d3_label_csv else "d3 (Å)"

        _grid_rows3 = pd.Series(
            [
                not is_preoptimization_record(record)
                for record in df.to_dict(orient="records")
            ],
            index=df.index,
        )
        modern_surface = "bias_converged" in df.columns
        if modern_surface:
            _eligible_rows3 = df["bias_converged"].map(
                lambda value: value is True
                or str(value).strip().lower() == "true"
            )
            if csv_path is None and "artifact_written" in df.columns:
                _eligible_rows3 &= df["artifact_written"].map(
                    lambda value: value is True
                    or str(value).strip().lower() == "true"
                )
        else:
            # Legacy CSVs have no convergence provenance; retain their
            # established finite-row plotting behavior.
            _eligible_rows3 = pd.Series(True, index=df.index)
        _eligible_rows3 &= _grid_rows3

        if "energy_hartree" in df.columns:
            _eligible_rows3 &= np.isfinite(
                df["energy_hartree"].to_numpy(dtype=float)
            )
            _elig_df3 = df[_eligible_rows3]

            def _eligible_min3() -> float:
                if not _elig_df3.empty:
                    return float(_elig_df3["energy_hartree"].min())
                if csv_path is None:
                    click.echo(
                        "No converged finite grid point with a written "
                        "geometry is available; relative energies and "
                        "interpolation are disabled.",
                        err=True,
                    )
                    return float("nan")
                return float(df["energy_hartree"].min())

            if baseline == "first":
                ref_mask = (
                    (df["i"] == 0)
                    & (df["j"] == 0)
                    & (df["k"] == 0)
                    & _eligible_rows3
                )
                if not ref_mask.any():
                    click.echo(
                        "[baseline] 'first' requested but no eligible (i=0,j=0,k=0); using eligible minimum instead.",
                        err=True,
                    )
                    ref = _eligible_min3()
                else:
                    ref = float(df.loc[ref_mask, "energy_hartree"].iloc[0])
            else:
                ref = _eligible_min3()

            df["energy_kcal"] = (df["energy_hartree"] - ref) * AU2KCALPERMOL
        elif "energy_kcal" not in df.columns:
            click.echo(
                "[baseline] energy_kcal is missing and energy_hartree is not available in CSV; aborting.",
                err=True,
            )
            sys.exit(1)

        # Only write surface.csv when we actually performed the scan in this run
        if csv_path is None:
            surface_csv = final_dir / "surface.csv"
            df["d1_label"] = d1_label_csv
            df["d2_label"] = d2_label_csv
            df["d3_label"] = d3_label_csv
            for axis_number, axis_kind in enumerate(kinds, start=1):
                df[f"q{axis_number}"] = df[f"d{axis_number}_A"]
                df[f"q{axis_number}_unit"] = coordinate_unit(axis_kind)
                target_column = f"target_d{axis_number}_A"
                if target_column in df.columns:
                    df[f"target_q{axis_number}"] = df[target_column]
            # Keep the internal-only artifact-provenance column out of the public
            # CSV so a genuinely converged run's surface.csv schema is unchanged.
            _csv_drop3 = [
                c
                for c in ("artifact_written", "geometry_file")
                if c in df.columns
            ]
            df.drop(columns=_csv_drop3).to_csv(surface_csv, index=False)
            click.echo(f"[write] Wrote '{surface_csv}'.")

        # ===== 3D RBF interpolation & visualization (isosurface only) =====
        (final_dir / "scan3d_density.html").unlink(missing_ok=True)
        plot_requested = plot_enabled()
        plot_written = False
        has_plot_data = False
        if plot_requested or csv_path is not None:
            d1_points = df["d1_A"].to_numpy(dtype=float)
            d2_points = df["d2_A"].to_numpy(dtype=float)
            d3_points = df["d3_A"].to_numpy(dtype=float)
            _axis_kinds3 = tuple(kinds) if csv_path is None else None
            _unwrapped_axes = []
            for _axis_idx, (_pts, _lbl) in enumerate(
                (
                    (d1_points, d1_label_csv),
                    (d2_points, d2_label_csv),
                    (d3_points, d3_label_csv),
                ),
                start=1,
            ):
                _tgt_col = (
                    f"target_d{_axis_idx}_A"
                    if f"target_d{_axis_idx}_A" in df.columns
                    else (
                        f"target_q{_axis_idx}"
                        if f"target_q{_axis_idx}" in df.columns
                        else None
                    )
                )
                _tgts = df[_tgt_col].to_numpy(dtype=float) if _tgt_col else None
                _unit_col = f"q{_axis_idx}_unit"
                _unit_val = None
                if _unit_col in df.columns:
                    _non_null = df[_unit_col].dropna()
                    if not _non_null.empty:
                        _unit_val = str(_non_null.iloc[0])
                _is_dih = (
                    _axis_kinds3[_axis_idx - 1] == "dihedral"
                    if _axis_kinds3 is not None
                    else is_dihedral_axis_series(_lbl, _unit_val, _tgts)
                )
                _unwrapped_axes.append(
                    unwrap_dihedral_plot_values(_pts, _tgts) if _is_dih else _pts
                )
            d1_points, d2_points, d3_points = _unwrapped_axes
            z_points = df["energy_kcal"].to_numpy(dtype=float)

            mask = (
                np.isfinite(d1_points)
                & np.isfinite(d2_points)
                & np.isfinite(d3_points)
                & np.isfinite(z_points)
            )
            mask &= _eligible_rows3.to_numpy(dtype=bool)
            has_plot_data = bool(np.any(mask))
        if plot_requested:
            if not has_plot_data:
                click.echo("[plot] No finite data for plotting.")
            n_unique, support_rank = _rbf_support_3d(
                d1_points[mask],
                d2_points[mask],
                d3_points[mask],
            )
            # Keep the data when the usable points cannot support a volume plot.
            n_duplicates = int(np.count_nonzero(mask)) - n_unique
            plot_written = n_unique >= 4 and support_rank >= 3 and not n_duplicates
            if n_duplicates:
                click.echo(
                    "[plot] NOTE: Volume plot skipped: 3D interpolation requires "
                    f"unique coordinate triples; found {n_duplicates} duplicate row(s).",
                    err=True,
                )
            elif n_unique and not plot_written:
                click.echo(
                    "[plot] NOTE: Volume plot skipped: a 3D energy volume needs at least "
                    "four non-coplanar converged finite grid points; found "
                    f"{n_unique} unique point(s) with geometric rank {support_rank}.",
                    err=True,
                )
        if plot_written:
            x_min, x_max = float(np.min(d1_points[mask])), float(np.max(d1_points[mask]))
            y_min, y_max = float(np.min(d2_points[mask])), float(np.max(d2_points[mask]))
            z_min_val, z_max_val = float(np.min(d3_points[mask])), float(np.max(d3_points[mask]))

            xi = np.linspace(x_min, x_max, _VOLUME_GRID_N)
            yi = np.linspace(y_min, y_max, _VOLUME_GRID_N)
            zi = np.linspace(z_min_val, z_max_val, _VOLUME_GRID_N)

            click.echo("[plot] 3D RBF interpolation on a 50×50×50 grid ...")
            x_span = (x_max - x_min) or 1.0
            y_span = (y_max - y_min) or 1.0
            z_span = (z_max_val - z_min_val) or 1.0
            rbf3d = Rbf(
                (d1_points[mask] - x_min) / x_span,
                (d2_points[mask] - y_min) / y_span,
                (d3_points[mask] - z_min_val) / z_span,
                z_points[mask],
                function="multiquadric",
            )

            XI, YI, ZI = np.meshgrid(xi, yi, zi, indexing="xy")
            X_flat = XI.flatten()
            Y_flat = YI.flatten()
            Z_flat = ZI.flatten()
            E_flat = np.empty_like(X_flat, dtype=float)
            for start in range(0, X_flat.size, _RBF_EVAL_CHUNK_SIZE):
                batch = slice(start, start + _RBF_EVAL_CHUNK_SIZE)
                E_flat[batch] = rbf3d(
                    (X_flat[batch] - x_min) / x_span,
                    (Y_flat[batch] - y_min) / y_span,
                    (Z_flat[batch] - z_min_val) / z_span,
                )

            vmin = float(np.nanmin(E_flat)) if zmin is None else float(zmin)
            vmax = float(np.nanmax(E_flat)) if zmax is None else float(zmax)
            if not np.isfinite(vmin) or not np.isfinite(vmax) or vmax <= vmin:
                vmin, vmax = float(np.nanmin(E_flat)), float(np.nanmax(E_flat))

            # Discrete isosurfaces (mesh) with banded colors (no XY/YZ/ZX planes)
            n_levels = 8
            level_values = np.linspace(vmin, vmax, n_levels + 2)[1:-1]
            level_colors = [
                "#0d0887",
                "#5b02a3",
                "#9c179e",
                "#cb4679",
                "#ed7953",
                "#fb9f3a",
                "#fdca26",
                "#f0f921",
            ]

            # One opacity per isosurface level (outermost surfaces more transparent)
            level_opacity = [
                1.000,
                0.667,
                0.444,
                0.296,
                0.198,
                0.132,
                0.088,
                0.059,
            ]

            isosurfaces = []
            for lvl, color, opacity_lvl in zip(level_values, level_colors, level_opacity):
                trace = go.Isosurface(
                    x=X_flat,
                    y=Y_flat,
                    z=Z_flat,
                    value=E_flat,
                    isomin=lvl,
                    isomax=lvl,
                    surface_count=1,
                    opacity=opacity_lvl,
                    showscale=False,
                    colorscale=[[0.0, color], [1.0, color]],
                    caps=dict(x_show=False, y_show=False, z_show=False),
                    name=f"{lvl:.1f} kcal/mol",
                )
                isosurfaces.append(trace)

            # Add a dummy scatter trace to host a global colorbar
            colorbar_colorscale = [
                [0.0, level_colors[0]],
                *[[idx / (n_levels + 1), color] for idx, color in enumerate(level_colors, 1)],
                [1.0, level_colors[-1]],
            ]
            cb_tickvals = [float(v) for v in level_values]
            cb_ticktext = [f"{v:.1f}" for v in level_values]

            colorbar_trace = go.Scatter3d(
                x=[x_min],
                y=[y_min],
                z=[z_min_val],
                mode="markers",
                marker=dict(
                    size=0,
                    opacity=0.0,
                    color=[vmin, vmax],
                    colorscale=colorbar_colorscale,
                    showscale=True,
                    colorbar=dict(
                        title=dict(text="(kcal/mol)", side="top", font=dict(size=16, color="#1C1C1C")),
                        tickfont=dict(size=14, color="#1C1C1C"),
                        ticks="inside",
                        ticklen=10,
                        tickcolor="#1C1C1C",
                        outlinecolor="#1C1C1C",
                        outlinewidth=2,
                        lenmode="fraction",
                        len=1.11,
                        x=1.05,
                        y=0.53,
                        xanchor="left",
                        yanchor="middle",
                        tickvals=cb_tickvals,
                        ticktext=cb_ticktext,
                    ),
                ),
                hoverinfo="none",
                showlegend=False,
            )

            fig3d = go.Figure(data=isosurfaces + [colorbar_trace])

            fig3d.update_layout(
                title="3D Energy Landscape",
                autosize=True,
                scene=dict(
                    bgcolor="rgba(0,0,0,0)",
                    xaxis=dict(
                        title=d1_label_html,
                        range=[x_min, x_max],
                        showline=True,
                        linewidth=4,
                        linecolor="#1C1C1C",
                        mirror=True,
                        ticks="inside",
                        tickwidth=4,
                        tickcolor="#1C1C1C",
                        gridcolor="rgba(0,0,0,0.1)",
                        zerolinecolor="rgba(0,0,0,0.1)",
                        showbackground=False,
                    ),
                    yaxis=dict(
                        title=d2_label_html,
                        range=[y_min, y_max],
                        showline=True,
                        linewidth=4,
                        linecolor="#1C1C1C",
                        mirror=True,
                        ticks="inside",
                        tickwidth=4,
                        tickcolor="#1C1C1C",
                        gridcolor="rgba(0,0,0,0.1)",
                        zerolinecolor="rgba(0,0,0,0.1)",
                        showbackground=False,
                    ),
                    zaxis=dict(
                        title=d3_label_html,
                        range=[z_min_val, z_max_val],
                        showline=True,
                        linewidth=4,
                        linecolor="#1C1C1C",
                        mirror=True,
                        ticks="inside",
                        tickwidth=4,
                        tickcolor="#1C1C1C",
                        gridcolor="rgba(0,0,0,0.1)",
                        zerolinecolor="rgba(0,0,0,0.1)",
                        showbackground=False,
                    ),
                    aspectmode="cube",
                ),
                margin=dict(l=10, r=20, b=10, t=40),
                paper_bgcolor="white",
            )

            html3d = final_dir / "scan3d_density.html"
            fig3d.write_html(
                str(html3d),
                config={"responsive": True, "displaylogo": False},
                default_width="100%",
                default_height="100%",
            )
            click.echo(f"[plot] Wrote '{html3d}'.")

        emit("\n====== 3D Scan finished ======\n", narrative=True)

        # result.json (if --out-json)
        from pdb2reaction.core.utils import atom_label_from_meta, write_result_json
        grid_records = (
            [
                rec
                for rec in records
                if not bool(rec.get("is_preopt", False))
            ]
            if csv_path is None
            else []
        )
        if not df.empty and "energy_hartree" in df.columns:
            _eligible_energies = df.loc[
                _eligible_rows3, "energy_hartree"
            ].to_numpy(dtype=float)
            min_energy = (
                float(np.min(_eligible_energies))
                if len(_eligible_energies)
                else None
            )
        else:
            min_energy = None

        _grid_row_count3 = int(np.count_nonzero(_grid_rows3))
        plot_files = (
            {"scan3d_density_html": "scan3d_density.html"} if plot_written else {}
        )

        result_data: Dict[str, Any] = {
            "status": "completed",
            **_result_calculator_fields(
                calc_cfg,
                backend=backend,
                charge=charge_val,
                spin=spin_val,
                plot_only=csv_path is not None,
            ),
            "n_grid_points": _grid_row_count3,
            "min_energy_hartree": min_energy,
            "files": dict(plot_files),
        }
        if csv_path is None:
            grid_geometry_files = [
                str(rec["geometry_file"])
                for rec in grid_records
                if rec.get("geometry_file")
            ]
            result_data["grid_points"] = []
            for rec in grid_records:
                point = {
                    "index": [int(rec["i"]), int(rec["j"]), int(rec["k"])],
                    "coordinate_values": [
                        float(rec["d1_A"]),
                        float(rec["d2_A"]),
                        float(rec["d3_A"]),
                    ],
                    "coordinate_targets": [
                        float(rec["target_d1_A"]),
                        float(rec["target_d2_A"]),
                        float(rec["target_d3_A"]),
                    ],
                    "coordinate_units": [coordinate_unit(kind) for kind in kinds],
                    "energy_hartree": rec.get("energy_hartree"),
                    "converged": rec.get("bias_converged"),
                    "geometry_file": rec.get("geometry_file"),
                }
                if all(kind == "distance" for kind in kinds):
                    point["distances_angstrom"] = list(point["coordinate_values"])
                    point["targets_angstrom"] = list(point["coordinate_targets"])
                result_data["grid_points"].append(point)
            result_data["current_output_paths"] = [
                "surface.csv",
                *plot_files.values(),
                *grid_geometry_files,
            ]
            _pair1: Dict[str, Any] = {"kind": kinds[0], "atoms_1based": [int(i + 1) for i in atoms1], "unit": coordinate_unit(kinds[0]), "low": float(low1), "high": float(high1)}
            _pair2: Dict[str, Any] = {"kind": kinds[1], "atoms_1based": [int(i + 1) for i in atoms2], "unit": coordinate_unit(kinds[1]), "low": float(low2), "high": float(high2)}
            _pair3: Dict[str, Any] = {"kind": kinds[2], "atoms_1based": [int(i + 1) for i in atoms3], "unit": coordinate_unit(kinds[2]), "low": float(low3), "high": float(high3)}
            for payload, kind_axis, atoms_axis in zip(
                (_pair1, _pair2, _pair3), kinds, (atoms1, atoms2, atoms3)
            ):
                if kind_axis == "distance":
                    payload.update(i=int(atoms_axis[0] + 1), j=int(atoms_axis[1] + 1))
            if pdb_atom_meta:
                _pair1["atom_labels"] = [atom_label_from_meta(pdb_atom_meta, i) for i in atoms1]
                _pair2["atom_labels"] = [atom_label_from_meta(pdb_atom_meta, i) for i in atoms2]
                _pair3["atom_labels"] = [atom_label_from_meta(pdb_atom_meta, i) for i in atoms3]
            result_data["pair1"] = _pair1
            result_data["pair2"] = _pair2
            result_data["pair3"] = _pair3
            result_data["grid_shape"] = [len(d1_values), len(d2_values), len(d3_values)]
            result_data["files"]["surface_csv"] = "surface.csv"
            # Additive outcome fields (fresh scan only; plot-only has no
            # per-point convergence provenance). Legacy ``status`` stays
            # "completed".
            _point_outcomes3 = [
                make_scan_point(
                    f"i{rec.get('i')}_j{rec.get('j')}_k{rec.get('k')}",
                    executed=True,
                    converged=rec.get("bias_converged"),
                    energy=rec.get("energy_hartree"),
                    artifact_written=bool(rec.get("artifact_written", False)),
                )
                for rec in grid_records
            ]
            _sci3, _sci3_reasons = scan_scientific_status(_point_outcomes3)
            result_data["execution_status"] = "completed"
            result_data["n_points_attempted"] = len(_point_outcomes3)
            result_data["n_points_usable"] = sum(
                1 for p in _point_outcomes3 if p.seed_eligible
            )
            attach_outcomes(
                result_data,
                point_outcomes=_point_outcomes3,
                scientific_status=_sci3,
                scientific_status_reasons=_sci3_reasons,
            )
        else:
            result_data["scientific_status"] = "success" if has_plot_data else "failed"
            result_data["current_output_paths"] = list(plot_files.values())
        record_completion(result_data, command="scan3d")
        if out_json:
            write_result_json(
                final_dir, result_data,
                command="scan3d",
                elapsed_seconds=time.perf_counter() - time_start,
            )
        emit(
            format_elapsed("[time] Elapsed Time for 3D Scan", time_start),
            narrative=True,
        )

    try:
        if csv_path is None:
            if input_path is None:
                raise click.BadParameter("-i/--input is required unless --csv is provided.")
            if scan_list_raw is None:
                raise click.BadParameter("--scan-lists is required unless --csv is provided.")
            with prepared_cli_input(
                input_path,
                ref_pdb=ref_pdb,
                charge=charge,
                spin=spin,
                ligand_charge=ligand_charge,
                prefix="[scan3d]",
            ) as (prepared_input, charge_val, spin_val):
                validate_charge_spin_for_prepared(prepared_input, charge_val, spin_val)
                scan_atom_meta = (
                    load_pdb_atom_metadata(prepared_input.source_path)
                    if prepared_input.source_path.suffix.lower() == ".pdb"
                    else []
                )
                scan_request = parse_grid_scan_request(
                    scan_list_raw,
                    dimensions=3,
                    one_based=one_based,
                    atom_meta=scan_atom_meta,
                    forbid_int_indices=bool(getattr(prepared_input, "has_altloc_removed", False)),
                    altloc_source=prepared_input.display_path,
                )
                if dry_run:
                    freeze = _dry_run_freeze_atoms(
                        merged_yaml_cfg,
                        prepared_input.source_path,
                        freeze_links,
                        freeze_atoms_text,
                        prepared_input=prepared_input,
                    )
                    validate_scan_coordinate_mobility(scan_request.pairs, freeze, is_range=True)
                    click.echo("[scan3d] --dry-run: input, charge/spin parity, and --scan-lists parse OK.")
                    click.echo(f"[scan3d] input geometry  : {prepared_input.geom_path}")
                    click.echo(f"[scan3d] resolved charge : {int(charge_val):+d}")
                    click.echo(f"[scan3d] resolved spin   : {int(spin_val)} (multiplicity)")
                    click.echo(f"[scan3d] out_dir         : {Path(out_dir).resolve()}")
                    click.echo(
                        f"[scan3d] --scan-lists    : {scan_request.raw_value} "
                        f"→ {len(scan_request.pairs)} axis tuples"
                    )
                    click.echo(f"[scan3d] preopt={bool(preopt)}  freeze_links={bool(freeze_links)}")
                    click.echo("[scan3d] No 3D scan was executed.")
                    emit_dry_run_complete()
                    return
                _run_scan3d(
                    prepared_input,
                    charge_val,
                    spin_val,
                    prepared_input.geom_path,
                    prepared_input.source_path,
                )
        else:
            if dry_run:
                click.echo("[scan3d] --dry-run with --csv: option parsing OK.")
                click.echo(f"[scan3d] csv input  : {csv_path}")
                click.echo(f"[scan3d] out_dir    : {Path(out_dir).resolve()}")
                click.echo("[scan3d] No 3D scan was executed.")
                emit_dry_run_complete()
                return
            _run_scan3d(None, charge, spin, None, None)
    except KeyboardInterrupt:
        click.echo("Interrupted by user.", err=True)
        sys.exit(130)
    except click.ClickException:
        # Request validation is part of Click's usage boundary.  Let Click
        # render the clean diagnostic and conventional exit status instead of
        # treating malformed user input as an internal scan failure.
        raise
    except Exception as e:
        _write_error_json(Path(out_dir).resolve(), "scan3d", e, "UnhandledError", None)
        exit_if_missing_prerequisite(e)
        tb = "".join(traceback.format_exception(type(e), e, e.__traceback__))
        click.echo("Unhandled exception during 3D scan:\n" + textwrap.indent(tb, "  "), err=True)
        sys.exit(1)
    finally:
        if _scan3d_tmp_root is not None:
            shutil.rmtree(_scan3d_tmp_root, ignore_errors=True)

cli.callback = completion_guard(cli.callback)
