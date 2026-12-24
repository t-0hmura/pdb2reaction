# pdb2reaction/workflows/scan2d.py

"""
2D grid scan with harmonic restraints on two internal coordinates.

Example:
    pdb2reaction scan2d -i input.pdb -q 0 --scan-lists '[(12,45,1.30,3.10),(10,55,1.20,3.20)]'

For detailed documentation, see: docs/scan2d.md
"""

from __future__ import annotations

from pdb2reaction.core.plotting import add_plot_option, plot_enabled

from pdb2reaction.cli.completion import completion_guard, record_completion

from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import logging
import math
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
    OPT_MODE_ALIASES,
    OPT_BASE_KW,
    LBFGS_KW,
    RFO_KW,
    UMA_CALC_KW,
    OUT_DIR_SCAN2D,
    apply_backend_defaults,
)
from pdb2reaction.backends import create_calculator
from pdb2reaction.io.plotly_image import write_plotly_image
from pdb2reaction.workflows.restraints import HarmonicBiasCalculator
from pdb2reaction.workflows._outcomes import (
    attach_outcomes,
    make_scan_point,
    optimizer_converged_bit,
    scan_scientific_status,
    seed_eligible_mask,
)
from pdb2reaction.core.utils import (
    axis_label_csv,
    axis_label_html,
    build_sopt_kwargs,
    make_sopt_optimizer,
    unbiased_energy_hartree,
    values_from_bounds,
    pretty_block,
    strip_inherited_keys,
    format_geom_for_echo,
    emit_dry_run_complete,
    format_elapsed,
    normalize_choice,
    prepared_cli_input,
    validate_charge_spin_for_prepared,
    set_convert_file_enabled,
    load_pdb_atom_metadata,
    format_pdb_atom_metadata,
    format_pdb_atom_metadata_header,
    ensure_dir,
    make_snapshot_geometry,
    convert_xyz_like_outputs,
    build_scan_configs,
    cli_param_overridden,
    resolve_freeze_atoms,
    distance_A_from_coords,
    distance_tag,
    claim_unique_scan_stem,
    set_freeze_atoms_or_warn,
    yaml_freeze_to_internal,
    _parse_freeze_atoms,
    merge_freeze_atom_indices,
    echo_resolved_device,
)
from pdb2reaction.workflows.scan_common import (
    add_scan_common_options,
    parse_grid_scan_request,
    scan_point_support,
)
from pdb2reaction.domain.scan_coordinates import (
    coordinate_delta,
    coordinate_atoms,
    coordinate_bounds,
    coordinate_kind,
    coordinate_step_cap,
    coordinate_unit,
    coordinate_value,
    format_coordinate,
)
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

_snapshot_geometry = make_snapshot_geometry(GEOM_KW_DEFAULT["coord_type"])


def _rbf_support(points_x: np.ndarray, points_y: np.ndarray) -> Tuple[int, int]:
    """Return the unique-point count and geometric rank for 2D interpolation."""

    return scan_point_support(
        np.column_stack(
            (
                np.asarray(points_x, dtype=float),
                np.asarray(points_y, dtype=float),
            )
        )
    )


def _contour_line_segments(
    x_grid: np.ndarray,
    y_grid: np.ndarray,
    z_grid: np.ndarray,
    levels: np.ndarray,
) -> Tuple[List[Optional[float]], List[Optional[float]]]:
    """Return marching-squares contour segments separated by ``None``.

    Plotly's ``Surface.contours.z.project`` draws directly on the scene floor.
    When an opaque coloured floor surface occupies the same depth, the two
    WebGL layers z-fight and produce camera-dependent white speckle. Explicit
    line segments let the caller place the contours slightly above that floor.
    """

    x_arr = np.asarray(x_grid, dtype=float)
    y_arr = np.asarray(y_grid, dtype=float)
    z_arr = np.asarray(z_grid, dtype=float)
    if x_arr.ndim != 2 or x_arr.shape != y_arr.shape or x_arr.shape != z_arr.shape:
        raise ValueError("Contour grids must be matching two-dimensional arrays.")

    edge_corners = ((0, 1), (1, 2), (2, 3), (3, 0))
    case_pairs = {
        1: ((3, 0),), 2: ((0, 1),), 3: ((3, 1),), 4: ((1, 2),),
        6: ((0, 2),), 7: ((3, 2),), 8: ((2, 3),), 9: ((0, 2),),
        11: ((1, 2),), 12: ((1, 3),), 13: ((0, 1),), 14: ((3, 0),),
    }
    line_x: List[Optional[float]] = []
    line_y: List[Optional[float]] = []

    for level_raw in np.asarray(levels, dtype=float).ravel():
        level = float(level_raw)
        if not np.isfinite(level):
            continue
        for row in range(z_arr.shape[0] - 1):
            for col in range(z_arr.shape[1] - 1):
                points = (
                    (x_arr[row, col], y_arr[row, col]),
                    (x_arr[row, col + 1], y_arr[row, col + 1]),
                    (x_arr[row + 1, col + 1], y_arr[row + 1, col + 1]),
                    (x_arr[row + 1, col], y_arr[row + 1, col]),
                )
                values = (
                    z_arr[row, col], z_arr[row, col + 1],
                    z_arr[row + 1, col + 1], z_arr[row + 1, col],
                )
                if not all(np.isfinite(value) for value in values):
                    continue

                case = sum((1 << index) for index, value in enumerate(values) if value > level)
                if case in (0, 15):
                    continue
                if case == 5:
                    pairs = (((0, 1), (2, 3)) if float(np.mean(values)) > level
                             else ((3, 0), (1, 2)))
                elif case == 10:
                    pairs = (((3, 0), (1, 2)) if float(np.mean(values)) > level
                             else ((0, 1), (2, 3)))
                else:
                    pairs = case_pairs.get(case, ())

                intersections: Dict[int, Tuple[float, float]] = {}
                for edge in {edge for pair in pairs for edge in pair}:
                    first, second = edge_corners[edge]
                    z_first, z_second = float(values[first]), float(values[second])
                    if z_first == z_second:
                        continue
                    fraction = (level - z_first) / (z_second - z_first)
                    if fraction < -1.0e-12 or fraction > 1.0 + 1.0e-12:
                        continue
                    fraction = min(1.0, max(0.0, fraction))
                    x_first, y_first = points[first]
                    x_second, y_second = points[second]
                    intersections[edge] = (
                        float(x_first + fraction * (x_second - x_first)),
                        float(y_first + fraction * (y_second - y_first)),
                    )

                for first_edge, second_edge in pairs:
                    if first_edge not in intersections or second_edge not in intersections:
                        continue
                    first_point = intersections[first_edge]
                    second_point = intersections[second_edge]
                    line_x.extend((first_point[0], second_point[0], None))
                    line_y.extend((first_point[1], second_point[1], None))

    return line_x, line_y


def _sort_values_by_reference(
    values: np.ndarray, ref: Optional[float], kind: str
) -> np.ndarray:
    """Visit the targets in order of distance from the reference."""
    if ref is None or not np.isfinite(ref):
        return values
    distances = (
        [abs(coordinate_delta(kind, value, ref)) for value in values]
        if kind == "dihedral"
        else np.abs(values - ref)
    )
    return values[np.argsort(distances)]


def _build_scan_context(
    *,
    yaml_cfg: Dict[str, Any],
    geom_kw: Dict[str, Any],
    calc_kw: Dict[str, Any],
    opt_kw: Dict[str, Any],
    lbfgs_kw: Dict[str, Any],
    rfo_kw: Dict[str, Any],
    bias_kw: Dict[str, Any],
    charge: Optional[int],
    spin: Optional[int],
    workers: int,
    workers_per_node: int,
    out_dir: str,
    thresh: Optional[str],
    print_every: Optional[int],
    bias_k: Optional[float],
    opt_mode: str,
    relax_max_cycles: int,
    relax_max_cycles_overridden: bool,
    max_step_size: float,
    source_path: Optional[Path],
    freeze_links: bool,
    set_charge_spin: bool = True,
    workers_overridden: bool = True,
    workers_per_node_overridden: bool = True,
) -> Tuple[
    Dict[str, Any],
    Dict[str, Any],
    Dict[str, Any],
    Dict[str, Any],
    Dict[str, Any],
    Dict[str, Any],
    str,
    List[int],
    Path,
]:
    kind = normalize_choice(
        opt_mode,
        param="--opt-mode",
        alias_groups=OPT_MODE_ALIASES,
        allowed_hint="grad|hess",
    )
    geom_cfg, calc_cfg, opt_cfg, lbfgs_cfg, rfo_cfg, bias_cfg = build_scan_configs(
        yaml_cfg,
        kind=kind,
        geom_kw=geom_kw,
        calc_kw=calc_kw,
        opt_kw=opt_kw,
        lbfgs_kw=lbfgs_kw,
        rfo_kw=rfo_kw,
        bias_kw=bias_kw,
        charge=charge,
        spin=spin,
        workers=workers,
        workers_per_node=workers_per_node,
        out_dir=out_dir,
        thresh=thresh,
        print_every=print_every,
        bias_k=bias_k,
        relax_max_cycles=relax_max_cycles,
        relax_max_cycles_overridden=relax_max_cycles_overridden,
        set_charge_spin=set_charge_spin,
        workers_overridden=workers_overridden,
        workers_per_node_overridden=workers_per_node_overridden,
    )

    # Convert 1-based YAML freeze_atoms to 0-based internal
    if geom_cfg.get("freeze_atoms"):
        geom_cfg["freeze_atoms"] = yaml_freeze_to_internal(geom_cfg["freeze_atoms"])
    freeze: List[int] = []
    if source_path is not None:
        freeze = resolve_freeze_atoms(geom_cfg, source_path, freeze_links)
    calc_cfg["freeze_atoms"] = list(geom_cfg.get("freeze_atoms", []))
    calc_cfg["return_partial_hessian"] = True

    out_dir_path = Path(opt_cfg["out_dir"]).resolve()
    ensure_dir(out_dir_path)
    echo_geom = format_geom_for_echo(geom_cfg)
    echo_calc = format_geom_for_echo(calc_cfg)
    echo_opt = dict(opt_cfg)
    echo_opt["out_dir"] = str(out_dir_path)
    echo_bias = dict(bias_cfg)
    click.echo(pretty_block("geom", echo_geom))
    click.echo(pretty_block("calc", echo_calc))
    click.echo(pretty_block("opt", echo_opt))
    max_step_bohr_for_log = float(max_step_size) * ANG2BOHR
    echo_sopt = build_sopt_kwargs(
        kind,
        lbfgs_cfg,
        rfo_cfg,
        opt_cfg,
        max_step_bohr_for_log,
        out_dir=out_dir_path,
        prefix=str(opt_cfg.get("prefix", "")),
    )
    echo_sopt = strip_inherited_keys(echo_sopt, opt_cfg)
    click.echo(
        pretty_block("lbfgs" if kind == "lbfgs" else "rfo", echo_sopt)
    )
    click.echo(pretty_block("bias", echo_bias))

    return (
        geom_cfg,
        calc_cfg,
        opt_cfg,
        lbfgs_cfg,
        rfo_cfg,
        bias_cfg,
        kind,
        freeze,
        out_dir_path,
    )


@click.command(
    help="2D internal-coordinate scan with harmonic restraints.",
    context_settings={"help_option_names": ["-h", "--help"]},
)
@click.option(
    "-i",
    "--input",
    "input_path",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    required=True,
    help="Input structure file (.pdb, .cif, .mmcif, .xyz, ...).",
)
@click.option(
    "-s", "--scan-lists",
    "scan_list_raw",
    type=str,
    required=True,
    help=(
        "Two scan ranges as an inline literal or YAML/JSON file: distance "
        "(i,j,low,high), angle (i,j,k,low,high), or dihedral "
        "(i,j,k,l,low,high). "
        "Atom indices may also be strings like 'CE SAM 216'; use positional "
        "CHAIN:RESNAME:RESSEQ[ICODE]:ATOM when chain qualification is needed. "
        "Distances use Å; angles and dihedrals use degrees."
    ),
)
@add_solvent_xtb_cmd_option()
@add_scan_common_options(
    workers_default=UMA_CALC_KW["workers"],
    workers_per_node_default=UMA_CALC_KW["workers_per_node"],
    out_dir_default=OUT_DIR_SCAN2D,
    baseline_help="Reference for relative energy (kcal/mol): 'min' or 'first' (i=0,j=0).",
    dump_help="Write the inner-loop trajectory for each d1 value under <out-dir>/grid/.",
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
    input_path: Path,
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

    with prepared_cli_input(
        input_path,
        ref_pdb=ref_pdb,
        charge=charge,
        spin=spin,
        ligand_charge=ligand_charge,
        prefix="[scan2d]",
    ) as (prepared_input, resolved_charge, resolved_spin):
        validate_charge_spin_for_prepared(prepared_input, resolved_charge, resolved_spin)
        geom_input_path = prepared_input.geom_path
        source_path = prepared_input.source_path
        pdb_atom_meta: List[Dict[str, Any]] = []
        if source_path.suffix.lower() == ".pdb":
            pdb_atom_meta = load_pdb_atom_metadata(source_path)
        scan_request = parse_grid_scan_request(
            scan_list_raw,
            dimensions=2,
            one_based=one_based,
            atom_meta=pdb_atom_meta,
        )

        tmp_root = None
        out_dir_path = Path(out_dir).resolve()
        if dry_run:
            click.echo("[scan2d] --dry-run: input, charge/spin parity, and --scan-lists parse OK.")
            click.echo(f"[scan2d] input geometry  : {geom_input_path}")
            click.echo(f"[scan2d] resolved charge : {int(resolved_charge):+d}")
            click.echo(f"[scan2d] resolved spin   : {int(resolved_spin)} (multiplicity)")
            click.echo(f"[scan2d] out_dir         : {out_dir_path}")
            click.echo(
                f"[scan2d] --scan-lists    : {scan_request.raw_value} "
                f"→ {len(scan_request.pairs)} axis tuples"
            )
            click.echo(f"[scan2d] preopt={bool(preopt)}  freeze_links={bool(freeze_links)}")
            click.echo("[scan2d] No 2D scan was executed.")
            emit_dry_run_complete()
            return
        try:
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
                charge=resolved_charge,
                spin=resolved_spin,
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
                source_path=source_path,
                freeze_links=freeze_links,
                workers_overridden=cli_param_overridden(ctx, "workers"),
                workers_per_node_overridden=cli_param_overridden(ctx, "workers_per_node"),
            )

            # Merge CLI --freeze-atoms (already 0-based)
            try:
                freeze_atoms_cli = _parse_freeze_atoms(freeze_atoms_text)
            except click.BadParameter:
                raise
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
                ctx, calc_cfg, output_dir=out_dir_path
            )

            parsed = list(scan_request.pairs)
            raw_pairs = list(scan_request.raw_pairs)
            scan_one_based = scan_request.one_based
            scan_source = scan_request.source
            axis1, axis2 = parsed
            kind1, kind2 = coordinate_kind(axis1, is_range=True), coordinate_kind(axis2, is_range=True)
            unit1 = "Å" if kind1 == "distance" else "deg"
            unit2 = "Å" if kind2 == "distance" else "deg"
            atoms1, atoms2 = coordinate_atoms(axis1, is_range=True), coordinate_atoms(axis2, is_range=True)
            low1, high1 = coordinate_bounds(axis1)
            low2, high2 = coordinate_bounds(axis2)
            if kind1 == "distance":
                d1_label_csv = axis_label_csv("d1", *atoms1, scan_one_based, pdb_atom_meta, raw_pairs[0])
            else:
                d1_label_csv = f"d1_{kind1}_{'_'.join(str(i + 1) for i in atoms1)}_deg"
            if kind2 == "distance":
                d2_label_csv = axis_label_csv("d2", *atoms2, scan_one_based, pdb_atom_meta, raw_pairs[1])
            else:
                d2_label_csv = f"d2_{kind2}_{'_'.join(str(i + 1) for i in atoms2)}_deg"
            d1_label_html = axis_label_html(d1_label_csv)
            d2_label_html = axis_label_html(d2_label_csv)
            click.echo(
                pretty_block(
                    "scan-list (1-based)",
                    {"d1": format_coordinate(axis1, is_range=True), "d2": format_coordinate(axis2, is_range=True)},
                )
            )

            if pdb_atom_meta:
                emit("[scan2d] PDB atom details for scanned pairs:", detail=True)
                legend = format_pdb_atom_metadata_header()
                emit(f"        legend: {legend}", detail=True)
                for label, atoms in (("d1", atoms1), ("d2", atoms2)):
                    for pos, atom in enumerate(atoms, start=1):
                        emit(f"  {label} atom {pos}: {format_pdb_atom_metadata(pdb_atom_meta, atom)}", detail=True)

            # Temporary and grid directories
            tmp_root = Path(tempfile.mkdtemp(prefix="scan2d_tmp_"))
            grid_dir = out_dir_path / "grid"
            tmp_opt_dir = tmp_root / "opt"
            ensure_dir(grid_dir)
            ensure_dir(tmp_opt_dir)

            final_dir = out_dir_path
            if not out_json:
                for name in ("result.json", "summary.json"):
                    (final_dir / name).unlink(missing_ok=True)

            coord_type = geom_cfg.get("coord_type", GEOM_KW_DEFAULT["coord_type"])
            from pdb2reaction.core.utils import reject_internal_coordinates_with_frozen_atoms
            reject_internal_coordinates_with_frozen_atoms(coord_type, freeze)
            geom_outer = geom_loader(
                geom_input_path, coord_type=coord_type, freeze_atoms=freeze
            )
            set_freeze_atoms_or_warn(geom_outer, freeze, context="scan2d")

            base_calc = create_calculator(**calc_cfg)
            echo_resolved_device()
            biased = HarmonicBiasCalculator(base_calc, k=float(bias_cfg["k"]))

            # Records (including preopt) will be accumulated here
            records: List[Dict[str, Any]] = []
            ref_pdb_path = source_path if source_path.suffix.lower() == ".pdb" else None

            # Reference distances from the (pre)optimized structure, used for scan ordering
            d1_ref: Optional[float] = None
            d2_ref: Optional[float] = None

            # Cache of previously converged geometries for nearest-start logic:
            # each entry is (d1_A, d2_A, geometry_snapshot)
            visited_geoms: List[Tuple[float, float, Any]] = []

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

            # Always retain the starting reference as the -1 table row.  With
            # --preopt it is the accepted preoptimized geometry; otherwise it
            # is the unchanged input geometry.  It initializes the scan but is
            # never a PES/interpolation point.
            try:
                coords_outer = np.asarray(getattr(geom_outer, "coords3d"), dtype=float)
                d1_ref = coordinate_value(coords_outer, axis1, is_range=True)
                d2_ref = coordinate_value(coords_outer, axis2, is_range=True)

                d1_tag = distance_tag(d1_ref)
                d2_tag = distance_tag(d2_ref)

                preopt_xyz_path = grid_dir / f"preopt_i{d1_tag}_j{d2_tag}.xyz"
                preopt_artifact_written = False
                try:
                    s = geom_outer.as_xyz()
                    if not s.endswith("\n"):
                        s += "\n"
                    with open(preopt_xyz_path, "w") as f:
                        f.write(s)
                    preopt_artifact_written = True

                    convert_xyz_like_outputs(
                        preopt_xyz_path,
                        prepared_input,
                        ref_pdb_path=ref_pdb_path,
                        out_pdb_path=grid_dir / f"preopt_i{d1_tag}_j{d2_tag}.pdb",
                        out_gjf_path=grid_dir / f"preopt_i{d1_tag}_j{d2_tag}.gjf",
                        context=f"'{preopt_xyz_path.name}' to PDB/CIF/GJF",
                    )
                except Exception as e:
                    click.echo(
                        f"[reference] WARNING: failed to write or convert "
                        f"'{preopt_xyz_path.name}': {e}",
                        err=True,
                    )

                try:
                    E_pre_h = unbiased_energy_hartree(geom_outer, base_calc)
                except Exception as e:
                    click.echo(
                        f"[reference] WARNING: failed to evaluate the unbiased "
                        f"reference energy: {e}",
                        err=True,
                    )
                    E_pre_h = float("nan")

                records.append(
                    {
                        "i": -1,
                        "j": -1,
                        "d1_A": float(d1_ref),
                        "d2_A": float(d2_ref),
                        "energy_hartree": E_pre_h,
                        "bias_converged": _preopt_conv,
                        "artifact_written": preopt_artifact_written,
                        "is_preopt": True,
                    }
                )
                # Only an explicitly converged preoptimization may steer later
                # points through nearest-start selection.
                if _preopt_conv is True:
                    visited_geoms.append(
                        (float(d1_ref), float(d2_ref), _snapshot_geometry(geom_outer))
                    )

                reference_kind = (
                    "preoptimized" if _preopt_conv is True else "initial"
                )
                click.echo(
                    f"[reference] Recorded {reference_kind} structure at "
                    f"d1={d1_ref:.3f} {unit1}, d2={d2_ref:.3f} {unit2}."
                )
            except Exception as e:
                click.echo(
                    f"[reference] WARNING: failed to record the starting "
                    f"structure: {e}",
                    err=True,
                )

            max_step_bohr = float(max_step_size) * ANG2BOHR

            # Construct scan grids and reorder so that points near the preopt geometry are visited first
            d1_values = values_from_bounds(low1, high1, coordinate_step_cap(kind1, max_step_size, max_angle_step_size, max_dihedral_step_size))
            d2_values = values_from_bounds(low2, high2, coordinate_step_cap(kind2, max_step_size, max_angle_step_size, max_dihedral_step_size))
            used_grid_stems: set[str] = set()

            d1_values = _sort_values_by_reference(d1_values, d1_ref, kind1)
            d2_values = _sort_values_by_reference(d2_values, d2_ref, kind2)

            N1, N2 = len(d1_values), len(d2_values)
            click.echo(
                f"[grid] d1 steps = {N1}  values({unit1})={list(map(lambda x:f'{x:.3f}', d1_values))}"
            )
            click.echo(
                f"[grid] d2 steps = {N2}  values({unit2})={list(map(lambda x:f'{x:.3f}', d2_values))}"
            )
            emit(f"[grid] total grid points = {N1*N2}", narrative=True)

            # Track the start index of the previous row's entries in visited_geoms
            # so we can prune old rows and bound memory usage.
            _prev_row_start: int = 0

            for i_idx, d1_target in enumerate(d1_values):
                # Prune visited_geoms: keep only the previous row's entries
                # (current row hasn't started yet).  Entries before _prev_row_start
                # belong to even older rows and are unlikely nearest neighbors.
                if _prev_row_start > 0:
                    visited_geoms = visited_geoms[_prev_row_start:]
                    _prev_row_start = 0
                # Mark where the current row starts; this becomes _prev_row_start
                # at the beginning of the *next* outer iteration.
                _cur_row_start = len(visited_geoms)

                click.echo(
                    f"[stage] d1 step {i_idx+1}/{N1}: target = {d1_target:.3f} {unit1}"
                )
                biased.set_restraints([(*atoms1, float(d1_target))])
                geom_outer_start = _snapshot_geometry(geom_outer)
                geom_outer.set_calculator(biased)

                opt1 = make_sopt_optimizer(
                    geom_outer,
                    kind,
                    lbfgs_cfg,
                    rfo_cfg,
                    opt_cfg,
                    max_step_bohr=max_step_bohr,
                    out_dir=tmp_opt_dir,
                    prefix=f"d1_{i_idx:03d}",
                )
                outer_converged = None
                try:
                    opt1.run()
                    outer_converged = optimizer_converged_bit(opt1)
                except ZeroStepLength:
                    click.echo(
                        f"[d1 {i_idx}] ZeroStepLength — continuing to d2 scan."
                    )
                    outer_converged = optimizer_converged_bit(opt1)
                except OptimizationError as e:
                    click.echo(f"[d1 {i_idx}] OptimizationError — {e}")
                    outer_converged = False

                if outer_converged is not True:
                    geom_outer = _snapshot_geometry(geom_outer_start)

                geom_inner = _snapshot_geometry(geom_outer)
                geom_inner.set_calculator(biased)

                # Store the d1-relaxed structure as a candidate for nearest-start
                try:
                    coords_inner = np.asarray(getattr(geom_inner, "coords3d"), dtype=float)
                    d1_cur = coordinate_value(coords_inner, axis1, is_range=True)
                    d2_cur = coordinate_value(coords_inner, axis2, is_range=True)
                    if (
                        outer_converged is True
                        and np.isfinite(coords_inner).all()
                        and np.isfinite(d1_cur)
                        and np.isfinite(d2_cur)
                    ):
                        visited_geoms.append(
                            (
                                float(d1_cur),
                                float(d2_cur),
                                _snapshot_geometry(geom_inner),
                            )
                        )
                except Exception as e:
                    click.echo(
                        f"[nearest-start] WARNING: failed to store d1-relaxed structure for d1={d1_target:.3f} {unit1}: {e}",
                        err=True,
                    )

                trj_blocks = [] if dump else None

                for j_idx, d2_target in enumerate(d2_values):
                    # Choose initial structure: nearest previously converged (d1,d2) point
                    if visited_geoms:
                        try:
                            target_vec = np.array(
                                [float(d1_target), float(d2_target)], dtype=float
                            )
                            prev_coords = np.array(
                                [(g[0], g[1]) for g in visited_geoms],
                                dtype=float,
                            )
                            deltas = prev_coords - target_vec
                            for axis, axis_kind in enumerate((kind1, kind2)):
                                if axis_kind == "dihedral":
                                    deltas[:, axis] = [
                                        coordinate_delta(axis_kind, value, target_vec[axis])
                                        for value in prev_coords[:, axis]
                                    ]
                            best_idx = int(np.argmin(np.sum(deltas**2, axis=1)))
                            geom_inner = visited_geoms[best_idx][2].copy()
                            geom_inner.set_calculator(biased)
                        except Exception as e:
                            click.echo(
                                f"[nearest-start] WARNING: failed to select nearest previous structure for d1={d1_target:.3f}, d2={d2_target:.3f}: {e}",
                                err=True,
                            )

                    biased.set_restraints(
                        [
                            (*atoms1, float(d1_target)),
                            (*atoms2, float(d2_target)),
                        ]
                    )
                    geom_inner.set_calculator(biased)

                    opt2 = make_sopt_optimizer(
                        geom_inner,
                        kind,
                        lbfgs_cfg,
                        rfo_cfg,
                        opt_cfg,
                        max_step_bohr=max_step_bohr,
                        out_dir=tmp_opt_dir,
                        prefix=f"d1_{i_idx:03d}_d2_{j_idx:03d}",
                    )
                    converged: Optional[bool] = None
                    try:
                        opt2.run()
                        converged = optimizer_converged_bit(opt2)
                    except ZeroStepLength:
                        click.echo(
                            f"[d1 {i_idx}, d2 {j_idx}] ZeroStepLength — recorded anyway.",
                            err=True,
                        )
                        converged = optimizer_converged_bit(opt2)
                    except OptimizationError as e:
                        click.echo(
                            f"[d1 {i_idx}, d2 {j_idx}] OptimizationError — {e}"
                        )
                        converged = False

                    E_h = unbiased_energy_hartree(geom_inner, base_calc)

                    # Write per-grid XYZ snapshots under result_scan2d/grid/
                    d1_tag = distance_tag(d1_target)
                    d2_tag = distance_tag(d2_target)
                    point_stem = claim_unique_scan_stem(
                        f"point_i{d1_tag}_j{d2_tag}",
                        (i_idx, j_idx),
                        used_grid_stems,
                    )
                    xyz_path = grid_dir / f"{point_stem}.xyz"
                    _artifact_written = False
                    try:
                        s = geom_inner.as_xyz()
                        if not s.endswith("\n"):
                            s += "\n"
                        with open(xyz_path, "w") as f:
                            f.write(s)
                        _artifact_written = True
                        convert_xyz_like_outputs(
                            xyz_path,
                            prepared_input,
                            ref_pdb_path=ref_pdb_path,
                            out_pdb_path=grid_dir / f"{point_stem}.pdb",
                            out_gjf_path=grid_dir / f"{point_stem}.gjf",
                            context=f"'{xyz_path.name}' to PDB/CIF/GJF",
                        )
                    except Exception as e:
                        click.echo(
                            f"[write] WARNING: failed to write {xyz_path.name}: {e}",
                            err=True,
                        )

                    # Store this grid point for nearest-start initialization ONLY
                    # when it explicitly converged; a nonconverged/failed point
                    # must never become the seed for a later target.
                    if converged is True:
                        try:
                            coords_inner = np.asarray(getattr(geom_inner, "coords3d"), dtype=float)
                            d1_cur = coordinate_value(coords_inner, axis1, is_range=True)
                            d2_cur = coordinate_value(coords_inner, axis2, is_range=True)
                            visited_geoms.append(
                                (float(d1_cur), float(d2_cur), _snapshot_geometry(geom_inner))
                            )
                        except Exception as e:
                            click.echo(
                                f"[nearest-start] WARNING: failed to store geometry for d1={d1_target:.3f}, d2={d2_target:.3f}: {e}",
                                err=True,
                            )

                    if dump and trj_blocks is not None:
                        sblock = geom_inner.as_xyz()
                        if not sblock.endswith("\n"):
                            sblock += "\n"
                        trj_blocks.append(sblock)

                    coords_realized = np.asarray(geom_inner.coords3d, dtype=float)
                    d1_realized = coordinate_value(coords_realized, axis1, is_range=True)
                    d2_realized = coordinate_value(coords_realized, axis2, is_range=True)
                    records.append(
                        {
                            "i": int(i_idx),
                            "j": int(j_idx),
                            "d1_A": float(d1_realized),
                            "d2_A": float(d2_realized),
                            "target_d1_A": float(d1_target),
                            "target_d2_A": float(d2_target),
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

                # Update row tracking: current row entries start at _cur_row_start
                _prev_row_start = _cur_row_start

                if dump and trj_blocks:
                    trj_path = grid_dir / f"inner_path_d1_{i_idx:03d}_trj.xyz"
                    try:
                        with open(trj_path, "w") as f:
                            f.write("".join(trj_blocks))
                        click.echo(f"[write] Wrote '{trj_path}'.")
                        convert_xyz_like_outputs(
                            trj_path,
                            prepared_input,
                            ref_pdb_path=ref_pdb_path,
                            out_pdb_path=grid_dir / f"inner_path_d1_{i_idx:03d}.pdb",
                            context=f"'{trj_path.name}' to PDB",
                        )
                    except Exception as e:
                        click.echo(
                            f"[write] WARNING: failed to write '{trj_path}': {e}"
                        )

            # ===== surface.csv (final output directly under result_scan2d) =====
            df = pd.DataFrame.from_records(records)
            if df.empty:
                click.echo("No grid records produced; aborting.")
                sys.exit(1)

            # Seed/reference-minimum eligibility: only points whose
            # optimizer explicitly converged with a finite unbiased energy may
            # define the baseline or the reported minimum. Failed/nonconverged
            # rows are retained in surface.csv for diagnostics but excluded here.
            df["seed_eligible"] = seed_eligible_mask(records)
            _elig_df = df[df["seed_eligible"]]

            def _eligible_min() -> float:
                if not _elig_df.empty:
                    return float(_elig_df["energy_hartree"].min())
                click.echo(
                    "No converged finite grid point with a written geometry "
                    "is available; relative energies and interpolation are "
                    "disabled.",
                    err=True,
                )
                return float("nan")

            if baseline == "first":
                mask = (df["i"] == 0) & (df["j"] == 0) & df["seed_eligible"]
                if mask.sum() == 0:
                    click.echo("WARNING: baseline='first' but no eligible grid point (0,0); falling back to eligible min.", err=True)
                    ref = _eligible_min()
                else:
                    ref = float(df.loc[mask, "energy_hartree"].iloc[0])
            else:
                ref = _eligible_min()
            df["energy_kcal"] = (df["energy_hartree"] - ref) * AU2KCALPERMOL
            df["d1_label"] = d1_label_csv
            df["d2_label"] = d2_label_csv
            for axis_number, axis_kind in ((1, kind1), (2, kind2)):
                df[f"q{axis_number}"] = df[f"d{axis_number}_A"]
                df[f"q{axis_number}_unit"] = coordinate_unit(axis_kind)
                target_column = f"target_d{axis_number}_A"
                if target_column in df.columns:
                    df[f"target_q{axis_number}"] = df[target_column]

            surface_csv = final_dir / "surface.csv"
            # Keep internal-only eligibility columns out of the public CSV so a
            # genuinely converged run's surface.csv schema is unchanged.
            _csv_drop = [
                c
                for c in ("seed_eligible", "artifact_written", "geometry_file")
                if c in df.columns
            ]
            df.drop(columns=_csv_drop).to_csv(surface_csv, index=False)
            click.echo(f"[write] Wrote '{surface_csv}'.")

            # ===== Plots (RBF on a fixed 50×50 grid, unified layout, placed under final_dir) =====
            for plot_name in ("scan2d_map.png", "scan2d_landscape.html"):
                (final_dir / plot_name).unlink(missing_ok=True)
            d1_points = df["d1_A"].to_numpy(dtype=float)
            d2_points = df["d2_A"].to_numpy(dtype=float)
            z_points = df["energy_kcal"].to_numpy(dtype=float)
            mask = (
                np.isfinite(d1_points)
                & np.isfinite(d2_points)
                & np.isfinite(z_points)
                & df["seed_eligible"].to_numpy(dtype=bool)
            )
            if not np.any(mask) and plot_enabled():
                click.echo("[plot] No finite data for plotting.")
            n_unique, support_rank = _rbf_support(
                d1_points[mask], d2_points[mask]
            )
            # Too few or collinear usable points: keep surface.csv, skip only the plots.
            plots_written = plot_enabled() and n_unique >= 3 and support_rank >= 2
            if not plots_written:
                if n_unique and plot_enabled():
                    click.echo(
                        "[plot] NOTE: Plots skipped: a 2D energy surface needs at least "
                        "three non-collinear converged finite grid points; found "
                        f"{n_unique} unique point(s) with geometric rank {support_rank}.",
                        err=True,
                    )
            else:
                x_min, x_max = float(np.min(d1_points[mask])), float(
                    np.max(d1_points[mask])
                )
                y_min, y_max = float(np.min(d2_points[mask])), float(
                    np.max(d2_points[mask])
                )

                xi = np.linspace(x_min, x_max, 50)
                yi = np.linspace(y_min, y_max, 50)
                XI, YI = np.meshgrid(xi, yi)

                rbf = Rbf(
                    d1_points[mask], d2_points[mask], z_points[mask], function="multiquadric"
                )
                ZI = rbf(XI, YI)

                vmin = float(np.nanmin(ZI)) if zmin is None else float(zmin)
                vmax = float(np.nanmax(ZI)) if zmax is None else float(zmax)
                if (
                    not np.isfinite(vmin)
                    or not np.isfinite(vmax)
                    or vmax <= vmin
                ):
                    vmin, vmax = float(np.nanmin(ZI)), float(np.nanmax(ZI))

                # Choose neat contour/tick steps
                def _nice_step(span: float) -> float:
                    if span <= 0:
                        return 1.0
                    raw = span / 6.0
                    mag = 10 ** math.floor(math.log10(raw))
                    candidates = (0.5, 1, 2, 5, 10, 20)
                    best = candidates[0] * mag
                    best_err = abs(best - raw)
                    for m in candidates[1:]:
                        s = m * mag
                        err = abs(s - raw)
                        if err < best_err:
                            best, best_err = s, err
                    return best

                c_step = _nice_step(vmax - vmin)
                c_start = math.floor(vmin / c_step) * c_step
                c_end = math.ceil(vmax / c_step) * c_step

                # ---- 2D contour plot (PNG with explicit size) ----
                fig2d = go.Figure(
                    data=go.Contour(
                        z=ZI,
                        x=xi,
                        y=yi,
                        contours=dict(start=c_start, end=c_end, size=c_step),
                        zmin=vmin,
                        zmax=vmax,
                        contours_coloring="heatmap",
                        colorscale="plasma",
                        colorbar=dict(
                            title=dict(
                                text="(kcal/mol)", side="top", font=dict(size=16, color="#1C1C1C")
                            ),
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
                        ),
                    )
                )
                fig2d.update_layout(
                    width=640,
                    height=600,
                    xaxis_title=d1_label_html,
                    yaxis_title=d2_label_html,
                    plot_bgcolor="white",
                    xaxis=dict(
                        range=[x_min, x_max],
                        showline=True,
                        linewidth=3,
                        linecolor="#1C1C1C",
                        mirror=True,
                        tickson="boundaries",
                        ticks="inside",
                        tickwidth=3,
                        tickcolor="#1C1C1C",
                        title_font=dict(size=18, color="#1C1C1C"),
                        tickfont=dict(size=18, color="#1C1C1C"),
                        tickvals=list(np.linspace(x_min, x_max, 6)),
                        tickformat=".2f",
                    ),
                    yaxis=dict(
                        range=[y_min, y_max],
                        showline=True,
                        linewidth=3,
                        linecolor="#1C1C1C",
                        mirror=True,
                        tickson="boundaries",
                        ticks="inside",
                        tickwidth=3,
                        tickcolor="#1C1C1C",
                        title_font=dict(size=18, color="#1C1C1C"),
                        tickfont=dict(size=18, color="#1C1C1C"),
                        tickvals=list(np.linspace(y_min, y_max, 6)),
                        tickformat=".2f",
                    ),
                    margin=dict(l=10, r=10, b=10, t=40),
                )
                png2d = final_dir / "scan2d_map.png"
                try:
                    write_plotly_image(
                        fig2d,
                        png2d,
                        scale=2,
                        width=680,
                        height=600,
                    )
                except Exception as e:
                    click.echo(
                        f"[plot] NOTE: PNG export skipped: {e}",
                        err=True,
                    )
                else:
                    click.echo(f"[plot] Wrote '{png2d}'.")

                # ---- 3D surface plus the authored coloured base-plane projection ----
                spread = vmax - vmin if (vmax > vmin) else 1.0
                z_bottom = vmin - spread
                z_top = vmax

                # Avoid ticks below zmin (= vmin) and snap to sensible values
                z_step = _nice_step(vmax - vmin)
                z_start_tick = math.ceil(vmin / z_step) * z_step  # First tick must be ≥ vmin
                z_ticks = np.arange(z_start_tick, z_top + 0.5 * z_step, z_step).tolist()

                surface3d = go.Surface(
                    x=XI,
                    y=YI,
                    z=ZI,
                    colorscale="plasma",
                    cmin=vmin,
                    cmax=vmax,
                    colorbar=dict(
                        title=dict(
                            text="(kcal/mol)", side="top", font=dict(size=16, color="#1C1C1C")
                        ),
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
                    ),
                    contours={
                        "z": {
                            "show": True,
                            "start": c_start,
                            "end": c_end,
                            "size": c_step,
                            "color": "black",
                        }
                    },
                    name="3D Surface",
                )

                plane_z = z_bottom + 0.005
                plane_proj = go.Surface(
                    x=XI,
                    y=YI,
                    z=np.full_like(ZI, plane_z),
                    surfacecolor=ZI,
                    colorscale="plasma",
                    cmin=vmin,
                    cmax=vmax,
                    showscale=False,
                    opacity=1.0,
                    name="2D Contour Projection (Bottom)",
                )

                contour_levels = np.arange(
                    c_start, c_end + 0.5 * c_step, c_step, dtype=float
                )
                contour_x, contour_y = _contour_line_segments(XI, YI, ZI, contour_levels)
                contour_z = z_bottom + 0.01
                bottom_contours = go.Scatter3d(
                    x=contour_x,
                    y=contour_y,
                    z=[contour_z if value is not None else None for value in contour_x],
                    mode="lines",
                    line=dict(color="black", width=3),
                    hoverinfo="skip",
                    showlegend=False,
                    name="2D Contour Lines (Bottom)",
                )

                # The generated artifact keeps the original scientific rendering.
                # Notebook-only white grid controls are injected only into the linked
                # Results card and therefore never modify this authored HTML.
                fig3d = go.Figure(data=[surface3d, plane_proj, bottom_contours])
                fig3d.update_layout(
                    title="Energy Landscape with 2D PES Scan",
                    width=800,
                    height=700,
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
                            title="Potential Energy (kcal/mol)",
                            range=[z_bottom, z_top],
                            tickmode="array",
                            tickvals=z_ticks,
                            showline=True,
                            linewidth=4,
                            linecolor="#1C1C1C",
                            mirror=True,
                            ticks="inside",
                            tickwidth=4,
                            tickcolor="#1C1C1C",
                            showgrid=True,
                            gridcolor="rgba(0,0,0,0.1)",
                            zerolinecolor="rgba(0,0,0,0.1)",
                            showbackground=False,
                        ),
                    ),
                    margin=dict(l=10, r=20, b=10, t=40),
                    paper_bgcolor="white",
                )

                html3d = final_dir / "scan2d_landscape.html"
                fig3d.write_html(
                    str(html3d),
                    config={"responsive": True, "displaylogo": False},
                    default_width="100%",
                    default_height="100%",
                )
                click.echo(f"[plot] Wrote '{html3d}'.")

            emit("\n====== 2D Scan finished ======\n", narrative=True)

            # result.json (if --out-json)
            from pdb2reaction.core.utils import (
                atom_label_from_meta,
                calculator_provenance,
                write_result_json,
            )
            grid_records = [
                rec for rec in records if not bool(rec.get("is_preopt", False))
            ]
            grid_geometry_files = [
                str(rec["geometry_file"])
                for rec in grid_records
                if rec.get("geometry_file")
            ]
            grid_points = []
            for rec in grid_records:
                point = {
                    "index": [int(rec["i"]), int(rec["j"])],
                    "coordinate_values": [
                        float(rec["d1_A"]),
                        float(rec["d2_A"]),
                    ],
                    "coordinate_targets": [
                        float(rec["target_d1_A"]),
                        float(rec["target_d2_A"]),
                    ],
                    "coordinate_units": [coordinate_unit(kind1), coordinate_unit(kind2)],
                    "energy_hartree": rec.get("energy_hartree"),
                    "converged": rec.get("bias_converged"),
                    "geometry_file": rec.get("geometry_file"),
                }
                if kind1 == kind2 == "distance":
                    point["distances_angstrom"] = list(point["coordinate_values"])
                    point["targets_angstrom"] = list(point["coordinate_targets"])
                grid_points.append(point)
            grid_seed_eligible = seed_eligible_mask(grid_records)
            # The optional preoptimization row stays in surface.csv as a
            # plotting reference, but it is not a grid point.
            eligible_grid_energies = [
                float(rec["energy_hartree"])
                for rec, eligible in zip(grid_records, grid_seed_eligible)
                if bool(eligible)
            ]
            min_energy = (
                min(eligible_grid_energies) if eligible_grid_energies else None
            )
            _pair1: Dict[str, Any] = {"kind": kind1, "atoms_1based": [int(i + 1) for i in atoms1], "unit": coordinate_unit(kind1), "low": float(low1), "high": float(high1)}
            _pair2: Dict[str, Any] = {"kind": kind2, "atoms_1based": [int(i + 1) for i in atoms2], "unit": coordinate_unit(kind2), "low": float(low2), "high": float(high2)}
            if kind1 == "distance":
                _pair1.update(i=int(atoms1[0] + 1), j=int(atoms1[1] + 1))
            if kind2 == "distance":
                _pair2.update(i=int(atoms2[0] + 1), j=int(atoms2[1] + 1))
            if pdb_atom_meta:
                _pair1["atom_labels"] = [atom_label_from_meta(pdb_atom_meta, i) for i in atoms1]
                _pair2["atom_labels"] = [atom_label_from_meta(pdb_atom_meta, i) for i in atoms2]
            plot_files = (
                {
                    "scan2d_map_png": "scan2d_map.png",
                    "scan2d_landscape_html": "scan2d_landscape.html",
                }
                if plots_written
                else {}
            )
            # A failed PNG export only prints a NOTE; list files that exist.
            if not (final_dir / "scan2d_map.png").is_file():
                plot_files.pop("scan2d_map_png", None)
            result_data: Dict[str, Any] = {
                "status": "completed",
                "charge": resolved_charge,
                "spin": resolved_spin,
                "backend": calc_cfg.get("backend", backend),
                "model": calc_cfg.get("model"),
                **calculator_provenance(calc_cfg),
                "solvent": calc_cfg.get("solvent", "none"),
                "max_step_size_angstrom": float(max_step_size),
                "max_angle_step_size_degree": float(max_angle_step_size),
                "max_dihedral_step_size_degree": float(max_dihedral_step_size),
                "n_grid_points": len(grid_records),
                "grid_shape": [len(d1_values), len(d2_values)],
                "pair1": _pair1,
                "pair2": _pair2,
                "min_energy_hartree": min_energy,
                "grid_points": grid_points,
                "current_output_paths": [
                    "surface.csv",
                    *plot_files.values(),
                    *grid_geometry_files,
                ],
                "files": {
                    "surface_csv": "surface.csv",
                    **plot_files,
                },
            }
            # Additive outcome fields: every attempted point, with its
            # seed-eligibility, plus an aggregate scientific_status. Legacy
            # ``status`` stays "completed" (the process completed).
            _point_outcomes = [
                make_scan_point(
                    f"i{rec.get('i')}_j{rec.get('j')}",
                    executed=True,
                    converged=rec.get("bias_converged"),
                    energy=rec.get("energy_hartree"),
                    artifact_written=bool(rec.get("artifact_written", False)),
                )
                for rec in grid_records
            ]
            _sci, _sci_reasons = scan_scientific_status(_point_outcomes)
            result_data["execution_status"] = "completed"
            result_data["n_points_attempted"] = len(_point_outcomes)
            result_data["n_points_usable"] = sum(
                1 for p in _point_outcomes if p.seed_eligible
            )
            attach_outcomes(
                result_data,
                point_outcomes=_point_outcomes,
                scientific_status=_sci,
                scientific_status_reasons=_sci_reasons,
            )
            record_completion(result_data, command="scan2d")
            if out_json:
                write_result_json(
                    final_dir, result_data,
                    command="scan2d",
                    elapsed_seconds=time.perf_counter() - time_start,
                )

            emit(
                format_elapsed("[time] Elapsed Time for 2D Scan", time_start),
                narrative=True,
            )

        except KeyboardInterrupt:
            click.echo("Interrupted by user.", err=True)
            sys.exit(130)
        except click.ClickException:
            raise
        except Exception as e:
            _write_error_json(out_dir_path, "scan2d", e, "UnhandledError", time_start)
            exit_if_missing_prerequisite(e)
            tb = "".join(traceback.format_exception(type(e), e, e.__traceback__))
            click.echo(
                "Unhandled exception during 2D scan:\n"
                + textwrap.indent(tb, "  "),
                err=True,
            )
            sys.exit(1)
        finally:
            if tmp_root is not None:
                shutil.rmtree(tmp_root, ignore_errors=True)

cli.callback = completion_guard(cli.callback)
