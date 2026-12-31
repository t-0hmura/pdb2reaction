"""
Energy-profile plotting utility for XYZ trajectories.

Example:
    pdb2reaction trj2fig -i traj.xyz --reverse-x

For detailed documentation, see: docs/trj2fig.md
"""

from __future__ import annotations

from pdb2reaction.cli.completion import completion_guard

import csv
import logging
import math
import time
from pathlib import Path
from typing import Any, Callable, List, Optional, Sequence, Tuple

import click
import numpy as np
from ase import Atoms
from ase.io import read
from pysisyphus.constants import AU2KCALPERMOL, ANG2BOHR

from pdb2reaction.core.output import emit
from pdb2reaction.cli.common_options import (
    add_backend_model_option,
    add_precision_option,
    add_compile_option,
    add_solvent_xtb_cmd_option,
    solvent_xtb_cmd_override,
)
from pdb2reaction.io.xyz_trajectory import read_xyz_trajectory
from pdb2reaction.core.plotting import plot_enabled
from pdb2reaction.io.static_figure import AXIS_TITLE_SIZE, AXIS_WIDTH, FONT_SIZE, GRID_COLOR, INK, figure_text, new_figure, points, write_figure

logger = logging.getLogger(__name__)

LINE_WIDTH = 2         # curve width
MARKER_SIZE = 6        # marker size
CURVE_COLOR = "#636EFA"


def recompute_energies(
    traj_path: Path, charge: Optional[int], multiplicity: Optional[int],
    backend: str = "uma", solvent: str = "none", solvent_model: str = "alpb",
    xtb_cmd: str = "xtb", backend_model: Optional[str] = None,
    precision: Optional[str] = None, compile_model: Optional[bool] = None,
) -> List[float]:
    """
    Recalculate Hartree energies for every frame using the backend factory.
    """
    # Import lazily so comment-only mode does not require torch/UMA deps.
    from pdb2reaction.backends import create_calculator
    from pdb2reaction.core.utils import validate_charge_spin

    frames_obj = read(traj_path, index=":", format="xyz")
    frames = [frames_obj] if isinstance(frames_obj, Atoms) else list(frames_obj)
    if not frames:
        raise RuntimeError(f"No frames found in {traj_path}")

    validate_charge_spin(
        frames[0].get_chemical_symbols(), charge or 0, multiplicity or 1
    )
    calc_cfg, _ = _resolved_backend_config(
        backend, backend_model=backend_model, precision=precision,
        compile_model=compile_model,
    )
    calc_cfg.pop("backend")
    calc = create_calculator(
        backend=backend, charge=charge or 0, spin=multiplicity or 1,
        solvent=solvent, solvent_model=solvent_model, xtb_cmd=xtb_cmd,
        **calc_cfg,
    )
    energies: List[float] = []
    for atoms in frames:
        elems = atoms.get_chemical_symbols()
        coords_bohr = atoms.get_positions() * ANG2BOHR
        energies.append(float(calc.get_energy(elems, coords_bohr)["energy"]))

    return energies


def _resolved_backend_config(
    backend: str,
    *,
    backend_model: Optional[str] = None,
    precision: Optional[str] = None,
    compile_model: Optional[bool] = None,
) -> Tuple[dict, dict]:
    """Resolve backend-specific model/precision/compilation and its public provenance."""
    from pdb2reaction.backends import (
        apply_backend_model_to_calc_cfg,
        apply_effective_precision,
    )
    from pdb2reaction.core.compile_policy import apply_compile_option
    from pdb2reaction.core.utils import calculator_provenance

    calc_cfg = {"backend": backend}
    apply_backend_model_to_calc_cfg(calc_cfg, backend_model)
    apply_effective_precision(calc_cfg, precision)
    apply_compile_option(calc_cfg, compile_model)
    provenance = calculator_provenance(calc_cfg)
    return calc_cfg, {
        key: provenance[key]
        for key in (
            "mlip_backend", "mlip_model", "mlip_model_label", "mlip_task",
            "mlip_precision", "mlip_compiled",
        )
    }


def _parse_reference_spec(spec: str | None) -> str | int | None:
    """
    Normalize the reference specification:
      - 'init' (case-insensitive) -> 'init'
      - 'none'/'null'             -> None
      - integer-like string       -> int
    """
    if spec is None:
        return "init"
    s = str(spec).strip()
    lower = s.lower()
    if lower in {"none", "null"}:
        return None
    if lower == "init":
        return "init"
    try:
        return int(s)
    except ValueError:
        raise ValueError(
            f"Invalid -r/--reference: {spec!r}. Use 'init', 'None', or an integer index."
        )


def _resolve_reference_index(
    n_frames: int, ref_spec: str | int | None, reverse_x: bool
) -> Tuple[Optional[int], bool]:
    """
    Decide the reference index and whether to compute a ΔE series.

    Returns (reference_index or None, is_delta).
    """
    if ref_spec is None:
        return None, False  # absolute energies
    if ref_spec == "init":
        idx = 0 if not reverse_x else n_frames - 1
        return idx, True
    idx = int(ref_spec)
    if idx < 0 or idx >= n_frames:
        raise ValueError(f"Reference index {idx} out of range (0..{n_frames-1}).")
    return idx, True


def transform_series(
    energies_hartree: Sequence[float],
    ref_spec_raw: str | None,
    unit: str,
    reverse_x: bool,
) -> Tuple[List[float], str, bool]:
    """
    Compute the y-series and its axis label.

    Returns (values, ylabel, is_delta).
    """
    ref_spec = _parse_reference_spec(ref_spec_raw)
    ref_idx, is_delta = _resolve_reference_index(len(energies_hartree), ref_spec, reverse_x)

    scale = AU2KCALPERMOL if unit == "kcal" else 1.0
    if is_delta:
        base = energies_hartree[ref_idx]  # type: ignore[index]
        values = [float((e - base) * scale) for e in energies_hartree]
        ylabel = f"ΔE ({'kcal/mol' if unit == 'kcal' else 'hartree'})"
    else:
        values = [float(e * scale) for e in energies_hartree]
        ylabel = f"E ({'kcal/mol' if unit == 'kcal' else 'hartree'})"

    return values, ylabel, is_delta


def _axis_template() -> dict:
    return dict(
        showline=True,
        linewidth=AXIS_WIDTH,
        linecolor="#1C1C1C",
        mirror=True,
        ticks="inside",
        tickwidth=AXIS_WIDTH,
        tickcolor="#1C1C1C",
        tickfont=dict(size=FONT_SIZE, color="#1C1C1C"),
        gridcolor="lightgrey",
        gridwidth=0.5,
        zeroline=False,
    )


def build_figure(delta_or_abs: Sequence[float], ylabel: str, reverse_x: bool):
    """
    Build the energy profile as a matplotlib figure without a title.
    """
    values = [float(value) for value in delta_or_abs]
    frames = list(range(len(values)))
    fig, ax = new_figure()
    if len(values) > 2 and all(math.isfinite(value) for value in values):
        # A curve through every point that does not overshoot between them.
        from scipy.interpolate import PchipInterpolator

        fine = np.linspace(0, len(values) - 1, 20 * (len(values) - 1) + 1)
        ax.plot(fine, PchipInterpolator(frames, values)(fine), color=CURVE_COLOR, linewidth=points(LINE_WIDTH))
        ax.plot(frames, values, "o", color=CURVE_COLOR, markersize=points(MARKER_SIZE), markeredgewidth=0)
    else:
        ax.plot(frames, values, "o-", color=CURVE_COLOR, linewidth=points(LINE_WIDTH),
                markersize=points(MARKER_SIZE), markeredgewidth=0)
    ax.xaxis.get_major_locator().set_params(integer=True)
    ax.grid(color=GRID_COLOR, linewidth=points(0.5))
    ax.set_xlabel("Frame", fontsize=points(AXIS_TITLE_SIZE), color=INK)
    ax.set_ylabel(figure_text(ylabel), fontsize=points(AXIS_TITLE_SIZE), color=INK)
    if reverse_x:
        ax.invert_xaxis()
    return fig


def build_html_figure(delta_or_abs: Sequence[float], ylabel: str, reverse_x: bool):
    """
    Build the interactive energy profile written as HTML.
    """
    import plotly.graph_objects as go

    fig = go.Figure(
        go.Scatter(
            x=list(range(len(delta_or_abs))))
    )
    fig.data[0].update(
        y=list(delta_or_abs),
        mode="lines+markers",
        marker=dict(size=MARKER_SIZE),
        line=dict(shape="spline", smoothing=1.0, width=LINE_WIDTH),
    )

    xaxis_conf = _axis_template() | {
        "title": dict(text="Frame", font=dict(size=AXIS_TITLE_SIZE, color=INK))
    }
    if reverse_x:
        xaxis_conf["autorange"] = "reversed"

    fig.update_layout(
        xaxis=xaxis_conf,
        yaxis=_axis_template() | {
            "title": dict(text=ylabel, font=dict(size=AXIS_TITLE_SIZE, color=INK))
        },
        plot_bgcolor="white",
        paper_bgcolor="white",
        margin=dict(l=80, r=40, t=40, b=80),
    )
    return fig


def save_outputs(
    outs: Sequence[Path],
    build: Callable[[str], Any],
    energies: Sequence[float],
    values: Sequence[float],
    unit: str,
    is_delta: bool,
) -> None:
    """
    Write all requested outputs.
    """
    for out in outs:
        ext = out.suffix.lower()
        if ext != ".csv" and not plot_enabled():
            continue
        if ext == ".csv":
            write_csv(out, energies, values, unit, is_delta)
        elif ext == ".html":
            out.parent.mkdir(parents=True, exist_ok=True)
            build("html").write_html(out)
            emit(f"[trj2fig] Saved figure -> {out}", detail=True)
        elif ext in {".png", ".jpg", ".jpeg", ".pdf", ".svg"}:
            write_figure(build("image"), out)
            emit(f"[trj2fig] Saved figure -> {out}", detail=True)
        else:
            raise ValueError(f"Unsupported format: {ext}")


def write_csv(
    out: Path,
    energies_hartree: Sequence[float],
    series: Sequence[float],
    unit: str,
    is_delta: bool,
) -> None:
    """
    Save energies (hartree) and ΔE/E series to CSV.
    """
    colname = (f"delta_{unit}" if is_delta else f"energy_{unit}")
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        if colname == "energy_hartree":
            w.writerow(["frame", "energy_hartree"])
            for i, eh in enumerate(energies_hartree):
                w.writerow([i, f"{eh:.8f}"])
        else:
            w.writerow(["frame", "energy_hartree", colname])
            for i, (eh, y) in enumerate(zip(energies_hartree, series)):
                w.writerow([i, f"{eh:.8f}", f"{y:.6f}"])
    emit(f"[trj2fig] Saved CSV -> {out}", detail=True)


def run_trj2fig(
    input_path: Path,
    outs: Sequence[Path],
    unit: str,
    reference: str,
    reverse_x: bool,
    charge: Optional[int] = None,
    multiplicity: Optional[int] = None,
    backend: str = "uma",
    solvent: str = "none",
    solvent_model: str = "alpb",
    xtb_cmd: str = "xtb",
    backend_model: Optional[str] = None,
    precision: Optional[str] = None,
    compile_model: Optional[bool] = None,
) -> dict:
    """Run trj2fig and return a summary dict with energies and output paths."""
    traj = input_path.expanduser().resolve()
    if not traj.is_file():
        raise FileNotFoundError(traj)

    recomputed = charge is not None or multiplicity is not None
    if not recomputed:
        parsed = read_xyz_trajectory(traj, require_energies=True)
        energies = [float(value) for value in parsed["energies_ha"]]
        energy_provenance = list(parsed["energy_provenance"])
        provenance = {
            "mlip_backend": None,
            "mlip_model": None,
            "mlip_model_label": None,
            "mlip_task": None,
            "mlip_precision": None,
            "mlip_compiled": None,
        }
    else:
        _, provenance = _resolved_backend_config(
            backend, backend_model=backend_model, precision=precision,
            compile_model=compile_model,
        )
        energies = recompute_energies(
            traj, charge, multiplicity,
            backend=backend, solvent=solvent, solvent_model=solvent_model,
            xtb_cmd=xtb_cmd, backend_model=backend_model, precision=precision,
            compile_model=compile_model,
        )
        energy_provenance = ["mlip-recomputed"] * len(energies)
    values, ylabel, is_delta = transform_series(energies, reference, unit, reverse_x)

    out_paths = [Path(o).expanduser().resolve() for o in outs]
    out_paths = [o for o in out_paths if o.suffix.lower() == ".csv" or plot_enabled()]

    def build(kind: str):
        return (build_html_figure if kind == "html" else build_figure)(values, ylabel, reverse_x)

    save_outputs(out_paths, build, energies, values, unit, is_delta)

    return {
        "energies_hartree": energies,
        "out_paths": out_paths,
        "energy_source": "mlip_recomputed" if recomputed else "trajectory_comment",
        "energy_provenance": energy_provenance,
        "energy_unit": "hartree",
        # A CLI backend default is not provenance when no calculator ran.
        "backend": backend if recomputed else None,
        **provenance,
        "charge": int(charge if charge is not None else 0) if recomputed else None,
        "multiplicity": int(multiplicity if multiplicity is not None else 1) if recomputed else None,
        "solvent": str(solvent) if recomputed else None,
        "solvent_model": str(solvent_model) if recomputed else None,
        "xtb_cmd": str(xtb_cmd) if recomputed else None,
    }


@click.command(
    name="trj2fig",
    help="Plot ΔE or E from an XYZ trajectory and export figure/CSV.",
    context_settings={"help_option_names": ["-h", "--help"]},
)
@click.option(
    "-i",
    "--input",
    "input_path",
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help="XYZ trajectory file.",
)
@click.option(
    "-o",
    "--output",
    "--out",
    "outs",
    multiple=True,
    default=(),
    type=click.Path(dir_okay=False, path_type=Path),
    help="Output file(s) (.png/.jpg/.jpeg/.html/.svg/.pdf/.csv). You can repeat -o and/or "
         "list extra filenames after options. Defaults to energy.png.",
)
@click.argument(
    "extra_outs",
    nargs=-1,
    type=click.Path(dir_okay=False, path_type=Path),
)
@click.option(
    "--unit",
    type=click.Choice(["kcal", "hartree"]),
    default="kcal", show_default=True,
    help="Target unit for plotted and exported energy values.",
)
@click.option(
    "-r",
    "--reference",
    default="init", show_default=True,
    help="Reference: 'init' (initial frame; last frame if --reverse-x), 'None' (absolute E), or a zero-based integer frame index.",
)
@click.option(
    "-q",
    "--charge",
    type=int,
    default=None,
    help="Total charge. Triggers energy recomputation when supplied.",
)
@click.option(
    "-m",
    "--multiplicity",
    type=click.IntRange(min=1),
    default=None,
    show_default="1",
    help="Spin multiplicity (2S+1). Triggers energy recomputation when supplied.",
)
@click.option(
    "--reverse-x/--no-reverse-x",
    default=False,
    show_default=True,
    help="Reverse the x-axis (last frame on the left).",
)
@click.option("-b", "--backend", type=click.Choice(["uma", "orb", "mace", "aimnet2"]), default="uma",
              show_default=True, help="MLIP backend.")
@add_backend_model_option()
@add_precision_option()
@add_compile_option()
@click.option("--solvent", default="none", show_default=True,
              help="Optional xTB or AnySolv solvent correction. 'none' disables it. AnySolv MoE is recommended for accuracy-sensitive reaction calculations; see docs for model access and setup.")
@click.option("--solvent-model", "solvent_model", default="alpb", type=click.Choice(["alpb", "cpcmx", "anysolv"]),
              show_default=True, help="Solvent correction: ALPB/CPCMx or AnySolv. For AnySolv, MoE is recommended; select its weights with calc.anysolv_checkpoint (see docs for model access).")
@add_solvent_xtb_cmd_option()
@click.option(
    "--out-json/--no-out-json",
    "out_json",
    default=False,
    show_default=True,
    help="Write result.json to the output directory.",
)
@click.pass_context
def cli(
    ctx: click.Context,
    input_path: Path,
    outs: Tuple[Path, ...],
    extra_outs: Tuple[Path, ...],
    unit: str,
    reference: str,
    charge: Optional[int],
    multiplicity: Optional[int],
    reverse_x: bool,
    backend: str,
    backend_model: Optional[str],
    precision: Optional[str],
    compile_model: Optional[bool],
    solvent: str,
    solvent_model: str,
    out_json: bool,
) -> None:
    time_start = time.perf_counter()
    # Combine outputs from -o with positional filenames that follow the options
    all_outs: List[Path] = list(outs) + list(extra_outs)
    if not all_outs:
        all_outs = [Path("energy.png")]
    try:
        info = run_trj2fig(
            input_path,
            all_outs,
            unit,
            reference,
            reverse_x,
            charge,
            multiplicity,
            backend=backend,
            solvent=solvent,
            solvent_model=solvent_model,
            xtb_cmd=solvent_xtb_cmd_override(ctx) or "xtb",
            backend_model=backend_model,
            precision=precision,
            compile_model=compile_model,
        )
    except (ValueError, RuntimeError) as exc:
        raise click.ClickException(str(exc)) from exc

    if out_json:
        from pdb2reaction.core.utils import write_result_json

        energies = info["energies_hartree"]
        written_paths = info["out_paths"]
        out_dir = written_paths[0].parent if written_paths else Path.cwd()

        result_data = {
            "status": "ok",
            "n_frames": len(energies),
            "min_energy_hartree": float(min(energies)) if energies else None,
            "max_energy_hartree": float(max(energies)) if energies else None,
            "energy_source": info["energy_source"],
            "energy_provenance": info["energy_provenance"],
            "energy_unit": info["energy_unit"],
            "backend": info["backend"],
            "mlip_backend": info["mlip_backend"],
            "mlip_model": info["mlip_model"],
            "mlip_model_label": info["mlip_model_label"],
            "mlip_task": info["mlip_task"],
            "mlip_precision": info["mlip_precision"],
            "mlip_compiled": info["mlip_compiled"],
            "charge": info["charge"],
            "multiplicity": info["multiplicity"],
            "solvent": info["solvent"],
            "solvent_model": info["solvent_model"],
            "xtb_cmd": info["xtb_cmd"],
            # Preserve order and duplicate basenames across output
            # directories. ``files`` remains the legacy compatibility map.
            "output_files": [str(p) for p in written_paths],
            "files": {p.name: str(p) for p in written_paths},
        }
        write_result_json(
            out_dir,
            result_data,
            command="trj2fig",
            backup_existing_summary=True,
        )
    from pdb2reaction.core.utils import format_elapsed

    emit(
        format_elapsed("[time] Elapsed Time for Trajectory Figure", time_start),
        narrative=True,
    )


cli.callback = completion_guard(cli.callback)
