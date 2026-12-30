"""CPU regressions for scan, path-search, frequency and optimizer workflows."""

import json
from itertools import product
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from click.testing import CliRunner

from pysisyphus.constants import ANG2BOHR
from pysisyphus.Geometry import Geometry
from pysisyphus.helpers import geom_loader

from pdb2reaction.cli import cli
from pdb2reaction.workflows import align_freeze, path_search, scan, scan2d, scan3d


class ConstantCalculator:
    freeze_atoms = []
    analytical_2d = False

    def get_energy(self, atoms, coords, **kwargs):
        return {"energy": -1.0}

    def get_forces(self, atoms, coords, **kwargs):
        return {"energy": -1.0, "forces": np.zeros(np.asarray(coords).size)}


def write_pdb(path, coords, symbols=None):
    symbols = symbols or ["C"] * len(coords)
    path.write_text("".join(
        f"HETATM{i:5d}  {symbol}{i:<2d} MOL A   1    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {symbol:>2s}  \n"
        for i, ((x, y, z), symbol) in enumerate(zip(coords, symbols), 1)
    ) + "END\n")
    return path


def run_scan(tmp_path, monkeypatch, source, optimizer, *parameters, workflow=scan):
    monkeypatch.setattr(workflow, "create_calculator", lambda **kwargs: ConstantCalculator())
    monkeypatch.setattr(workflow, "make_sopt_optimizer", optimizer)
    output = tmp_path / "scan"
    result = CliRunner().invoke(cli, [
        workflow.__name__.split(".")[-1], "-i", str(source), "-q", "0", "-m", "1",
        "--no-convert-files", "--out-json", "-o", str(output), *parameters,
    ])
    assert (output / "result.json").is_file(), result.output + repr(result.exception)
    return result, json.loads((output / "result.json").read_text())


def test_bidirectional_scan_restores_cartesian_geometry(tmp_path, monkeypatch):
    source = write_pdb(tmp_path / "peroxide.pdb", [
        (-0.93, 0.10, 0.0), (-0.38, 0.0, 0.0),
        (1.07, 0.0, 0.0), (1.40, 0.78, 0.45),
    ], ["H", "O", "O", "H"])
    starts = []

    def optimizer(geom, *args, **kwargs):
        starts.append(geom.cart_coords.copy())
        # Move away from the initial structure during the first leg.
        def run():
            coords = geom.coords3d.copy()
            coords[3] += [0.02, -0.08, 0.04]
            geom.cart_coords = coords.ravel()
        return SimpleNamespace(run=run, is_converged=True)

    result, _ = run_scan(tmp_path, monkeypatch, source, optimizer,
        "-s", "[(2,3,1.35,1.55)]", "--max-step-size", "0.2",
        "--coord-type", "dlc", "--no-preopt", "--no-endopt",
    )
    assert result.exit_code == 0, result.output + repr(result.exception)
    assert len(starts) == 2
    np.testing.assert_allclose(starts[1], starts[0], atol=1e-10)


def test_alignment_does_not_move_past_nearby_anchor(tmp_path, monkeypatch):
    ref = Geometry(["C"] * 3, np.array([[0., 0., 0.], [2., 0., 0.], [0., 2., 0.]]) * ANG2BOHR,
                   freeze_atoms=[0, 1])
    displaced = ref.coords3d.copy()
    displaced[:2, 0] += np.array([0.03, 0.35]) * ANG2BOHR
    mobile = Geometry(ref.atoms, displaced, freeze_atoms=[0, 1])
    samples = []
    monkeypatch.setattr(align_freeze, "_attach_calc_if_needed", lambda *a, **k: None)
    monkeypatch.setattr(align_freeze, "_alignment_lbfgs", lambda geom, *_: SimpleNamespace(
        run=lambda: samples.append(geom.coords3d.copy()), is_converged=True,
    ))
    result = align_freeze.scan_freeze_atoms_toward_target_inplace(
        ref, mobile, step_A=0.1, out_dir=tmp_path, verbose=False,
    )
    assert result["converged"]
    assert len(samples) >= 3
    np.testing.assert_allclose(np.asarray(samples)[:, 0, :], np.zeros((len(samples), 3)), atol=1e-12)


def test_bridge_keeps_shared_minima_in_segment_ranges(tmp_path, monkeypatch):
    def frame(x, tag=None):
        return SimpleNamespace(coords3d=np.array([[x, 0., 0.]]), mep_seg_tag=tag)

    left = [frame(0., "seg_001"), frame(1., "seg_001"), frame(2., "seg_001")]
    right = [frame(4., "seg_002"), frame(5., "seg_002"), frame(6., "seg_002")]
    bridge = SimpleNamespace(images=[left[-1], frame(3.), right[0]],
                             energies=[0., 1., 0.], hei_idx=1, is_converged=True)
    monkeypatch.setattr(path_search, "_bridge_segments", lambda *a, **k: bridge)
    reports = [path_search.SegmentReport(tag, 1., 0., "changed")
               for tag in ("seg_001", "seg_002")]
    images, energies = path_search._stitch_paths(
        [(left, [0., 1., 0.]), (right, [0., 1., 0.])],
        stitch_rmsd_thresh=1e-6, bridge_rmsd_thresh=1e-6,
        shared_calc=None, gs_cfg={}, stopt_cfg={}, out_dir=tmp_path,
        tag="pair", ref_pdb_path=None, segments_out=reports,
    )
    assert [im.coords3d[0, 0] for im in images] == list(range(7))
    assert len(images) == len(energies)
    indices = {report.tag: index for index, report in enumerate(reports, 1)}
    for image in images:
        image.mep_seg_index = indices[image.mep_seg_tag]
    ranges = path_search._frame_ranges_by_segment(images, indices)
    assert ranges[1]["frame_ranges"] == [[0, 3]]
    assert ranges[2]["frame_ranges"] == [[2, 5]]
    assert ranges[3]["frame_ranges"] == [[4, 7]]


def capture_volume(tmp_path, monkeypatch, axes, out_name):
    from plotly.graph_objects import Figure

    rows = [
        dict(i=i, j=j, k=k, d1_A=axes[0][i], d2_A=axes[1][j], d3_A=axes[2][k],
             energy_hartree=(i + j**2 + 2 * k) / 1000)
        for i, j, k in product(*(range(len(axis)) for axis in axes))
    ]
    csv = tmp_path / f"{out_name}.csv"
    pd.DataFrame(rows).to_csv(csv, index=False)
    figures = []
    monkeypatch.setattr(scan3d, "_VOLUME_GRID_N", 5)
    monkeypatch.setattr(Figure, "write_html", lambda self, *a, **k: figures.append(self))
    result = CliRunner().invoke(cli, [
        "scan3d", "--csv", str(csv), "-o", str(tmp_path / out_name), "--zmin", "0", "--zmax", "9",
    ])
    assert result.exit_code == 0, result.output + repr(result.exception)
    figure, = figures
    return figure


def test_scan3d_rbf_is_invariant_to_axis_units(tmp_path, monkeypatch):
    axes = ([1., 1.2, 1.4], [1., 2., 3.], [2., 2.5])
    figure = capture_volume(tmp_path, monkeypatch, axes, "reference")
    mixed = capture_volume(tmp_path, monkeypatch, (axes[0], [30., 60., 90.], axes[2]), "mixed")
    np.testing.assert_allclose(mixed.data[0].value, figure.data[0].value, atol=1e-9)


def test_scan3d_colorbar_colors_at_surface_energy(tmp_path, monkeypatch):
    figure = capture_volume(tmp_path, monkeypatch, ([1., 2.], [30., 60.], [3., 4.]), "colors")
    *surfaces, carrier = figure.data
    expected = {float(surface.isomin): surface.colorscale[0][1] for surface in surfaces}
    low, high = carrier.marker.color
    for energy, color in expected.items():
        position = (energy - low) / (high - low)
        assert any(np.isclose(stop, position) and entry == color
                   for stop, entry in carrier.marker.colorscale)


def test_scan2d_rbf_fit_and_evaluation_use_scaled_axes(tmp_path, monkeypatch):
    from plotly.graph_objects import Figure
    from pdb2reaction.domain.scan_coordinates import coordinate_kind

    source = write_pdb(tmp_path / "grid.pdb", [
        (0., 0., 0.), (1., 0., 0.), (0., 3., 0.), (1., 3., 0.), (1., 4., 0.),
    ])
    seen = []
    original_rbf = scan2d.Rbf

    def record(first, second, energies, **kwargs):
        fitted = original_rbf(first, second, energies, **kwargs)
        def evaluate(x, y):
            seen.append((np.ptp(first), np.ptp(second), np.ptp(x), np.ptp(y)))
            return fitted(x, y)
        return evaluate

    def optimizer(geom, *args, **kwargs):
        def run():
            coords = geom.coords3d.copy()
            for restraint in getattr(geom.calculator, "_restraints", []):
                if coordinate_kind(restraint) == "distance":
                    i, j, value = restraint
                    coords[j] = coords[i] + [value * ANG2BOHR, 0., 0.]
                else:
                    i, j, k, value = restraint
                    radians = np.deg2rad(value)
                    coords[k] = coords[j] + np.array([-np.cos(radians), np.sin(radians), 0.]) * ANG2BOHR
            geom.cart_coords = coords.ravel()
        return SimpleNamespace(run=run, is_converged=True)

    monkeypatch.setattr(scan2d, "Rbf", record)
    monkeypatch.setattr(scan2d, "unbiased_energy_hartree", lambda geom, calc: float(geom.cart_coords @ geom.cart_coords) / 1000)
    monkeypatch.setattr(scan2d, "write_figure", lambda *a, **k: None)
    monkeypatch.setattr(Figure, "write_html", lambda *a, **k: None)
    result, _ = run_scan(tmp_path, monkeypatch, source, optimizer,
        "-s", "[(1,2,1.0,1.2),(3,4,5,90,100)]",
        "--max-step-size", "0.2", "--max-angle-step-size", "10", "--no-preopt",
        workflow=scan2d,
    )
    assert result.exit_code == 0, result.output + repr(result.exception)
    assert seen
    np.testing.assert_allclose(seen, [(1., 1., 1., 1.)], atol=1e-9)


def test_full_system_merge_keeps_matching_model_atoms_after_link_atom(tmp_path, monkeypatch):
    full = np.array([[0., 0., 0.], [1.5, 0., 0.], [1.5, 1.2, 0.]])
    model = np.insert(full, 1, [0., 0.6, 0.], axis=0)
    image = SimpleNamespace(coords3d=model * ANG2BOHR)
    keys = ["C1", "link-H", "C2", "C3"]
    mapping = {"C1": 0, "C2": 1, "C3": 2}
    monkeypatch.setattr(path_search, "_model_keys_from_pdb", lambda _: keys)
    from Bio.PDB import PDBParser
    source = write_pdb(tmp_path / "template.pdb", full)
    structure = PDBParser(QUIET=True).get_structure("template", source)
    _, active = path_search._merge_pair_to_full(
        [image], source, structure, structure, full, full, mapping, mapping, None,
    )
    assert active == [1, 2, 3]
    np.testing.assert_allclose([atom.coord for atom in structure.get_atoms()], full, atol=1e-10)


def test_scan_json_reports_angle_and_dihedral_targets(tmp_path, monkeypatch):
    source = write_pdb(tmp_path / "chain.pdb", [
        (0., 0., 0.), (1., 0., 0.), (1., 1., 0.), (2., 1., 1.),
    ])
    result, payload = run_scan(tmp_path, monkeypatch, source,
        lambda *a, **k: SimpleNamespace(run=lambda: None, is_converged=True),
        "-s", "[(1,2,3,90),(1,2,3,4,135)]", "--target-mode", "--no-preopt", "--no-endopt",
    )
    assert result.exit_code == 0, result.output + repr(result.exception)
    stage, = payload["stages"]
    assert [(entry["kind"], entry["atoms_1based"], entry["target"]) for entry in stage["coordinates"]] == [
        ("angle", [1, 2, 3], 90.), ("dihedral", [1, 2, 3, 4], 135.),
    ]


def test_scan_range_spec_index_base_is_local_to_each_file(tmp_path, monkeypatch):
    source = write_pdb(tmp_path / "chain.pdb", [
        (0., 0., 0.), (1., 0., 0.), (1., 1., 0.), (2., 1., 1.),
    ])
    first = tmp_path / "zero.yaml"
    first.write_text("one_based: false\npairs: [[0, 1, 1.0, 1.0]]\n")
    second = tmp_path / "default.yaml"
    second.write_text("pairs: [[1, 2, 1.0, 1.0]]\n")
    result, payload = run_scan(tmp_path, monkeypatch, source,
        lambda *a, **k: SimpleNamespace(run=lambda: None, is_converged=True),
        "-s", str(first), "-s", str(second), "--no-preopt", "--no-endopt",
    )
    assert result.exit_code == 0, result.output + repr(result.exception)
    assert [stage["pairs_1based"] for stage in payload["stages"]] == [[[1, 2]]] * 4


def test_hessian_tsopt_serializes_stop_reason(tmp_path, monkeypatch):
    from test_ts_workflow_regressions import setup_cli

    output, args, _, _ = setup_cli(tmp_path, monkeypatch, minimum=True, stationary=True)
    result = CliRunner().invoke(cli, ["tsopt", *args, "--opt-mode", "hess"])
    assert result.exit_code == 1, result.output + repr(result.exception)
    payload = json.loads((output / "result.json").read_text())
    assert payload["safeguards"]["stop_reason"]
    assert payload["stop_reason"] == payload["safeguards"]["stop_reason"]


def test_dimer_plateau_window_spans_hessian_updates(tmp_path, monkeypatch):
    from pdb2reaction.workflows import tsopt

    source = tmp_path / "hydrogen.xyz"
    source.write_text("2\nhydrogen\nH 0 0 0\nH 0.8 0 0\n")
    runner = tsopt.HessianDimer(
        str(source), str(tmp_path), thresh="gau", device="cpu", uma_kwargs={},
        lbfgs_kwargs={"energy_plateau": True, "energy_plateau_window": 4},
    )

    def run_flat_segment(opt):
        opt.cur_cycle = opt.max_cycles - 1
        opt.energies = [-1.] * opt.max_cycles
        opt.is_stalled = opt._energy_plateau_range() == 0.
        opt.stop_reason = "energy_plateau" if opt.is_stalled else ""

    monkeypatch.setattr(tsopt, "create_calculator", lambda **kwargs: None)
    monkeypatch.setattr(tsopt, "Dimer", lambda **kwargs: object())
    monkeypatch.setattr(tsopt.LBFGS, "run", run_flat_segment)
    runner._dimer_segment("gau", 2)
    assert not runner.is_stalled
    runner._dimer_segment("gau", 2)
    assert runner.is_stalled
    assert runner.stop_reason == "energy_plateau"


def test_frequency_rejects_invalid_yaml_sort(tmp_path):
    source = write_pdb(tmp_path / "hydrogen.pdb", [(0., 0., 0.), (0.8, 0., 0.)], ["H", "H"])
    config = tmp_path / "freq.yaml"
    config.write_text("freq:\n  sort: magnitude\n")
    result = CliRunner().invoke(cli, [
        "freq", "-i", str(source), "-q", "0", "-m", "1", "--dry-run",
        "--config", str(config), "-o", str(tmp_path / "freq"),
    ])
    assert result.exit_code == 2, result.output + repr(result.exception)
    assert "freq.sort" in result.output


def test_scan_stage_convergence_includes_earlier_failed_steps(tmp_path, monkeypatch):
    source = write_pdb(tmp_path / "chain.pdb", [(0., 0., 0.), (1., 0., 0.)])
    outcomes = iter([False, True])

    def optimizer(*args, **kwargs):
        return SimpleNamespace(run=lambda: None, is_converged=next(outcomes))

    result, payload = run_scan(tmp_path, monkeypatch, source, optimizer,
        "-s", "[(1,2,1.3)]", "--max-step-size", "0.16", "--no-preopt", "--no-endopt",
    )
    assert result.exit_code == 1, result.output + repr(result.exception)
    assert payload["stage_outcomes"][0]["converged"] is False
    assert payload["stages"][0]["converged"] is False


