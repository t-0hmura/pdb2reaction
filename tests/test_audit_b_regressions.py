"""CPU regressions for reaction paths, scans and optimizer output."""

from pathlib import Path
from types import SimpleNamespace
import weakref

import numpy as np
import pandas as pd
import pytest
import torch
from click.testing import CliRunner
from pysisyphus.Geometry import Geometry
from pysisyphus.constants import ANG2BOHR
from pysisyphus.cos.GrowingString import GrowingString
from pysisyphus.irc.DWI import DWI
from pysisyphus.irc.IRC import IRC
from pysisyphus.optimizers.LBFGS import LBFGS
from pysisyphus.optimizers.RFOptimizer import RFOptimizer

from pdb2reaction.cli import cli
from pdb2reaction.core.defaults import BOND_KW
from pdb2reaction.workflows import opt, path_search, restraints, scan2d, scan3d


def write_water(path):
    path.write_text(
        "HETATM    1  O   HOH A   1       0.000   0.000   0.000  1.00  0.00           O  \n"
        "HETATM    2  H1  HOH A   1       0.950   0.000   0.000  1.00  0.00           H  \n"
        "HETATM    3  H2  HOH A   1      -0.250   0.920   0.000  1.00  0.00           H  \n"
        "END\n"
    )
    return path


def layer_args(source):
    return []


@pytest.mark.parametrize(("option", "filename", "output_name"), [
    ("-i", None, "optimization.pdb"),
    ("-i", None, "final_geometry.pdb"),
    ("-i", None, "optimization_trj.xyz"),
    ("--ref-pdb", "ref.pdb", "optimization.pdb"),
    ("--config", "cfg.yaml", "optimization.pdb"),
    ("--calc-file", "calc.py", "optimization.pdb"),
])
def test_opt_preserves_colliding_input(tmp_path, monkeypatch, option, filename, output_name):
    source = write_water(tmp_path / "input.pdb")
    protected = source if filename is None else tmp_path / filename
    if option == "--ref-pdb":
        write_water(protected)
    elif option == "--config":
        protected.write_text("{}\n")
    elif option == "--calc-file":
        toy_calc = Path(__file__).resolve().parents[1] / ".github/scripts/docs_harmonic_calc.py"
        protected.write_bytes(toy_calc.read_bytes())
    destination = tmp_path / output_name
    destination.hardlink_to(protected)
    before = protected.read_bytes()

    def unexpected_calculator(**kwargs):
        pytest.fail("The collision must be rejected before setting up the calculator.")

    monkeypatch.setattr(opt, "create_calculator", unexpected_calculator)
    extra_args = [option, str(protected)] if filename is not None else []
    result = CliRunner().invoke(cli, [
        "opt", "-i", str(source), "-q", "0", "-o", str(tmp_path), *extra_args,
    ])
    assert result.exit_code == 2, result.output
    assert "collides with reserved opt output" in result.output
    assert destination.samefile(protected)
    assert protected.read_bytes() == before


@pytest.mark.parametrize("refine_mode", ["peak", "minima"])
def test_refinement_preserves_endpoints_for_bond_comparison(tmp_path, monkeypatch, refine_mode):
    def hydrogen_pair(distance):
        return Geometry(["H", "H"], np.array([0., 0., 0., distance * ANG2BOHR, 0., 0.]))

    start, peak, end = (hydrogen_pair(distance) for distance in (0.74, 1.2, 2.0))
    primary = SimpleNamespace(images=[start, peak, end], energies=[0., 2., 0.], hei_idx=1)
    before = start.cart_coords.copy()
    refined = []
    bond_change = path_search.has_bond_change

    def optimize(geometry, *args, **kwargs):
        if not refined:
            geometry.cart_coords = hydrogen_pair(1.8).cart_coords
        refined.append(geometry)
        return geometry, True

    class RefinementReached(Exception):
        pass

    def next_interval(left, right, *args, **kwargs):
        assert bond_change(start, left, BOND_KW)[0]
        np.testing.assert_array_equal(start.cart_coords, before)
        assert right is not end
        raise RefinementReached

    monkeypatch.setattr(path_search, "_run_mep_between", lambda *args, **kwargs: primary)
    monkeypatch.setattr(path_search, "_optimize_single", optimize)
    monkeypatch.setattr(path_search, "_refine_between", next_interval)
    # Both refined structures are dissociated. Force the GSM-refinement branch
    # to test the copied structures at its boundary.
    monkeypatch.setattr(path_search, "has_bond_change", lambda *args: (True, ""))
    with pytest.raises(RefinementReached):
        path_search._build_multistep_path(
            start, end, None, geom_cfg={}, gs_cfg={}, stopt_cfg={},
            single_opt_kind="lbfgs", single_opt_cfg={}, bond_cfg=BOND_KW,
            search_cfg={"max_depth": 2}, refine_mode_kind=refine_mode,
            mep_mode_kind="gsm", calc_cfg={}, dmf_cfg={}, prepared_inputs=[], prepared_input=None,
            out_dir=tmp_path, ref_pdb_path=None, depth=0, seg_counter=[0], branch_tag="pair",
        )


@pytest.mark.parametrize("bias", [(0, 1, 0.9), (0, 1, 2, 100.), (0, 1, 2, 3, 170.)])
def test_compact_restraint_hessian_matches_full_without_full_allocation(bias, monkeypatch):
    n_atoms = 12
    coords = np.zeros((n_atoms, 3))
    coords[:4] = [[1.1, 0., 0.], [0., 0., 0.], [0., 1.8, 0.], [-0.2, 2., 1.]]
    active = [6, 7, 8, 2, 0, 1, 11, 4]
    base_result = {
        "energy": -2.,
        "forces": np.ones(coords.size),
        "hessian": np.eye(len(active)),
        "within_partial_hessian": {"active_dofs": active},
    }

    class Base:
        freeze_atoms = (0,)
        hess_freeze_atoms = (3,)

        def get_hessian(self, atoms, positions):
            return base_result

    energy, force, full = restraints.harmonic_internal_energy_forces_hessian(coords, 10., [bias])
    expected = base_result["hessian"] + full[np.ix_(active, active)]
    frozen = [i for i, dof in enumerate(active) if dof // 3 in (0,)]
    expected[frozen, :] = 0
    expected[:, frozen] = 0

    zeros = np.zeros

    def track_zeros(shape, *args, **kwargs):
        assert shape != (coords.size, coords.size)
        return zeros(shape, *args, **kwargs)

    monkeypatch.setattr(restraints.np, "zeros", track_zeros)
    calc = restraints.HarmonicBiasCalculator(Base(), pairs=[bias])
    result = calc.get_hessian(["H"] * n_atoms, coords)
    assert result["energy"] == pytest.approx(-2. + energy)
    np.testing.assert_allclose(result["forces"][:3], 0.)
    np.testing.assert_allclose(result["forces"][3:], 1. + force[3:])
    np.testing.assert_allclose(result["hessian"], expected, atol=1e-14)
    np.testing.assert_array_equal(base_result["hessian"], np.eye(len(active)))


@pytest.mark.parametrize("setting", ["max_pred_steps: 0", "max_pred_steps: true", "max_pred_steps: 2.5"])
def test_irc_rejects_invalid_yaml_before_dry_run(tmp_path, setting):
    source = write_water(tmp_path / "input.pdb")
    config = tmp_path / "irc.yaml"
    config.write_text(f"irc:\n  {setting}\n")
    destination = tmp_path / "out"
    result = CliRunner().invoke(cli, [
        "irc", "-i", str(source), "-q", "0", "--config", str(config),
        "--dry-run", "-o", str(destination), *layer_args(source),
    ])
    assert result.exit_code == 2, result.output
    assert "irc." + setting.split(":")[0] in result.output
    assert not list(destination.glob("*.xyz"))
    assert not list(destination.glob("*.h5"))


@pytest.mark.parametrize("use_torch", [False, True])
def test_irc_projects_only_selected_mode(use_torch):
    products = []

    class NumpyProjection(np.ndarray):
        def __matmul__(self, other):
            products.append(other.shape)
            return np.asarray(self) @ other

        def dot(self, other):
            return self @ other

    class TorchProjection(torch.Tensor):
        def __matmul__(self, other):
            products.append(tuple(other.shape))
            return super().__matmul__(other)

    rng = np.random.default_rng(41)
    q, _ = np.linalg.qr(rng.normal(size=(9, 9)))
    projection = q[:, :8].T
    hessian = np.diag([-.2, -.1, .3, .4, .5, .6, .7, .8])
    masses = np.repeat(np.sqrt([1., 12., 16.]), 3)
    engine = SimpleNamespace(
        coords=np.zeros(9), init_hessian=hessian, mm_inv2=1 / masses, m_sqrt=masses,
        root=1, imag_below=0., displ="length", downhill=False, displ_length=.1,
        _full=lambda vector: vector, log=lambda _: None, _mw_hessian_active=lambda h: h,
    )
    if use_torch:
        projected = torch.from_numpy(hessian), torch.from_numpy(projection).as_subclass(TorchProjection)
    else:
        projected = hessian, projection.view(NumpyProjection)
    engine._project_active = lambda *args, **kwargs: projected
    plus, minus = IRC.initial_displacement(engine)
    np.testing.assert_allclose(plus, 0.1 * projection[engine.root] / masses, atol=1e-15)
    np.testing.assert_array_equal(plus, -minus)
    assert products == [(8,)]


def test_growing_string_keeps_only_latest_perpendicular_forces(monkeypatch):
    left = Geometry(["H"], np.array([0., 0., 0.]))
    right = Geometry(["H"], np.array([5., 0., 0.]))
    gs = GrowingString(images=[left, right], calc_getter=lambda: None, max_nodes=3, climb=False)
    gs._forces = np.zeros((len(gs.images), 3))
    force = 1.0

    def climbing_forces(forces):
        forces[:] = 10.
        return forces

    monkeypatch.setattr(gs, "get_perpendicular_forces", lambda _: np.array([force, 0., 0.]))
    monkeypatch.setattr(gs, "set_climbing_forces", climbing_forces)
    monkeypatch.setattr(gs, "get_climbing_indices", lambda: [])
    np.testing.assert_array_equal(gs.forces, 10.)
    # The older implementation exposes the saved array through a list.
    saved = getattr(gs, "_perp_forces", None)
    if saved is None:
        saved = gs.perp_forces_list[-1]
    first = weakref.ref(saved)
    np.testing.assert_array_equal(saved.reshape(-1, 3)[:, 0], 1.)
    del saved
    force = 0.
    np.testing.assert_array_equal(gs.forces, 10.)
    assert first() is None
    assert not gs.fully_grown
    gs.reparametrize()
    assert gs.fully_grown
    assert gs._perp_forces is None
    gs._forces = np.zeros((len(gs.images), 3))
    np.testing.assert_array_equal(gs.forces, 10.)
    assert gs._perp_forces is None


@pytest.mark.parametrize("use_torch", [False, True])
def test_dwi_reuses_hessian_products_in_energy_and_gradient(use_torch):
    products = []

    class CountHessian(np.ndarray):
        def __matmul__(self, other):
            products.append(1)
            return np.asarray(self) @ other

        def __rmatmul__(self, other):
            products.append(1)
            return other @ np.asarray(self)

    class TorchHessian(torch.Tensor):
        def __matmul__(self, other):
            if 2 in (self.ndim, other.ndim):
                products.append(1)
            return super().__matmul__(other)

        def __rmatmul__(self, other):
            if 2 in (self.ndim, other.ndim):
                products.append(1)
            return super().__rmatmul__(other)

    dwi = DWI()
    for coord, e, grad, values in [
        ([0., 0.], 1.1, [0.01, 0.1], [[0.5, 0.2], [0.2, 0.3]]),
        ([0.3, 0.2], 1.3, [0.03, 0.2], [[0.3, 0.02], [0.02, 0.4]]),
    ]:
        hessian = np.asarray(values)
        counted = (torch.from_numpy(hessian).as_subclass(TorchHessian)
                   if use_torch else hessian.view(CountHessian))
        dwi.update(np.asarray(coord), e, np.asarray(grad), counted)

    x = np.array([0.12, 0.13])
    value, grad = dwi.interpolate(x, gradient=True)
    assert len(products) == 2
    assert value == pytest.approx(1.1909046016541684)
    for axis in range(x.size):
        dx = np.eye(x.size)[axis] * 1e-6
        fd = (dwi.interpolate(x + dx) - dwi.interpolate(x - dx)) / (2e-6)
        assert grad[axis] == pytest.approx(fd, abs=1e-8)


class Quadratic:
    def __init__(self, shift):
        self.target = np.array([shift, 0., 0., 1., 0., 0.])
        self.force_calls = 0

    def get_forces(self, atoms, coords):
        self.force_calls += 1
        dx = np.asarray(coords).ravel() - self.target
        return {"energy": 0.5 * dx @ dx, "forces": -dx}

    def get_energy(self, atoms, coords):
        dx = np.asarray(coords).ravel() - self.target
        return {"energy": 0.5 * dx @ dx}

    def get_hessian(self, atoms, coords):
        return {**self.get_forces(atoms, coords), "hessian": np.eye(6)}


@pytest.mark.parametrize("optimizer,options", [
    (LBFGS, {}), (RFOptimizer, {"hessian_init": "calc"}),
])
@pytest.mark.parametrize("shift", [0., 0.1])
def test_optimizer_trajectory_contains_final_geometry(tmp_path, optimizer, options, shift):
    geometry = Geometry(["H", "H"], np.array([0., 0., 0., 1., 0., 0.]))
    calc = Quadratic(shift)
    geometry.set_calculator(calc)
    engine = optimizer(geometry, thresh="baker", max_cycles=1, dump=True,
                       out_dir=tmp_path, **options)
    engine.run()
    trajectory = (tmp_path / "optimization_trj.xyz").read_text().strip()
    final = Path(engine.final_fn).read_text().strip()
    assert trajectory.endswith(final)
    expected_frames = 2 if shift else 1
    assert trajectory.splitlines().count("2") == expected_frames
    assert engine.is_converged is (shift == 0.)
    if optimizer is LBFGS:
        assert calc.force_calls == (2 if shift else 1)


def csv_scan_grid(tmp_path, *, duplicate=False):
    coords = [(1., 1., 1.), (1.1, 1., 1.), (1., 1.1, 1.), (1., 1., 1.1)]
    if duplicate:
        coords.append(coords[0])
    csv_path = tmp_path / "grid.csv"
    pd.DataFrame(
        [(i, 0, 0, *point, 0.001 * i, True, True) for i, point in enumerate(coords)],
        columns=["i", "j", "k", "d1_A", "d2_A", "d3_A", "energy_hartree",
                 "bias_converged", "artifact_written"],
    ).to_csv(csv_path, index=False)
    return csv_path


def test_scan3d_batches_interpolation_grid(tmp_path, monkeypatch):
    csv_path = csv_scan_grid(tmp_path)
    rbf = scan3d.Rbf
    calls = []
    outputs = []
    inputs = []
    models = []

    def build(*args, **kwargs):
        model = rbf(*args, **kwargs)
        models.append(model)

        def evaluate(*coords):
            calls.append(len(coords[0]))
            inputs.append(coords)
            outputs.append(model(*coords))
            return outputs[-1]

        return evaluate

    monkeypatch.setattr(scan3d, "Rbf", build)
    monkeypatch.setattr(scan3d, "_VOLUME_GRID_N", 3)
    monkeypatch.setattr(scan3d, "_RBF_EVAL_CHUNK_SIZE", 8, raising=False)
    result = CliRunner().invoke(cli, ["scan3d", "--csv", str(csv_path), "--plot",
                                      "-o", str(tmp_path / "plot")])
    assert result.exit_code == 0, result.output
    assert len(models) == 1
    assert calls == [8, 8, 8, 3]
    full_coords = tuple(np.concatenate(parts) for parts in zip(*inputs))
    np.testing.assert_allclose(np.concatenate(outputs), models[0](*full_coords), atol=1e-10)


def test_scan3d_releases_snapshots_between_slices(tmp_path, monkeypatch):
    source = write_water(tmp_path / "input.pdb")
    active = None
    geometry = None
    snapshots = {}
    snapshot = scan3d._snapshot_geometry

    def remember(geom):
        result = snapshot(geom)
        if geom is geometry and active is not None:
            snapshots[active] = weakref.ref(result)
        return result

    class ConstantCalculator:
        def get_energy(self, atoms, coords):
            return {"energy": -1.}

    def relax(geom, *args, prefix, **kwargs):
        def run():
            nonlocal active, geometry
            active, geometry = prefix, geom
            if prefix == "d1_000_d2_001":
                assert snapshots["d1_000_d2_000_d3_000"]() is None
            if prefix == "d1_001":
                assert snapshots["d1_000_d2_000"]() is None

        return SimpleNamespace(run=run, is_converged=True, is_stalled=False, stop_reason="")

    monkeypatch.setattr(scan3d, "_snapshot_geometry", remember)
    monkeypatch.setattr(scan3d, "create_calculator", lambda **kwargs: ConstantCalculator())
    monkeypatch.setattr(scan3d, "make_sopt_optimizer", relax)
    result = CliRunner().invoke(cli, [
        "scan3d", "-i", str(source), "-q", "0", "--no-preopt", "--one-based",
        "--no-convert-files", "--no-plot", "--no-dump", "-o", str(tmp_path / "grid"),
        "--scan-lists", "[(1,2,0.9,1.0),(1,3,0.9,1.0),(2,3,1.4,1.5)]",
        *layer_args(source),
    ])
    assert result.exit_code == 0, result.output or repr(result.exception)
    assert "d1_001" in snapshots

def test_path_reports_follow_inserted_segment_frames(tmp_path, monkeypatch):
    def image(x, tag):
        return SimpleNamespace(coords3d=np.array([[x, 0., 0.]]), mep_seg_tag=tag)

    def report(tag):
        return path_search.SegmentReport(tag=tag, barrier_kcal=1., delta_kcal=0., summary="changed")

    reports = [report("L"), report("R")]
    parts = [([image(0., "L"), image(1., "L")], [0., 0.]),
             ([image(3., "R"), image(4., "R")], [0., 0.])]

    def middle(*args):
        return SimpleNamespace(images=[image(1., "M"), image(2., "M"), image(3., "M")],
                               energies=[0., 1., 0.], segments=[report("M")])

    monkeypatch.setattr(path_search, "has_bond_change", lambda *args: (True, ""))
    images, energies = path_search._stitch_paths(
        parts, stitch_rmsd_thresh=1e-4, bridge_rmsd_thresh=1e-4, shared_calc=None,
        gs_cfg={}, stopt_cfg={}, out_dir=tmp_path, tag="pair", ref_pdb_path=None,
        bond_cfg={}, segment_builder=middle, segments_out=reports,
    )
    assert [report.tag for report in reports] == list(dict.fromkeys(img.mep_seg_tag for img in images))


def test_scan2d_restarts_dlc_from_selected_geometry(tmp_path, monkeypatch):
    source = write_water(tmp_path / "input.pdb")
    outer_positions = []
    inner_starts = []

    class ConstantCalculator:
        def get_energy(self, atoms, coords):
            return {"energy": -1.}

    def relax(geom, *args, prefix, **kwargs):
        def run():
            if prefix.startswith("d1_") and "_d2_" not in prefix:
                # Move the unscanned Cartesian component. Only the original
                # input matches both scan coordinates without strain.
                coords = geom.cart_coords.copy()
                coords[2] += 0.2
                geom.cart_coords = coords
                outer_positions.append(coords)
            elif "_d2_" in prefix:
                inner_starts.append(geom.cart_coords.copy())

        return SimpleNamespace(run=run, is_converged=True, is_stalled=False, stop_reason="")

    monkeypatch.setattr(scan2d, "create_calculator", lambda **kwargs: ConstantCalculator())
    monkeypatch.setattr(scan2d, "make_sopt_optimizer", relax)
    result = CliRunner().invoke(cli, [
        "scan2d", "-i", str(source), "-q", "0", "--preopt", "--one-based",
        "--coord-type", "dlc", "--no-convert-files", "--no-plot", "--no-dump",
        "--scan-lists", "[(1,2,0.95,0.96),(1,3,0.953,0.96)]", "-o", str(tmp_path / "scan"),
    ])
    assert result.exit_code == 0, result.output or repr(result.exception)
    assert outer_positions[0][2] == pytest.approx(0.2)
    assert inner_starts[0][2] == pytest.approx(0., abs=1e-8)


def test_scan2d_orders_dihedral_targets_across_wrap():
    np.testing.assert_array_equal(
        scan2d._sort_values_by_reference(np.array([-165., 179.]), -179., "dihedral"),
        [179., -165.],
    )


def test_scan3d_duplicate_csv_skips_volume_plot(tmp_path):
    csv_path = csv_scan_grid(tmp_path, duplicate=True)
    before = csv_path.read_bytes()
    out_dir = tmp_path / "plot"
    result = CliRunner().invoke(cli, ["scan3d", "--csv", str(csv_path), "--plot",
                                      "--out-json", "-o", str(out_dir)])
    assert result.exit_code == 0, result.output
    assert "1 duplicate" in result.output
    assert not list(out_dir.glob("*.html"))
    assert csv_path.read_bytes() == before


def test_scan2d_selects_periodic_nearest_dihedral_geometry(tmp_path, monkeypatch):
    from pdb2reaction.domain.scan_coordinates import coordinate_value

    def geometry(angle):
        theta = np.deg2rad(angle)
        return np.array([[0., 1., 0.], [0., 0., 0.], [1., 0., 0.],
                         [1., np.cos(theta), np.sin(theta)]])

    source = tmp_path / "dihedral.pdb"
    source.write_text("".join(
        f"HETATM{i:5d}  C{i:<2d} MOL A   1    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C  \n"
        for i, (x, y, z) in enumerate(geometry(179.), 1)
    ) + "END\n")
    inner_angles = []

    class ConstantCalculator:
        def get_energy(self, atoms, coords):
            return {"energy": -1.}

    def relax(geom, *args, prefix, **kwargs):
        def run():
            if "_d2_" in prefix:
                inner_angles.append(coordinate_value(geom.coords3d, (0, 1, 2, 3, 0.)))
            elif prefix.startswith("d1_"):
                geom.cart_coords = geometry(-165.).ravel() * ANG2BOHR

        return SimpleNamespace(run=run, is_converged=True, is_stalled=False, stop_reason="")

    monkeypatch.setattr(scan2d, "create_calculator", lambda **kwargs: ConstantCalculator())
    monkeypatch.setattr(scan2d, "make_sopt_optimizer", relax)
    result = CliRunner().invoke(cli, [
        "scan2d", "-i", str(source), "-q", "0", "--preopt", "--one-based",
        "--no-convert-files", "--no-plot", "--no-dump", "-o", str(tmp_path / "scan"),
        "--scan-lists", "[(1,2,3,4,-179,-178),(2,3,1.0,1.01)]",
    ])
    assert result.exit_code == 0, result.output
    assert inner_angles[0] == pytest.approx(179., abs=0.1)
