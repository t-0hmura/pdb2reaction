from types import SimpleNamespace

import numpy as np
import pytest
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes
from click.testing import CliRunner


@pytest.mark.parametrize(("task", "spin"), [("omol", 3), ("omat", 0)])
def test_uma_task_spin(task, spin):
    pytest.importorskip("pdb2reaction.backends.uma")
    from pdb2reaction.backends.uma import UMAcore

    backend = UMAcore.__new__(UMAcore)
    backend.task_name = task
    backend.charge, backend.spin, backend.precision = 0, 3, "fp32"
    backend._max_neigh, backend._radius, backend._r_edges = None, None, False
    backend._model_backbone = lambda: None
    backend._AtomicData = SimpleNamespace(
        from_ase=lambda atoms, **kwargs: SimpleNamespace(spin=atoms.info["spin"])
    )
    assert backend._atomic_data(Atoms("He")).spin == spin


@pytest.mark.parametrize("ase_factory", [False, True])
def test_aimnet2_pd_rejects_additional_solvent(monkeypatch, ase_factory):
    from pdb2reaction import backends

    monkeypatch.setattr(backends, "_import_cls", lambda *args: lambda **kwargs: backends.MLIPCalculator())
    create = backends.create_ase_calculator if ase_factory else backends.create_calculator
    assert create("aimnet2", model="aimnet2-pd", solvent="none") is not None
    with pytest.raises(backends.BackendError, match="THF"):
        create("aimnet2", model="aimnet2-pd", solvent="thf", solvent_model="alpb")


class ForceWithEnergy(Calculator):
    implemented_properties = ["energy", "forces"]

    def __init__(self):
        super().__init__()
        self.calls = 0

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        self.calls += 1
        self.results["energy"] = 7.0
        if "forces" in properties:
            self.results["forces"] = np.full((len(atoms), 3), 2.0)


def test_custom_force_request_reuses_energy():
    from pdb2reaction.backends.custom import CustomCalculator

    backend = CustomCalculator.__new__(CustomCalculator)
    backend.charge, backend.mult = 0, 1
    backend._ase_calc = ForceWithEnergy()
    energy, forces = backend._compute_energy_forces_ev(["He"], np.zeros((1, 3)))
    assert energy == 7.0
    np.testing.assert_array_equal(forces, [[2.0, 2.0, 2.0]])
    assert backend._ase_calc.calls == 1


def test_sp_hessian_reuses_energy_and_forces(monkeypatch, tmp_path):
    from pdb2reaction.cli import cli
    from pdb2reaction.workflows import sp

    calls = []
    forces = np.array([1.0, 2.0, 3.0])

    class CalculatorStub:
        def get_forces(self, atoms, coords):
            calls.append("forces")
            return {"energy": 4.0, "forces": forces.copy()}

        def get_hessian(self, atoms, coords):
            calls.append("hessian")
            return {"energy": 4.0, "forces": forces.copy(), "hessian": np.eye(3)}

    monkeypatch.setattr(sp, "create_calculator", lambda **kwargs: CalculatorStub())
    source = tmp_path / "input.xyz"
    source.write_text("1\nHe\nHe 0.0 0.0 0.0\n")
    out = tmp_path / "out"
    result = CliRunner().invoke(cli, ["sp", "-i", str(source), "-q", "0", "-m", "1",
                                      "--hess", "-o", str(out)])
    assert result.exit_code == 0, result.output
    assert "4.0000000000" in result.output
    np.testing.assert_array_equal(np.load(out / "forces.npy"), [forces])
    np.testing.assert_array_equal(np.load(out / "hessian.npy"), np.eye(3))
    assert calls == ["hessian"]


def test_uma_analytical_hessian_skips_frozen_rows(monkeypatch):
    pytest.importorskip("pdb2reaction.backends.uma")
    import torch

    from pdb2reaction.backends.uma import UMACalculator
    from test_uma_workers_analytical import _ScopePredictor, _scope_core, _scope_model

    model, inner, head = _scope_model()
    core = _scope_core(_ScopePredictor(model, inner, head))
    core.elem = ["H", "H"]
    calc = UMACalculator(device="cpu", hessian_calc_mode="Analytical")
    calc._core = core
    coords = np.array([[.2, .3, .4], [.5, .6, .7]])
    grad = torch.autograd.grad
    calls = []

    def counted(*args, **kwargs):
        calls.append(1)
        return grad(*args, **kwargs)

    monkeypatch.setattr(torch.autograd, "grad", counted)
    whole = calc.get_hessian(core.elem, coords)["hessian"]
    baseline = len(calls)
    calls.clear()
    calc.freeze_atoms = [1]
    part = calc.get_hessian(core.elem, coords)["hessian"]
    torch.testing.assert_close(part, whole[:3, :3], rtol=0., atol=0.)
    assert len(calls) == baseline - 3


def test_fp32_uma_hessian_uses_one_origin_for_the_stencil():
    pytest.importorskip("pdb2reaction.backends.uma")
    import torch

    from pdb2reaction.backends.uma import UMACalculator

    def compute(coords, **kwargs):
        model_coords = coords.astype(np.float32)
        relative = model_coords[1] - model_coords[0]
        return {"energy": float(relative @ relative),
                "forces": np.stack((2 * relative, -2 * relative))}

    calc = UMACalculator(device="cpu", precision="fp32")
    calc._core = SimpleNamespace(device=torch.device("cpu"), compute=compute, elem=["H", "H"], precision="fp32")
    expected = np.kron([[2., -2.], [-2., 2.]], np.eye(3))
    origin = np.array([[0., 0., 0.], [.25, .5, .75]])
    translated = origin + 117.
    result = calc._build_fd_hessian_gpu(["H", "H"], translated)
    before = compute(translated)
    assert result["energy"] == before["energy"]
    np.testing.assert_array_equal(result["forces"], before["forces"])
    hessian = result["hessian"].reshape(6, 6).numpy()
    np.testing.assert_allclose(hessian, expected, atol=8e-5, rtol=0.)


def test_xtb_solvent_hessian_evaluates_each_state_once(monkeypatch, tmp_path):
    from pathlib import Path

    from pdb2reaction.backends import xtb_alpb_correction as xtb

    calls = []

    def run(*, run_dir, xyz_filename, solvent, mode, **kwargs):
        calls.append((solvent, mode))
        output = Path(run_dir)
        if "grad" in mode:
            (output / Path(xyz_filename).with_suffix(".engrad")).write_text(solvent)
        if "hess" in mode:
            (output / "hessian.out").write_text(solvent)

    def engrad(path, nat):
        scale = float(Path(path).read_text() == "water")
        return scale, np.full((nat, 3), scale)

    def hessian(path, nat):
        scale = float(Path(path).read_text() == "water")
        return scale * np.eye(3 * nat)

    monkeypatch.setattr(xtb, "_run_xtb", run)
    monkeypatch.setattr(xtb, "_parse_engrad", engrad)
    monkeypatch.setattr(xtb, "_parse_xtb_hessian", hessian)
    actual = xtb.delta_alpb_minus_vac(
        ["H"], [[0., 0., 0.]], 0, 2, "water", True, True,
        xtb_workdir=str(tmp_path), ncores=1,
    )
    expected = xtb.convert_units_xtb_to_mlip(
        energy_ha=1., gradient_ha_bohr=np.ones((1, 3)), hessian_ha_bohr2=np.eye(3),
    )
    assert actual[0] == expected[0]
    np.testing.assert_array_equal(actual[1], expected[1])
    np.testing.assert_array_equal(actual[2], expected[2])
    assert [solvent for solvent, _ in calls] == ["none", "water"]


@pytest.mark.parametrize(("task", "spin"), [("omol", 3), ("omat", 0)])
def test_uma_ase_task_spin_does_not_modify_input(monkeypatch, task, spin):
    pytest.importorskip("fairchem.core.units.mlip_unit.api.inference")
    from pdb2reaction.backends import uma

    def init(self, predictor, task_name):
        self._task_name = task_name
        self.a2g = lambda atoms: atoms.info["spin"]

    monkeypatch.setattr(uma.FAIRChemCalculator, "__init__", init)
    monkeypatch.setattr(uma, "_uma_serial_predictor", lambda *args, **kwargs: object())
    monkeypatch.setattr(uma, "_verify_uma_precision", lambda *args: None)
    calculator = uma.UMAASECalculator(device="cpu", task_name=task)
    atoms = Atoms("He", info={"spin": 3})
    assert calculator.a2g(atoms) == spin
    assert atoms.info["spin"] == 3
