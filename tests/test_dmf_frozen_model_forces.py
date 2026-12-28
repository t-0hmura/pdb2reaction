import numpy as np
import pytest
from ase.calculators.calculator import Calculator, all_changes

from pdb2reaction.workflows import path_opt
from pysisyphus.Geometry import Geometry
from pysisyphus.constants import ANG2BOHR, AU2EV


def test_frozen_model_forces_do_not_lower_dmf_barrier(monkeypatch, tmp_path):
    pytest.importorskip("cyipopt")
    pytest.importorskip("dmf")
    reference = np.array([
        [2.5, 0., 0.], [-1.25, 2.165, 0.], [-1.25, -2.165, 0.],
        [0., 0., 0.], [1., 0., 0.],
    ])
    directions = reference[:3] / 2.5
    frozen = [0, 1, 2]

    def potential(positions, push):
        displacement = positions[:3] - reference[:3]
        support = positions[3]
        x, y, z = positions[4] - support
        well = (z / 0.8) ** 2 - 1.
        energy = (
            10. * np.sum(displacement**2) - push * np.sum(displacement * directions)
            + 15. * np.dot(support, support) + 10. * ((x - 1.)**2 + y**2)
            + 0.6 * well**2
        )
        forces = np.zeros_like(positions)
        forces[:3] = push * directions - 20. * displacement
        forces[4] = [-20. * (x - 1.), -20. * y, -2.4 * well * z / 0.8**2]
        forces[3] = -30. * support - forces[4]
        return energy, forces

    def run(push, output):
        class Model(Calculator):
            implemented_properties = ["energy", "forces"]

            def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
                super().calculate(atoms, properties, system_changes)
                energy, forces = potential(atoms.get_positions(), push)
                self.results = {"energy": energy, "forces": forces}

        class Energy:
            def get_energy(self, _elements, coord):
                energy, _ = potential(coord.reshape(-1, 3) / ANG2BOHR, push)
                return {"energy": energy / AU2EV}

        monkeypatch.setattr(path_opt, "_create_dmf_ase_calculator", lambda _config: Model())
        monkeypatch.setattr(path_opt, "create_calculator", lambda **_config: Energy())
        endpoints = []
        for z in (-0.8, 0.8):
            positions = reference.copy()
            positions[-1, 2] = z
            endpoints.append(Geometry(("C", "C", "C", "N", "H"),
                                      positions.ravel() * ANG2BOHR, freeze_atoms=frozen))
        output.mkdir()
        result = path_opt._run_dmf_mep(
            endpoints, {}, output, [], 8, frozen, dmf_cfg={"backend": "cpu"},
        )
        assert result.is_converged
        return result, (max(result.energies) - result.energies[0]) * AU2EV

    reference_run, reference_barrier = run(0., tmp_path / "zero")
    pushed_run, pushed_barrier = run(2., tmp_path / "pushed")
    assert abs(reference_barrier - pushed_barrier) < 0.003
    for image in (*reference_run.images, *pushed_run.images):
        np.testing.assert_allclose(image.positions[:3], reference[:3], atol=1e-12)
