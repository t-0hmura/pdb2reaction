"""Internal coordinates after a rebuild, along a path, and with frozen atoms."""

from __future__ import annotations

import math

import numpy as np
import pytest

from pysisyphus.cos.ChainOfStates import ChainOfStates
from pysisyphus.Geometry import Geometry
from pysisyphus.optimizers.LBFGS import LBFGS
from pysisyphus.optimizers.RFOptimizer import RFOptimizer

WATER = np.array([0.0, 0.0, 0.0, 1.8, 0.0, 0.0, -0.5, 1.7, 0.0])


class Potential:
    """Energy from a function of the coordinates; derivatives by central differences."""

    def __init__(self, energy):
        self.energy = energy

    def _gradient(self, x):
        h = 1e-5
        return np.array([(self.energy(x + h * u) - self.energy(x - h * u)) / (2 * h) for u in np.eye(x.size)])

    def get_forces(self, _atoms, coords, **_kwargs):
        x = np.asarray(coords, dtype=float).ravel()
        return {"energy": self.energy(x), "forces": -self._gradient(x)}

    get_energy = get_forces

    def get_hessian(self, _atoms, coords, **_kwargs):
        x = np.asarray(coords, dtype=float).ravel()
        h = 1e-3
        hessian = np.array([(self._gradient(x + h * u) - self._gradient(x - h * u)) / (2 * h) for u in np.eye(x.size)])
        return {**self.get_forces(None, x), "hessian": 0.5 * (hessian + hessian.T)}


def _angle_cos(X, i, j, k):
    u, v = X[i] - X[j], X[k] - X[j]
    return u @ v / np.linalg.norm(u) / np.linalg.norm(v)


@pytest.mark.parametrize("optimizer_class, options", [
    (RFOptimizer, dict(hessian_init="calc", trust_radius=0.1, trust_max=0.1, trust_min=1e-4, line_search=True)),
    (LBFGS, dict(max_step=0.3, line_search=True))])
def test_optimization_continues_after_a_bend_becomes_linear(tmp_path, optimizer_class, options):
    bonds = [(0, 1, 2.0), (1, 2, 2.2), (2, 3, 2.0), (3, 4, 2.6), (3, 5, 2.6)]

    def energy(x):
        X = x.reshape(-1, 3)
        return (sum(0.2 * (np.linalg.norm(X[i] - X[j]) - length) ** 2 for i, j, length in bonds)
                + 0.05 * (1 + _angle_cos(X, 0, 1, 2)) + 0.05 * (_angle_cos(X, 1, 2, 3) + 0.45) ** 2
                + 0.05 * ((_angle_cos(X, 2, 3, 4) + 0.4) ** 2 + (_angle_cos(X, 2, 3, 5) + 0.4) ** 2
                          + (_angle_cos(X, 4, 3, 5) + 0.3) ** 2))

    bend, tilt = math.radians(140), math.radians(63)
    X = np.zeros((6, 3))
    X[1], X[2] = [2, 0, 0], [4.2, 0, 0]
    X[0] = X[1] + 2 * np.array([math.cos(bend), math.sin(bend), 0])
    X[3] = X[2] + 2 * np.array([math.cos(tilt), 0, math.sin(tilt)])
    X[4], X[5] = X[3] + [1.6, 1.6, 1.2], X[3] + [1.6, -1.6, 1.2]
    geometry = Geometry(["H", "C", "C", "C", "H", "H"], X.ravel(), coord_type="redund")
    geometry.set_calculator(Potential(energy))
    n_start = geometry.coords.size
    optimizer = optimizer_class(geometry, thresh="gau", max_cycles=150, out_dir=tmp_path, **options)
    optimizer.run()
    assert optimizer.is_converged
    assert geometry.coords.size != n_start  # the coordinates were rebuilt


def test_uphill_tangent_is_in_the_basis_of_the_image():
    step = np.array([0.0, 0.0, 0.0, 0.05, 0.0, 0.0, 0.0, 0.0, 0.0])
    images = [Geometry(["O", "H", "H"], WATER + k * step, coord_type="dlc") for k in range(3)]
    for image, energy in zip(images, (0.0, 0.1, 0.2)):
        image.set_results({"energy": energy, "forces": np.zeros(9)})
    images[2].internal.U = -images[2].internal.U  # the bases of the images are independent
    tangent = ChainOfStates(images).get_tangent(1)
    reference = images[1] - images[0]
    assert tangent @ reference / np.linalg.norm(reference) > 0.99


CALC = """
import numpy as np
from ase.calculators.calculator import Calculator, all_changes

class Springs(Calculator):
    implemented_properties = ["energy", "forces"]
    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        x = atoms.get_positions()
        self.results = {"energy": 0.5 * float((x ** 2).sum()), "forces": -x}

def get_calculator(**kwargs):
    return Springs()
"""


@pytest.mark.parametrize("command", [
    ["opt"], ["opt", "--opt-mode", "hess"], ["tsopt"], ["tsopt", "--opt-mode", "dimer"],
    ["scan", "-s", "[(1,2,1.2)]"], ["path-opt"]])
@pytest.mark.parametrize("kind", ["dlc", "redund"])
def test_internal_coordinates_with_frozen_atoms_stop_before_the_calculation(tmp_path, command, kind):
    from click.testing import CliRunner

    from pdb2reaction.cli import cli

    (tmp_path / "calc.py").write_text(CALC)
    for name, shift in (("r.xyz", 0.0), ("p.xyz", 0.3)):
        (tmp_path / name).write_text(f"3\n\nO 0 0 0\nH 0.95 0 0\nH -0.26 {0.9 + shift} 0\n")
    (tmp_path / "c.yaml").write_text(f"geom:\n  coord_type: {kind}\n")
    inputs = [str(tmp_path / "r.xyz")] + ([str(tmp_path / "p.xyz")] if command[0] == "path-opt" else [])
    result = CliRunner().invoke(cli, [
        *command, "-i", *inputs, "-q", "0", "-m", "1", "--freeze-atoms", "1", "--calc-file", str(tmp_path / "calc.py"),
        "--config", str(tmp_path / "c.yaml"), "--out-dir", str(tmp_path / "out")])
    assert result.exit_code != 0
    assert f"'{kind}' cannot be used with frozen atoms, and 1 atoms are frozen" in result.output
