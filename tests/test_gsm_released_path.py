"""The Cartesian growing string keeps the path of the releases used for the papers.

The numbers come from the pysisyphus copy of pdb2reaction 0.8.0. A change of them is a
change of the path optimization, not an optimization of the code.
"""

import importlib

import numpy as np

from pysisyphus.cos.ChainOfStates import ChainOfStates
from pysisyphus.cos.GrowingString import GrowingString
from pysisyphus.Geometry import Geometry
from pysisyphus.optimizers.StringOptimizer import StringOptimizer

ATOMS = ["H"] * 6
FROZEN = [0, 1]
CLIMB_RMS = 5.0e-3
CYCLE = 35
ENERGIES = [
    0.0303483524, -0.0021629046, -0.0091819094, -0.0067122513, 0.0000295747,
    0.0231126883, 0.0397704375, 0.0341006309, 0.0173205488, 0.0098397124,
]


class TransferSurface:
    """One atom moves between two wells while the movable environment follows."""

    x0 = np.arange(18.0)

    def _energy_and_gradient(self, coords):
        d = np.asarray(coords, float).reshape(-1) - self.x0
        r, env = d[15], np.r_[d[:15], d[16:]]
        shift = np.zeros(17)
        shift[6:12] = 0.4
        rest = env - shift * r
        energy = 0.04 * (r**2 - 1.0) ** 2 + 0.01 * r + 0.05 * rest @ rest
        grad = np.empty(18)
        env_grad = 0.1 * rest
        grad[:15], grad[16:] = env_grad[:15], env_grad[15:]
        grad[15] = 0.16 * r * (r**2 - 1.0) + 0.01 - env_grad @ shift
        return float(energy), grad

    def get_energy(self, atoms, coords, **kwargs):
        return {"energy": self._energy_and_gradient(coords)[0]}

    def get_forces(self, atoms, coords, **kwargs):
        energy, grad = self._energy_and_gradient(coords)
        return {"energy": energy, "forces": -grad}


def end_image(r, relaxed=0.0):
    coords = TransferSurface.x0.copy()
    coords[6:15] += relaxed
    coords[6:12] += 0.4 * r
    coords[15] += r
    image = Geometry(ATOMS, coords, freeze_atoms=FROZEN)
    image.set_calculator(TransferSurface())
    return image


def run_string(out_dir):
    np.random.seed(0)
    string = GrowingString(
        images=[end_image(-1.03, relaxed=0.3), end_image(0.97)],
        calc_getter=TransferSurface,
        max_nodes=8,
        perp_thresh=5.0e-3,
        climb=True,
        climb_fixed=False,
        climb_rms=CLIMB_RMS,
        climb_lanczos=True,
        climb_lanczos_rms=CLIMB_RMS,
        reparam_every=1,
        reparam_every_full=1,
    )
    opt = StringOptimizer(
        string, max_cycles=100, max_step=0.1, thresh="gau_loose", dump=False,
        align=False, out_dir=str(out_dir),
    )
    opt.run()
    return opt, np.array([image.energy for image in string.images])


def test_cartesian_string_keeps_the_released_path(tmp_path):
    opt, energies = run_string(tmp_path)

    assert opt.is_converged
    assert opt.cur_cycle == CYCLE
    # Rounding differs between CPUs by up to about 1e-6.
    np.testing.assert_allclose(energies, ENERGIES, rtol=0, atol=1.0e-5)


def test_first_climbing_tangent_starts_from_a_random_vector(tmp_path, monkeypatch):
    cos_module = importlib.import_module(ChainOfStates.__module__)
    original = cos_module.geom_lanczos
    guesses = []

    def record(geom, *args, guess=None, **kwargs):
        guesses.append(guess is not None)
        return original(geom, *args, guess=guess, **kwargs)

    monkeypatch.setattr(cos_module, "geom_lanczos", record)
    run_string(tmp_path)

    assert guesses[0] is False  # later ones start from the previous tangent
    assert len(guesses) > 2 and all(guesses[1:])
