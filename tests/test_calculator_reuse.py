"""Flatten probes keep one fresh calculator per energy.

A UMA predictor reseeds the torch generator its random edge rotations draw
from when it is built, and every prediction advances it. A shared probe
calculator therefore returns different last bits from fresh ones at the same
geometry, so each probe builds its own calculator for every backend.
"""

from __future__ import annotations

import numpy as np
import pytest
import torch
from pysisyphus.Geometry import Geometry

from pdb2reaction.workflows import freq, tsopt


def _run_flatten(monkeypatch, calc_kwargs):
    built = []

    class Calculator:
        def __init__(self, **kwargs):
            built.append(dict(kwargs))

        def get_energy(self, atoms, coords):
            return {"energy": -float(np.asarray(coords).reshape(-1)[4]) ** 2}

    for module in (freq, tsopt):
        monkeypatch.setattr(module, "create_calculator", Calculator)
    geom = Geometry(["C", "H"], np.array([0.0, 0.0, 0.0, 2.0, 0.0, 0.0]))
    modes = torch.zeros((2, 6), dtype=torch.float64)
    modes[0, 0] = 1.0
    modes[1, 4] = 1.0
    did = tsopt._flatten_once_with_modes_for_geom(
        geom, np.array([12.011, 1.008]), dict(calc_kwargs),
        np.array([-100.0, -40.0]), modes, 5.0, 0.10, 0.0, 1, 0,
        reference_mode=modes[0].numpy(),
    )
    assert did is True
    return built


@pytest.mark.parametrize(
    "calc_kwargs",
    [{"backend": "uma"}, {"backend": "dft"}, {}],
    ids=["uma", "dft", "unspecified"],
)
def test_flatten_builds_one_calculator_per_probe(monkeypatch, calc_kwargs):
    # Reference, plus and minus energies.
    assert len(_run_flatten(monkeypatch, calc_kwargs)) == 3
