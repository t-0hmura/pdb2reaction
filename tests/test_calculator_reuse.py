"""Flatten probes share one calculator wherever reusing it cannot change an energy."""

from __future__ import annotations

import numpy as np
import pytest
import torch
from pysisyphus.Geometry import Geometry

from pdb2reaction.workflows import freq, tsopt


def _run_flatten(monkeypatch, calc_kwargs):
    built, closed = [], []

    class Calculator:
        def __init__(self, **kwargs):
            built.append(dict(kwargs))

        def get_energy(self, atoms, coords):
            return {"energy": -float(np.asarray(coords).reshape(-1)[4]) ** 2}

        def close(self):
            closed.append(True)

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
    return built, closed, geom.cart_coords.copy()


def test_flatten_shares_one_mlip_calculator(monkeypatch):
    shared, shared_closed, shared_coords = _run_flatten(monkeypatch, {"backend": "uma"})
    fresh, fresh_closed, fresh_coords = _run_flatten(monkeypatch, {"backend": "dft"})

    assert len(shared) == 1 and len(shared_closed) == 1
    # Stateful backends keep one calculator per probe, as before.
    assert len(fresh) == 3 and len(fresh_closed) == 3
    np.testing.assert_array_equal(shared_coords, fresh_coords)


@pytest.mark.parametrize(
    "calc_kwargs",
    [{}, {"backend": "custom"}, {"backend": "uma", "solvent": "water"}],
    ids=["unspecified", "custom", "xtb-solvent"],
)
def test_flatten_keeps_fresh_calculators_otherwise(monkeypatch, calc_kwargs):
    built, _, _ = _run_flatten(monkeypatch, calc_kwargs)
    assert len(built) == 3
