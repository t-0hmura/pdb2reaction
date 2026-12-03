"""Regression coverage for Orb's saved-tensor mutation during double backward."""

from __future__ import annotations

from types import SimpleNamespace

import pytest

torch = pytest.importorskip("torch")

from pdb2reaction.backends.orb import (  # noqa: E402
    BackendError,
    OrbCalculator,
    _autograd_hessian_with_mutation_guard,
)


def _mutating_energy(coords):
    intermediate = coords.clone()
    energy = (intermediate**2).sum()
    # Mutate a value that PowBackward saved.  This reproduces the same autograd
    # version-counter failure class seen in Orb message passing.
    intermediate.sin_()
    return energy


def test_orb_hessian_wraps_forward_and_backward_in_mutation_guard() -> None:
    coords = torch.tensor([1.0, 2.0], requires_grad=True)

    with pytest.raises(RuntimeError, match="modified by an inplace operation"):
        torch.autograd.functional.hessian(
            _mutating_energy,
            coords,
            vectorize=False,
            create_graph=False,
        )

    hessian = _autograd_hessian_with_mutation_guard(
        torch,
        _mutating_energy,
        coords,
    )
    torch.testing.assert_close(hessian, 2.0 * torch.eye(2))


@pytest.mark.parametrize("output_key", ["free_energy", None], ids=["mapping", "tensor"])
@pytest.mark.parametrize("energy_kind", ["detached", "linear", "quadratic"])
def test_orb_analytical_hessian_requires_energy_graph(energy_kind, output_key):
    class OrbModel(torch.nn.Module):
        def predict(self, graph):
            positions = graph.node_features["positions"]
            if energy_kind == "linear":
                energy = positions.sum()
            else:
                energy = positions.square().sum()
            if energy_kind == "detached":
                energy = energy.detach()
            return energy if output_key is None else {output_key: energy}

    def from_ase_atoms(*, atoms, device):
        positions = torch.tensor(atoms.positions, dtype=torch.float64, device=device)
        return SimpleNamespace(node_features={"positions": positions})

    model = OrbModel().eval()
    adapter = SimpleNamespace(from_ase_atoms=from_ase_atoms)
    calc = object.__new__(OrbCalculator)
    calc._torch = torch
    calc.device_str = "cpu"
    calc.charge = 0
    calc.mult = 1
    calc._model_obj = model
    calc._adapter = adapter

    def compute_hessian():
        return calc._compute_analytical_hessian_ev(["H"], [[0.2, 0.3, 0.4]])

    if energy_kind == "detached":
        with pytest.raises(BackendError, match="no autograd graph.*--hessian-calc-mode FiniteDifference"):
            compute_hessian()
    else:
        expected = torch.zeros((3, 3), dtype=torch.float64)
        if energy_kind == "quadratic":
            expected += 2.0 * torch.eye(3, dtype=torch.float64)
        torch.testing.assert_close(compute_hessian().reshape(3, 3), expected)

    assert not model.training
