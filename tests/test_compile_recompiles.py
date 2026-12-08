"""A compiled UMA model compiles each graph once per run.

Real UMA checkpoint on CUDA. One round is a prediction with forces and a
finite-difference Hessian whose last batch holds fewer pairs than the others;
the second round, at a new geometry, must not compile again.
"""

import logging
import re

import pytest
import torch

pytestmark = [pytest.mark.gpu, pytest.mark.slow, pytest.mark.timeout(1800)]


class _Recompiles(logging.Handler):
    def __init__(self):
        super().__init__(logging.DEBUG)
        self.reasons = []

    def emit(self, record):
        message = record.getMessage()
        if message.startswith("Recompiling function"):
            self.reasons.append(message)


@pytest.fixture
def recompiles():
    torch._logging.set_logs(recompiles=True)
    logger = logging.getLogger("torch._dynamo.guards")
    handler = _Recompiles()
    logger.addHandler(handler)
    try:
        yield handler.reasons
    finally:
        logger.removeHandler(handler)
        torch._logging.set_logs()


def test_compiled_uma_compiles_each_graph_once(monkeypatch, recompiles):
    if not torch.cuda.is_available():
        pytest.skip("needs CUDA")
    pytest.importorskip("fairchem.core")
    from ase.build import molecule

    from pdb2reaction.backends import uma
    from pdb2reaction.core.compile_policy import find_compiler

    if find_compiler("cuda") is None:
        pytest.skip("torch.compile needs a C compiler")
    atoms = molecule("CH3CH2OCH3")
    elem = atoms.get_chemical_symbols()
    # 21 active DOFs: an odd count leaves a short last batch.
    calculator = uma.UMACalculator(compile_model=True, device="cuda", freeze_atoms=[0, 1, 2, 3, 4])
    try:
        calculator._ensure_core(elem)
    except Exception as exc:  # no checkpoint access on this machine
        pytest.skip(f"UMA checkpoint unavailable: {exc}")
    core = calculator._core
    assert core.compiled
    core.compute(atoms.get_positions(), forces=True)

    # Size the batches from a measured single prediction: four pairs (or two).
    device = core.device
    torch.cuda.empty_cache()
    before = torch.cuda.memory_allocated(device)
    torch.cuda.reset_peak_memory_stats(device)
    core._forces_batch([atoms.get_positions()])
    peak = torch.cuda.max_memory_allocated(device) - before
    monkeypatch.setattr(uma, "deterministic_batch_budget", lambda _device: 9 * peak)

    def one_round(coords):
        core.compute(coords, forces=True)
        hessian = calculator._build_fd_hessian_gpu(elem, coords)["hessian"]
        assert torch.isfinite(hessian).all()

    one_round(atoms.get_positions())
    first_round = len(recompiles)
    moved = atoms.get_positions()
    moved[5:] += 0.01
    one_round(moved)

    assert recompiles[first_round:] == []
    # Only the change from one structure to a full batch may add graphs.
    for reason in recompiles:
        for expected in re.findall(r"size mismatch at index 0\. expected (\d+),", reason):
            assert expected == "1", reason
