"""`--flatten` after a plateau stop keeps the reaction mode given by a reference."""

from __future__ import annotations

import json

import numpy as np
import pytest
from click.testing import CliRunner

from pdb2reaction.workflows import tsopt

POTENTIAL = """
import numpy as np
from ase.calculators.calculator import Calculator, all_changes


class TwoWells(Calculator):
    implemented_properties = ["energy", "forces"]

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        x, y, z = atoms.get_positions()[3]
        forces = np.zeros((4, 3))
        forces[3] = [16.0 * x - 80.0 * x**3, 0.1 * y - 0.08 * y**3, -20.0 * z]
        energy = -8.0 * x**2 + 20.0 * x**4 - 0.05 * y**2 + 0.02 * y**4 + 10.0 * z**2
        self.results = {"energy": energy, "forces": forces}


def get_calculator(**_kwargs):
    return TwoWells()
"""


@pytest.mark.parametrize("with_reference", [False, True])
def test_flatten_runs_after_a_plateau_stop(tmp_path, monkeypatch, with_reference):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "calc.py").write_text(POTENTIAL)
    # x is the reaction mode, y an extra imaginary mode with minima at y = +-1.12.
    (tmp_path / "in.xyz").write_text(
        "4\n\nC 3.0 0.0 0.0\nC 0.0 3.0 0.0\nC 0.0 0.0 3.0\nH 0.01 0.02 0.01\n")
    reference = np.zeros(12)
    reference[9] = 1.0
    np.save("ref.npy", reference)
    result = CliRunner().invoke(tsopt.cli, [
        "-i", "in.xyz", "--calc-file", "calc.py", "-q", "0", "-m", "2", "--freeze-atoms", "1,2,3",
        "--flatten", "--stop-plateau", "--stop-plateau-window", "3", "--thresh", "gau_vtight",
        "--max-cycles", "120", "--out-json", "-o", "out", *(["--ref-mode", "ref.npy"] if with_reference else [])])
    assert "starting RSIRFO flatten loop" in result.output, result.output
    assert "target mode sign never determined" not in result.output
    assert json.loads((tmp_path / "out" / "result.json").read_text())["n_imaginary_modes"] == 1
