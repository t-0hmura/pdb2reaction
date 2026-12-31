import json

import numpy as np
import pytest
import torch
from click.testing import CliRunner

from pdb2reaction.cli import cli as root_cli
from pdb2reaction.io import energy_diagram
from pdb2reaction.workflows import tsopt
from pysisyphus.Geometry import Geometry
from pysisyphus.constants import BOHR2ANG
from test_ts_numeric_regressions import Quadratic


@pytest.mark.parametrize("token", ["nan", "inf", "1e999", "0,nan,3", "[0, 'inf', 3]"])
def test_energy_diagram_rejects_nonfinite_input_before_export(tmp_path, monkeypatch, token):
    def unexpected_export(*_args, **_kwargs):
        pytest.fail("The input reached image export")

    monkeypatch.setattr(energy_diagram, "write_figure", unexpected_export)
    result = CliRunner().invoke(
        energy_diagram.cli, ["-i", "0", "-i", token, "-i", "3", "-o", str(tmp_path / "out.png")],
    )
    assert result.exit_code == 2, result.output
    assert "finite" in result.output
    assert any(value in result.output for value in ("nan", "inf"))


def setup_cli(tmp_path, monkeypatch, minimum, *, stationary=False):
    source = tmp_path / "input.pdb"
    source.write_text(
        "HETATM    1 H1   MOL A   1      -0.500   0.000   0.000  1.00  0.00           H\n"
        "HETATM    2 H2   MOL A   1       0.500   0.000   0.000  1.00  0.00           H\nEND\n"
    )
    direction = np.array([-1., 0., 0., 1., 0., 0.]) / np.sqrt(2.)
    center = np.array([-.5, 0., 0., .5, 0., 0.]) / BOHR2ANG
    hessian = 0.1 * np.outer(direction, direction)
    if not minimum:
        if not stationary:
            center += 0.01 * direction
        hessian *= -1
    calls = []

    class Calculator(Quadratic):
        def __init__(self, **_):
            super().__init__(center, hessian)

        def get_hessian(self, atoms, coords):
            calls.append(coords.copy())
            return {**self.get_forces(atoms, coords), "hessian": torch.tensor(hessian)}

    output = tmp_path / "output"
    monkeypatch.setattr(tsopt, "_calc_energy", lambda *_a, **_k: 0.)
    args = ["-i", str(source), "-q", "0", "-m", "1", "--thresh", "gau",
            "--out-json", "--max-cycles", "4", "-o", str(output)]
    calculator = Calculator()
    monkeypatch.setattr(tsopt, "create_calculator", lambda **_: calculator)

    def evaluate(geometry, _kwargs, device):
        return calculator.get_hessian(geometry.atoms, geometry.cart_coords)["hessian"].to(device)

    monkeypatch.setattr(tsopt, "_calc_full_hessian_torch", evaluate)
    return output, args, calls, hessian


@pytest.mark.parametrize("mode", ["hess", "rsirfo", "trim", "dimer"])
@pytest.mark.parametrize(
    "minimum, read_seed", [(True, True), (False, True), (False, False)],
    ids=["seeded-minimum", "seeded-saddle", "unseeded-saddle"],
)
def test_read_hess_only_seeds_the_search(tmp_path, monkeypatch, mode, minimum, read_seed):
    output, args, calls, physical_hessian = setup_cli(
        tmp_path, monkeypatch, minimum, stationary=True,
    )
    seed = tmp_path / "seed.npy"
    initial_hessian = -physical_hessian if minimum else 2 * physical_hessian
    if read_seed:
        np.save(seed, initial_hessian)
        args.extend(["--read-hess", str(seed)])
    dumped = tmp_path / "terminal.npy"
    result = CliRunner().invoke(
        root_cli, ["tsopt", *args, "--opt-mode", mode, "--dump-hess", str(dumped)],
    )
    payload = json.loads((output / "result.json").read_text())
    assert len(calls) == 1
    if minimum:
        assert result.exit_code == 1, (result.output, result.exception)
        assert payload["scientific_status"] == "failed"
        assert payload["n_imaginary_modes"] == 0
        assert payload["saddle_validation"] == "no_imaginary"
        assert payload["hessian_status"] == "completed"
        if mode != "dimer":
            assert payload["optimization_status"] == "not_converged"
            assert payload["safeguards"]["last_exact_n_imaginary"] == 0
            assert not dumped.exists()
        else:
            np.testing.assert_allclose(np.load(dumped), physical_hessian)
    else:
        assert result.exit_code == 0, (result.output, result.exception)
        assert payload["n_imaginary_modes"] == 1
        assert payload["saddle_validation"] == "first_order"
        np.testing.assert_allclose(np.load(dumped), physical_hessian)
    if read_seed:
        np.testing.assert_array_equal(np.load(seed), initial_hessian)
    if mode == "dimer":
        assert (output / ".dimer_mode.dat").is_file()
        assert not list(output.rglob("*.N"))


@pytest.mark.parametrize("skip", [False, True])
def test_skip_final_freq_preserves_internal_saddle_check(tmp_path, monkeypatch, skip):
    output, args, calls, _ = setup_cli(tmp_path, monkeypatch, minimum=False)
    if skip:
        args.append("--skip-final-freq")
    result = CliRunner().invoke(root_cli, ["tsopt", *args, "--opt-mode", "hess"])
    assert result.exit_code == 0, (result.output, result.exception)
    payload = json.loads((output / "result.json").read_text())
    assert len(calls) == 2
    assert payload["n_imaginary_modes"] == (None if skip else 1)
    assert payload["hessian_status"] == ("skipped" if skip else "completed")
    if skip:
        assert "Skipped post-convergence frequency analysis" in result.output
        assert "optimizer's saddle check" in result.output


@pytest.mark.parametrize("command", ["tsopt", "all"])
def test_skip_final_freq_help_distinguishes_optimizer_check(command):
    result = CliRunner().invoke(root_cli, [command, "--help-advanced"])
    assert result.exit_code == 0, result.output
    assert "optimizer's saddle check" in " ".join(result.output.split())


def test_compact_phva_modes_write_the_same_trajectories(tmp_path):
    geometry = Geometry(["H", "C", "O"], np.arange(9, dtype=float))
    frequencies = np.array([-250.0, 120.0])
    compact = torch.tensor([[1., 2., 0., 3., 0., 1.], [0., 1., 0., 0., 0., 1.]])
    full = torch.zeros(2, 9)
    full[:, [0, 1, 2, 6, 7, 8]] = compact
    baseline = tmp_path / "baseline"
    result = tmp_path / "result"

    assert tsopt._write_all_imaginary_modes(
        geometry, frequencies, full, 5.0,
        [1.0, 12.0, 16.0],
        baseline,
    ) == 1
    assert tsopt._write_all_imaginary_modes(
        geometry, frequencies, compact, 5.0,
        [1.0, 12.0, 16.0],
        result, active_atoms=[0, 2],
    ) == 1
    expected = {file.name: file.read_bytes() for file in baseline.glob("*.xyz")}
    assert len(expected) == 1
    assert {file.name: file.read_bytes() for file in result.glob("*.xyz")} == expected
