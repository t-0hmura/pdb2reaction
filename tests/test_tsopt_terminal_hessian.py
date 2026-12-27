import json

import numpy as np
import torch
from click.testing import CliRunner

from pdb2reaction.io import hessian_cache
from pdb2reaction.workflows import freq, tsopt
from pysisyphus.Geometry import Geometry


def test_dlc_terminal_workflow_reuses_cartesian_hessian(tmp_path, monkeypatch):
    center = np.array([0., 0., 0., 1.6, 0., 0., .8, 1.4, 0.])
    atoms = ["H"] * 3
    geom = Geometry(atoms, center, coord_type="dlc")
    _, _, directions = np.linalg.svd(geom.internal.B, full_matrices=False)
    exact = (directions.T * [-.1, .2, .3]) @ directions
    hessian_calls = []

    class Quadratic:
        def get_forces(self, atoms, coords):
            delta = coords - center
            return {"energy": float(.5 * delta @ exact @ delta), "forces": -exact @ delta}

        get_energy = get_forces

        def get_hessian(self, atoms, coords):
            hessian_calls.append(coords.copy())
            return {**self.get_forces(atoms, coords), "hessian": torch.as_tensor(exact.copy())}

    for module in (tsopt, freq):
        monkeypatch.setattr(module, "create_calculator", lambda **kwargs: Quadratic())
    source = tmp_path / "in.xyz"
    source.write_text("3\n\nH 0 0 0\nH 0.85 0 0\nH 0.42 0.74 0\n")
    monkeypatch.setattr(tsopt, "geom_loader", lambda _path, **kw:
                        Geometry(atoms, center + 1e-5 * directions[1], **kw))
    monkeypatch.setattr(hessian_cache, "_cache", {})
    output = tmp_path / "terminal"
    result = CliRunner().invoke(tsopt.cli, [
        "-i", str(source), "-q", "0", "-m", "2", "--hess-device", "cpu",
        "--coord-type", "dlc", "--opt-mode", "rsprfo", "--no-stop-plateau",
        "--no-convert-files", "--no-dump", "--out-json", "-o", str(output),
    ], catch_exceptions=False)
    assert result.exit_code == 0, result.output
    report = json.loads((output / "result.json").read_text())
    assert report["n_imaginary_modes"] == 1
    cache = hessian_cache.load("ts")
    np.testing.assert_array_equal(cache["hessian"], exact)
    assert len(hessian_calls) == 2


def test_dimer_reports_the_terminal_hessian_energy_without_reloading(monkeypatch, tmp_path):
    center = np.array([0., 0., 0., 2., 0., 0., 0., 2., 0., 0., 0., 2.])
    atoms = ["H"] * 4
    diagonal = np.r_[np.zeros(9), -.1, .2, .3]
    counts = []

    class Quadratic:
        def __init__(self, **kwargs):
            counts.append("build")

        def get_forces(self, atoms, coords):
            delta = coords - center
            return {"energy": float(1. + .5 * np.dot(diagonal, delta**2)),
                    "forces": -diagonal * delta}

        def get_energy(self, atoms, coords):
            counts.append("energy")
            return self.get_forces(atoms, coords)

        def get_hessian(self, atoms, coords):
            return {**self.get_forces(atoms, coords), "hessian": torch.diag(torch.as_tensor(diagonal))}

    monkeypatch.setattr(tsopt, "create_calculator", Quadratic)
    monkeypatch.setattr(freq, "create_calculator", Quadratic)
    monkeypatch.setattr(tsopt, "geom_loader", lambda _path, **kw:
                        Geometry(atoms, center.copy(), **kw))
    monkeypatch.setattr(hessian_cache, "_cache", {})
    source = tmp_path / "in.xyz"
    source.write_text("4\n\nH 0 0 0\nH 1 0 0\nH 0 1 0\nH 0 0 1\n")

    def run(label):
        counts.clear()
        out = tmp_path / label
        result = CliRunner().invoke(tsopt.cli, [
            "-i", str(source), "-q", "0", "-m", "1", "-b", "orb", "--hess-device", "cpu",
            "--opt-mode", "grad", "--freeze-atoms", "1,2,3",
            "--no-convert-files", "--no-dump", "--out-json", "-o", str(out),
        ], catch_exceptions=False)
        assert result.exit_code == 0, result.output
        report = json.loads((out / "result.json").read_text())
        assert report["saddle_order_verified"] is True
        return (report["energy_hartree"], report["imaginary_frequencies_cm"],
                (out / "final_geometry.xyz").read_bytes()), counts.copy()

    with monkeypatch.context() as legacy:
        legacy.setattr(tsopt, "_reuse_ts_calculator", lambda _cfg: False, raising=False)
        expected, baseline_counts = run("baseline")
    actual, reused_counts = run("reused")
    assert actual == expected
    assert baseline_counts.count("build") - reused_counts.count("build") == 1
    assert baseline_counts.count("energy") - reused_counts.count("energy") == 1
