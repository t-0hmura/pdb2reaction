import json
from copy import deepcopy

import numpy as np
import pytest
from click.testing import CliRunner

from pdb2reaction.cli import cli
from pdb2reaction.io import hessian_cache
from pdb2reaction.workflows import freq


def test_loaded_and_cached_hessians_still_need_energy_at_input_coordinates(monkeypatch, tmp_path):
    source = tmp_path / "water.xyz"
    source.write_text("3\nwater\nO 0 0 0\nH 0.76 0.59 0\nH -0.76 0.59 0\n")
    matrix = np.eye(9) * 0.001
    hess_file = tmp_path / "hessian.npy"
    np.save(hess_file, matrix)
    calls = []
    cached_energies = []
    load_matching = hessian_cache.load_matching
    monkeypatch.setenv(hessian_cache.RUN_ID_ENV, "freq-energy-probe")

    def potential(coords):
        return -1. + 0.02 * coords[0] + 0.5 * coords @ matrix @ coords

    class Calculator:
        def get_energy(self, _atoms, coords):
            calls.append("energy")
            return {"energy": potential(coords)}

        def get_hessian(self, *_args):
            pytest.fail("reused Hessian was evaluated again")

    def create_calculator(**_config):
        calls.append("create")
        return Calculator()

    def load_cache(key, identity, **kwargs):
        stored = deepcopy(identity)
        cached_coords = stored["system"]["cart_coords_bohr"]
        cached_coords[0] += 0.001
        cached_energies.append(potential(cached_coords))
        hessian_cache.store(
            key, matrix, meta={"cart_coords": cached_coords}, identity=stored,
        )
        try:
            entry = load_matching(key, identity, **kwargs)
            assert entry is not None
            assert "energy_ha" not in entry["meta"]
            return entry
        finally:
            hessian_cache.discard(key)

    monkeypatch.setattr(freq, "create_calculator", create_calculator)
    monkeypatch.setattr(hessian_cache, "load_matching", load_cache)

    def invoke(kind, *extra):
        calls.clear()
        out = tmp_path / kind
        result = CliRunner().invoke(cli, [
            "freq", "-i", str(source), "-q", "0", "-m", "1", "--hess-device", "cpu",
            "--max-write", "0", "--out-json", "-o", str(out), *extra,
        ])
        assert result.exit_code == 0, result.output + repr(result.exception)
        payload = json.loads((out / "result.json").read_text())
        assert payload["rigid_projection"]["hessian_source"] == kind
        assert calls == ["create", "energy"]
        return payload

    from_file = invoke("file", "--read-hess", str(hess_file))
    from_cache = invoke("cache")
    assert from_cache["frequencies_cm"] == from_file["frequencies_cm"]
    assert from_cache["thermochemistry"] == from_file["thermochemistry"]
    reported_energy = from_cache["thermochemistry"]["electronic_energy_ha"]
    assert abs(cached_energies[0] - reported_energy) > 1e-6
