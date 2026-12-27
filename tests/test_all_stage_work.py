import json

import pytest

import test_all_root_summary_golden as golden


@pytest.mark.parametrize("machine_energies, evaluations", [(False, 2), (True, 0)])
def test_all_reuses_child_energies(tmp_path, monkeypatch, machine_energies, evaluations):
    original_irc = golden.PipelineStubs._irc

    def irc(stubs, out, args):
        original_irc(stubs, out, args)
        if not machine_energies:
            return
        result = out / "result.json"
        data = json.loads(result.read_text())
        data.update(energy_first_hartree=-100.0, energy_ts_hartree=-99.95,
                    energy_last_hartree=-100.01)
        result.write_text(json.dumps(data))

    calls = []
    old_get_energy = golden.EnergyCalculator.get_energy

    def get_energy(calculator, *args, **kwargs):
        calls.append(1)
        return old_get_energy(calculator, *args, **kwargs)

    monkeypatch.setattr(golden.PipelineStubs, "_irc", irc)
    monkeypatch.setattr(golden.EnergyCalculator, "get_energy", get_energy)
    run = golden.invoke(tmp_path, monkeypatch, golden.Scenario("reuse", (1,), ["--tsopt"]))
    assert run.exit_code == 0, run.output
    result = json.loads((run.out / "summary.json").read_text())["post_segments"][0]
    assert result["mlip"]["energies_au"] == pytest.approx([-100.0, -99.95, -100.01], abs=1e-12)
    assert len(calls) == evaluations

