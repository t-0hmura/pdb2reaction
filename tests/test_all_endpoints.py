import json

import pytest

from test_all_root_summary_golden import (
    PipelineStubs, Scenario, all_workflow, coords, frame_of, invoke, read_first_coords,
)


def test_ts_only_assigns_converged_endpoints_by_optimized_energy(tmp_path, monkeypatch):
    def optimize(stubs, geom, mode, out, tag, *, dump, outcome):
        if frame_of(geom.cart_coords.reshape(-1, 3) * all_workflow.BOHR2ANG) == 0:
            geom.cart_coords = (all_workflow.np.asarray(coords(4)) / all_workflow.BOHR2ANG).ravel()
        stubs.endpoint_opt = None
        try:
            return stubs.optimize_endpoint(geom, mode, out, tag, dump=dump, outcome=outcome)
        finally:
            stubs.endpoint_opt = optimize

    run = invoke(tmp_path, monkeypatch, Scenario("order", (1,), ["--tsopt"]),
                 endpoint_opt=optimize)
    assert run.exit_code == 0, run.output
    summary = json.loads((run.out / "summary.json").read_text())
    assignment = summary["endpoint_assignment"]
    assert assignment["left_role"] == "product"
    assert assignment["left_energy_hartree"] == pytest.approx(-100.02)
    assert assignment["right_energy_hartree"] == pytest.approx(-100.01)
    segment = summary["segments"][0]
    assert segment["delta_kcal"] == pytest.approx(-0.01 * all_workflow.AU2KCALPERMOL)
    assert segment["barrier_kcal"] == pytest.approx(0.06 * all_workflow.AU2KCALPERMOL)
    assert frame_of(read_first_coords(next(run.out.rglob("reactant.pdb")))) == 2


@pytest.mark.parametrize("frames", [(1,), (0, 2)])
def test_thermo_reports_endpoint_imaginary_modes(tmp_path, monkeypatch, frames):
    original = PipelineStubs._freq

    def freq(stubs, out, args):
        original(stubs, out, args)
        count = {"R": 2, "TS": 1, "P": 0}[out.name]
        with (out / "thermoanalysis.yaml").open("a") as handle:
            handle.write(f"num_imag_freq: {count}\n")

    monkeypatch.setattr(PipelineStubs, "_freq", freq)
    run = invoke(tmp_path, monkeypatch, Scenario("imag", frames, ["--tsopt", "--thermo"]))
    summary = json.loads((run.out / "summary.json").read_text())
    assert summary["scientific_status"] == "success", run.output
    assert summary["post_segments"][0]["endpoint_imaginary_modes"] == {"R": 2, "P": 0}
    assert "imaginary modes" in run.output
    assert "Endpoint imaginary modes: R=2, P=0" in (run.out / "summary.log").read_text()
