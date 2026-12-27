"""Endpoint hard failures stop real all-branch control flow before consumers.

The TS-only and MEP-segment routes run through the real ``all`` CLI with the
children, DFT and calculator stubbed (tests/test_all_root_summary_golden.py);
only the endpoint optimizer is replaced, so exception handlers, retention,
return/continue and cleanup execute unchanged.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from pdb2reaction.workflows import all as workflow
from test_all_root_summary_golden import Scenario, coords, invoke, read_first_coords


@pytest.mark.parametrize(
    ("verdict", "reactant_diff", "product_diff"),
    [
        (False, "Bond formed (1):\n  - C1-O2 : 2.800 Å --> 1.400 Å", ""),
        (False, "Bond formed (1):\n  - C1-O2 : 2.800 Å --> 1.400 Å",
         "Bond broken (1):\n  - C1-O2 : 1.400 Å --> 2.800 Å"),
        (True, "", ""),
        (None, "", ""),
        ("missing-mep", "", ""),
    ],
    ids=["reactant-mismatch", "both-mismatch", "match", "unchecked", "missing-mep"],
)
def test_optimized_endpoint_connectivity_warning(
    tmp_path, monkeypatch, verdict, reactant_diff, product_diff,
):
    validate = workflow._validate_optimized_endpoint_pair
    missing_mep = verdict == "missing-mep"
    if missing_mep:
        verdict = False

    def validate_with_bond_differences(reactant, product, *args, **kwargs):
        if missing_mep:
            kwargs["endpoint_trajectory"] = None
            return validate(reactant, product, *args, **kwargs)
        checks = 0

        def compare(first, second, _cfg):
            nonlocal checks
            checks += 1
            if not np.isclose(first.cart_coords[0], second.cart_coords[0]):
                return True, "Cross-pair bond difference"
            difference = reactant_diff if first is reactant else product_diff
            return bool(difference), difference or "Bond formed: None\nBond broken: None"

        with monkeypatch.context() as probe:
            probe.setattr(workflow._path_search, "has_bond_change", compare)
            result = validate(reactant, product, *args, **kwargs)
        assert checks == 4
        if verdict is None:
            result["connectivity_validated"] = None
        return result

    monkeypatch.setattr(workflow, "_validate_optimized_endpoint_pair", validate_with_bond_differences)
    run = invoke(tmp_path, monkeypatch, Scenario("endpoint_connectivity", (0, 2), ["--tsopt"]))
    assert run.exit_code == 0, run.output
    console = run.output
    summary = json.loads((run.out / "summary.json").read_text(encoding="utf-8"))
    assert summary["scientific_status"] == "success"
    assert summary["execution_status"] == "completed"
    assert summary.get("scientific_status_reasons", []) == []
    (segment,) = summary["post_segments"]
    endpoint_opt = segment["endpoint_opt"]
    assert endpoint_opt["reactant_converged"] is True
    assert endpoint_opt["product_converged"] is True
    assert endpoint_opt["connectivity_validated"] is verdict
    expected = {
        "source": "optimized_endpoints",
        "method": "rmsd_topology_unmatched" if verdict is False else "bond_topology",
        "connectivity_validated": verdict,
        "match_matrix": {
            "left_to_mep_left": not reactant_diff,
            "left_to_mep_right": False,
            "right_to_mep_left": False,
            "right_to_mep_right": not product_diff,
        },
    }
    if missing_mep:
        expected = {
            "source": "optimized_endpoints",
            "method": "raw",
            "connectivity_validated": False,
            "match_matrix": None,
            "reason": "optimized reactant/product did not match their assigned MEP endpoint bond topologies",
        }
    elif verdict is False:
        expected.update(
            reason="optimized reactant/product did not match their assigned MEP endpoint bond topologies",
            reactant_vs_mep=reactant_diff,
            product_vs_mep=product_diff,
        )
    assert endpoint_opt["connectivity"] == expected

    run_log = (run.out / "run.log").read_text(encoding="utf-8")
    summary_log = (run.out / "summary.log").read_text(encoding="utf-8")
    warning = "Could not validate optimized IRC endpoint connectivity against the assigned MEP endpoints."
    if verdict is False and not missing_mep:
        details = []
        for role, difference in (("Reactant", reactant_diff), ("Product", product_diff)):
            if difference:
                details.append(f"  {role} to MEP:")
                details.extend(f"    {line}" for line in difference.splitlines())
        run_block = "\n".join([f"[all] WARNING: Segment 01: {warning}", *details])
        assert run_log.count(warning) == 1
        assert run_block in run_log
        assert run_block in console
        summary_block = "\n".join([
            "      NOTE         : OK (single imaginary mode)",
            f"      WARNING      : {warning}",
            *(f"      {line}" for line in details),
        ])
        assert summary_log.count(warning) == 1
        assert summary_block in summary_log
    else:
        assert warning not in run_log
        assert warning not in console
        assert warning not in summary_log
    for log in (run_log, summary_log):
        assert "Cross-pair bond difference" not in log
        assert ("Product to MEP:" in log) is bool(product_diff)


def test_failed_ts_only_summary_does_not_invent_a_barrier(tmp_path):
    stop = {"stage": "endpoint_opt", "reason": "endpoint_execution_failed"}
    summary = {
        "segments": [{"index": 1, "tag": "seg_01", "kind": "tsopt"}],
        "pipeline_stop": stop, "energy_diagrams": [],
    }
    post = [{
        "index": 1, "kind": "tsopt", "pipeline_stop": stop,
        "tsopt": {"continue_irc": True, "saddle_validation": "first_order",
                  "optimization_status": "converged", "hessian_status": "completed",
                  "n_imaginary_modes": 1, "energy_valid": True,
                  "structure_valid": True},
        "irc": {"usable": True, "reason": "ok"}, "irc_traj": "irc.xyz",
        "endpoint_opt": {
            "reactant_converged": None,
            "product_converged": True,
            "failures": {"reactant": {"error_type": "ValueError", "error": "boom"}},
        },
    }]
    workflow._enrich_summary(
        summary, pipeline_mode="tsopt-only", out_dir=tmp_path,
        mlip_backend="orb", mlip_model="orb_v3_conservative_omol",
        charge=0, spin=1, post_segments=post,
        config={"tsopt": True, "thermo": True, "dft": True},
    )
    assert summary["scientific_status"] == "partial"
    assert summary["execution_status"] == "failed"
    assert any(
        "reactant_execution_failed" in reason
        for reason in summary["scientific_status_reasons"]
    )
    assert "rate_limiting_step" not in summary


def test_valid_ts1_with_one_nonconverged_endpoint_is_partial_not_failed(tmp_path):
    summary = {
        "segments": [{"index": 1, "kind": "tsopt"}],
        "energy_diagrams": [],
    }
    post = [{
        "index": 1,
        "kind": "tsopt",
        "tsopt": {
            "optimization_status": "converged",
            "hessian_status": "completed",
            "n_imaginary_modes": 1,
            "energy_valid": True,
            "structure_valid": True,
        },
        "endpoint_opt": {
            "reactant_converged": True,
            "product_converged": False,
        },
    }]

    truth = workflow._pipeline_aggregate_truth(
        summary,
        post_segments=post,
        config={"tsopt": True},
        legacy_status="partial",
    )

    assert truth.scientific_status == "partial"
    assert truth.execution_status == "completed"
    assert "all:segment_1:endpoint_opt:product_not_converged" in truth.status_reasons


class Geometry:
    def __init__(self, coordinate):
        self.cart_coords = np.array([coordinate, 0.0, 0.0])
        self.energy = -1.0
        self.calculator = None
        self.freeze_atoms = []

    def set_calculator(self, calculator):
        self.calculator = calculator

    def as_xyz(self):
        return f"1\nobserved\nH {self.cart_coords[0]} 0 0\n"


STATES = ("reactant", "product")


def _endpoint_optimizer(failed_endpoint, outcome_kind, calls):
    """Move each endpoint, then fail one of them, or return its convergence."""

    def optimize(_stubs, geom, _mode, out_dir, tag, *, dump, outcome):
        index = len(calls)
        calls.append(tag)
        if outcome is not None:
            outcome.update({
                "optimization_status": "converged", "converged": True,
                "n_opt_cycles": index + 3, "max_cycles": 3000,
            })
        child = Path(out_dir) / f"{tag}_{workflow._endpoint_optimizer_kind(_mode)}_opt"
        child.mkdir(parents=True, exist_ok=True)
        moved = np.array(geom.cart_coords, dtype=float)
        moved[0] = (10 + index) / workflow.BOHR2ANG
        geom.cart_coords = moved
        (child / "iterate.xyz").write_text(geom.as_xyz() + "\n")
        if index == failed_endpoint and outcome_kind in {"hard_error", "nonfinite_error"}:
            if outcome_kind == "nonfinite_error":
                geom.cart_coords = np.full_like(moved, np.nan)
            raise ValueError("endpoint numerical failure")
        return geom, child / "iterate.xyz", outcome_kind != "not_converged"

    return optimize


@pytest.mark.parametrize("branch", ["ts", "seg"])
@pytest.mark.parametrize("dump", [False, True])
# The failed endpoint matters only when an endpoint raises.
@pytest.mark.parametrize(
    ("failed_endpoint", "outcome"),
    [
        (0, "hard_error"), (1, "hard_error"),
        (0, "nonfinite_error"), (1, "nonfinite_error"),
        (0, "converged"), (0, "not_converged"),
    ],
)
def test_endpoint_boundary_retains_provenance_and_stops_consumers(
    monkeypatch, tmp_path, branch, failed_endpoint, dump, outcome,
):
    """Both endpoints are tried; a failed or non-converged endpoint keeps its
    diagnostics and stops freq/DFT."""
    calls = []
    scenario = Scenario(
        f"endpoint_{branch}", (1,) if branch == "ts" else (0, 2),
        ["--tsopt", "--thermo", "--dft", "--dump" if dump else "--no-dump"],
    )
    run = invoke(tmp_path, monkeypatch, scenario,
                 endpoint_opt=_endpoint_optimizer(failed_endpoint, outcome, calls))
    seg_root = run.out / "segments" / "seg_01"
    structures = seg_root / "structures"
    summary = json.loads((run.out / "summary.json").read_text())
    (post,) = summary["post_segments"]
    prefix = "" if branch == "ts" else "seg_01_"

    assert calls == [f"{prefix}{state}" for state in STATES]
    assert (structures / "ts.xyz").is_file()
    # The IRC snapshots keep the IRC coordinates, not the optimizer's iterates.
    reassigned = branch == "ts" and outcome == "converged"
    for state, frame in zip(STATES, (2, 0) if reassigned else (0, 2)):
        np.testing.assert_allclose(
            read_first_coords(structures / f"{state}_irc.xyz"), coords(frame), atol=1e-5,
        )
    assert run.closed == ["close"]
    failed = outcome in {"hard_error", "nonfinite_error"}
    freq_calls = [call for call in run.children if call[0] == "freq"]
    if failed:
        assert not any((structures / f"{state}.xyz").exists() for state in STATES)
        assert freq_calls == [] and run.dft_calls == []
        assert not (seg_root / "energy_diagram_MLIP.png").exists()
        assert not (seg_root / "reactant.pdb").exists()
        failure = json.loads((seg_root / "endpoint_opt" / "failure.json").read_text())
        info = failure["failures"][STATES[failed_endpoint]]
        assert set(failure["failures"]) == {STATES[failed_endpoint]}
        assert info["error_type"] == "ValueError"
        assert info["error"] == "endpoint numerical failure"
        assert Path(info["irc_structure"]).is_file()
        assert list((seg_root / "endpoint_opt").rglob("iterate.xyz"))
        assert info["geometry_role"] == "last_observed_acceptance_unknown"
        assert info["coordinates_finite"] is (outcome == "hard_error")
        if outcome == "hard_error":
            observed = read_first_coords(Path(info["last_observed_xyz"]))
            assert observed[0][0] == pytest.approx(10 + failed_endpoint)
        else:
            assert "last_observed_xyz" not in info
        assert post["pipeline_stop"]["stage"] == "endpoint_opt"
        if branch == "ts":
            assert summary["pipeline_stop"]["stage"] == "endpoint_opt"
            assert summary["execution_status"] == "failed"
    else:
        assert all((structures / f"{state}.xyz").is_file() for state in STATES)
        assert (seg_root / "endpoint_opt").exists() is (dump or outcome == "not_converged")
        role_cycles = (4, 3) if reassigned else (3, 4)
        for state, cycle_count in zip(STATES, role_cycles):
            assert post["endpoint_opt"][state]["n_opt_cycles"] == cycle_count
        if reassigned and dump:
            for state, x in zip(STATES, (11, 10)):
                trajectory = seg_root / "endpoint_opt" / f"{state}_rfo_opt" / "iterate.xyz"
                assert read_first_coords(trajectory)[0][0] == pytest.approx(x)
        if outcome == "converged":
            assert len(freq_calls) == 3 and run.dft_calls == ["R", "TS", "P"]
            assert "pipeline_stop" not in post
        else:
            # Neither endpoint converged, so freq and DFT are skipped.
            assert freq_calls == [] and run.dft_calls == []
            assert post["pipeline_stop"] == {
                "stage": "endpoint_opt", "segment": 1, "reason": "endpoint_not_converged",
            }


@pytest.mark.parametrize("branch", ["ts", "seg"])
def test_unconverged_endpoint_skips_freq_and_dft_of_its_segment(monkeypatch, tmp_path, branch):
    """freq and DFT are not run for a segment whose endpoint did not converge; the
    next segment is still processed and the result is partial with exit 0."""
    if branch == "ts":
        scenario = Scenario("ts_only", (1,), ["--tsopt", "--thermo", "--dft"],
                            endpoint_not_converged="product")
    else:
        scenario = Scenario("two_segments", (0, 2, 4), ["--tsopt", "--thermo", "--dft"],
                            endpoint_not_converged="seg_01_product")
    run = invoke(tmp_path, monkeypatch, scenario)
    summary = json.loads((run.out / "summary.json").read_text())
    first = summary["post_segments"][0]
    freq_segments = [
        Path(call[call.index("--out-dir") + 1]).parent.parent.name
        for call in run.children if call[0] == "freq"
    ]

    assert run.exit_code == 0, run.output
    assert (summary["execution_status"], summary["scientific_status"]) == ("completed", "partial")
    assert summary["scientific_status_reasons"] == ["all:segment_1:endpoint_opt:product_not_converged"]
    for stage in ("thermo", "dft"):
        assert (
            f"[{stage}] seg_01: skipped because the product endpoint optimization did not converge"
            in run.output
        )
    assert first["pipeline_stop"] == {
        "stage": "endpoint_opt", "segment": 1, "reason": "endpoint_not_converged",
    }
    assert first["endpoint_opt"]["product_converged"] is False
    assert isinstance(first["mlip"], dict)
    assert not {"gibbs_mlip", "dft", "gibbs_dft_mlip", "thermo_symmetry"} & set(first)
    assert (run.out / "segments" / "seg_01" / "energy_diagram_MLIP.png").is_file()
    assert not (run.out / "segments" / "seg_01" / "freq").exists()
    assert not (run.out / "segments" / "seg_01" / "dft").exists()
    # A G or DFT diagram over all segments needs every segment.
    assert (run.out / "energy_diagram_MLIP_all.png").is_file()
    for stem in ("G_MLIP", "DFT", "G_DFT_plus_MLIP"):
        assert not (run.out / f"energy_diagram_{stem}_all.png").exists()
    assert summary["rate_limiting_step"]["method"] == "MLIP"
    if branch == "ts":
        assert freq_segments == [] and run.dft_calls == []
        assert summary["config"]["dft_status"] is None
    else:
        assert freq_segments == ["seg_02"] * 3 and run.dft_calls == ["R", "TS", "P"]
        second = summary["post_segments"][1]
        assert "pipeline_stop" not in second
        assert {"gibbs_mlip", "dft", "gibbs_dft_mlip"} <= set(second)


def test_ts_only_endpoint_failure_records_irc_trajectory(monkeypatch, tmp_path):
    scenario = Scenario("ts_only_product_failure", (1,), ["--tsopt"],
                        endpoint_failure="product")
    run = invoke(tmp_path, monkeypatch, scenario)
    (stop_log,) = json.loads((run.out / "summary.json").read_text())["post_segments"]
    assert stop_log["pipeline_stop"]["stage"] == "endpoint_opt"
    assert set(stop_log["endpoint_opt"]["failures"]) == {"product"}
    trajectory = run.out / "segments" / "seg_01" / "irc" / "finished_irc_trj.xyz"
    assert trajectory.is_file()
    assert stop_log["irc_traj"] == str(trajectory)


def test_ts_only_endpoint_failure_summary_keeps_provenance_and_config(monkeypatch, tmp_path):
    """The endpoint-failure exit records the same calculator and config as the other TS-only exits."""
    failed = invoke(tmp_path / "failed", monkeypatch, Scenario(
        "ts_only_product_failure", (1,), ["--tsopt"], endpoint_failure="product",
    ))
    stopped = invoke(tmp_path / "stopped", monkeypatch, Scenario(
        "ts_only_stopped", (1,), ["--tsopt"], tsopt_converged=False,
    ))
    failed_summary = json.loads((failed.out / "summary.json").read_text())
    stopped_summary = json.loads((stopped.out / "summary.json").read_text())
    for key in ("primary_method", "primary_method_label"):
        assert failed_summary[key] == stopped_summary[key]
    assert failed_summary["primary_method"] == "mlip"
    assert failed_summary["config"] == stopped_summary["config"]


@pytest.mark.parametrize(
    "outcome",
    ["converged", "not_converged", "handled_stop", "missing", "stale", "nonfinite_coords", "nonfinite_energy"],
)
def test_endpoint_helper_requires_current_finite_output(monkeypatch, tmp_path, outcome):
    import click
    from pdb2reaction.workflows._run_session import ArtifactClaimError

    final_path = tmp_path / "reactant_lbfgs_opt" / "final.xyz"
    if outcome == "stale":
        final_path.parent.mkdir()
        final_path.write_text("prior invocation")
    geom = Geometry(1)

    class Optimizer:
        def __init__(self, geometry, **_kwargs):
            self.final_fn = final_path
            self.is_converged = outcome == "converged"
            self.is_stalled = False
            self.cur_cycle = 6
            self.stop_reason = ""

        def run(self):
            geom.cart_coords[0] = 2
            if outcome == "handled_stop":
                raise workflow.ZeroStepLength("test stop")
            if outcome not in {"missing", "stale"}:
                final_path.write_text(geom.as_xyz())

    terminal = Geometry(np.nan if outcome == "nonfinite_coords" else 2)
    if outcome == "nonfinite_energy":
        terminal.energy = np.inf
    monkeypatch.setattr(workflow, "LBFGS", Optimizer)
    monkeypatch.setattr(workflow, "geom_loader", lambda *_a, **_kw: terminal)

    if outcome in {"missing", "stale", "nonfinite_coords", "nonfinite_energy"}:
        with pytest.raises((click.ClickException, ArtifactClaimError)):
            workflow._optimize_endpoint_geom(
                geom, "grad", tmp_path, "reactant", dump=False, thresh=None,
            )
    else:
        endpoint_outcome = {}
        result, path, converged = workflow._optimize_endpoint_geom(
            geom, "grad", tmp_path, "reactant", dump=False, thresh=None,
            outcome=endpoint_outcome,
        )
        assert result is terminal and path == final_path
        assert converged is (outcome == "converged")
        assert path.is_file()
        assert endpoint_outcome["optimization_status"] == (
            "converged" if outcome == "converged" else "not_converged"
        )
        assert endpoint_outcome["n_opt_cycles"] == 7
        assert "max_cycles" in endpoint_outcome
