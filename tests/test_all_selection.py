"""``all`` with ``--selection rule``: usage errors, dry run, extraction and the settings that --resume checks."""

from __future__ import annotations

import json
import shutil

import pytest
from click.testing import CliRunner

from pdb2reaction.cli.app import cli as root_cli
from pdb2reaction.workflows import all as all_workflow
from pdb2reaction.workflows.extract import extract_api
from test_all_root_summary_golden import Scenario, invoke
from test_selection_rule import GLU_SITE, _residues, _write

RULE = ("--selection", "rule", "--max", "40", "--min", "3")


@pytest.mark.parametrize("extra, message", [
    (["--selection", "rule", "-r", "4.0"], "-r/--radius can be used only with --selection radius."),
    (["--selection", "rule", "--no-exclude-backbone"], "--exclude-backbone can be used only with --selection radius."),
    (["--selection", "radius", "--max-atoms", "200"], "--max-atoms can be used only with --selection rule."),
    (["-r", "4.0", "--max-atoms", "200"], "-r/--radius (selection by radius) cannot be combined with --max-atoms (selection by rule)."),
    (["--min", "600"], "--min-atoms 600 is larger than --max-atoms 500."),
])
def test_all_rejects_options_of_the_other_selection(tmp_path, extra, message):
    source = _write(tmp_path / "in.pdb", [("C1", GLU_SITE)])
    out = tmp_path / "out"
    result = CliRunner().invoke(
        root_cli, ["all", "-i", str(source), "-c", "LIG", "--tsopt", "--out-dir", str(out), *extra])
    assert result.exit_code == 2
    assert message in " ".join(result.output.split())
    assert not out.exists()


def _record_models(monkeypatch):
    """Call the real extraction and keep the options and the text of each model."""
    calls = []

    def record(**options):
        result = extract_api(**options)
        calls.append((options, [open(path, encoding="utf-8").read() for path in options["output"]]))
        return result

    monkeypatch.setattr(all_workflow, "extract_api", record)
    return calls


def test_dry_run_checks_the_rule_model(tmp_path, monkeypatch):
    calls = _record_models(monkeypatch)
    source = _write(tmp_path / "in.pdb", [("C1", GLU_SITE), ("H1", (26.1, -3.6, 17.4))])
    args = ["all", "-i", str(source), "-c", "LIG", "-l", "LIG:-1", "-m", "1", "--tsopt", "--dry-run",
            "--out-dir", str(tmp_path / "out")]

    result = CliRunner().invoke(root_cli, [*args, *RULE])
    assert result.exit_code == 0, result.output
    model = tmp_path / "model.pdb"
    direct = extract_api([str(source)], "LIG", [str(model)], ligand_charge="LIG:-1",
                         selection="rule", max_atoms=40, min_atoms=3)
    (options, models), = calls
    assert (options["selection"], options["max_atoms"], options["min_atoms"]) == ("rule", 40, 3)
    assert models == [model.read_text(encoding="utf-8")]
    assert set(_residues(model)) == {("GLU", 12), ("LYS", 14)}
    charge = int(direct["charge_summary"]["total_charge"])
    assert f"model total_charge = {charge:+d}" in result.output

    # Without --selection the model is chosen by rule, and by radius when an option of that selection is given.
    for extra, options in (([], {"selection": "rule"}), (["-r", "4.0"], {"radius": 4.0})):
        calls.clear()
        CliRunner().invoke(root_cli, [*args, *extra])
        extract_api([str(source)], "LIG", [str(model)], ligand_charge="LIG:-1", **options)
        assert calls[0][1] == [model.read_text(encoding="utf-8")]


def test_scan_atom_outside_the_rule_model_is_named_with_the_options_that_add_it(tmp_path):
    source = _write(tmp_path / "in.pdb", [("C1", GLU_SITE), ("H1", (26.1, -3.6, 17.4))])
    args = ["all", "-i", str(source), "-c", "LIG", "-q", "0", "-m", "1", "--dry-run", "--scan-lists", "[(1, 5, 2.0)]"]
    rule = CliRunner().invoke(root_cli, args)
    radius = CliRunner().invoke(root_cli, [*args, "-r", "2.6"])
    text = [" ".join(result.output.split()) for result in (rule, radius)]
    assert "(e.g., --max-atoms or --selected-resn)" in text[0]
    assert "(e.g., --radius/--radius-het2het, --selected-resn, or set --no-exclude-backbone)" in text[1]


def _run(tmp_path, monkeypatch, extra):
    return invoke(tmp_path, monkeypatch, Scenario("selection", (0, 2), ["-c", "MOL", *extra]))


def _resume(tmp_path, monkeypatch, extra):
    """Resume from the output of the first run, also after a refused attempt."""
    out, saved = tmp_path / "out", tmp_path / "saved"
    if not saved.exists():
        shutil.copytree(out, saved)
    shutil.rmtree(out)
    shutil.copytree(saved, out)
    return _run(tmp_path, monkeypatch, ["--tsopt", "--resume-segment", "1", *extra])


def test_settings_of_the_rule_selection_are_recorded_and_checked_on_resume(tmp_path, monkeypatch):
    calls = _record_models(monkeypatch)
    first = _run(tmp_path, monkeypatch, ["--tsopt", *RULE[:4]])
    assert first.exit_code == 0, first.output
    assert (calls[0][0]["selection"], calls[0][0]["max_atoms"], calls[0][0]["min_atoms"]) == ("rule", 40, 0)
    request = json.loads((first.out / "summary.json").read_text(encoding="utf-8"))["resume_identity"]["path_request"]
    assert (request["selection"], request["max_atoms"], request["min_atoms"]) == ("rule", 40, 0)

    for other in ([], ["--selection", "rule"], ["--selection", "rule", "--max", "40", "--min", "1"]):
        refused = _resume(tmp_path, monkeypatch, other)
        assert refused.exit_code != 0
        assert "cannot reuse the saved MEP because path_request changed" in " ".join(refused.output.split())
    same = _resume(tmp_path, monkeypatch, RULE[:4])
    assert same.exit_code == 0, same.output


def test_recorded_settings_of_the_radius_selection_keep_their_keys(tmp_path, monkeypatch):
    # A run saved without the keys of --selection rule still resumes.
    first = _run(tmp_path, monkeypatch, ["--tsopt", "-r", "2.6"])
    assert first.exit_code == 0, first.output
    request = json.loads((first.out / "summary.json").read_text(encoding="utf-8"))["resume_identity"]["path_request"]
    assert request["radius"] == 2.6
    assert not {"selection", "max_atoms", "min_atoms"} & set(request)

    assert _resume(tmp_path, monkeypatch, []).exit_code != 0
    assert _resume(tmp_path, monkeypatch, ["--selection", "radius"]).exit_code == 0


@pytest.mark.parametrize("extra", [["--dry-run"], []], ids=["dry-run", "run"])
def test_all_reports_centers_above_the_atom_limit_as_a_usage_error(tmp_path, monkeypatch, extra):
    result = _run(tmp_path, monkeypatch, ["--tsopt", "--selection", "rule", "--max", "1", *extra])
    assert result.exit_code == 2
    assert result.output.splitlines()[-1] == (
        "Error: The centers and --selected-resn alone give 2 atoms, more than --max-atoms 1.")
