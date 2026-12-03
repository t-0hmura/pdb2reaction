"""Regression tests for the documentation command validator."""

from __future__ import annotations

import importlib.util
import subprocess
from pathlib import Path

import pytest
from _repo_files import require_repo_files


def _load_smoke_module():
    require_repo_files(".github/scripts/smoke_docs_commands.py")
    path = Path(__file__).parents[1] / ".github" / "scripts" / "smoke_docs_commands.py"
    spec = importlib.util.spec_from_file_location("smoke_docs_commands", path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_placeholder_command_options_are_validated() -> None:
    smoke = _load_smoke_module()
    smoke._validate_option_names(
        ["pdb2reaction opt -i <input.pdb> -q <charge> --dry-run"]
    )


def test_invalid_standalone_option_is_rejected() -> None:
    smoke = _load_smoke_module()
    with pytest.raises(RuntimeError, match="--definitely-not-an-option"):
        smoke._validate_option_names(
            ["pdb2reaction opt -i <input.pdb> --definitely-not-an-option"]
        )


def test_custom_xyz_examples_are_fenced_and_supply_charge_spin() -> None:
    smoke = _load_smoke_module()
    commands = smoke._extract_docs_commands()
    custom = [cmd for cmd in commands if "--calc-file my_calc.py" in cmd]

    assert custom
    for command in custom:
        assert "-q 0" in command
        assert "-m 1" in command


def test_dynamic_smoke_excludes_usage_synopses() -> None:
    smoke = _load_smoke_module()

    selected = smoke._select_executable_all_commands(
        [
            "pdb2reaction all [OPTIONS]...",
            "pdb2reaction all -i R.pdb P.pdb --resume-segment 2 --out-dir prior",
            "pdb2reaction all -i R.pdb P.pdb -c LIG --dry-run",
        ]
    )

    assert selected == ["pdb2reaction all -i R.pdb P.pdb -c LIG --dry-run"]


def test_dynamic_smoke_preserves_all_input_mode(tmp_path: Path) -> None:
    smoke = _load_smoke_module()
    fixture = smoke._prepare_fixture_files(tmp_path)

    endpoint = smoke._sanitize_all_args(
        ["all", "-i", "R.pdb", "P.pdb", "-c", "LIG"], fixture
    )
    staged_scan = smoke._sanitize_all_args(
        [
            "all",
            "-i",
            "R.pdb",
            "-c",
            "LIG",
            "--scan-lists",
            "[(1, 2, 1.5)]",
        ],
        fixture,
    )

    endpoint_i = endpoint.index("-i")
    assert endpoint[endpoint_i + 1 : endpoint_i + 3] == [
        str(fixture["r_pdb"]),
        str(fixture["p_pdb"]),
    ]
    scan_i = staged_scan.index("-i")
    assert staged_scan[scan_i + 1] == str(fixture["r_pdb"])
    assert staged_scan[scan_i + 2] == "-c"
    assert staged_scan[staged_scan.index("--scan-lists") + 1] == "[(1,2,1.5)]"


@pytest.mark.parametrize(
    ("inputs", "extensions"),
    [
        (["TS.pdb"], [".pdb"]),
        (["R.xyz", "P.xyz"], [".xyz", ".xyz"]),
        (["R.cif", "I.mmcif", "P.cif"], [".cif", ".mmcif", ".cif"]),
    ],
)
def test_dynamic_smoke_preserves_count_and_structure_formats(tmp_path, inputs, extensions):
    smoke = _load_smoke_module()
    fixture = smoke._prepare_fixture_files(tmp_path)
    args = smoke._sanitize_all_args(["all", "-i", *inputs, "--tsopt"], fixture)

    start = args.index("-i") + 1
    stop = next(i for i in range(start, len(args)) if args[i].startswith("-"))
    paths = [Path(value) for value in args[start:stop]]
    assert [path.suffix for path in paths] == extensions
    assert len(set(paths)) == len(extensions)
    assert all(path.is_file() for path in paths)


def test_dynamic_smoke_rejects_an_unexpected_plan(monkeypatch):
    smoke = _load_smoke_module()

    def run(*args, **kwargs):
        return subprocess.CompletedProcess(args, 0, "[all] Planned stages: path_opt.\n", "")

    monkeypatch.setattr(smoke.subprocess, "run", run)
    with pytest.raises(RuntimeError, match="expected ts-only"):
        smoke._run_all_dry_run_smoke([f"{smoke.TOOL_NAME} all -i TS.pdb --tsopt"])


def test_dynamic_smoke_runs_identical_sanitized_arguments_once(monkeypatch):
    smoke = _load_smoke_module()
    dry_runs = []

    def run(args, **kwargs):
        if "--dry-run" in args:
            dry_runs.append(args)
        return subprocess.CompletedProcess(args, 0, "[all] Planned stages: tsopt -> irc.\n", "")

    monkeypatch.setattr(smoke.subprocess, "run", run)
    smoke._run_all_dry_run_smoke(
        [
            "pdb2reaction all -i first.pdb --tsopt",
            "pdb2reaction all -i second.pdb --tsopt",
        ]
    )
    assert len(dry_runs) == 1
