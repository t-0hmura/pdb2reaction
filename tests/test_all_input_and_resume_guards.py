"""Guards of `all` and its stages against mixed inputs, solvents and segments."""

from __future__ import annotations

import json
import re
from pathlib import Path
from types import SimpleNamespace

import click
import numpy as np
import pytest
import yaml
from click.testing import CliRunner

import test_all_root_summary_golden as golden
from pdb2reaction.core.dft_settings import drop_defaults_given_in_pyscf
from pdb2reaction.workflows import path_search
from pdb2reaction.workflows._segment_resume import retained_energy_diagrams


def _case(tmp_path: Path, indices, paths=None):
    out = tmp_path / "out"
    paths = paths or golden.inputs_for(tmp_path, indices)
    base = ["all", *[token for path in paths for token in ("-i", str(path))], "-q", "0",
            "--out-dir", str(out), "--no-preopt", "--no-freeze-links", "--no-tsopt-from-mep-tan"]
    return out, base, golden.Scenario("guards", indices, [])


def _run(args):
    return CliRunner().invoke(golden.root_cli, args)


def test_inputs_with_one_file_name_and_no_elements_stay_apart(tmp_path, monkeypatch):
    paths = [tmp_path / "r" / "model.pdb", tmp_path / "p" / "model.pdb"]
    for path, frame in zip(paths, (0, 2)):
        golden.write(path, "\n".join(line[:76] for line in golden.pdb_frame(frame).splitlines()) + "\n")
    out, base, scenario = _case(tmp_path, (0, 2), paths)
    stubs = golden.PipelineStubs(tmp_path, scenario)
    stubs.install(monkeypatch)
    child, seen = stubs.child, []

    def capture(stage, command, args, **kwargs):
        if stage.startswith("path"):
            i = args.index("-i")
            seen.append([golden.read_first_coords(Path(p))[0, 0] for p in args[i + 1:i + 3]])
        return child(stage, command, args, **kwargs)

    monkeypatch.setattr(golden.all_workflow, "_run_cli_main", capture)
    result = _run(base)
    assert result.exit_code == 0, result.output
    assert seen and seen[0] == pytest.approx([golden.coords(0)[0][0], golden.coords(2)[0][0]], abs=2e-3)


def test_resume_refuses_another_implicit_solvent(tmp_path, monkeypatch):
    out, base, scenario = _case(tmp_path, (0, 2, 4))
    golden.PipelineStubs(tmp_path, scenario).install(monkeypatch)
    first = _run([*base, "--tsopt"])
    assert first.exit_code == 0, first.output
    changed = _run([*base, "--tsopt", "--resume-segment", "2", "--solvent", "water"])
    assert changed.exit_code == 2 and "calculator_identity changed" in changed.output
    same = _run([*base, "--tsopt", "--resume-segment", "2"])
    assert same.exit_code == 0, same.output


def test_resume_with_newly_requested_dft_reprocesses_segments(tmp_path, monkeypatch):
    out, base, scenario = _case(tmp_path, (0, 2))
    golden.PipelineStubs(tmp_path, scenario).install(monkeypatch)

    first = _run([*base, "--tsopt", "--thermo"])
    assert first.exit_code == 0, first.output
    first_summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert first_summary["scientific_status"] == "success"
    assert "dft" not in first_summary["post_segments"][0]

    resumed = _run([*base, "--tsopt", "--thermo", "--resume", "--dft"])
    assert resumed.exit_code == 0, resumed.output
    assert "resuming post-processing at segment 01" in resumed.output
    resumed_summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert resumed_summary["scientific_status"] == "success"
    assert isinstance(resumed_summary["post_segments"][0].get("dft"), dict)
    assert isinstance(resumed_summary["post_segments"][0].get("gibbs_dft_mlip"), dict)
    assert (out / "energy_diagram_DFT_all.png").is_file()

    # Re-running --resume with the exact same completed stages keeps success.
    again = _run([*base, "--tsopt", "--thermo", "--resume", "--dft"])
    assert again.exit_code == 0, again.output
    again_summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert again_summary["scientific_status"] == "success"
    assert isinstance(again_summary["post_segments"][0].get("dft"), dict)


def test_summary_table_shows_no_value_of_a_single_segment(tmp_path, monkeypatch):
    class Stubs(golden.PipelineStubs):
        def _freq(self, out, args):
            super()._freq(out, args)
            path = out / "thermoanalysis.yaml"
            data = yaml.safe_load(path.read_text())
            data.update(temperature_K=float(golden.option_value(args, "--temperature")), pressure_atm=1.0)
            path.write_text(yaml.safe_dump(data))

    out, base, scenario = _case(tmp_path, (0, 2, 4))
    Stubs(tmp_path, scenario).install(monkeypatch)
    flags = ["--tsopt", "--thermo", "--freq-temperature"]
    assert _run([*base, *flags, "298.15"]).exit_code == 0
    resumed = _run([*base, *flags, "500", "--resume-segment", "2"])
    assert resumed.exit_code == 0, resumed.output
    table = (out / "summary.log").read_text().split("Energy diagram overview table", 1)[1]
    row = next(line for line in table.splitlines() if re.match(r"\s*MLIP ΔG", line))
    # The segments have different temperatures, so no whole-reaction ΔG exists.
    assert not re.search(r"\d\.\d", row), row


@pytest.mark.parametrize("option", ["forward", "backward"])
def test_all_rejects_a_one_sided_irc(tmp_path, option):
    config = tmp_path / "irc.yaml"
    config.write_text(f"irc:\n  {option}: false\n")
    _out, base, _scenario = _case(tmp_path, (0,))
    result = _run([*base, "--tsopt", "--config", str(config), "--dry-run"])
    assert result.exit_code == 2 and f"irc.{option}" in result.output
    allowed = _run([*base, "--config", str(config), "--dry-run", "--no-tsopt"])
    assert "needs both IRC directions" not in allowed.output


@pytest.mark.parametrize("detail", [
    "grids:\n      level: 1\n", "mf:\n      max_cycle: 77\n", "with_solvent:\n      solvent: water\n"])
def test_all_accepts_dft_settings_given_only_in_pyscf_detail(tmp_path, detail):
    config = tmp_path / "dft.yaml"
    config.write_text(f"dft:\n  engine: cpu\n  func_basis: hf/sto-3g\n  pyscf:\n    {detail}")
    _out, base, _scenario = _case(tmp_path, (0,))
    result = _run([*base, "--tsopt", "--dft", "--config", str(config), "--dry-run"])
    assert result.exit_code == 0, result.output


def test_a_pyscf_detail_yields_only_to_a_given_value():
    settings = {"grid_level": 3, "solvent": "none", "max_cycle": 100,
                "pyscf": {"grids": {"level": 1}, "with_solvent": {"solvent": "water"}}}
    kept = drop_defaults_given_in_pyscf(dict(settings), {"grid_level"})
    assert kept["grid_level"] == 3 and kept["max_cycle"] == 100 and "solvent" not in kept


@pytest.mark.parametrize("name", ["energy_diagram_mep", "energy_diagram_MEP"])
def test_resume_keeps_the_mep_diagram_without_an_image(name):
    summary = {"energy_diagrams": [{"name": name}, {"name": "energy_diagram_MLIP"}]}
    assert [d["name"] for d in retained_energy_diagrams(summary, 2)] == [name]


def test_each_input_pair_starts_its_own_kink_count(tmp_path, monkeypatch):
    for i in range(3):
        (tmp_path / f"{i}.xyz").write_text(f"2\n\nH 0 0 0\nH 0 0 {0.8 + 0.2 * i}\n")
    counts = []

    class Stop(Exception):
        pass

    def build(gA, gB, *_args, **kwargs):
        counts.append(kwargs.get("kink_seq_count", 0))
        if len(counts) == 2:
            raise Stop
        kink = path_search.SegmentReport(tag="seg_000_kink", barrier_kcal=None, delta_kcal=0.0,
                                         summary="", kind="kink", converged=True)
        return path_search.CombinedPath(images=[gA, gB], energies=[0.0, 0.0], segments=[kink])

    monkeypatch.setattr(path_search, "_build_multistep_path", build)
    monkeypatch.setattr(path_search, "create_calculator", lambda **_k: SimpleNamespace(
        get_energy=lambda *_a, **_k: {"energy": 0.0}))
    result = CliRunner().invoke(path_search.cli, [
        *(token for i in range(3) for token in ("-i", str(tmp_path / f"{i}.xyz"))), "-q", "0", "--no-preopt",
        "--out-dir", str(tmp_path / "out"), "--no-plot"])
    assert counts == [0, 0], result.output


def test_main_chain_pieces_of_a_pdb2pocket_model_carry_no_charge(tmp_path):
    from pdb2reaction.io.charge import compute_charge_summary
    from Bio.PDB import PDBParser

    atoms = {
        "ASP": ("N", "CA", "C", "O"),
        "LYS": (
            "N", "H", "CA", "HA", "C", "O",
            "CB", "HB2", "HB3", "CG", "HG2", "HG3",
            "CD", "HD2", "HD3", "CE", "HE2", "HE3",
            "NZ", "HZ1", "HZ2", "HZ3",
        ),
        "EU": ("EU",),
    }
    lines, serial = [], 0
    for number, (name, names) in enumerate(atoms.items(), 1):
        for atom in names:
            serial += 1
            record = "HETATM" if name == "EU" else "ATOM  "
            lines.append(f"{record}{serial:5d} {atom:<4s} {name:>3s} A{number:4d}    "
                         f"{serial * 1.5:8.3f}{number * 5.0:8.3f}{0.0:8.3f}  1.00  0.00          {atom[:2] if name == 'EU' else atom[0]:>2s}\n")
    path = tmp_path / "model.pdb"
    path.write_text("".join(lines) + "END\n")
    structure = PDBParser(QUIET=True).get_structure("m", str(path))
    ids = {res.get_full_id() for res in structure.get_residues()}
    summary = compute_charge_summary(structure, ids, set())
    assert summary["protein_charge"] == 1.0  # LYS; ASP has no side chain
    assert summary["ion_total_charge"] == 2.0


def test_dmf_rejects_endpoints_with_another_atom_order(tmp_path):
    pytest.importorskip("cyipopt")
    pytest.importorskip("dmf")
    from pdb2reaction.workflows import path_opt
    from pysisyphus.helpers import geom_loader

    for name, order in (("r", "OC"), ("p", "CO")):
        (tmp_path / f"{name}.xyz").write_text(f"2\n\n{order[0]} 0 0 0\n{order[1]} 0 0 1.2\n")
    geoms = [geom_loader(tmp_path / f"{n}.xyz") for n in "rp"]
    with pytest.raises(click.ClickException, match="different order"):
        path_opt._run_dmf_mep(geoms, {"charge": 0, "spin": 1}, tmp_path, None, 3, [])
