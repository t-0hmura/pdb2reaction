"""CPU regressions for structure I/O and all workflow outputs."""

import json
from pathlib import Path

import click
import pytest
import yaml

from pdb2reaction.core.utils import _iter_plain_xyz_atoms
from pdb2reaction.domain.add_elem_info import assign_elements
from pdb2reaction.io.structure_formats import read_pdb_atom_sites
from pdb2reaction.io.summary import method_references, write_summary_log
from pdb2reaction.io.trj2fig import save_outputs
from pdb2reaction.workflows.extract import load_structure


@pytest.mark.parametrize("method", ["read", "assign"])
def test_residue_overflow_with_unshifted_coordinates(tmp_path, method):
    source = tmp_path / "metal.pdb"
    source.write_text(
        "HETATM    1 ZN    ZN A10000   -123.456  12.345   6.789  1.00 20.00          ZN  \n"
    )
    if method == "assign":
        dest = tmp_path / "assigned.pdb"
        line = source.read_text()
        source.write_text(line[:76] + "  " + line[78:])
        assign_elements(str(source), str(dest), overwrite_elem=True)
        assert dest.read_text().splitlines()[0][76:78] == "Zn"
    else:
        (atom,), nonstandard = read_pdb_atom_sites(source)
        assert nonstandard
        assert (atom.resseq, atom.icode, atom.x, atom.element) == ("10000", "", -123.456, "Zn")


def test_wrapped_water_and_ion_with_shared_residue_number(tmp_path):
    source = tmp_path / "wrapped.pdb"
    rows = [("MG", "MG", 1, "MG")]
    rows.extend(("O", "WAT", number, "O") for number in range(2, 10000))
    rows.extend((name, "WAT", 1, element) for name, element in (
        ("O", "O"), ("H1", "H"), ("H2", "H"),
    ))
    source.write_text("".join(
        f"ATOM  {serial:5d} {name:>4} {resname:>3}  {number:4d}    "
        f"{0:8.3f}{0:8.3f}{0:8.3f}  1.00  0.00          {element:>2}\n"
        for serial, (name, resname, number, element) in enumerate(rows, 1)
    ) + "END\n")
    structure = load_structure(str(source), "wrapped")
    assert sum(1 for _ in structure.get_atoms()) == len(rows)
    assert [residue.resname for residue in structure.get_residues()][-1] == "WAT"


def test_plain_xyz_skips_blank_frame_separators(tmp_path):
    trajectory = tmp_path / "frames.xyz"
    trajectory.write_text("1\n\nH 0 0 0\n\n \t\n1\nframe 2\nH 1 0 0\n \t\n\n")
    assert [atoms.positions[0, 0] for atoms in _iter_plain_xyz_atoms(trajectory)] == [0, 1]


@pytest.mark.parametrize("ending,error", [
    ("oops\n", "Malformed XYZ header in frame 2"),
    ("2\n\nH 1 0 0\n", "Incomplete XYZ frame 2"),
])
def test_plain_xyz_still_rejects_invalid_frames(tmp_path, ending, error):
    trajectory = tmp_path / "bad.xyz"
    trajectory.write_text("1\n\nH 0 0 0\n" + ending)
    with pytest.raises(ValueError, match=error):
        list(_iter_plain_xyz_atoms(trajectory))


def test_overview_includes_later_intermediate_in_reaction_order(tmp_path):
    log = tmp_path / "summary.log"
    write_summary_log(log, {
        "energy_diagrams": [
            {"name": "energy_diagram_MEP", "labels": ["R", "TS1", "IM1_1", "TS2", "P"],
             "energies_kcal": [0, 5, 2, 6, 1]},
            {"name": "energy_diagram_MLIP_all", "labels": ["R", "TS1", "IM1_1", "IM1_2", "TS2", "P"],
             "energies_kcal": [0, 4, 2, -1, 6, 1]},
        ],
    })
    assert any(
        line.split() == ["State", "R", "TS1", "IM1_1", "IM1_2", "TS2", "P"]
        for line in log.read_text().splitlines()
    )


@pytest.mark.parametrize("payload,expected", [
    ({"mlip_backend": "dft", "dft_settings": {"engine": "cpu"}}, {"PySCF"}),
    ({"mlip_backend": "uma", "post_segments": [{"dft": {"settings": {"engine": "gpu"}}}]},
     {"PySCF", "GPU4PySCF"}),
])
def test_dft_citations_follow_the_executed_engine(payload, expected):
    methods = {entry["method"] for entry in method_references(payload)}
    assert methods & {"PySCF", "GPU4PySCF"} == expected


@pytest.mark.parametrize("suffix", [".csv", ".html"])
def test_trj2fig_creates_nested_parent(tmp_path, suffix):
    class Figure:
        def write_html(self, path):
            path.write_text("<html></html>")

    out = tmp_path / "plots" / "energy" / ("trajectory" + suffix)
    save_outputs([out], lambda _kind: Figure(), [-1.0], [0.0], "kcal", True)
    assert out.read_text()


@pytest.mark.parametrize("existing", [False, True])
def test_failed_all_writes_current_error_summary(tmp_path, monkeypatch, existing):
    from test_all_root_summary_golden import PipelineStubs, Scenario, invoke

    out = tmp_path / "out"
    summary_path = out / "summary.json"
    before_failure = []
    if existing:
        out.mkdir()
        summary_path.write_text(json.dumps({
            "run_id": "old-run", "status": "completed", "scientific_status": "success",
        }))

    def fail(self, stage, *_args, **_kwargs):
        assert stage == "path-opt"
        if summary_path.exists():
            before_failure.append(json.loads(summary_path.read_text()))
        raise click.ClickException("fixture path failed")

    monkeypatch.setattr(PipelineStubs, "child", fail)
    run = invoke(tmp_path, monkeypatch, Scenario("failure", (0, 2), []))
    assert run.exit_code == 1, run.output
    summary = json.loads((out / "summary.json").read_text())
    assert (summary["execution_status"], summary["scientific_status"]) == ("failed", "failed")
    assert summary["run_id"] != "old-run"
    assert summary["error_type"] == "ClickException"
    assert "fixture path failed" in summary["error"]
    assert before_failure == [{"status": "running", "run_id": summary["run_id"]}]


def test_all_publishes_prefixed_irc_trajectory(tmp_path, monkeypatch):
    from test_all_root_summary_golden import PipelineStubs, Scenario, invoke, option_value

    config = tmp_path / "all.yaml"
    config.write_text("irc:\n  prefix: custom\n")
    original = PipelineStubs._irc

    def prefixed(self, out, args):
        original(self, out, args)
        prefix = yaml.safe_load(Path(option_value(args, "--config")).read_text())["irc"]["prefix"]
        path = out / f"{prefix}_finished_irc_trj.xyz"
        (out / "finished_irc_trj.xyz").rename(path)
        result = out / "result.json"
        payload = json.loads(result.read_text())
        payload["files"]["finished_irc"] = path.name
        result.write_text(json.dumps(payload))

    monkeypatch.setattr(PipelineStubs, "_irc", prefixed)
    run = invoke(tmp_path, monkeypatch, Scenario("prefix", (0, 2), ["--tsopt"]),
                 extra=["--config", str(config)])
    assert run.exit_code == 0, run.output
    summary = json.loads((run.out / "summary.json").read_text())
    assert "segments/seg_01/irc/custom_finished_irc_trj.xyz" in summary["current_output_paths"]


def test_refine_path_resume_republishes_segment_trajectory(tmp_path, monkeypatch):
    from test_all_root_summary_golden import SEGMENT_1, SEGMENT_2, Scenario, invoke

    scenario = Scenario("resume_refined", (0, 2), ["--refine-path", "--tsopt"],
                        path_search_segments=[SEGMENT_1, SEGMENT_2])
    first = invoke(tmp_path, monkeypatch, scenario)
    assert first.exit_code == 0, first.output
    relative = "segments/seg_02/mep_trj.xyz"
    expected = (first.out / relative).read_bytes()
    resumed = invoke(tmp_path, monkeypatch, scenario, extra=["--resume-segment", "2"])
    assert resumed.exit_code == 0, resumed.output
    assert (resumed.out / relative).read_bytes() == expected
    assert relative in json.loads((resumed.out / "summary.json").read_text())["current_output_paths"]


@pytest.mark.parametrize("model,method,doi", [
    ("alpb", "ALPB", "10.1021/acs.jctc.1c00471"),
    ("cpcmx", "CPCM-X", "10.1021/acs.jpca.3c04382"),
])
def test_xtb_solvent_model_is_cited(model, method, doi):
    solvated = {"mlip_backend": "uma", "solvation_correction": {"method": model, "solvent": "water"}}
    assert (method, doi) in {
        (reference["method"], reference["doi"]) for reference in method_references(solvated)
    }


def test_all_cites_effective_xtb_solvent_model(tmp_path, monkeypatch):
    from test_all_root_summary_golden import Scenario, invoke

    run = invoke(tmp_path, monkeypatch, Scenario("alpb", (0, 2), ["--solvent", "water"]))
    assert run.exit_code == 0, run.output
    summary = json.loads((run.out / "summary.json").read_text())
    assert "ALPB" in {ref["method"] for ref in summary["references"]}
    assert "ALPB:" in (run.out / "summary.log").read_text()
    assert "ALPB:" in run.output
    assert "solvation_correction" not in summary
