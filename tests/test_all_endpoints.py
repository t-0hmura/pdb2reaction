import json
import re

import pytest

import test_all_root_summary_golden as golden
from test_all_root_summary_golden import (
    PipelineStubs, Scenario, all_workflow, coords, frame_of, invoke, read_first_coords,
)


_COLUMNS = ("group_PDB id type_symbol label_atom_id label_alt_id label_comp_id label_asym_id label_entity_id "
            "label_seq_id pdbx_PDB_ins_code Cartn_x Cartn_y Cartn_z auth_seq_id auth_comp_id auth_asym_id "
            "auth_atom_id").split()


def _cif(path, positions):
    rows = [f"HETATM {i} {name[0]} {name} . MOL A 1 . ? {x:.3f} {y:.3f} {z:.3f} 1 MOL A {name}"
            for i, (name, (x, y, z)) in enumerate(zip(("C1", "O1"), positions), 1)]
    header = ["data_x", "loop_", *(f"_atom_site.{column}" for column in _COLUMNS)]
    path.write_text("\n".join([*header, *rows, "#"]) + "\n", encoding="utf-8")
    return path


def _first_x(path):
    """x of the first atom of a structure file."""
    lines = path.read_text(encoding="utf-8").splitlines()
    if path.suffix == ".xyz":
        return float(lines[2].split()[1])
    row = next(line for line in lines if line.startswith("HETATM"))
    if path.suffix == ".pdb":
        return float(row[30:38])
    return float(next(value for value in row.split() if re.fullmatch(r"-?\d+\.\d{3,}", value)))


def _reverse_the_order(stubs, geom, mode, out, tag, *, dump, outcome):
    """Endpoint optimization that takes the lower IRC end above the other one."""
    if frame_of(geom.cart_coords.reshape(-1, 3) * all_workflow.BOHR2ANG) == 0:
        geom.cart_coords = (all_workflow.np.asarray(coords(4)) / all_workflow.BOHR2ANG).ravel()
    stubs.endpoint_opt = None
    try:
        return stubs.optimize_endpoint(geom, mode, out, tag, dump=dump, outcome=outcome)
    finally:
        stubs.endpoint_opt = _reverse_the_order


def test_ts_only_assigns_converged_endpoints_by_optimized_energy(tmp_path, monkeypatch):
    run = invoke(tmp_path, monkeypatch, Scenario("order", (1,), ["--tsopt"]),
                 endpoint_opt=_reverse_the_order)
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


def test_every_format_of_the_irc_ends_follows_the_optimized_order(tmp_path, monkeypatch):
    monkeypatch.setattr(golden, "inputs_for",
                        lambda path, frames: [_cif(path / f"input{k}.cif", coords(k)) for k in frames])
    run = invoke(tmp_path, monkeypatch, Scenario("cif", (1,), ["--tsopt"]), endpoint_opt=_reverse_the_order)
    assert run.exit_code == 0, run.output
    structures = run.out / "segments" / "seg_01" / "structures"
    for role in ("reactant_irc", "product_irc"):
        values = {suffix: _first_x(structures / f"{role}{suffix}") for suffix in (".xyz", ".pdb", ".cif")}
        assert len(set(values.values())) == 1, values
    assert _first_x(structures / "reactant_irc.cif") != _first_x(structures / "product_irc.cif")


def test_a_failed_endpoint_does_not_deny_the_ts(tmp_path, monkeypatch):
    run = invoke(tmp_path, monkeypatch, Scenario("ts", (0, 2), ["--tsopt"], endpoint_failure="seg_01"))
    line = next(line for line in run.output.splitlines() if "Highest local barrier" in line)
    assert line.endswith("method MEP; estimate from the path)")


def test_resume_without_a_center_ignores_how_residues_are_chosen(tmp_path, monkeypatch):
    run = invoke(tmp_path, monkeypatch, Scenario(
        "resume", (0, 2), ["--tsopt", "--resume-segment", "1"], resume_from=["--tsopt", "--selection", "radius"],
    ))
    assert run.exit_code == 0, run.output
