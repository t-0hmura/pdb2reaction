"""CPU regressions for structure preparation and extraction."""

import os
from concurrent.futures import ThreadPoolExecutor
from threading import Event, current_thread

import numpy as np
import pytest
from click import ClickException, UsageError
from click.testing import CliRunner

from pdb2reaction.cli import cli
from pdb2reaction.domain.bond_summary import _load_geom
from pdb2reaction.workflows import extract


def _atom(serial, name, x, *, residue="LIG", element="C"):
    return (
        f"HETATM{serial:5d} {name:^4s} {residue:>3s} A   1    "
        f"{x:8.3f}{0:8.3f}{0:8.3f}  1.00  0.00          {element:>2s}\n"
    )


@pytest.mark.parametrize(
    ("route", "expected_bohr"),
    [("", None), ("Units=Ang", None), ("Units=Bohr", 1.4), ("uNiTs(AU)", 1.4),
     ("Units = ( Bohrs, Deg )", 1.4), ("Units(Rad,Angstrom)", None)],
)
def test_gaussian_cartesian_units(tmp_path, route, expected_bohr):
    from pysisyphus.constants import ANG2BOHR

    gjf = tmp_path / "coords.gjf"
    gjf.write_text(
        f"# HF/STO-3G\n{route or 'NoSymm'}\n\nTitle Units=ignored\n\n"
        "0 1\nH 0 0 0\nH 0 0 1.4\n\n"
    )
    assert _load_geom(str(gjf)).coords3d[1, 2] == pytest.approx(
        1.4 * ANG2BOHR if expected_bohr is None else expected_bohr
    )


def test_gaussian_rejects_unknown_cartesian_units(tmp_path):
    gjf = tmp_path / "coords.gjf"
    gjf.write_text("# HF/STO-3G Units=Nanometers\n\nTitle\n\n0 1\nH 0 0 0\n\n")
    with pytest.raises(ValueError, match="Unsupported Gaussian Units"):
        _load_geom(str(gjf))


def test_parallel_extract_residue_charges_are_local(tmp_path, monkeypatch):
    source = tmp_path / "input.pdb"
    source.write_text(_atom(1, "C1", 1.0, residue="ZZZ") + "END\n")
    select = extract.select_residues
    first_entered, second_entered, first_done = Event(), Event(), Event()

    def synchronized_select(*args, **kwargs):
        if current_thread().name.startswith("first"):
            first_entered.set()
            assert second_entered.wait(5)
        else:
            second_entered.set()
            assert first_done.wait(5)
        return select(*args, **kwargs)

    def charge(name, value):
        result = extract.extract_api(
            [str(source)], "ZZZ", [str(tmp_path / f"{name}.pdb")],
            modified_residue=f"ZZZ:{value}", add_linkh=False,
        )
        return result["charge_summary"]["total_charge"]

    monkeypatch.setattr(extract, "select_residues", synchronized_select)
    # Isolate the baseline leak from the rest of the suite.
    from pdb2reaction.io import charge as charge_mod

    table = extract.AMINO_ACIDS.copy()
    monkeypatch.setattr(extract, "AMINO_ACIDS", table)
    monkeypatch.setattr(charge_mod, "AMINO_ACIDS", table)
    with ThreadPoolExecutor(1, thread_name_prefix="first") as first, ThreadPoolExecutor(
        1, thread_name_prefix="second"
    ) as second:
        first_task = first.submit(charge, "first", 1)
        assert first_entered.wait(5)
        second_task = second.submit(charge, "second", 2)
        try:
            first_charge = first_task.result(timeout=8)
        finally:
            first_done.set()
        second_charge = second_task.result(timeout=8)

    assert (first_charge, second_charge, extract.AMINO_ACIDS.get("ZZZ")) == (1, 2, None)


@pytest.mark.parametrize("input_count", [1, 2])
def test_bad_extract_charge_preserves_outputs(tmp_path, input_count):
    sources = [tmp_path / f"input{i}.pdb" for i in range(input_count)]
    outputs = [tmp_path / f"out{i}.pdb" for i in range(input_count)]
    for source in sources:
        source.write_text(_atom(1, "C1", 1.0) + "END\n")
    for output in outputs:
        output.write_bytes(b"previous PDB\n")
        output.with_suffix(".cif").write_bytes(b"previous CIF\n")

    args = ["extract", "-c", "LIG", "-l", "LIG:bad"]
    for source in sources:
        args.extend(["-i", str(source)])
    for output in outputs:
        args.extend(["-o", str(output)])
    result = CliRunner().invoke(cli, args)
    assert result.exit_code == 2, result.output
    for output in outputs:
        assert output.read_bytes() == b"previous PDB\n"
        assert output.with_suffix(".cif").read_bytes() == b"previous CIF\n"


@pytest.mark.parametrize("alias", ["same", "symlink", "hardlink"])
@pytest.mark.parametrize("protected", ["input", "center"])
def test_extract_rejects_output_aliases(tmp_path, alias, protected):
    content = _atom(1, "C1", 1.0) + "END\n"
    source = tmp_path / "input.pdb"
    source.write_text(content)
    center = tmp_path / "center.pdb"
    center.write_text(content)
    original = source if protected == "input" else center
    destination = tmp_path / "out.pdb"
    if alias == "same":
        destination = original
    elif alias == "symlink":
        destination.symlink_to(original)
    else:
        os.link(original, destination)

    args = ["-i", str(source), "-c", str(center), "-o", str(destination)]
    result = CliRunner().invoke(cli, ["extract", *args])
    assert result.exit_code == 2
    assert "aliases extract output" in result.output
    with pytest.raises(UsageError, match="aliases extract output"):
        extract.extract_api([str(source)], str(center), [str(destination)])
    assert original.read_text() == content


def test_extract_protects_cif_companion_input(tmp_path):
    from pdb2reaction.io.structure_formats import (
        CoordinateTemplate, read_pdb_atom_sites, write_mmcif_frames,
    )

    source = tmp_path / "input.pdb"
    source.write_text(_atom(1, "C1", 1.0) + "END\n")
    records, _ = read_pdb_atom_sites(source)
    template = CoordinateTemplate(tuple(records), source, "pdb", "center")
    center = tmp_path / "center.cif"
    write_mmcif_frames([np.array([[1., 0., 0.]])], template, center)
    previous = center.read_bytes()

    with pytest.raises(UsageError, match="aliases extract output"):
        extract.extract_api([str(source)], str(center), [str(center.with_suffix(".pdb"))])
    assert center.read_bytes() == previous
    assert not center.with_suffix(".pdb").exists()


def test_gaussian_bohr_output_retains_template_units(tmp_path):
    from pdb2reaction.core.utils import convert_xyz_to_gjf, parse_gjf_template
    from pysisyphus.constants import BOHR2ANG

    template = tmp_path / "in.gjf"
    xyz = tmp_path / "in.xyz"
    output = tmp_path / "out.gjf"
    template.write_text("# HF Units=Bohr\n\nTitle\n\n0 1\nH 0.00000 0.00000 0.00000\n\n")
    xyz.write_text(f"1\n\nH 0 0 {2.5 * BOHR2ANG}\n")
    convert_xyz_to_gjf(xyz, parse_gjf_template(template), output)
    assert "# HF Units=Bohr" in output.read_text()
    assert "2.50000" in output.read_text()


@pytest.mark.parametrize("input_kind", ["xyz", "pdb"])
def test_ref_pdb_rejects_atom_reordering(tmp_path, input_kind):
    from pdb2reaction.core.utils import apply_ref_pdb_override, prepare_input_structure

    source = tmp_path / f"input.{input_kind}"
    ref = tmp_path / "reference.pdb"
    ref.write_text(_atom(1, "C1", 1.0) + _atom(2, "C2", 2.0) + "END\n")
    if input_kind == "xyz":
        source.write_text("2\n\nO 0 0 0\nC 1 0 0\n")
    else:
        source.write_text(_atom(1, "C2", 2.0) + _atom(2, "C1", 1.0) + "END\n")
    with prepare_input_structure(source) as prepared:
        with pytest.raises(ClickException, match="atom-order .* mismatch"):
            apply_ref_pdb_override(prepared, ref)
        assert prepared.source_path == source


def test_all_rejects_wrong_ref_pdb_element_order(tmp_path):
    xyz = tmp_path / "input.xyz"
    xyz.write_text("2\n\nO 0 0 0\nC 1 0 0\n")
    ref = tmp_path / "reference.pdb"
    ref.write_text(_atom(1, "C1", 1.0) + _atom(2, "O1", 2.0, element="O") + "END\n")
    result = CliRunner().invoke(
        cli, ["all", "-i", str(xyz), "--ref-pdb", str(ref), "-q", "0",
              "--tsopt", "--dry-run", "--out-dir", str(tmp_path / "out")],
    )
    assert result.exit_code != 0
    assert "atom-order element mismatch" in result.output
