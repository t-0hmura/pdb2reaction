"""Unit tests for pdb2reaction.workflows.extract helpers and the charge/residue-data modules it re-exports."""

from __future__ import annotations

import pytest


def _atom_line(serial, atom, resname, resseq, x, element, record="ATOM", y=0.0):
    return (
        f"{record:<6}{serial:>5} {atom:<4} {resname:>3} A{resseq:>4}    "
        f"{x:>8.3f}{y:>8.3f}{0.0:>8.3f}{1.00:>6.2f}{20.00:>6.2f}"
        f"          {element:>2}\n"
    )


def _linear_peptide_pdb():
    names = {112: "CYS", 113: "THR", 114: "ASP"}
    sidechains = {
        "ALA": (
            ("CB", "C", 1.45, 1.50, 0.0),
            ("HB1", "H", 1.45, 2.55, 0.0),
            ("HB2", "H", 0.55, 1.50, 0.6),
            ("HB3", "H", 2.35, 1.50, -0.6),
        ),
        "CYS": (
            ("CB", "C", 1.45, 1.50, 0.0),
            ("HB2", "H", 0.55, 1.50, 0.6),
            ("HB3", "H", 2.35, 1.50, -0.6),
            ("SG", "S", 1.45, 3.30, 0.0),
            ("HG", "H", 1.45, 4.60, 0.0),
        ),
        "THR": (
            ("CB", "C", 1.45, 1.50, 0.0),
            ("HB", "H", 0.55, 1.50, 0.6),
            ("OG1", "O", 1.45, 2.90, 0.0),
            ("HG1", "H", 1.45, 3.85, 0.0),
            ("CG2", "C", 2.55, 2.20, 0.6),
            ("HG21", "H", 2.55, 3.25, 0.6),
            ("HG22", "H", 3.45, 2.20, 1.1),
            ("HG23", "H", 2.55, 1.70, 1.5),
        ),
        "ASP": (
            ("CB", "C", 1.45, 1.50, 0.0),
            ("HB2", "H", 0.55, 1.50, 0.6),
            ("HB3", "H", 2.35, 1.50, -0.6),
            ("CG", "C", 1.45, 3.00, 0.0),
            ("OD1", "O", 0.50, 3.80, 0.0),
            ("OD2", "O", 2.40, 3.80, 0.0),
        ),
    }
    lines = []
    serial = 1
    for offset, resseq in enumerate(range(108, 119)):
        base = offset * 4.2
        rn = names.get(resseq, "ALA")
        backbone = (
            ("N", "N", base, 0.0, 0.0),
            ("H", "H", base, -1.0, 0.0),
            ("CA", "C", base + 1.45, 0.0, 0.0),
            ("HA", "H", base + 1.45, -1.0, 0.0),
            ("C", "C", base + 2.90, 0.0, 0.0),
            ("O", "O", base + 3.50, 0.8, 0.0),
        )
        for atom, element, x, y, _z in (*backbone, *((a, e, base + dx, dy, dz) for a, e, dx, dy, dz in sidechains[rn])):
            lines.append(
                _atom_line(serial, atom, rn, resseq, x, element, y=y)
            )
            serial += 1
    lines.append(_atom_line(serial, "C1", "PRD", 200, 100.0, "C", "HETATM"))
    return "".join(lines) + "TER\nEND\n"


def _residue_atoms(path):
    from Bio import PDB

    structure = PDB.PDBParser(QUIET=True).get_structure("model", path)
    return {
        residue.id[1]: {atom.get_name() for atom in residue}
        for residue in structure.get_residues()
        if residue.get_parent().id == "A"
    }


@pytest.mark.parametrize("n_inputs", [1, 2])
def test_amino_acid_centers_preserve_contiguous_peptide(tmp_path, n_inputs):
    from pdb2reaction.workflows.extract import extract_api

    sources = [tmp_path / f"state_{index}.pdb" for index in range(n_inputs)]
    outputs = [tmp_path / f"model_{index}.pdb" for index in range(n_inputs)]
    for source in sources:
        source.write_text(_linear_peptide_pdb(), encoding="utf-8")

    result = extract_api(
        [str(path) for path in sources],
        center="A:PRD,A:CYS:112,A:ASP:114",
        output=[str(path) for path in outputs],
        radius=2.6,
    )

    for output in outputs:
        atoms = _residue_atoms(output)
        for resseq in range(111, 116):
            assert {"N", "CA", "C"} <= atoms[resseq]
        assert "N" not in atoms[110]
        assert "C" not in atoms[116]
    assert result["n_link_hydrogens"] == 2


@pytest.mark.parametrize("exclude_backbone", [False, True])
def test_zero_radius_cuts_isolated_amino_acid_center_like_other_residues(
    tmp_path, exclude_backbone
):
    from pdb2reaction.workflows.extract import extract_api

    source = tmp_path / "complex.pdb"
    output = tmp_path / "model.pdb"
    source.write_text(_linear_peptide_pdb(), encoding="utf-8")
    result = extract_api(
        [str(source)], center="A:CYS:112", output=[str(output)],
        radius=0.0, exclude_backbone=exclude_backbone,
    )

    atoms = _residue_atoms(output)
    assert set(atoms) == {112}
    assert atoms[112] == {"CB", "HB2", "HB3", "SG", "HG"}
    assert result["n_link_hydrogens"] == 1
    assert result["uncapped_boundaries"] == []


@pytest.mark.parametrize("add_linkh", [True, False])
@pytest.mark.parametrize(
    ("kept_element", "other_element", "expect_warning"),
    [("N", "C", True), ("C", "N", False), ("C", "C", False), ("N", "ZN", False)],
)
def test_model_boundary_warns_for_covalent_cut_without_cap_position(
    tmp_path, capsys, kept_element, other_element, expect_warning, add_linkh
):
    from pdb2reaction.workflows.extract import extract_api

    source = tmp_path / "complex.pdb"
    source.write_text(
        _atom_line(1, kept_element, "ONE", 1, 0.0, kept_element, "HETATM")
        + _atom_line(2, other_element, "TWO", 2, 1.4, other_element, "HETATM")
        + "END\n",
        encoding="utf-8",
    )
    result = extract_api(
        [str(source)],
        center="A:ONE:1",
        output=[str(tmp_path / "model.pdb")],
        radius=0.0,
        add_linkh=add_linkh,
    )

    warning = capsys.readouterr().err
    assert ("without a cap hydrogen" in warning) is expect_warning
    assert len(result["uncapped_boundaries"]) == int(expect_warning)
    assert result["n_link_hydrogens"] == int(add_linkh and kept_element == "C")
    if expect_warning:
        assert result["uncapped_boundaries"][0]["kept"] == f"A:ONE:1:{kept_element}"


class TestFormatEchoMessage:
    def test_no_args(self):
        from pdb2reaction.workflows.extract import _format_echo_message

        assert _format_echo_message("hello") == "hello"

    def test_with_args(self):
        from pdb2reaction.workflows.extract import _format_echo_message

        assert _format_echo_message("value=%d", 42) == "value=42"

    def test_format_error_fallback(self):
        from pdb2reaction.workflows.extract import _format_echo_message

        # Wrong format specifier should fall back gracefully
        result = _format_echo_message("value=%d", "not_a_number")
        assert isinstance(result, str)


class TestParseResTokens:
    def test_single_resseq(self):
        from pdb2reaction.workflows.extract import _parse_res_tokens

        result = _parse_res_tokens("123")
        assert len(result) == 1
        chain, resseq, icode = result[0]
        assert resseq == 123

    def test_chain_resseq(self):
        from pdb2reaction.workflows.extract import _parse_res_tokens

        result = _parse_res_tokens("A:123")
        assert len(result) == 1
        chain, resseq, icode = result[0]
        assert chain == "A"
        assert resseq == 123

    def test_chain_resseq_icode(self):
        from pdb2reaction.workflows.extract import _parse_res_tokens

        result = _parse_res_tokens("A:123A")
        assert len(result) == 1
        chain, resseq, icode = result[0]
        assert chain == "A"
        assert resseq == 123
        assert icode == "A"

    def test_multiple(self):
        from pdb2reaction.workflows.extract import _parse_res_tokens

        result = _parse_res_tokens("A:10,B:20")
        assert len(result) == 2

    def test_negative_resseq(self):
        from pdb2reaction.workflows.extract import _parse_res_tokens

        assert _parse_res_tokens("A:-2") == [("A", -2, None)]


def test_chain_resname_selector_limits_repeated_ligands_to_requested_chain():
    import io
    from Bio import PDB
    from pdb2reaction.workflows.extract import resolve_substrate_residues

    pdb_text = (
        "HETATM    1  C1  SAM A  10       0.000   0.000   0.000  1.00  0.00           C\n"
        "HETATM    2  C1  SAM A  20       1.000   0.000   0.000  1.00  0.00           C\n"
        "HETATM    3  C1  SAM B  10       2.000   0.000   0.000  1.00  0.00           C\n"
        "END\n"
    )
    structure = PDB.PDBParser(QUIET=True).get_structure("repeated", io.StringIO(pdb_text))

    chain_matches = resolve_substrate_residues(structure, "A:SAM")
    assert [residue.id[1] for residue in chain_matches] == [10, 20]
    exact_match = resolve_substrate_residues(structure, "A:SAM:20")
    assert len(exact_match) == 1
    assert exact_match[0].get_parent().id == "A"
    assert exact_match[0].id[1] == 20


def test_chain_resname_parser_accepts_ccd_and_negative_ids():
    from pdb2reaction.workflows.extract import _parse_chain_resname_tokens

    assert _parse_chain_resname_tokens("A:1AB:-2C") == [("A", "1AB", -2, "C")]


def test_valid_selector_not_found_error_is_not_reinterpreted_as_resname():
    import io

    import pytest
    from Bio import PDB
    from pdb2reaction.workflows.extract import resolve_substrate_residues

    pdb_text = (
        "HETATM    1  C1  SAM A  10       0.000   0.000   0.000  1.00  0.00           C\n"
        "END\n"
    )
    structure = PDB.PDBParser(QUIET=True).get_structure("single", io.StringIO(pdb_text))

    with pytest.raises(ValueError, match="A:999"):
        resolve_substrate_residues(structure, "A:999")
    with pytest.raises(ValueError, match="A:SAM:999"):
        resolve_substrate_residues(structure, "A:SAM:999")


class TestMaxSerialFromPdbText:
    def test_basic(self):
        from pdb2reaction.workflows.extract import _max_serial_from_pdb_text

        pdb_text = (
            "ATOM      1  N   ALA A   1       1.000   2.000   3.000  1.00  0.00           N\n"
            "ATOM     42  CA  ALA A   1       4.000   5.000   6.000  1.00  0.00           C\n"
        )
        assert _max_serial_from_pdb_text(pdb_text) == 42

    def test_empty(self):
        from pdb2reaction.workflows.extract import _max_serial_from_pdb_text

        assert _max_serial_from_pdb_text("") == 0


class TestStripTrailingEND:
    def test_strips_end(self):
        from pdb2reaction.workflows.extract import _strip_trailing_END

        text = "ATOM      1  N   ALA A   1\nEND\n"
        result = _strip_trailing_END(text)
        assert "END" not in result.split("\n")[-1] or result.strip().endswith("ALA A   1")

    def test_no_end(self):
        from pdb2reaction.workflows.extract import _strip_trailing_END

        text = "ATOM      1  N   ALA A   1\n"
        result = _strip_trailing_END(text)
        assert result == text


class TestParseLigandChargeOption:
    def test_none(self):
        from pdb2reaction.workflows.extract import _parse_ligand_charge_option

        total, mapping = _parse_ligand_charge_option(None)
        assert total is None
        assert mapping is None

    def test_numeric_int(self):
        from pdb2reaction.workflows.extract import _parse_ligand_charge_option

        total, mapping = _parse_ligand_charge_option(-3)
        assert total == -3.0
        assert mapping is None

    def test_numeric_string(self):
        from pdb2reaction.workflows.extract import _parse_ligand_charge_option

        total, mapping = _parse_ligand_charge_option("-3")
        assert total == -3.0
        assert mapping is None

    def test_mapping_string(self):
        from pdb2reaction.workflows.extract import _parse_ligand_charge_option

        total, mapping = _parse_ligand_charge_option("GPP:-3,SAM:1")
        assert total is None
        assert mapping == {"GPP": -3.0, "SAM": 1.0}

    def test_dict_input(self):
        from pdb2reaction.workflows.extract import _parse_ligand_charge_option

        total, mapping = _parse_ligand_charge_option({"GPP": -3, "SAM": 1})
        assert total is None
        assert mapping == {"GPP": -3.0, "SAM": 1.0}


class TestFormatLinkHBlock:
    def test_basic(self):
        from pdb2reaction.workflows.extract import _format_linkH_block

        coords = [(1.0, 2.0, 3.0), (4.0, 5.0, 6.0)]
        result = _format_linkH_block(coords, start_serial=100)
        lines = [l for l in result.strip().split("\n") if l.strip()]
        assert len(lines) == 2
        assert "HETATM" in lines[0]
        # start_serial=100 means first atom gets serial 101
        assert "101" in lines[0] or " 101" in lines[0]


class TestIonDictCaseFolding:
    """Regression test: lookup in compute_charge_summary is `rn = res.get_resname().upper()`,
    so any mixed-case ION key is unreachable and silently produces charge 0."""

    def test_all_keys_uppercase(self):
        from pdb2reaction.workflows.extract import ION

        non_upper = [k for k in ION if k != k.upper()]
        assert non_upper == [], (
            f"ION dict must use only uppercase keys (case-folded lookup); "
            f"found mixed-case keys: {non_upper}"
        )

    def test_no_duplicate_uppercase_keys(self):
        """If two source-level keys differ only in case, the dict literal collapses to one
        and the other charge is silently lost. Guard against future reintroduction."""
        import ast

        # The ION literal now lives in the canonical leaf data module
        # (re-exported by extract); parse it where it is defined.
        from pdb2reaction.domain import residue_data as _res_mod

        src = open(_res_mod.__file__).read()
        tree = ast.parse(src)
        for node in ast.walk(tree):
            if (
                isinstance(node, ast.AnnAssign)
                and getattr(node.target, "id", None) == "ION"
                and isinstance(node.value, ast.Dict)
            ):
                raw_keys = [
                    k.value for k in node.value.keys if isinstance(k, ast.Constant)
                ]
                upper_keys = [k.upper() for k in raw_keys]
                dupes = {k for k in upper_keys if upper_keys.count(k) > 1}
                assert not dupes, (
                    f"ION dict has source-level duplicate uppercase keys: {sorted(dupes)}"
                )
                return
        raise AssertionError("ION dict literal not found in residue_data.py via AST")


def test_ambiguous_modified_residue_charges_require_explicit_input():
    from pdb2reaction.domain.residue_data import AMINO_ACIDS

    for residue in ("PYL", "LLP", "SEC", "CSO", "CSX"):
        assert residue not in AMINO_ACIDS


def test_modified_residue_overrides_existing_charge_for_one_extract_call(tmp_path):
    from pdb2reaction.domain.residue_data import AMINO_ACIDS
    from pdb2reaction.workflows.extract import extract_api

    source = tmp_path / "source.pdb"
    lys_atoms = (
        ("N", "N"), ("H", "H"), ("CA", "C"), ("HA", "H"), ("C", "C"), ("O", "O"),
        ("CB", "C"), ("HB2", "H"), ("HB3", "H"), ("CG", "C"), ("HG2", "H"), ("HG3", "H"),
        ("CD", "C"), ("HD2", "H"), ("HD3", "H"), ("CE", "C"), ("HE2", "H"), ("HE3", "H"),
        ("NZ", "N"), ("HZ1", "H"), ("HZ2", "H"), ("HZ3", "H"),
    )
    source.write_text(
        "".join(
            _atom_line(idx, aname, "LYS", 1, float(idx) * 0.1, elem)
            for idx, (aname, elem) in enumerate(lys_atoms, 1)
        )
        + _atom_line(len(lys_atoms) + 1, "C1", "ZZZ", 2, 3.0, "C", "HETATM")
        + "END\n"
    )
    args = ([str(source)], "LYS,ZZZ")
    overridden = extract_api(*args, [str(tmp_path / "override.pdb")],
                             modified_residue="lys:0,ZZZ:-2")
    baseline = extract_api(*args, [str(tmp_path / "normal.pdb")])
    assert overridden["charge_summary"]["total_charge"] == -2
    assert baseline["charge_summary"]["total_charge"] == 1
    assert AMINO_ACIDS["LYS"] == 1
    assert "ZZZ" not in AMINO_ACIDS


def test_compute_charge_summary_terminus_cap_charges():
    """A kept terminal cap carries the ionized-terminus formal charge the internal
    residue charge omits: C-terminus carboxylate (OXT) -> -1, N-terminus ammonium
    (H1/H2/H3) -> +1. No correction unless the cap is kept (keep_ncap/ccap)."""
    import io as _io
    from Bio import PDB
    from pdb2reaction.io.charge import infer_present_terminal_cap_ids
    from pdb2reaction.workflows.extract import compute_charge_summary

    def _atom(serial, atom, resname, chain, resseq, x, y, z, element):
        return (
            f"ATOM  {serial:>5} {atom:<4} {resname:>3} {chain:1}{resseq:>4}    "
            f"{x:>8.3f}{y:>8.3f}{z:>8.3f}{1.00:>6.2f}{20.00:>6.2f}          {element:>2}\n"
        )

    lines = [
        _atom(1, "N", "ALA", "A", 1, 0.0, 0.0, 0.0, "N"),
        _atom(2, "H", "ALA", "A", 1, -0.5, -0.8, 0.0, "H"),
        _atom(3, "CA", "ALA", "A", 1, 1.5, 0.0, 0.0, "C"),
        _atom(4, "HA", "ALA", "A", 1, 1.5, 0.0, 1.0, "H"),
        _atom(5, "C", "ALA", "A", 1, 2.0, 1.4, 0.0, "C"),
        _atom(6, "O", "ALA", "A", 1, 1.3, 2.4, 0.0, "O"),
        _atom(7, "OXT", "ALA", "A", 1, 3.3, 1.4, 0.0, "O"),
        _atom(8, "CB", "ALA", "A", 1, 2.1, -1.2, 0.0, "C"),
        _atom(9, "HB1", "ALA", "A", 1, 2.1, -2.2, 0.0, "H"),
        _atom(10, "HB2", "ALA", "A", 1, 3.1, -1.2, 0.0, "H"),
        _atom(11, "HB3", "ALA", "A", 1, 1.5, -1.2, -0.9, "H"),
        "TER\n",
        _atom(12, "N", "ALA", "B", 1, 10.0, 0.0, 0.0, "N"),
        _atom(13, "H1", "ALA", "B", 1, 9.5, 0.8, 0.0, "H"),
        _atom(14, "H2", "ALA", "B", 1, 9.5, -0.8, 0.0, "H"),
        _atom(15, "H3", "ALA", "B", 1, 10.8, 0.0, 0.0, "H"),
        _atom(16, "CA", "ALA", "B", 1, 11.5, 0.0, 0.0, "C"),
        _atom(17, "HA", "ALA", "B", 1, 11.5, 0.0, 1.0, "H"),
        _atom(18, "C", "ALA", "B", 1, 12.0, 1.4, 0.0, "C"),
        _atom(19, "O", "ALA", "B", 1, 11.3, 2.4, 0.0, "O"),
        _atom(20, "CB", "ALA", "B", 1, 12.1, -1.2, 0.0, "C"),
        _atom(21, "HB1", "ALA", "B", 1, 12.1, -2.2, 0.0, "H"),
        _atom(22, "HB2", "ALA", "B", 1, 13.1, -1.2, 0.0, "H"),
        _atom(23, "HB3", "ALA", "B", 1, 11.5, -1.2, -0.9, "H"),
        "TER\n", "END\n",
    ]
    structure = PDB.PDBParser(QUIET=True).get_structure("term", _io.StringIO("".join(lines)))
    res = list(structure.get_residues())
    cterm = next(r.get_full_id() for r in res if r.get_parent().id == "A")
    nterm = next(r.get_full_id() for r in res if r.get_parent().id == "B")
    sel = {r.get_full_id() for r in res}
    inferred_ncap, inferred_ccap = infer_present_terminal_cap_ids(structure, sel)

    assert compute_charge_summary(structure, sel, set())["protein_charge"] == 0.0
    assert inferred_ncap == {nterm}
    assert inferred_ccap == {cterm}
    assert compute_charge_summary(structure, sel, set(), keep_ccap_ids={cterm})["protein_charge"] == -1.0
    assert compute_charge_summary(structure, sel, set(), keep_ncap_ids={nterm})["protein_charge"] == 1.0
    assert compute_charge_summary(
        structure, sel, set(), keep_ncap_ids={nterm}, keep_ccap_ids={cterm}
    )["protein_charge"] == 0.0


def _charge_test_structure():
    """Return a tiny selected LIG + MG structure for charge-mapping tests."""
    import numpy as np
    from Bio.PDB import Atom, Chain, Model, Residue, Structure

    structure = Structure.Structure("charge")
    model = Model.Model(0)
    chain = Chain.Chain("A")
    structure.add(model)
    model.add(chain)

    ligand = Residue.Residue(("H_LIG", 1, " "), "LIG", " ")
    ligand.add(Atom.Atom("C1", np.zeros(3), 0.0, 1.0, " ", " C1 ", 1, "C"))
    chain.add(ligand)

    magnesium = Residue.Residue(("H_MG", 2, " "), "MG", " ")
    magnesium.add(Atom.Atom("MG", np.ones(3), 0.0, 1.0, " ", " MG ", 2, "MG"))
    chain.add(magnesium)
    return structure, ligand, magnesium


def test_compute_charge_summary_ligand_mapping_matches_unknown(monkeypatch):
    from pdb2reaction.workflows import extract as extract_module
    from pdb2reaction.io import charge as charge_module

    structure, ligand, magnesium = _charge_test_structure()
    warnings = []
    # compute_charge_summary now lives in io.charge (re-exported by extract);
    # patch the warning sink where the engine looks it up.
    monkeypatch.setattr(
        charge_module,
        "_echo_warning",
        lambda msg, *args: warnings.append(charge_module._format_echo_message(msg, *args)),
    )

    result = extract_module.compute_charge_summary(
        structure,
        {ligand.get_full_id(), magnesium.get_full_id()},
        {ligand.get_full_id()},
        "LIG:-2",
    )

    assert result["ligand_total_charge"] == -2.0
    assert result["ion_total_charge"] == 2.0
    assert result["total_charge"] == 0.0
    assert warnings == []


def test_compute_charge_summary_warns_for_unmatched_mapping_entries(monkeypatch):
    from pdb2reaction.workflows import extract as extract_module
    from pdb2reaction.io import charge as charge_module

    structure, ligand, magnesium = _charge_test_structure()
    warnings = []
    monkeypatch.setattr(
        charge_module,
        "_echo_warning",
        lambda msg, *args: warnings.append(charge_module._format_echo_message(msg, *args)),
    )

    result = extract_module.compute_charge_summary(
        structure,
        {ligand.get_full_id(), magnesium.get_full_id()},
        {ligand.get_full_id()},
        "LIG:-2,MG:99,ABS:1",
    )

    assert result["total_charge"] == 0.0
    assert len(warnings) == 1
    assert "ABS, MG" in warnings[0]
    assert "matched no unknown" in warnings[0]
    assert "Use -q to override" in warnings[0]


def test_compute_charge_summary_accepts_exact_known_ion_mapping(monkeypatch):
    from pdb2reaction.workflows import extract as extract_module
    from pdb2reaction.io import charge as charge_module

    structure, ligand, magnesium = _charge_test_structure()
    warnings = []
    monkeypatch.setattr(
        charge_module,
        "_echo_warning",
        lambda msg, *args: warnings.append(
            charge_module._format_echo_message(msg, *args)
        ),
    )

    result = extract_module.compute_charge_summary(
        structure,
        {ligand.get_full_id(), magnesium.get_full_id()},
        {ligand.get_full_id()},
        "LIG:-2,MG:2",
    )

    assert result["total_charge"] == 0.0
    assert warnings == []


def test_modified_residue_charge_requires_an_integer_value():
    """`--modified-residue NAME:charge` must not truncate the electronic state."""
    import click
    import pytest

    from pdb2reaction.core.utils import lossless_int

    # Integer and integer-valued decimal syntax stay accepted.
    assert lossless_int("-1", "--modified-residue charge for 'LLP'") == -1
    assert lossless_int("-1.0", "--modified-residue charge for 'LLP'") == -1
    for bad in ("-1.5", "0.7", "true", "", "nan"):
        with pytest.raises(click.BadParameter):
            lossless_int(bad, "--modified-residue charge for 'LLP'")


def _audit_structure(tmp_path, rows, name="input"):
    lines = []
    for serial, (atom, residue, number, x, element, record, chain, icode, segid) in enumerate(rows, 1):
        line = _atom_line(serial, atom, residue[:3], number, x, element, record)
        line = line[:17] + f"{residue:>3}" + (" " if len(residue) < 4 else "") + line[21:]
        lines.append(line[:21] + chain + line[22:26] + icode + line[27:72] + f"{segid:4}" + line[76:])
    path = tmp_path / f"{name}.pdb"
    path.write_text("".join(lines) + "END\n", encoding="utf-8")
    return path


def test_extract_mixed_center_and_forced_selectors(tmp_path):
    from pdb2reaction.workflows.extract import extract_api

    source = _audit_structure(tmp_path, [
        ("C1", "SAM", 1, 0.0, "C", "HETATM", "A", " ", ""),
        ("C1", "LIG", 2, 10.0, "C", "HETATM", "A", " ", ""),
        ("C1", "DRG", 3, 20.0, "C", "HETATM", "A", " ", ""),
        ("C1", "XXX", 4, 30.0, "C", "HETATM", "A", " ", ""),
    ])
    for n_inputs in (1, 2):
        outputs = [tmp_path / f"out{index}.pdb" for index in range(n_inputs)]
        extract_api(
            [str(source)] * n_inputs, "SAM,A:2", [str(path) for path in outputs],
            selected_resn="DRG,A:4", radius=0.0,
        )
        for output in outputs:
            assert {line[17:20] for line in output.read_text().splitlines()
                    if line.startswith("HETATM")} == {"SAM", "LIG", "DRG", "XXX"}


@pytest.mark.parametrize(("selector", "expected"), [("12A", "12A"), ("A:12A", "12A"), ("13P", "13P")])
def test_extract_digit_prefixed_residue_names(tmp_path, selector, expected):
    from pdb2reaction.workflows.extract import load_structure, resolve_substrate_residues

    source = _audit_structure(tmp_path, [
        ("C1", "12A", 51, 0.0, "C", "HETATM", "A", " ", ""),
        ("C1", "13P", 52, 5.0, "C", "HETATM", "A", " ", ""),
    ])
    residues = resolve_substrate_residues(load_structure(str(source), "test"), selector)
    assert [res.get_resname() for res in residues] == [expected]


def test_extract_ambiguous_numeric_residue_name(tmp_path):
    from pdb2reaction.workflows.extract import load_structure, resolve_substrate_residues

    source = _audit_structure(tmp_path, [
        ("C1", "004", 51, 0.0, "C", "HETATM", "A", " ", ""),
        ("CB", "PRO", 4, 5.0, "C", "ATOM", "A", " ", ""),
    ])
    structure = load_structure(str(source), "test")
    with pytest.raises(ValueError, match="matches residue number.*and residue name.*A:004:51"):
        resolve_substrate_residues(structure, "004")
    assert [res.get_resname() for res in resolve_substrate_residues(structure, "A:004:51")] == ["004"]


def test_extract_rejects_empty_center_list(tmp_path):
    import click

    from pdb2reaction.workflows.extract import extract_api

    source = _audit_structure(tmp_path, [("C1", "LIG", 1, 0.0, "C", "HETATM", "A", " ", "")])
    output = tmp_path / "empty_model.pdb"
    with pytest.raises(click.BadParameter, match="names no residue"):
        extract_api([str(source)], ",", [str(output)])
    assert not output.exists()


@pytest.mark.parametrize("selector", ["A:SER:60", "A:60", "60"])
def test_extract_omitted_insertion_code_selects_blank(tmp_path, selector):
    from pdb2reaction.workflows.extract import load_structure, resolve_substrate_residues

    source = _audit_structure(tmp_path, [
        ("CB", "SER", 60, 0.0, "C", "ATOM", "A", " ", ""),
        ("CB", "SER", 60, 5.0, "C", "ATOM", "A", "A", ""),
    ])
    structure = load_structure(str(source), "test")
    assert [res.id[2] for res in resolve_substrate_residues(structure, selector)] == [" "]
    assert [res.id[2] for res in resolve_substrate_residues(structure, "A:SER:60A")] == ["A"]


def test_extract_insertion_code_required_for_blank_chain(tmp_path):
    from pdb2reaction.workflows.extract import load_structure, resolve_substrate_residues

    source = _audit_structure(tmp_path, [("CB", "SER", 60, 5.0, "C", "ATOM", " ", "A", "")])
    structure = load_structure(str(source), "test")
    with pytest.raises(ValueError, match="Add the insertion code, for example '60A'"):
        resolve_substrate_residues(structure, "60")


def _asp_sidechain_entries(resname, resseq, x0, chain, segid):
    return [
        ("CB", resname, resseq, x0, "C", "ATOM", chain, " ", segid),
        ("HB2", resname, resseq, x0 + 0.1, "H", "ATOM", chain, " ", segid),
        ("HB3", resname, resseq, x0 - 0.1, "H", "ATOM", chain, " ", segid),
        ("CG", resname, resseq, x0 + 0.2, "C", "ATOM", chain, " ", segid),
        ("OD1", resname, resseq, x0 + 0.3, "O", "ATOM", chain, " ", segid),
        ("OD2", resname, resseq, x0 + 0.4, "O", "ATOM", chain, " ", segid),
    ]


@pytest.mark.parametrize("normalize", [False, True])
def test_extract_distinct_segments_keep_both_aspartates_with_charge_override(tmp_path, normalize):
    from pdb2reaction.workflows.extract import extract_api

    source = _audit_structure(tmp_path, [
        ("C1", "LIG", 9, 0.0, "C", "HETATM", " ", " ", ""),
        *_asp_sidechain_entries("ASP", 1, 2.0, " ", "ONE"),
        *_asp_sidechain_entries("ASP", 1, -2.0, " ", "TWO"),
    ])
    if normalize:
        text = source.read_text()
        source.write_text(text[:6] + "A0000" + text[11:])
    for ligand_charge in (None, "LIG:0"):
        output = tmp_path / "single.pdb"
        result = extract_api([str(source)], "LIG", [str(output)], ligand_charge=ligand_charge)
        assert result["charge_summary"]["total_charge"] == -2.0
        assert sum(line.startswith("ATOM") and line[12:16].strip() == "CB" for line in output.read_text().splitlines()) == 2
    outputs = [tmp_path / f"multi{index}.pdb" for index in range(2)]
    result = extract_api([str(source)] * 2, "LIG", [str(path) for path in outputs])
    assert result["charge_summary"]["protein_charge"] == -2.0
    for output in outputs:
        assert sum(line.startswith("ATOM") and line[12:16].strip() == "CB" for line in output.read_text().splitlines()) == 2


def test_extract_multiple_inputs_keep_the_near_copy_of_repeated_residue(tmp_path):
    from pdb2reaction.workflows.extract import extract_api

    inputs = [
        _audit_structure(tmp_path, [
            ("C1", "LIG", 1, 0.0, "C", "HETATM", "A", " ", ""),
            *_asp_sidechain_entries("ASP", 2, 2.0, "A", segment),
            ("CB", "ALA", 9999, 70.0, "C", "ATOM", "A", " ", ""),
            *_asp_sidechain_entries("ASP", 2, 80.0, "A", segment),
        ], name=f"input{index}")
        for index, segment in enumerate(("PROA", ""))
    ]
    outputs = [tmp_path / f"model{index}.pdb" for index in range(2)]
    extract_api([str(path) for path in inputs], "LIG", [str(path) for path in outputs])
    for output in outputs:
        assert [float(line[30:38]) for line in output.read_text().splitlines()
                if line.startswith("ATOM") and line[17:20] == "ASP" and line[12:16].strip() == "CB"] == [2.0]


def test_extract_mixed_case_aspartate_retains_protein_charge_with_override(tmp_path):
    from pdb2reaction.workflows.extract import extract_api

    source = _audit_structure(tmp_path, [
        ("C1", "LIG", 1, 0.0, "C", "HETATM", "A", " ", ""),
        *_asp_sidechain_entries("Asp", 2, 2.0, "A", ""),
    ])
    result = extract_api([str(source)], "LIG", [str(tmp_path / "model.pdb")], ligand_charge="LIG:-2")
    assert result["charge_summary"]["protein_charge"] == -1.0
    assert result["charge_summary"]["total_charge"] == -3.0


def test_extract_charge_summary_distinguishes_charged_and_neutral_sam(tmp_path, capsys):
    from pdb2reaction.workflows.extract import extract_api

    source = _audit_structure(tmp_path, [
        ("C1", "SAM", 1, 0.0, "C", "HETATM", "A", " ", ""),
        ("C1", "SAM", 2, 5.0, "C", "HETATM", "A", " ", ""),
    ])
    result = extract_api(
        [str(source)], "A:SAM:1", [str(tmp_path / "model.pdb")],
        selected_resn="A:SAM:2", ligand_charge=1,
    )
    assert result["charge_summary"]["unknown_residue_charges"] == {"A:1 SAM": 1.0, "A:2 SAM": 0.0}
    assert "[extract] Ligand charges: A:1 SAM: 1, A:2 SAM: 0" in capsys.readouterr().out
