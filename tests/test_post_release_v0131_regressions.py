"""Regression tests for post-0.13.0 fixes (v0.13.1)."""

from __future__ import annotations

from pathlib import Path

import click
import pytest
from Bio.PDB import PDBParser
from click.testing import CliRunner

from pdb2reaction.cli import cli as root_cli
from pdb2reaction.io.charge import compute_charge_summary
from pdb2reaction.workflows.extract import extract_api


def _write_protonated_asp_named_asp(path: Path) -> Path:
    """Write a minimal single-residue PDB with ASH atoms mislabeled as ASP (total neutral charge 0)."""
    # Complete neutral protonated ASP (ASH) with N-cap (H, H2) and C-cap (OXT, HXT)
    # Wait: neutral backbone N-H + COOH? Let's use internal ASP + extra HD2 (C4H5NO3 -> 13 atoms, odd/even check):
    # Actually make a valid closed-shell capped residue:
    # Neutral ASH (NH2-CH(CH2-COOH)-COOH -> C4 H7 N1 O4):
    # Atomic numbers: 4*6=24, 7*1=7, 1*7=7, 4*8=32 => 70 electrons (even -> charge 0, spin 1).
    # Mislabeled as ASP (expected C4H6NO4 for neutral? For uncapped internal ASP expected is C4H4NO3,
    # with terminal atoms OXT+HXT+H2 expected shifts accordingly, but HD2 extra H always triggers mismatch!).
    atoms = [
        ("N", "N", 0.000, 0.000, 0.000),
        ("H", "H", -0.500, 0.866, 0.000),
        ("H2", "H", -0.500, -0.866, 0.000),
        ("CA", "C", 1.458, 0.000, 0.000),
        ("HA", "H", 1.800, 0.500, 0.900),
        ("C", "C", 2.000, 1.400, 0.000),
        ("O", "O", 1.250, 2.380, 0.000),
        ("OXT", "O", 3.250, 1.500, 0.000),
        ("HXT", "H", 3.550, 2.400, 0.000),
        ("CB", "C", 2.000, -0.750, -1.200),
        ("HB2", "H", 1.650, -1.780, -1.200),
        ("HB3", "H", 3.090, -0.750, -1.200),
        ("CG", "C", 1.500, -0.100, -2.480),
        ("OD1", "O", 0.300, 0.200, -2.600),
        ("OD2", "O", 2.400, 0.100, -3.450),
        ("HD2", "H", 2.050, 0.500, -4.250),
    ]
    lines = []
    for serial, (name, elem, x, y, z) in enumerate(atoms, start=1):
        lines.append(
            f"ATOM  {serial:5d} {name:<4s} ASP A   1    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {elem:>2s}\n"
        )
    lines.append("END\n")
    path.write_text("".join(lines), encoding="utf-8")
    return path


def test_compute_charge_summary_respects_strict_composition_flag(tmp_path: Path) -> None:
    pdb_path = _write_protonated_asp_named_asp(tmp_path / "bad_asp.pdb")
    structure = PDBParser(QUIET=True).get_structure("m", str(pdb_path))
    ids = {res.get_full_id() for res in structure.get_residues()}

    with pytest.raises(click.BadParameter, match="Residue atomic composition does not match"):
        compute_charge_summary(structure, ids, set(), strict_composition=True)

    summary = compute_charge_summary(structure, ids, set(), strict_composition=False)
    assert "total_charge" in summary


def test_extract_api_strict_composition_override(tmp_path: Path) -> None:
    pdb_path = _write_protonated_asp_named_asp(tmp_path / "bad_asp.pdb")
    out_strict = tmp_path / "strict.pdb"
    out_relaxed = tmp_path / "relaxed.pdb"

    with pytest.raises(click.BadParameter, match="Residue atomic composition does not match"):
        extract_api(
            complex_pdb=[str(pdb_path)],
            center="1",
            output=[str(out_strict)],
            radius=2.6,
            strict_composition=True,
        )

    res = extract_api(
        complex_pdb=[str(pdb_path)],
        center="1",
        output=[str(out_relaxed)],
        radius=2.6,
        strict_composition=False,
    )
    assert out_relaxed.is_file()
    assert "charge_summary" in res


def test_all_explicit_charge_override_allows_mismatched_residue_composition(tmp_path: Path) -> None:
    pdb_path = _write_protonated_asp_named_asp(tmp_path / "bad_asp.pdb")

    # Without -q, strict residue composition check still aborts.
    no_q = CliRunner().invoke(
        root_cli,
        ["all", "-i", str(pdb_path), "-c", "1", "-r", "2.6", "--tsopt", "--dry-run"],
    )
    assert no_q.exit_code == 2
    assert "Residue atomic composition does not match" in no_q.output

    # With explicit -q 0 (even electrons = 70, singlet), extraction succeeds with warning.
    with_q = CliRunner().invoke(
        root_cli,
        ["all", "-i", str(pdb_path), "-c", "1", "-r", "2.6", "-q", "0", "--tsopt", "--dry-run"],
    )
    assert with_q.exit_code == 0, with_q.output

    # Wrong parity explicit -q 1 still fails the electron parity guard.
    bad_parity = CliRunner().invoke(
        root_cli,
        ["all", "-i", str(pdb_path), "-c", "1", "-r", "2.6", "-q", "1", "--tsopt", "--dry-run"],
    )
    assert bad_parity.exit_code != 0

    # Without -c, explicit -q 0 also bypasses unnecessary ligand-charge residue check.
    no_extract = CliRunner().invoke(
        root_cli,
        ["all", "-i", str(pdb_path), "-q", "0", "-l", "LIG:0", "--tsopt", "--dry-run"],
    )
    assert no_extract.exit_code == 0, no_extract.output
