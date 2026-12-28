"""Contracts for full-system coordinate composites used for inspection."""

from __future__ import annotations

from io import StringIO
from pathlib import Path
from types import SimpleNamespace

import pytest
from Bio.PDB import PDBParser
from pysisyphus.constants import BOHR2ANG
from pysisyphus.helpers import geom_loader
from pdb2reaction.workflows.path_search import (
    _INSPECTION_MERGE_REMARKS,
    cli,
    _full_system_merge_enabled,
    _load_structures_and_chain_align,
    _merge_pair_to_full,
    _model_keys_from_pdb,
    _structure_to_arrays,
    SegmentReport,
)


def test_reference_merge_requires_explicit_request_and_alignment() -> None:
    refs = (Path("template.pdb"),)

    assert _full_system_merge_enabled(
        refs, align=True, write_ref_merge=True
    ) is True
    assert _full_system_merge_enabled(
        refs, align=True, write_ref_merge=False
    ) is False
    assert _full_system_merge_enabled(
        refs, align=False, write_ref_merge=True
    ) is False
    assert _full_system_merge_enabled(
        (), align=True, write_ref_merge=True
    ) is False


def test_reference_merge_dependency_is_documented_on_requesting_option() -> None:
    options = {param.name: param for param in cli.params}

    assert "write-ref-merge" not in (options["align"].help or "")
    assert "write-ref-merge" not in (options["ref_pdb_paths"].help or "")
    assert "first -i input" in (options["ref_pdb_paths"].help or "")
    request_help = options["write_ref_merge"].help or ""
    assert "--align" in request_help
    assert "--ref-full-pdb" in request_help


def test_reference_merge_pdb_remark_is_compact_and_unambiguous() -> None:
    assert _INSPECTION_MERGE_REMARKS == (
        "FOR_INSPECTION ACTIVE_SITE_PATH_IN_STATIC_FULL_SYSTEM_TEMPLATE",
    )
    assert all(len(f"REMARK   1 {line}") <= 80 for line in _INSPECTION_MERGE_REMARKS)


@pytest.mark.parametrize("kind,barrier", [("seg", 3.5), ("kink", None)])
def test_reference_merge_writes_inspection_remark(tmp_path: Path, kind, barrier) -> None:
    template = tmp_path / "template.pdb"
    template.write_text(
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\n"
        "ATOM      2  CA  ALA A   1       1.500   0.000   0.000  1.00  0.00           C\n"
        "ATOM      3  C   ALA A   1       1.500   1.500   0.000  1.00  0.00           C\n"
        "END\n",
        encoding="utf-8",
    )
    parser = PDBParser(QUIET=True)
    struct_a = parser.get_structure("a", str(template))
    struct_b = parser.get_structure("b", str(template))
    coords_a, _, _, keymap_a = _structure_to_arrays(struct_a)
    coords_b, _, _, keymap_b = _structure_to_arrays(struct_b)
    image = SimpleNamespace(coords3d=coords_a / BOHR2ANG)

    blocks, _ = _merge_pair_to_full(
        pair_images=[image],
        model_ref_pdb=template,
        structA=struct_a,
        structB=struct_b,
        coordsA_aligned=coords_a,
        coordsB_aligned=coords_b,
        keymapA=keymap_a,
        keymapB=keymap_b,
        out_path=None,
        seg_indices_for_frames=[1],
        seg_report_lookup={1: SegmentReport("seg_000", barrier, 1.0, "", kind=kind)},
    )

    assert len(blocks) == 1
    assert (
        "REMARK   1 FOR_INSPECTION ACTIVE_SITE_PATH_IN_STATIC_FULL_SYSTEM_TEMPLATE"
        in blocks[0]
    )
    expected_barrier = "3.500000" if barrier is not None else "n/a"
    assert f"KIND {kind} DELTAE_BARRIER_KCAL {expected_barrier} DELTAE_KCAL 1.000000" in blocks[0]


def test_reference_merge_follows_the_file_order_of_a_resumed_residue(tmp_path: Path) -> None:
    # The ligand hydrogen comes after the next residue, as in a file with the hydrogens last.
    source = tmp_path / "resumed.pdb"
    source.write_text(
        "HETATM    1  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00           C\n"
        "HETATM    2  CA  ALA A   2       7.000   3.000   0.000  1.00  0.00           C\n"
        "HETATM    3  H1  LIG A   1       1.000   0.000   0.000  1.00  0.00           H\n"
        "END\n",
        encoding="utf-8",
    )
    structs, coords, _, keymaps = _load_structures_and_chain_align([source, source])
    blocks, _ = _merge_pair_to_full(
        [geom_loader(source)], source, *structs, *coords, *keymaps, None,
    )
    merged = PDBParser(QUIET=True).get_structure("merged", StringIO(blocks[0]))
    positions = {atom.name: [round(float(x), 3) for x in atom.coord] for atom in merged.get_atoms()}
    assert positions["C1"] == [0.0, 0.0, 0.0]
    assert positions["CA"] == [7.0, 3.0, 0.0]


def test_model_keys_of_atoms_with_an_alternate_location(tmp_path: Path) -> None:
    source = tmp_path / "altloc.pdb"
    source.write_text(
        "HETATM    1  C1 ALIG A   1       0.000   0.000   0.000  0.60  0.00           C\n"
        "HETATM    2  C1 BLIG A   1       0.100   0.000   0.000  0.40  0.00           C\n"
        "HETATM    3  CA  ALA A   2       7.000   3.000   0.000  1.00  0.00           C\n"
        "HETATM    4  H1  LIG A   1       1.000   0.000   0.000  1.00  0.00           H\n"
        "END\n",
        encoding="utf-8",
    )
    assert [key[-1] for key in _model_keys_from_pdb(source)] == ["C1", "CA", "H1"]
