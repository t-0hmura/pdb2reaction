"""Format bridge for mmCIF and PDB-size-limit-safe structure handling.

The computational core intentionally continues to consume PDB.  This module
normalizes mmCIF files, and PDB files that exceed fixed-column limits, into a
temporary standards-compliant PDB while retaining the original atom-site
metadata.  Coordinates written by a workflow can then be rendered back to
mmCIF without losing multi-character chain IDs or large residue numbers.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, replace
from itertools import groupby
import logging
import math
from pathlib import Path
import re
import shutil
import tempfile
from typing import Any, Iterable, Iterator, Optional, Sequence

import numpy as np

from pdb2reaction.io.altloc import (
    choose_altloc_label,
    occupancy_rank,
    parsed_occupancy,
    residue_altloc_aliases,
)
from pdb2reaction.domain.residue_data import C_TERMINAL_RESNAMES, N_TERMINAL_RESNAMES, TERMINAL_RESNAME_BASE, WATER_RES


logger = logging.getLogger(__name__)

_FOUR_CHAR_RESNAMES = N_TERMINAL_RESNAMES | C_TERMINAL_RESNAMES

CIF_SUFFIXES = frozenset({".cif", ".mmcif"})
_CHAIN_IDS = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"
_MAX_RESIDUES = len(_CHAIN_IDS) * 9999
_ResidueKey = tuple[str, str, str, str, str, int]


@dataclass(frozen=True)
class AtomSiteRecord:
    """Metadata for one atom in input-file order."""

    group_pdb: str
    element: str
    atom_name: str
    altloc: str
    resname: str
    chain_id: str
    resseq: str
    icode: str
    occupancy: float
    bfactor: float
    segid: str = ""
    occupancy_known: bool = True
    formal_charge: str = "."
    label_atom_id: str = ""
    label_comp_id: str = ""
    label_asym_id: str = ""
    label_entity_id: str = "1"
    label_seq_id: str = "."
    x: float = 0.0
    y: float = 0.0
    z: float = 0.0
    residue_occurrence: int = 0

    @property
    def residue_key(self) -> _ResidueKey:
        return (self.chain_id, self.resseq, self.icode, self.segid, self.group_pdb, self.residue_occurrence)

    def with_coordinates(self, xyz: Sequence[float]) -> "AtomSiteRecord":
        return replace(self, x=float(xyz[0]), y=float(xyz[1]), z=float(xyz[2]))


@dataclass(frozen=True)
class CoordinateTemplate:
    """Original atom-site metadata associated with an internal PDB."""

    records: tuple[AtomSiteRecord, ...]
    source_path: Path
    source_format: str
    reason: str
    # The internal PDB has the input's chain IDs, so Bio.PDB lists it chain by chain.
    keeps_chains: bool = False
    altloc_removed_count: int = 0

    @property
    def natoms(self) -> int:
        return len(self.records)


_TEMPLATE_REGISTRY: dict[Path, CoordinateTemplate] = {}


def _registry_key(path: Path | str) -> Path:
    return Path(path).expanduser().resolve(strict=False)


def register_coordinate_template(
    pdb_path: Path | str,
    template: CoordinateTemplate,
) -> None:
    """Associate an internal PDB path with its original atom-site metadata."""

    _TEMPLATE_REGISTRY[_registry_key(pdb_path)] = template


def coordinate_template_for(path: Path | str) -> Optional[CoordinateTemplate]:
    """Return the registered template for *path*, if any."""

    return _TEMPLATE_REGISTRY.get(_registry_key(path))


def unregister_coordinate_template(path: Path | str) -> None:
    _TEMPLATE_REGISTRY.pop(_registry_key(path), None)


def is_cif_path(path: Path | str) -> bool:
    return Path(path).suffix.lower() in CIF_SUFFIXES


def _as_list(value: Any) -> list[str]:
    if value is None:
        return []
    if isinstance(value, list):
        return [str(item) for item in value]
    return [str(value)]


def _column(data: dict[str, Any], key: str, nrows: int, default: str) -> list[str]:
    values = _as_list(data.get(key))
    if not values:
        return [default] * nrows
    if len(values) == 1 and nrows > 1:
        return values * nrows
    if len(values) != nrows:
        raise ValueError(
            f"mmCIF column {key!r} has {len(values)} rows; expected {nrows}."
        )
    return values


def _present(value: str) -> bool:
    return bool(value) and value not in {".", "?"}


def _first_present(*values: str, default: str = "") -> str:
    for value in values:
        if _present(value):
            return value
    return default


def _float_or(value: str, default: float) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def _water_molecules(block: list[AtomSiteRecord]) -> list[list[AtomSiteRecord]]:
    """Split consecutive waters that share one residue number, at each repeat of the first atom name.

    Other residues, and waters whose atoms are not listed molecule by molecule, stay one block.
    """
    names = [(record.atom_name, record.altloc) for record in block]
    starts = [index for index, name in enumerate(names) if name == names[0]]
    pieces = [slice(start, end) for start, end in zip(starts, [*starts[1:], len(block)])]
    if block[0].resname.upper() not in WATER_RES or any(
        len(set(names[piece])) < len(names[piece]) for piece in pieces
    ):
        return [block]
    return [block[piece] for piece in pieces]


def _separate_repeated_residues(records: list[AtomSiteRecord]) -> list[AtomSiteRecord]:
    """Separate waters that share one number, and a repeated residue after numbering wraps,
    while keeping appended atoms."""
    seen: dict[tuple[_ResidueKey, bool], tuple[int, set[tuple[str, str]]]] = {}
    occurrences: dict[_ResidueKey, int] = {}
    numbered = []
    blocks = (
        block
        for _, group in groupby(records, key=lambda r: (r.residue_key, r.resname.upper() in WATER_RES))
        for block in _water_molecules(list(group))
    )
    for block in blocks:
        key = block[0].residue_key
        identity = (key, block[0].resname.upper() in WATER_RES)
        names = {(record.atom_name, record.altloc) for record in block}
        occurrence, previous_names = seen.get(identity, (-1, set()))
        if occurrence < 0 or names & previous_names:
            occurrence = occurrences.get(key, 0)
            occurrences[key] = occurrence + 1
            previous_names = set()
        seen[identity] = occurrence, previous_names | names
        if occurrence:
            block = [replace(record, residue_occurrence=occurrence) for record in block]
        numbered.extend(block)
    return numbered


def _shared_atom_in_conformer(record: AtomSiteRecord, chosen: AtomSiteRecord) -> AtomSiteRecord:
    if (record.group_pdb, record.resname, record.label_asym_id) == (
        chosen.group_pdb, chosen.resname, chosen.label_asym_id
    ):
        return record
    return replace(
        record, group_pdb=chosen.group_pdb, resname=chosen.resname,
        label_comp_id=chosen.label_comp_id, label_asym_id=chosen.label_asym_id,
        label_entity_id=chosen.label_entity_id, label_seq_id=chosen.label_seq_id,
    )


def _coherent_altloc_records(
    records: Sequence[AtomSiteRecord], *, preserve_repeated_names: bool = False
) -> tuple[list[AtomSiteRecord], int]:
    """Choose one labelled conformer per residue and retain shared atoms."""

    if not any(record.altloc.strip() for record in records):
        return list(records), 0

    keys = [
        (record.residue_key, record.label_asym_id,
         record.resname if record.group_pdb == "HETATM" else "")
        for record in records
    ]
    aliases = residue_altloc_aliases(
        ((*record.residue_key[:4], record.residue_occurrence), key,
         record.atom_name.strip(), record.altloc.strip())
        for key, record in zip(keys, records)
        if record.resname.upper() not in WATER_RES
    )
    grouped: dict[tuple[_ResidueKey, str, str], list[AtomSiteRecord]] = {}
    for key, record in zip(keys, records):
        grouped.setdefault(aliases.get(key, key), []).append(record)

    selected: list[AtomSiteRecord] = []
    removed = 0
    for residue_records in grouped.values():
        labels: list[str] = []
        for record in residue_records:
            label = record.altloc.strip()
            if label and label not in labels:
                labels.append(label)
        # Small-molecule PDB files commonly reuse generic atom names such as
        # ``C`` or ``H`` within one residue.  Duplicate names alone do not
        # denote alternate conformers: only an explicit altloc label does.
        # Preserve the original atom order and multiplicity when no label is
        # present anywhere in the residue.
        if not labels:
            selected.extend(residue_records)
            continue
        chosen = choose_altloc_label(
            (
                record.altloc.strip(),
                record.occupancy if record.occupancy_known else None,
                index,
            )
            for index, record in enumerate(residue_records)
            if record.altloc.strip()
        )

        chosen_records = [
            record for record in residue_records if record.altloc.strip() == chosen
        ]
        chosen_site = chosen_records[0]
        blank_counts = Counter(
            record.atom_name.strip() for record in residue_records if not record.altloc.strip()
        )
        if preserve_repeated_names:
            chosen_names = {record.atom_name.strip() for record in chosen_records}
            before = len(selected)
            for record in residue_records:
                label = record.altloc.strip()
                name = record.atom_name.strip()
                if label == chosen:
                    selected.append(replace(record, altloc=""))
                elif not label and (blank_counts[name] != 1 or name not in chosen_names):
                    selected.append(_shared_atom_in_conformer(record, chosen_site))
            removed += len(residue_records) - (len(selected) - before)
            continue

        chosen_by_name: dict[str, list[AtomSiteRecord]] = {}
        for record in chosen_records:
            chosen_by_name.setdefault(record.atom_name.strip(), []).append(record)

        kept = 0
        emitted_chosen: set[str] = set()
        for record in residue_records:
            label = record.altloc.strip()
            name = record.atom_name.strip()
            if not label:
                if blank_counts[name] != 1 or name not in chosen_by_name:
                    selected.append(_shared_atom_in_conformer(record, chosen_site))
                    kept += 1
                continue
            if label != chosen or name in emitted_chosen:
                continue
            candidates = chosen_by_name[name]
            winner = max(
                enumerate(candidates),
                key=lambda item: occupancy_rank(
                    item[1].occupancy if item[1].occupancy_known else None,
                    item[0],
                ),
            )
            selected.append(replace(winner[1], altloc=""))
            emitted_chosen.add(name)
            kept += 1
        removed += len(residue_records) - kept
    return selected, removed


def read_mmcif_atom_sites(
    path: Path | str,
    *,
    _altloc_removed_out: Optional[list[int]] = None,
) -> list[AtomSiteRecord]:
    """Read the first coordinate model from an mmCIF atom_site loop."""

    from Bio.PDB.MMCIF2Dict import MMCIF2Dict

    path = Path(path)
    data = MMCIF2Dict(str(path))
    groups = _as_list(data.get("_atom_site.group_PDB"))
    if not groups:
        raise ValueError(f"No _atom_site rows found in mmCIF file: {path}")
    nrows = len(groups)

    element = _column(data, "_atom_site.type_symbol", nrows, "")
    label_atom = _column(data, "_atom_site.label_atom_id", nrows, "")
    auth_atom = _column(data, "_atom_site.auth_atom_id", nrows, "")
    altloc = _column(data, "_atom_site.label_alt_id", nrows, ".")
    label_comp = _column(data, "_atom_site.label_comp_id", nrows, "UNK")
    auth_comp = _column(data, "_atom_site.auth_comp_id", nrows, "")
    label_asym = _column(data, "_atom_site.label_asym_id", nrows, "")
    auth_asym = _column(data, "_atom_site.auth_asym_id", nrows, "")
    label_entity = _column(data, "_atom_site.label_entity_id", nrows, "1")
    label_seq = _column(data, "_atom_site.label_seq_id", nrows, ".")
    auth_seq = _column(data, "_atom_site.auth_seq_id", nrows, "")
    icodes = _column(data, "_atom_site.pdbx_PDB_ins_code", nrows, "?")
    xs = _column(data, "_atom_site.Cartn_x", nrows, "nan")
    ys = _column(data, "_atom_site.Cartn_y", nrows, "nan")
    zs = _column(data, "_atom_site.Cartn_z", nrows, "nan")
    occupancies = _column(data, "_atom_site.occupancy", nrows, "?")
    bfactors = _column(data, "_atom_site.B_iso_or_equiv", nrows, "0.0")
    charges = _column(data, "_atom_site.pdbx_formal_charge", nrows, ".")
    models = _column(data, "_atom_site.pdbx_PDB_model_num", nrows, "1")

    first_model = models[0]
    if any(model != first_model for model in models):
        logger.warning(
            "mmCIF input %s contains multiple coordinate models; using model %s only.",
            path,
            first_model,
        )

    records: list[AtomSiteRecord] = []
    unnumbered_group: tuple[str, ...] | None = None
    unnumbered_start = 0
    unnumbered_atoms: set[tuple[str, str]] = set()
    for idx in range(nrows):
        if models[idx] != first_model:
            continue
        xyz = (_float_or(xs[idx], np.nan), _float_or(ys[idx], np.nan), _float_or(zs[idx], np.nan))
        if not np.all(np.isfinite(xyz)):
            raise ValueError(f"Non-finite coordinates in mmCIF atom_site row {idx + 1}: {path}")
        atom_name = _first_present(auth_atom[idx], label_atom[idx], default=element[idx])
        resname = _first_present(auth_comp[idx], label_comp[idx], default="UNK")
        chain = _first_present(auth_asym[idx], label_asym[idx], default="_")
        resseq = _first_present(auth_seq[idx], label_seq[idx])
        if resseq:
            unnumbered_group = None
        else:
            # Non-polymers can lack both sequence IDs. Keep consecutive atoms
            # together until the group changes or its atom list repeats.
            group = (chain, resname, groups[idx], label_asym[idx], label_entity[idx], icodes[idx])
            atom = (atom_name, _first_present(altloc[idx]))
            if group != unnumbered_group or atom in unnumbered_atoms:
                unnumbered_group = group
                unnumbered_start = idx
                unnumbered_atoms.clear()
            unnumbered_atoms.add(atom)
            resseq = str(unnumbered_start + 1)
        parsed_occ = parsed_occupancy(occupancies[idx])
        occupancy_known = parsed_occ is not None
        record = AtomSiteRecord(
            group_pdb=(groups[idx].upper() if groups[idx] else "HETATM"),
            element=element[idx].strip().title(),
            atom_name=atom_name.strip(),
            altloc=(altloc[idx] if _present(altloc[idx]) else "").strip(),
            resname=resname.strip(),
            chain_id=chain.strip(),
            resseq=resseq.strip(),
            icode=(icodes[idx] if _present(icodes[idx]) else "").strip(),
            occupancy=1.0 if parsed_occ is None else parsed_occ,
            bfactor=_float_or(bfactors[idx], 0.0),
            occupancy_known=occupancy_known,
            formal_charge=charges[idx] if _present(charges[idx]) else ".",
            label_atom_id=label_atom[idx].strip() or atom_name.strip(),
            label_comp_id=label_comp[idx].strip() or resname.strip(),
            label_asym_id=label_asym[idx].strip() or chain.strip(),
            label_entity_id=label_entity[idx] if _present(label_entity[idx]) else "1",
            label_seq_id=label_seq[idx] if _present(label_seq[idx]) else ".",
            x=xyz[0],
            y=xyz[1],
            z=xyz[2],
        )
        if not record.element:
            raise ValueError(f"Missing type_symbol in mmCIF atom_site row {idx + 1}: {path}")
        records.append(record)

    records = _separate_repeated_residues(records)
    records, removed = _coherent_altloc_records(records)
    if _altloc_removed_out is not None:
        _altloc_removed_out.append(int(removed))
    if removed:
        logger.warning(
            "mmCIF input %s contained alternate locations; retained one coherent "
            "conformer per residue and removed %d atom-site row(s).",
            path,
            removed,
        )
    return records


_BASE36_UPPER = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
_BASE36_LOWER = "0123456789abcdefghijklmnopqrstuvwxyz"


def _base36_value(text: str, digits: str) -> int:
    value = 0
    for char in text:
        try:
            digit = digits.index(char)
        except ValueError as exc:
            raise ValueError(f"Invalid base-36 digit {char!r} in {text!r}.") from exc
        value = value * 36 + digit
    return value


def _hy36decode(width: int, text: str) -> int:
    """Decode decimal or upper/lower hybrid-36 fields used by large PDBs."""

    stripped = text.strip()
    if not stripped:
        return 0
    try:
        return int(stripped)
    except ValueError:
        pass
    if len(stripped) != width:
        raise ValueError(f"Invalid hybrid-36 value {text!r} for width {width}.")
    if stripped[0] in _BASE36_UPPER[10:]:
        return (
            _base36_value(stripped, _BASE36_UPPER)
            - 10 * (36 ** (width - 1))
            + 10**width
        )
    if stripped[0] in _BASE36_LOWER[10:]:
        return (
            _base36_value(stripped, _BASE36_LOWER)
            + 16 * (36 ** (width - 1))
            + 10**width
        )
    raise ValueError(f"Invalid hybrid-36 value {text!r} for width {width}.")


def _guess_pdb_element(atom_name: str, resname: str, is_hetatm: bool) -> str:
    from pdb2reaction.domain.add_elem_info import guess_element

    value = guess_element(atom_name, resname, is_hetatm)
    return (value or "").title()


def _formal_charge_from_pdb(field: str) -> str:
    value = field.strip()
    if not value:
        return "."
    match = re.fullmatch(r"(?P<magnitude>\d)(?P<sign>[+-])", value)
    if match is None:
        return value
    magnitude = match.group("magnitude")
    return f"-{magnitude}" if match.group("sign") == "-" else magnitude


def _formal_charge_to_pdb(value: str) -> str:
    text = str(value or "").strip()
    if text in {"", ".", "?", "0", "+0", "-0"}:
        return "  "
    if re.fullmatch(r"\d[+-]", text):
        return text
    try:
        charge = int(text)
    except ValueError:
        return "  "
    if not 1 <= abs(charge) <= 9:
        return "  "
    return f"{abs(charge)}{'+' if charge > 0 else '-'}"


def read_pdb_atom_sites(
    path: Path | str,
    *,
    warn_altloc: bool = True,
    original_path: Path | None = None,
    _altloc_removed_out: Optional[list[int]] = None,
) -> tuple[list[AtomSiteRecord], bool]:
    """Read PDB atom records, including common decimal-overflow variants."""

    from pdb2reaction.domain.add_elem_info import pdb_coordinate_offset, pdb_decimal_overflow_shifts

    path = Path(path)
    display_path = original_path or path
    records: list[AtomSiteRecord] = []
    nonstandard = False
    in_first_model = True
    saw_model = False
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line_number, line in enumerate(handle, start=1):
            if line.startswith("MODEL"):
                if saw_model:
                    in_first_model = False
                else:
                    saw_model = True
                    in_first_model = True
                continue
            if line.startswith("ENDMDL"):
                if saw_model:
                    in_first_model = False
                continue
            if not in_first_model or not line.startswith(("ATOM  ", "HETATM")):
                continue

            serial_shift, residue_shift = pdb_decimal_overflow_shifts(line)
            if serial_shift or line[11:12].isdigit():
                nonstandard = True
            offset = serial_shift
            record_name = line[:6].strip().upper()
            atom_name = line[12 + offset : 16 + offset].strip()
            altloc = line[16 + offset : 17 + offset].strip()
            # Amber terminal names (NPRO) may fill columns 18-21.
            resname = line[17 + offset : 21 + offset].strip()
            if resname.upper() not in _FOUR_CHAR_RESNAMES:
                resname = line[17 + offset : 20 + offset].strip()
            chain = line[21 + offset : 22 + offset].strip()

            resseq_field = line[22 + offset : 26 + offset]
            if residue_shift:
                resseq_field = line[22 + offset : 26 + offset + residue_shift].strip()
                nonstandard = True
            try:
                resseq_value = _hy36decode(4, resseq_field) if not residue_shift else int(resseq_field)
            except ValueError as exc:
                raise ValueError(
                    f"Cannot parse residue number at {display_path}:{line_number}: {resseq_field!r}"
                ) from exc
            if re.search(r"[A-Za-z]", resseq_field):
                nonstandard = True
            icode = line[26 + offset + residue_shift : 27 + offset + residue_shift].strip()
            coord_offset = pdb_coordinate_offset(line, offset, residue_shift)
            try:
                x = float(line[30 + coord_offset : 38 + coord_offset])
                y = float(line[38 + coord_offset : 46 + coord_offset])
                z = float(line[46 + coord_offset : 54 + coord_offset])
            except ValueError as exc:
                raise ValueError(
                    f"Cannot parse coordinates at {display_path}:{line_number}."
                ) from exc
            if not np.all(np.isfinite((x, y, z))):
                raise ValueError(
                    f"Non-finite coordinates at {display_path}:{line_number}."
                )
            occupancy_text = line[54 + coord_offset : 60 + coord_offset].strip()
            parsed_occ = parsed_occupancy(occupancy_text)
            occupancy = 1.0 if parsed_occ is None else parsed_occ
            occupancy_known = parsed_occ is not None
            bfactor = _float_or(line[60 + coord_offset : 66 + coord_offset].strip(), 0.0)
            segid = line[72 + coord_offset : 76 + coord_offset].strip()
            element = line[76 + coord_offset : 78 + coord_offset].strip().title()
            formal_charge = _formal_charge_from_pdb(
                line[78 + coord_offset : 80 + coord_offset]
            )
            if not element:
                element = _guess_pdb_element(
                    line[12 + offset : 16 + offset], resname, record_name == "HETATM"
                )
            if not element:
                raise ValueError(
                    f"Cannot determine element at {display_path}:{line_number} ({atom_name!r})."
                )
            serial_field = line[6 : 11 + serial_shift]
            try:
                _hy36decode(5, serial_field)
            except ValueError:
                nonstandard = True
            if re.search(r"[A-Za-z]", serial_field):
                nonstandard = True
            records.append(
                AtomSiteRecord(
                    group_pdb=record_name,
                    element=element,
                    atom_name=atom_name,
                    altloc=altloc,
                    resname=resname,
                    chain_id=chain,
                    resseq=str(resseq_value),
                    icode=icode,
                    occupancy=occupancy,
                    bfactor=bfactor,
                    segid=segid,
                    occupancy_known=occupancy_known,
                    formal_charge=formal_charge,
                    label_atom_id=atom_name,
                    label_comp_id=resname,
                    label_asym_id=chain or "_",
                    label_seq_id=str(resseq_value),
                    x=x,
                    y=y,
                    z=z,
                )
            )
    if not records:
        raise ValueError(f"No ATOM/HETATM records found in PDB file: {display_path}")
    records = _separate_repeated_residues(records)
    records, removed = _coherent_altloc_records(records, preserve_repeated_names=True)
    if _altloc_removed_out is not None:
        _altloc_removed_out.append(int(removed))
    if removed:
        nonstandard = True
        if warn_altloc:
            logger.warning(
                "PDB input %s contained alternate locations; retained one coherent "
                "conformer per residue and removed %d atom record(s) during normalization.",
                display_path,
                removed,
            )
    return records, nonstandard


def pdb_has_decimal_overflow(path: Path) -> bool:
    """Detect coordinates that do not fit the standard serial or residue fields."""
    from pdb2reaction.domain.add_elem_info import pdb_decimal_overflow_shifts

    with path.open("r", encoding="utf-8", errors="surrogateescape") as handle:
        return any(
            any(pdb_decimal_overflow_shifts(line))
            for line in handle if line.startswith(("ATOM  ", "HETATM"))
        )


def pdb_model_count(path: Path | str) -> int:
    count = 0
    with Path(path).open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line[:6].strip() == "MODEL":
                count += 1
    return count


def _biopython_pdb_residue_id(record: AtomSiteRecord) -> tuple[str, str, str, str]:
    """Return the identity used by Bio.PDB before internal normalization."""
    hetflag = " "
    if record.group_pdb == "HETATM":
        resname = record.resname[:3]
        hetflag = "W" if resname in {"HOH", "WAT"} else f"H_{resname}"
    return record.chain_id, hetflag, record.resseq, record.icode


def pdb_requires_normalization(
    path: Path | str, *, original_path: Path | None = None
) -> bool:
    """Return whether a PDB needs safe internal reindexing."""

    if pdb_model_count(path) > 1:
        return True
    try:
        records, nonstandard = read_pdb_atom_sites(
            path, warn_altloc=False, original_path=original_path
        )
    except ValueError as exc:
        # Defer empty placeholders to the normal geometry-validation stage.
        if "No ATOM/HETATM records" in str(exc):
            return False
        raise
    first_records = {record.residue_key: record for record in reversed(records)}
    nres = len(first_records)
    merged_by_biopython = len({_biopython_pdb_residue_id(r) for r in first_records.values()}) < nres
    atom_keys = [(record.residue_key, record.atom_name.strip()) for record in records]
    has_duplicate_names = len(atom_keys) != len(set(atom_keys))
    return (
        nonstandard
        or has_duplicate_names
        or any(record.residue_occurrence for record in records)
        or merged_by_biopython
        or nres >= 10_000
        or len(records) >= 99_999
    )


def read_pdb_ase_atoms(path: Path | str) -> Any:
    """First-model PDB atoms as ASE ``Atoms`` with this module's element rules.

    ASE's own PDB reader guesses a blank element column from the atom name
    (``CA`` becomes calcium).
    """
    from ase import Atoms

    try:
        records, _ = read_pdb_atom_sites(path, warn_altloc=False)
    except ValueError as exc:
        if "No ATOM/HETATM records" in str(exc):
            return Atoms()
        raise
    return Atoms(
        symbols=[r.element for r in records],
        positions=[(r.x, r.y, r.z) for r in records],
    )


def read_structure_atoms(path: Path | str) -> Any:
    """First structure in *path* as ASE ``Atoms``; a PDB never goes through ASE's reader."""
    if Path(path).suffix.lower() in (".pdb", ".ent"):
        return read_pdb_ase_atoms(path)
    from ase.io import read

    return read(str(path), index=0)


def _pdb_atom_field(atom_name: str, element: str) -> str:
    name = atom_name.strip()[:4]
    if len(name) == 4:
        return name
    if len(element.strip()) == 1 and name and name[0].upper() == element[0].upper():
        return f" {name:<3}"
    return f"{name:<4}"


def _base36_name(value: int, element: str) -> str:
    """Return an element-preserving atom identifier for the internal PDB bridge."""

    prefix = str(element).strip().title()
    width = 4 - len(prefix)
    if width < 1 or not 0 <= value < 36**width:
        raise ValueError(
            f"A single residue exceeds the internal PDB atom-name capacity for {prefix}."
        )
    digits = _BASE36_UPPER
    chars = []
    for _ in range(width):
        value, remainder = divmod(value, 36)
        chars.append(digits[remainder])
    return prefix + "".join(reversed(chars))


def _internal_atom_names(records: Sequence[AtomSiteRecord]) -> list[str]:
    """Return PDB-safe names that are unique within every internal residue.

    mmCIF permits atom identifiers that become non-unique after conversion to
    PDB's four-column atom-name field.  Bio.PDB indexes atoms by that field and
    otherwise drops later duplicates.  Preserve the first usable name and give
    only colliding records a bridge-local surrogate; original identifiers stay
    in the coordinate template used for selectors and output restoration.
    """

    candidates = [
        (record.atom_name.strip() or record.element.strip() or "X")[:4]
        for record in records
    ]
    reserved: dict[_ResidueKey, set[str]] = {}
    for record, candidate in zip(records, candidates):
        reserved.setdefault(record.residue_key, set()).add(candidate)

    used: dict[_ResidueKey, set[str]] = {}
    counters: dict[tuple[_ResidueKey, str], int] = {}
    names: list[str] = []
    for record, candidate in zip(records, candidates):
        key = record.residue_key
        residue_used = used.setdefault(key, set())
        if candidate not in residue_used:
            name = candidate
        else:
            element = record.element.strip().title()
            counter_key = (key, element)
            counter = counters.get(counter_key, 0)
            while True:
                name = _base36_name(counter, element)
                counter += 1
                if name not in reserved[key] and name not in residue_used:
                    break
            counters[counter_key] = counter
        residue_used.add(name)
        names.append(name)
    return names


def _internal_atom_serial(atom_index: int) -> int:
    """Return a PDB-safe serial for a zero-based internal atom index."""

    if atom_index < 0:
        raise ValueError("Internal atom index must be non-negative.")
    return atom_index % 99_999 + 1


def _bridge_residue_ids(residue_keys: Sequence[tuple]) -> Iterator[tuple[str, int]]:
    """Keep each source chain together when it fits in one internal chain."""
    chain_index = count = 0
    spare = _MAX_RESIDUES - len(residue_keys)
    for _, keys in groupby(residue_keys, key=lambda key: (key[0], key[3])):
        size = sum(1 for _ in keys)
        if 0 < count and 9999 - count < size <= 9999 and 9999 - count <= spare:
            spare -= 9999 - count
            chain_index, count = chain_index + 1, 0
        for _ in range(size):
            if count == 9999:
                chain_index, count = chain_index + 1, 0
            if chain_index == len(_CHAIN_IDS):
                raise ValueError(f"Structure exceeds the internal PDB bridge limit of {_MAX_RESIDUES:,} residues.")
            count += 1
            yield _CHAIN_IDS[chain_index], count


def _wrapped_pdb_residue_ids(
    records: Sequence[AtomSiteRecord],
) -> dict[_ResidueKey, tuple[str, int, str]]:
    """Keep wrapped PDB numbers and use free insertion codes for repeated IDs."""
    first_records = {record.residue_key: record for record in reversed(records)}
    ids = {}
    for key, record in first_records.items():
        number = int(record.resseq)
        if not -999 <= number <= 9999:
            return {}
        chain, hetero, _, code = _biopython_pdb_residue_id(record)
        ids[key] = (chain, number, code, hetero)

    occupied = set(ids.values())
    assigned = set()
    result = {}
    for key in dict.fromkeys(record.residue_key for record in records):
        chain, number, code, hetero = ids[key]
        ident = (chain, number, code, hetero)
        if ident in assigned:
            code = next((candidate for candidate in "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
                         if (chain, number, candidate, hetero) not in occupied), "")
            if not code:
                return {}
            ident = (chain, number, code, hetero)
            occupied.add(ident)
        assigned.add(ident)
        result[key] = (chain, number, code)
    return result


def pdb_real_field(value: float) -> str:
    """Fit an occupancy or B-factor in six columns of the temporary PDB."""
    for decimals in (2, 1, 0):
        field = f"{value:6.{decimals}f}"
        if len(field) <= 6:
            return field
    return f"{min(max(value, -99_999.0), 999_999.0):6.0f}"


def write_internal_pdb(
    records: Sequence[AtomSiteRecord], path: Path | str, *, keep_wrapped_ids: bool = False,
) -> bool:
    """Write a safe internal PDB in the order of the records; return whether it keeps the residue IDs."""

    path = Path(path)
    residue_order = list(dict.fromkeys(record.residue_key for record in records))
    if len(residue_order) > _MAX_RESIDUES:
        raise ValueError(
            f"Structure has {len(residue_order)} residues; internal PDB bridge supports "
            f"at most {_MAX_RESIDUES:,}."
        )
    wrapped_ids = _wrapped_pdb_residue_ids(records) if keep_wrapped_ids else {}
    residue_map = wrapped_ids or {
        key: (chain, number, "")
        for key, (chain, number) in zip(residue_order, _bridge_residue_ids(residue_order))
    }

    internal_atom_names = _internal_atom_names(records)
    lines: list[str] = []
    previous_chain: Optional[str] = None
    for index, (record, internal_atom_name) in enumerate(
        zip(records, internal_atom_names)
    ):
        chain, resseq, icode = residue_map[record.residue_key]
        if previous_chain is not None and chain != previous_chain:
            lines.append("TER\n")
        previous_chain = chain
        serial = _internal_atom_serial(index)
        record_name = "ATOM  " if record.group_pdb.upper() == "ATOM" else "HETATM"
        atom_field = _pdb_atom_field(internal_atom_name, record.element)
        resname = (record.resname or "UNK")[:3]
        if not (-999.999 <= record.x <= 9999.999 and -999.999 <= record.y <= 9999.999 and -999.999 <= record.z <= 9999.999):
            raise ValueError(
                "Coordinates exceed the fixed-column PDB range required by the internal bridge. "
                "Translate the structure closer to the origin before running pdb2reaction."
            )
        lines.append(
            f"{record_name}{serial:5d} {atom_field}{' ':1}{resname:>3} {chain:1}{resseq:4d}{icode:1}   "
            f"{record.x:8.3f}{record.y:8.3f}{record.z:8.3f}"
            f"{pdb_real_field(record.occupancy)}{pdb_real_field(record.bfactor)}          "
            f"{record.element:>2s}{_formal_charge_to_pdb(record.formal_charge)}\n"
        )
    lines.append("END\n")
    path.write_text("".join(lines), encoding="utf-8")
    return bool(wrapped_ids)


def normalize_structure_to_pdb(
    path: Path | str,
    *,
    original_path: Path | None = None,
) -> tuple[Path, CoordinateTemplate, Path]:
    """Create and register a temporary internal PDB for CIF or oversized PDB input.

    Returns ``(internal_pdb, template, temporary_directory)``.
    """

    source = Path(path).expanduser().resolve()
    display_path = original_path.resolve() if original_path is not None else source
    altloc_removed: list[int] = []
    if is_cif_path(source):
        records = read_mmcif_atom_sites(source, _altloc_removed_out=altloc_removed)
        source_format = "mmcif"
        reason = "mmCIF input"
    elif source.suffix.lower() == ".pdb":
        records, _ = read_pdb_atom_sites(
            source, original_path=display_path, _altloc_removed_out=altloc_removed
        )
        source_format = "pdb"
        model_count = pdb_model_count(source)
        if model_count > 1:
            logger.warning(
                "PDB input %s contains %d coordinate models; using the first model only.",
                display_path,
                model_count,
            )
            reason = "multi-model PDB input"
        else:
            reason = "PDB fixed-column size limit"
    else:
        raise ValueError(f"Cannot normalize unsupported structure format: {source}")

    tmp_dir = Path(tempfile.mkdtemp(prefix="p2r_structure_"))
    internal = tmp_dir / f"{source.stem}.pdb"
    try:
        # Residues that reuse a number after other residues; the waters of one block do not count.
        runs = groupby(records, key=lambda record: record.residue_key[:-1])
        wrapped = any(next(run).residue_occurrence for _, run in runs)
        keeps_chains = write_internal_pdb(
            records, internal, keep_wrapped_ids=source_format == "pdb" and wrapped,
        )
    except BaseException:
        shutil.rmtree(tmp_dir, ignore_errors=True)
        raise
    template = CoordinateTemplate(
        records=tuple(records),
        source_path=display_path,
        source_format=source_format,
        reason=reason,
        keeps_chains=keeps_chains,
        altloc_removed_count=int(altloc_removed[0]) if altloc_removed else 0,
    )
    register_coordinate_template(internal, template)
    return internal, template, tmp_dir


def cleanup_normalized_structure(path: Path | str, tmp_dir: Optional[Path]) -> None:
    unregister_coordinate_template(path)
    if tmp_dir is not None:
        shutil.rmtree(tmp_dir, ignore_errors=True)


def records_in_biopython_order(template: CoordinateTemplate) -> list[AtomSiteRecord]:
    """Return the records as Bio.PDB lists the internal PDB: chain by chain and residue by
    residue, also when the file returns to an earlier chain or residue."""

    chains: dict[str, int] = {}
    residues: dict[tuple, int] = {}
    ranks = []
    for record in template.records:
        chain = record.chain_id if template.keeps_chains else ""
        residue = (record.residue_key, _biopython_pdb_residue_id(record)[1])
        ranks.append((chains.setdefault(chain, len(chains)), residues.setdefault(residue, len(residues))))
    return [template.records[index] for index in sorted(range(len(ranks)), key=ranks.__getitem__)]


def attach_template_metadata(structure: Any, template: CoordinateTemplate) -> None:
    """Attach original atom/residue identifiers to a Biopython Structure."""

    atoms = list(structure.get_atoms())
    if len(atoms) != template.natoms:
        raise ValueError(
            f"Internal PDB atom count ({len(atoms)}) does not match retained template "
            f"({template.natoms}) from {template.source_path}."
        )
    setattr(structure, "_p2r_coordinate_template", template)
    for atom, record in zip(atoms, records_in_biopython_order(template)):
        atom.xtra["p2r_atom_site"] = record
        residue = atom.get_parent()
        residue.xtra.setdefault("p2r_auth_chain", record.chain_id)
        residue.xtra.setdefault("p2r_auth_resseq", record.resseq)
        residue.xtra.setdefault("p2r_auth_icode", record.icode)
        residue.xtra.setdefault("p2r_auth_resname", record.resname)
    # Pair repeated author IDs by file order, independent of PDB segment IDs.
    occurrences: dict[tuple[str, ...], int] = {}
    for residue in structure.get_residues():
        key = (residue.id[0], *residue_auth_identity(residue))
        occurrence = occurrences.get(key, 0)
        if occurrence:
            residue.xtra["auth_residue_occurrence"] = occurrence
        occurrences[key] = occurrence + 1


def residue_auth_identity(residue: Any) -> tuple[str, str, str, str]:
    """Return original chain, residue number, insertion code, and residue name."""

    chain = str(residue.xtra.get("p2r_auth_chain", residue.get_parent().id or ""))
    resseq = str(residue.xtra.get("p2r_auth_resseq", residue.id[1]))
    icode = str(residue.xtra.get("p2r_auth_icode", residue.id[2] or "")).strip()
    resname = str(residue.xtra.get("p2r_auth_resname", residue.get_resname()))
    return chain, resseq, icode, resname


def residue_auth_number(residue: Any) -> int | str:
    """Return the input residue number, as an integer when it is numeric."""
    number = residue_auth_identity(residue)[1]
    try:
        return int(number)
    except ValueError:
        return number


def standard_resname(residue: Any) -> str:
    """Return the residue name used for chemistry; Amber terminal names read as the standard residue."""

    auth = str(residue.xtra.get("p2r_auth_resname", residue.get_resname())).strip().upper()
    return TERMINAL_RESNAME_BASE.get(auth, auth)


def restore_pdb_terminal_resnames(structure: Any, pdb_path: Path | str) -> None:
    """Keep Amber terminal names written in PDB columns 18-21 (NPRO) as auth names.

    Biopython reads columns 18-20 only ("NPR").
    """

    names: dict[tuple[str, int, str], str] = {}
    with Path(pdb_path).open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            name = line[17:21].strip()
            if name.upper() not in _FOUR_CHAR_RESNAMES:
                continue
            try:
                names[(line[21:22] or " ", int(line[22:26]), line[26:27] or " ")] = name
            except ValueError:
                continue
    if not names:
        return
    for residue in structure.get_residues():
        name = names.get((residue.get_parent().id, residue.id[1], residue.id[2]))
        if (
            name is not None
            and residue.get_resname() == name[:3]
            and "p2r_auth_resname" not in residue.xtra
        ):
            residue.xtra["p2r_auth_resname"] = name


def atom_site_from_biopython_atom(atom: Any) -> Optional[AtomSiteRecord]:
    value = atom.xtra.get("p2r_atom_site")
    if not isinstance(value, AtomSiteRecord):
        return None
    return value.with_coordinates(atom.get_coord())


def template_from_selected_structure(
    structure: Any,
    selected_ids: Iterable[tuple],
    skip_map: dict[tuple, set[str]],
    *,
    link_coordinates: Sequence[Sequence[float]] = (),
) -> Optional[CoordinateTemplate]:
    """Build an output template while preserving selected atoms' original IDs."""

    selected = set(selected_ids)
    records: list[AtomSiteRecord] = []
    source_template = getattr(structure, "_p2r_coordinate_template", None)
    if not isinstance(source_template, CoordinateTemplate):
        return None
    for atom in structure.get_atoms():
        residue = atom.get_parent()
        fid = residue.get_full_id()
        if fid not in selected or atom.get_name() in skip_map.get(fid, set()):
            continue
        record = atom_site_from_biopython_atom(atom)
        if record is None:
            raise ValueError("Selected atom is missing retained mmCIF/PDB metadata.")
        records.append(record)
    for index, xyz in enumerate(link_coordinates, start=1):
        records.append(
            AtomSiteRecord(
                group_pdb="HETATM",
                element="H",
                atom_name="HL",
                altloc="",
                resname="LKH",
                chain_id="_LINK",
                resseq=str(index),
                icode="",
                occupancy=1.0,
                bfactor=0.0,
                label_atom_id="HL",
                label_comp_id="LKH",
                label_asym_id="_LINK",
                label_entity_id=".",
                label_seq_id=".",
                x=float(xyz[0]),
                y=float(xyz[1]),
                z=float(xyz[2]),
            )
        )
    return CoordinateTemplate(
        records=tuple(records),
        source_path=source_template.source_path,
        source_format=source_template.source_format,
        reason=source_template.reason,
    )


def _cif_quote(value: Any) -> str:
    text = str(value)
    if not text:
        return "."
    if text in {".", "?"}:
        return text
    lower = text.lower()
    reserved = lower in {"loop_", "stop_", "global_"} or lower.startswith(
        ("data_", "save_")
    )
    if reserved or re.search(r"\s", text) or text[0] in {"_", "#", "$", ";"} or "'" in text or '"' in text:
        if "'" not in text:
            return f"'{text}'"
        if '"' not in text:
            return f'"{text}"'
        raise ValueError(f"Cannot safely quote mmCIF token: {text!r}")
    return text


_ATOM_SITE_COLUMNS = (
    "group_PDB",
    "id",
    "type_symbol",
    "label_atom_id",
    "label_alt_id",
    "label_comp_id",
    "label_asym_id",
    "label_entity_id",
    "label_seq_id",
    "pdbx_PDB_ins_code",
    "Cartn_x",
    "Cartn_y",
    "Cartn_z",
    "occupancy",
    "B_iso_or_equiv",
    "pdbx_formal_charge",
    "auth_seq_id",
    "auth_comp_id",
    "auth_asym_id",
    "auth_atom_id",
    "pdbx_PDB_model_num",
)


def _pdb_coordinate_field(value: float) -> str:
    """Format one PDB coordinate without overflowing its eight columns."""

    coordinate = float(value)
    if not np.isfinite(coordinate):
        raise ValueError("PDB coordinate frames must contain only finite values.")
    field = f"{coordinate:8.3f}"
    if len(field) != 8:
        raise ValueError(
            "Coordinates exceed the fixed-column PDB range required by the "
            "internal bridge. Translate the structure closer to the origin."
        )
    return field


def _pdb_coordinate_fields(array: np.ndarray) -> str:
    """Format a finite (N, 3) frame as consecutive eight-column fields.

    The text equals :func:`_pdb_coordinate_field` applied to every value in
    order, formatted in one call; a value that does not fit raises the same
    error.
    """
    flat = array.reshape(-1).tolist()
    fields = ("%8.3f" * len(flat)) % tuple(flat)
    if len(fields) != 8 * len(flat):
        for value in flat:
            _pdb_coordinate_field(value)
    return fields


def render_pdb_coordinate_frames(
    ref_pdb_path: Path | str,
    frame_symbols: Sequence[Sequence[str]],
    frames: Sequence[np.ndarray],
) -> str:
    """Render validated coordinate frames on one fixed PDB topology.

    Every frame is validated before any caller-visible path is replaced.  The
    ordered element list is part of the topology contract; atom count alone is
    insufficient because an element permutation can silently corrupt atom
    identities while retaining a valid array shape.
    """

    ref_pdb_path = Path(ref_pdb_path)
    ref_text = ref_pdb_path.read_text(encoding="utf-8")
    ref_lines = [
        line
        for line in ref_text.splitlines(keepends=True)
        if not (line.startswith(("MODEL", "ENDMDL")) or line.strip() == "END")
    ]
    atom_line_indices = [
        index
        for index, line in enumerate(ref_lines)
        if line.startswith(("ATOM  ", "HETATM"))
    ]
    if not atom_line_indices:
        raise ValueError(f"No ATOM/HETATM records in reference PDB: {ref_pdb_path}")

    reference_records, _ = read_pdb_atom_sites(ref_pdb_path, warn_altloc=False)
    if len(reference_records) != len(atom_line_indices):
        raise ValueError(
            "Reference PDB topology contains multiple models or unresolved alternate "
            "locations; normalize it before coordinate overlay."
        )
    expected_symbols = tuple(record.element.title() for record in reference_records)
    if len(frame_symbols) != len(frames):
        raise ValueError("frame_symbols must contain one ordered element list per frame.")
    if not frames:
        raise ValueError("No coordinate frames were provided for PDB rendering.")

    validated_frames: list[np.ndarray] = []
    for frame_index, (symbols, positions) in enumerate(
        zip(frame_symbols, frames), start=1
    ):
        normalized_symbols = tuple(str(symbol).strip().title() for symbol in symbols)
        if len(normalized_symbols) != len(expected_symbols):
            raise ValueError(
                f"Atom count mismatch in XYZ frame {frame_index}: "
                f"got {len(normalized_symbols)}, expected {len(expected_symbols)}."
            )
        if normalized_symbols != expected_symbols:
            mismatch = next(
                index
                for index, (actual, expected) in enumerate(
                    zip(normalized_symbols, expected_symbols), start=1
                )
                if actual != expected
            )
            raise ValueError(
                f"Ordered elements differ from the reference topology in XYZ frame "
                f"{frame_index} at atom {mismatch}: got {normalized_symbols[mismatch - 1]}, "
                f"expected {expected_symbols[mismatch - 1]}."
            )
        array = np.asarray(positions, dtype=float)
        if array.shape != (len(expected_symbols), 3):
            raise ValueError(
                f"Coordinate frame {frame_index} has shape {array.shape}; expected "
                f"({len(expected_symbols)}, 3)."
            )
        if not np.all(np.isfinite(array)):
            raise ValueError(
                f"XYZ frame {frame_index} contains non-finite coordinates."
            )
        # Formatting is itself validation: values close to a decimal boundary
        # can round outside the nominal fixed-column range.
        validated_frames.append(_pdb_coordinate_fields(array))

    first_atom = atom_line_indices[0]
    last_atom = atom_line_indices[-1]
    def file_record(line: str) -> bool:
        return not line.startswith(("MODEL", "ENDMDL")) and line.strip() != "END"

    prefix_lines = [line for line in ref_lines[:first_atom] if file_record(line)]
    model_lines = ref_lines[first_atom : last_atom + 1]
    suffix_lines = [line for line in ref_lines[last_atom + 1 :] if file_record(line)]
    model_atom_line_set = {
        index - first_atom for index in atom_line_indices
    }
    multi_frame = len(validated_frames) > 1
    output: list[str] = list(prefix_lines)
    for model_number, fields in enumerate(validated_frames, start=1):
        if multi_frame:
            output.append(f"MODEL     {model_number:>4d}\n")
        atom_index = 0
        for line_index, line in enumerate(model_lines):
            if line_index not in model_atom_line_set:
                output.append(line)
                continue
            start = 24 * atom_index
            output.append(line[:30] + fields[start : start + 24] + line[54:])
            atom_index += 1
        if output and not output[-1].endswith("\n"):
            output.append("\n")
        if multi_frame:
            output.append("ENDMDL\n")
    output.extend(suffix_lines)
    output.append("END\n")
    return "".join(output)


def render_mmcif_frames(
    frames: Sequence[np.ndarray],
    template: CoordinateTemplate,
    *,
    occupancy_frames: Optional[Sequence[np.ndarray]] = None,
    bfactor_frames: Optional[Sequence[np.ndarray]] = None,
) -> str:
    """Render one or more coordinate frames with retained atom-site metadata."""

    lines = ["data_pdb2reaction\n", "#\n", "loop_\n"]
    lines.extend(f"_atom_site.{column}\n" for column in _ATOM_SITE_COLUMNS)
    if occupancy_frames is not None and len(occupancy_frames) != len(frames):
        raise ValueError("occupancy_frames must contain one array per coordinate frame.")
    if bfactor_frames is not None and len(bfactor_frames) != len(frames):
        raise ValueError("bfactor_frames must contain one array per coordinate frame.")
    atom_id = 1
    for model_number, positions in enumerate(frames, start=1):
        array = np.asarray(positions, dtype=float)
        if array.shape != (template.natoms, 3):
            raise ValueError(
                f"Coordinate frame has shape {array.shape}; expected ({template.natoms}, 3)."
            )
        if not np.all(np.isfinite(array)):
            raise ValueError(
                f"Coordinate frame {model_number} contains non-finite values."
            )
        occupancies = None
        if occupancy_frames is not None:
            occupancies = np.asarray(occupancy_frames[model_number - 1], dtype=float)
            if occupancies.shape != (template.natoms,):
                raise ValueError(
                    f"Occupancy frame has shape {occupancies.shape}; expected ({template.natoms},)."
                )
            if not np.all(np.isfinite(occupancies)):
                raise ValueError(
                    f"Occupancy frame {model_number} contains non-finite values."
                )
        bfactors = None
        if bfactor_frames is not None:
            bfactors = np.asarray(bfactor_frames[model_number - 1], dtype=float)
            if bfactors.shape != (template.natoms,):
                raise ValueError(
                    f"B-factor frame has shape {bfactors.shape}; expected ({template.natoms},)."
                )
            if not np.all(np.isfinite(bfactors)):
                raise ValueError(
                    f"B-factor frame {model_number} contains non-finite values."
                )
        for atom_index, (record, xyz) in enumerate(zip(template.records, array)):
            occupancy = record.occupancy if occupancies is None else float(occupancies[atom_index])
            bfactor = record.bfactor if bfactors is None else float(bfactors[atom_index])
            if not math.isfinite(occupancy):
                raise ValueError(
                    f"Atom {atom_index + 1} in frame {model_number} has non-finite occupancy."
                )
            if not math.isfinite(bfactor):
                raise ValueError(
                    f"Atom {atom_index + 1} in frame {model_number} has a non-finite B-factor."
                )
            values = (
                record.group_pdb,
                atom_id,
                record.element,
                record.label_atom_id or record.atom_name,
                record.altloc or ".",
                record.label_comp_id or record.resname,
                record.label_asym_id or record.chain_id or "_",
                record.label_entity_id or ".",
                record.label_seq_id or ".",
                record.icode or "?",
                f"{float(xyz[0]):.6f}",
                f"{float(xyz[1]):.6f}",
                f"{float(xyz[2]):.6f}",
                f"{occupancy:.2f}",
                f"{bfactor:.2f}",
                record.formal_charge or ".",
                record.resseq,
                record.resname,
                record.chain_id or "_",
                record.atom_name,
                model_number,
            )
            lines.append(" ".join(_cif_quote(value) for value in values) + "\n")
            atom_id += 1
    lines.append("#\n")
    return "".join(lines)


def write_mmcif_frames(
    frames: Sequence[np.ndarray],
    template: CoordinateTemplate,
    out_path: Path | str,
    *,
    occupancy_frames: Optional[Sequence[np.ndarray]] = None,
    bfactor_frames: Optional[Sequence[np.ndarray]] = None,
) -> None:
    """Write rendered mmCIF frames to *out_path*."""

    rendered = render_mmcif_frames(
        frames,
        template,
        occupancy_frames=occupancy_frames,
        bfactor_frames=bfactor_frames,
    )
    Path(out_path).write_text(rendered, encoding="utf-8")


def _pdb_frame_data(
    path: Path | str,
) -> tuple[list[np.ndarray], list[np.ndarray], list[np.ndarray]]:
    path = Path(path)
    frames: list[list[tuple[float, float, float]]] = []
    occupancy_frames: list[list[float]] = []
    bfactor_frames: list[list[float]] = []
    current: list[tuple[float, float, float]] = []
    current_occupancies: list[float] = []
    current_bfactors: list[float] = []
    saw_model = False

    def finish_frame() -> None:
        nonlocal current, current_occupancies, current_bfactors
        if not current:
            return
        frames.append(current)
        occupancy_frames.append(current_occupancies)
        bfactor_frames.append(current_bfactors)
        current = []
        current_occupancies = []
        current_bfactors = []

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("MODEL"):
                finish_frame()
                saw_model = True
                continue
            if line.startswith("ENDMDL"):
                finish_frame()
                continue
            if line.startswith(("ATOM  ", "HETATM")):
                current.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
                current_occupancies.append(_float_or(line[54:60].strip(), 1.0))
                current_bfactors.append(_float_or(line[60:66].strip(), 0.0))
    if current or not saw_model:
        finish_frame()
    if not frames:
        raise ValueError(f"No coordinate frames found in PDB file: {path}")
    return (
        [np.asarray(frame, dtype=float) for frame in frames],
        [np.asarray(frame, dtype=float) for frame in occupancy_frames],
        [np.asarray(frame, dtype=float) for frame in bfactor_frames],
    )


def write_pdb_as_mmcif(
    pdb_path: Path | str,
    template: CoordinateTemplate,
    out_path: Path | str,
) -> None:
    frames, occupancies, bfactors = _pdb_frame_data(pdb_path)
    write_mmcif_frames(
        frames,
        template,
        out_path,
        occupancy_frames=occupancies,
        bfactor_frames=bfactors,
    )


def companion_cif_path(output_path: Path | str) -> Path:
    """Return the CIF destination for an extract output path."""
    path = Path(output_path)
    if is_cif_path(path):
        return path
    if path.suffix.lower() == ".pdb":
        return path.with_suffix(".cif")
    return path.with_name(path.name + ".cif")


def register_output_template_and_write_cif(
    pdb_path: Path | str,
    template: Optional[CoordinateTemplate],
    *,
    preserve_existing_companion: bool = False,
) -> Optional[Path]:
    """Write mmCIF and return the path only when it is a separate companion."""

    pdb_path = Path(pdb_path)
    out_cif = companion_cif_path(pdb_path)
    if out_cif == pdb_path:
        unregister_coordinate_template(pdb_path)
        if template is None:
            with pdb_path.open(encoding="utf-8", errors="replace") as handle:
                has_atoms = any(line.startswith(("ATOM  ", "HETATM")) for line in handle)
            if not has_atoms:
                pdb_path.write_text("data_pdb2reaction\n#\n", encoding="utf-8")
                return None
            records, _ = read_pdb_atom_sites(pdb_path, warn_altloc=False)
            template = CoordinateTemplate(tuple(records), pdb_path, "pdb", "mmCIF output")
        if template.natoms:
            write_pdb_as_mmcif(pdb_path, template, out_cif)
        else:
            pdb_path.write_text("data_pdb2reaction\n#\n", encoding="utf-8")
        return None
    if template is None or not template.natoms:
        unregister_coordinate_template(pdb_path)
        if not preserve_existing_companion:
            out_cif.unlink(missing_ok=True)
        return None
    try:
        write_pdb_as_mmcif(pdb_path, template, out_cif)
    except BaseException:
        unregister_coordinate_template(pdb_path)
        raise
    register_coordinate_template(pdb_path, template)
    return out_cif
