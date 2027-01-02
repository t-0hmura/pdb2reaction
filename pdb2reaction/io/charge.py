"""Active-site model charge engine (structure -> charge summary).

Product-local service consumed by both the extraction workflow
(``workflows.extract``) and CLI-input preparation (``core.utils``). It lives
below ``core`` and depends only on leaf data and identity modules.

Pure of ``core``/``workflows``: it depends only on the canonical residue tables
(``domain.residue_data``) and structure-identity helpers (``io.structure_formats``).
Verbosity-gated logging of a summary (``log_charge_summary``) lives in
``core.utils`` because it reads the CLI console-gating state.
"""

from __future__ import annotations

import re
from typing import Any, Dict, List, Mapping, Optional, Set, Tuple

import click

from pdb2reaction.domain.residue_data import (
    AMINO_ACID_COMPOSITIONS,
    AMINO_ACIDS,
    C_TERMINAL_CARBOXYLATE_O,
    C_TERMINAL_PROTON_H,
    C_TERMINAL_RESNAMES,
    ION,
    N_TERMINAL_RESNAMES,
    PROLINE_RESNAMES,
    ResidueKey,
    TERMINAL_RESNAME_BASE,
    WATER_RES,
    expected_residue_composition,
    format_composition,
    observed_residue_composition,
)
from pdb2reaction.io.structure_formats import residue_auth_identity, residue_auth_number


def _format_echo_message(msg: str, *args: Any) -> str:
    if not args:
        return str(msg)
    try:
        return str(msg) % args
    except Exception:
        tail = " ".join(str(x) for x in args)
        return f"{msg} {tail}".strip()


def _echo_warning(msg: str, *args: Any) -> None:
    click.echo(f"WARNING: {_format_echo_message(msg, *args)}", err=True)


def _fmt_res_id(res) -> str:
    """
    Return a compact residue tag like 'A:123A SER' or '123 SER'.
    """
    chain, resseq, icode_txt, resname = residue_auth_identity(res)
    chain_txt = f"{chain}:" if chain.strip() else ""
    return f"{chain_txt}{resseq}{icode_txt} {resname}"


def _fmt_fid(structure, fid: Tuple) -> str:
    """
    Format a full-id into a human-friendly residue tag.
    """
    res = structure[fid[1]][fid[2]].child_dict[fid[3]]
    return _fmt_res_id(res)


def _residue_key_from_res(res) -> ResidueKey:
    """
    Build a cross-structure residue key from a residue.
    """
    chain_id, resseq, icode, resname = residue_auth_identity(res)
    hetflag = str(res.id[0])
    return (chain_id.strip(), hetflag, resseq, icode, resname,
            res.xtra.get("auth_residue_occurrence", 0))


def _residue_key_from_fid(structure, fid: Tuple) -> ResidueKey:
    """
    Build a cross-structure residue key from a full-id.
    """
    res = structure[fid[1]][fid[2]].child_dict[fid[3]]
    return _residue_key_from_res(res)


def _residue_name(res) -> str:
    name = residue_auth_identity(res)[3].upper()
    return TERMINAL_RESNAME_BASE.get(name, name)


def _has_n_terminal_hydrogens(resname: str, atom_names: Set[str]) -> bool:
    """Recognize Amber, CHARMM and OpenMM names for the terminal ammonium hydrogens."""
    # OpenMM and PDBFixer write H, H2 and H3.
    amber_count = max(len({"H1", "H2", "H3"} & atom_names), len({"H", "H2", "H3"} & atom_names))
    # CHARMM CT3 uses HT1-HT3 for the C-terminal methyl group on CAT.
    charmm_count = 0 if {"NT", "CAT"} <= atom_names else len({"HT1", "HT2", "HT3"} & atom_names)
    count = max(amber_count, charmm_count)
    if resname in PROLINE_RESNAMES:
        return count >= 2 or {"HN1", "HN2"} <= atom_names
    return count == 3


# ---- helper for parsing --ligand-charge (number or 'RES:Q' mapping) ----
def _parse_ligand_charge_option(ligand_charge: float | str | Dict[str, float] | None
                                ) -> Tuple[Optional[float], Optional[Dict[str, float]]]:
    """
    Returns
    -------
    (total_charge, mapping)
      total_charge : float | None
      mapping      : dict[RESNAME -> float] | None
    """
    if ligand_charge is None:
        return None, None
    if isinstance(ligand_charge, (int, float)):
        return float(ligand_charge), None
    if isinstance(ligand_charge, dict):
        mapping = {str(k).upper(): float(v) for k, v in ligand_charge.items()}
        return None, mapping
    if isinstance(ligand_charge, str):
        s = ligand_charge.strip()
        if not s:
            return None, None
        # try numeric
        try:
            return float(s), None
        except ValueError:
            pass
        # mapping: tokens "RES:Q"
        tokens = [t for t in re.split(r"[,\s]+", s) if t]
        mapping: Dict[str, float] = {}
        for tok in tokens:
            if ":" not in tok:
                raise click.BadParameter(
                    f"Invalid --ligand-charge token '{tok}'. "
                    "Use 'RES:Q' (e.g., GPP:-3) or a bare number (e.g., -3).",
                    param_hint="-l / --ligand-charge",
                )
            res, qtxt = tok.split(":", 1)
            resname = res.strip().upper()
            if not resname:
                raise click.BadParameter(
                    f"Invalid --ligand-charge token '{tok}': empty residue name.",
                    param_hint="-l / --ligand-charge",
                )
            try:
                qval = float(qtxt.strip())
            except ValueError:
                raise click.BadParameter(
                    f"Invalid --ligand-charge token '{tok}': "
                    f"'{qtxt}' is not a number.",
                    param_hint="-l / --ligand-charge",
                )
            mapping[resname] = qval
        if not mapping:
            raise ValueError("Empty --ligand-charge mapping.")
        return None, mapping
    raise TypeError(f"Unsupported type for ligand_charge: {type(ligand_charge)!r}")


def _sorted_fids_by_file_order(structure, fids) -> List[Tuple]:
    """
    Sort full-ids by file order using a residue index map.
    """
    order: Dict[Tuple, int] = {}
    idx = 0
    for model in structure:
        for chain in model:
            for res in chain.get_residues():
                order[res.get_full_id()] = idx
                idx += 1
    return sorted(set(fids), key=lambda fid: order.get(fid, 10**12))


def infer_present_terminal_cap_ids(
    structure,
    selected_ids: Set[Tuple],
) -> Tuple[Set[Tuple], Set[Tuple]]:
    """Return selected residues whose explicit atoms encode ionized termini.

    This helper is for full/model structures that were not produced by the
    extraction truncation logic.  It deliberately infers only from explicit
    OXT or N-terminal H atoms; it does not guess terminal protonation from
    chain position alone.
    """

    keep_ncap_ids: Set[Tuple] = set()
    keep_ccap_ids: Set[Tuple] = set()
    for fid in selected_ids:
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        rn = _residue_name(res)
        if rn not in AMINO_ACIDS or rn in {"ACE", "NME"}:
            continue
        atom_names = {atom.get_name().strip().upper() for atom in res}
        if (atom_names & C_TERMINAL_CARBOXYLATE_O) and not (atom_names & C_TERMINAL_PROTON_H):
            keep_ccap_ids.add(fid)
        if _has_n_terminal_hydrogens(rn, atom_names):
            keep_ncap_ids.add(fid)
    return keep_ncap_ids, keep_ccap_ids


# Atoms of a residue of which a model keeps only the main chain.
_MAIN_CHAIN_ATOMS = frozenset({
    "N", "CA", "C", "O", "OXT", "OT1", "OT2", "HXT", "HOXT",
    "H", "HN", "HA", "HA2", "HA3",
    "H1", "H2", "H3", "HT1", "HT2", "HT3", "HN1", "HN2",
})


def compute_charge_summary(structure,
                           selected_ids: Set[Tuple],
                           substrate_ids: Set[Tuple],
                           ligand_charge: float | str | Dict[str, float] | None = None,
                           keep_ncap_ids: Set[Tuple] | None = None,
                           keep_ccap_ids: Set[Tuple] | None = None,
                           *,
                           neutral_ids: Set[Tuple] | None = None,
                           amino_acids: Mapping[str, int] = AMINO_ACIDS,
                           explicit_charge_resnames: Set[str] | None = None,
                           strict_composition: bool = True) -> Dict[str, Any]:
    """
    Compute model charge summary.

    Args
    ----
    structure : Bio.PDB.Structure.Structure
        The (first) structure to evaluate.
    selected_ids : set[tuple]
        Residues included in the model.
    substrate_ids : set[tuple]
        Residues designated as substrate.
    neutral_ids : set[tuple] | None
        Amino acids of which the model keeps only the main chain; their side-chain charge is not counted.
    ligand_charge : float | str | dict[str,float] | None
        - float: total charge to assign across **unknown residues** (preferring unknown substrate).
        - str  : numeric string (total) or mapping like 'GPP:-3,SAM:1' (per‑resname).
        - dict : mapping {RESNAME: charge}. In mapping mode, other unknown residues remain 0.

    Returns
    -------
    dict with keys:
      - total_charge : float
      - protein_charge : float
      - ligand_total_charge : float
      - ion_total_charge : float
      - ion_charges : list[(str tag, float)]
      - unknown_residue_charges : dict[str -> float]  # keyed by name, or by residue when charges differ
    """
    keep_ncap_ids = keep_ncap_ids or set()
    keep_ccap_ids = keep_ccap_ids or set()
    neutral_ids = neutral_ids or set()
    explicit_resnames = {str(n).strip().upper() for n in (explicit_charge_resnames or set())}
    terminal_corrections: List[Tuple[str, Any, int]] = []

    # Parse --ligand-charge up front so explicit RES:Q overrides can resolve
    # composition-mismatched catalog residues cleanly.
    total_spec, mapping_spec = _parse_ligand_charge_option(ligand_charge)
    matched_override_resnames: Set[str] = set()
    composition_mismatches: List[str] = []

    per_map: Dict[Tuple, float] = {}
    aa_charge = 0.0
    total = 0.0

    fids_in_order = _sorted_fids_by_file_order(structure, selected_ids)

    # First pass: dictionary/ion/water charges; collect unknowns and ions
    unknown_fids: List[Tuple] = []
    unknown_substrate_fids: List[Tuple] = []
    ion_entries: List[Tuple[str, float]] = []
    selected_ion_charges: Dict[str, float] = {}

    for fid in fids_in_order:
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        raw_rn = residue_auth_identity(res)[3].upper()
        rn = _residue_name(res)
        if rn in WATER_RES:
            q = 0.0
        elif rn in amino_acids:
            q = float(amino_acids[rn])
            atom_names = {a.get_name().strip().upper() for a in res}
            is_main_chain_only = (
                rn not in {"GLY", "ACE", "NME", "NHE", "FOR", "NTER", "CTER"}
                and (
                    fid in neutral_ids
                    or (q == AMINO_ACIDS.get(rn) and atom_names <= _MAIN_CHAIN_ATOMS)
                )
            )
            is_explicit_override = (
                rn in explicit_resnames
                or raw_rn in explicit_resnames
                or rn not in AMINO_ACIDS
                or amino_acids[rn] != AMINO_ACIDS.get(rn)
            )
            overridden_by_ligand_map = False
            if is_main_chain_only:
                q = 0.0  # main-chain piece without its charged side chain (pdb2pocket models)
            elif not is_explicit_override and rn in AMINO_ACID_COMPOSITIONS:
                expected_comp = expected_residue_composition(rn, atom_names)
                observed_comp = observed_residue_composition(
                    (a.get_name(), getattr(a, "element", "")) for a in res
                )
                if expected_comp is not None and observed_comp != expected_comp:
                    override_key = None
                    if mapping_spec is not None:
                        if raw_rn in mapping_spec:
                            override_key = raw_rn
                        elif rn in mapping_spec:
                            override_key = rn
                    if override_key is not None:
                        q = float(mapping_spec[override_key])
                        matched_override_resnames.add(override_key)
                        overridden_by_ligand_map = True
                    else:
                        composition_mismatches.append(
                            f"  - {_fmt_res_id(res)} (nominal charge {int(amino_acids[rn]):+d}): "
                            f"observed {format_composition(observed_comp)}, "
                            f"expected {format_composition(expected_comp)}"
                        )
            if rn == "NTER" and fid not in keep_ncap_ids:
                q = 0.0
            elif rn == "CTER" and (
                fid not in keep_ccap_ids or bool(atom_names & C_TERMINAL_PROTON_H)
            ):
                q = 0.0
            # Terminal-cap charge: a residue at a true chain terminus whose
            # terminal cap is KEPT carries an ionized-terminus formal charge
            # (-COO- = -1, -NH3+ = +1). Protonated C-termini (-COOH, OXT+HXT)
            # carry 0 terminal charge.
            if not overridden_by_ligand_map and rn not in {"ACE", "NME"} and (keep_ccap_ids or keep_ncap_ids):
                if (
                    fid in keep_ccap_ids
                    and (atom_names & C_TERMINAL_CARBOXYLATE_O)
                    and not (atom_names & C_TERMINAL_PROTON_H)
                    and rn not in C_TERMINAL_RESNAMES
                ):
                    q -= 1.0
                    terminal_corrections.append(
                        (residue_auth_identity(res)[3], residue_auth_number(res), -1)
                    )
                if (
                    fid in keep_ncap_ids
                    and _has_n_terminal_hydrogens(rn, atom_names)
                    and rn not in N_TERMINAL_RESNAMES
                ):
                    q += 1.0
                    terminal_corrections.append(
                        (residue_auth_identity(res)[3], residue_auth_number(res), 1)
                    )
            aa_charge += q
        elif rn in ION:
            q = float(ION[rn])
            ion_entries.append((_fmt_fid(structure, fid), q))
            selected_ion_charges[rn] = q
        else:
            q = 0.0
            unknown_fids.append(fid)
            if fid in substrate_ids:
                unknown_substrate_fids.append(fid)
        per_map[fid] = q
        total += q

    if composition_mismatches:
        if strict_composition:
            raise click.BadParameter(
                "Residue atomic composition does not match the expected charge-table entry:\n"
                + "\n".join(composition_mismatches)
                + "\nFix the residue name/protonation state in the input structure "
                "(e.g. ASP vs ASH, GLU vs GLH, HIS/HID/HIE vs HIP), or specify the charge "
                "explicitly via -l/--ligand-charge (e.g. 'RES:Q'), --modified-residue, or -q/--charge.",
                param_hint="-l / --ligand-charge or -q / --charge",
            )
        _echo_warning(
            "[extract] WARNING: Residue atomic composition mismatch ignored because an explicit charge override was provided:\n%s",
            "\n".join(composition_mismatches),
        )

    if total_spec is not None:
        # Distribute total across unknown substrate if present, else across all unknowns
        targets = unknown_substrate_fids if unknown_substrate_fids else unknown_fids
        if targets:
            per_res_val = float(total_spec) / float(len(targets))
            for fid in targets:
                per_map[fid] = per_res_val
            # recompute totals
            total = sum(per_map.values())
        else:
            _echo_warning(
                "[extract] --ligand-charge %s was provided but no unknown "
                "(non-dictionary) residues were found to apply it to; the value "
                "is ignored — check the substrate/ligand resname.", total_spec)
    elif mapping_spec is not None:
        # Per‑resname mapping. Unspecified unknown residues remain 0.
        matched_resnames: Set[str] = set(matched_override_resnames)
        for fid in unknown_fids:
            res = structure[fid[1]][fid[2]].child_dict[fid[3]]
            rn = _residue_name(res)
            if rn in mapping_spec:
                per_map[fid] = float(mapping_spec[rn])
                matched_resnames.add(rn)
        # The Colab charge editor shows locked, authoritative ion charges in
        # the generated -l mapping so the complete charge choice is visible.
        # An exact table value is therefore an acknowledged no-op, not an
        # unmatched ligand warning.  Conflicting ion values remain unmatched
        # and are reported below; the internal ion table still wins.
        matched_resnames.update(
            rn
            for rn, q in selected_ion_charges.items()
            if rn in mapping_spec and abs(float(mapping_spec[rn]) - q) <= 1e-9
        )
        unmatched_resnames = sorted(set(mapping_spec) - matched_resnames)
        if unmatched_resnames:
            _echo_warning(
                "[extract] --ligand-charge mapping entr%s %s matched no "
                "unknown (non-dictionary) selected residue%s and %s ignored. "
                "Standard/modified amino acids, ions, and water use the "
                "internal charge tables; otherwise check the input and "
                "residue selector. Use -q to override the derived total charge.",
                "y" if len(unmatched_resnames) == 1 else "ies",
                ", ".join(unmatched_resnames),
                "" if len(unmatched_resnames) == 1 else "s",
                "was" if len(unmatched_resnames) == 1 else "were",
            )
        # recompute totals
        total = sum(per_map.values())

    ligand_total = sum(per_map[fid] for fid in unknown_fids)
    ion_total = sum(q for _, q in ion_entries)

    # Use the residue name when all instances carry the same charge.
    fids_by_name: Dict[str, List[Tuple]] = {}
    for fid in unknown_fids:
        res = structure[fid[1]][fid[2]].child_dict[fid[3]]
        fids_by_name.setdefault(_residue_name(res), []).append(fid)
    unknown_residue_charges: Dict[str, float] = {}
    for rn, fids in fids_by_name.items():
        if len({per_map[fid] for fid in fids}) == 1:
            unknown_residue_charges[rn] = float(per_map[fids[0]])
        else:
            for fid in fids:
                label = _fmt_fid(structure, fid)
                copy = _residue_key_from_fid(structure, fid)[-1]
                if copy:
                    label = f"{label} (copy {copy + 1})"
                unknown_residue_charges[label] = float(per_map[fid])

    return {
        "total_charge": float(total),
        "protein_charge": float(aa_charge),
        "ligand_total_charge": float(ligand_total),
        "ion_total_charge": float(ion_total),
        "ion_charges": [(tag, float(q)) for tag, q in ion_entries],
        "unknown_residue_charges": unknown_residue_charges,
        "terminal_corrections": terminal_corrections,
    }
