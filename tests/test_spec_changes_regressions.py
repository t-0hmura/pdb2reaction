"""Regression tests for approved spec-change themes in pdb2reaction."""

from __future__ import annotations

from types import SimpleNamespace

import click
import numpy as np
import pytest
import torch


# ---------------------------------------------------------------------------
# Theme 1: RedundantCoords svd_inv squared threshold + LinearBend rigid cleanup
# ---------------------------------------------------------------------------
def test_redundant_coords_preserves_soft_physical_modes_between_thresh_and_sq():
    """Eigenvalues of G = B @ B.T between svd_inv_thresh**2 and svd_inv_thresh must survive."""
    from pysisyphus.intcoords.RedundantCoords import RedundantCoords

    # Straight 20-carbon chain (C20H42) has soft physical G eigenvalues ~2e-4 < 3.16e-4.
    n_c = 20
    atoms = []
    coords = []
    cc_x = 2.40  # bohr step along x
    cc_z = 1.65  # zig-zag along z
    ch = 2.05
    for i in range(n_c):
        x = i * cc_x
        z = cc_z if (i % 2 == 1) else 0.0
        atoms.append("C")
        coords.append([x, 0.0, z])
        sign = 1.0 if (i % 2 == 1) else -1.0
        atoms.extend(["H", "H"])
        coords.append([x, ch * 0.82, z + sign * ch * 0.57])
        coords.append([x, -ch * 0.82, z + sign * ch * 0.57])
        if i == 0:
            atoms.append("H")
            coords.append([x - ch * 0.82, 0.0, z - ch * 0.57])
        if i == n_c - 1:
            atoms.append("H")
            coords.append([x + ch * 0.82, 0.0, z + sign * ch * 0.57])

    rc = RedundantCoords(atoms, np.asarray(coords, dtype=float))
    B = rc.B_prim
    G = B @ B.T
    w = np.linalg.eigvalsh(G)
    dof = 3 * len(atoms) - 6
    phys_w = w[-dof:]
    assert phys_w[0] < rc.svd_inv_thresh, (
        f"Expected soft physical G eigenvalue < {rc.svd_inv_thresh}, got {phys_w[0]}"
    )
    assert phys_w[0] > rc.svd_inv_thresh ** 2

    # Force along the softest physical mode must NOT be annihilated by Bt_inv.
    _, U = np.linalg.eigh(G)
    soft_q = U[:, -dof]
    f_cart = B.T @ soft_q
    f_cart /= np.linalg.norm(f_cart)
    f_int = rc.transform_forces(f_cart)
    assert float(np.max(np.abs(f_int))) > 1e-2


# ---------------------------------------------------------------------------
# Theme 2: -b dft calc.solvent inheritance and top-level JSON sync
# ---------------------------------------------------------------------------
def test_dft_solvent_conflict_and_model_sync():
    from pdb2reaction.core.dft_settings import (
        finalize_dft_calculator_config,
        resolve_dft_settings,
    )

    # Matching parent and child values are allowed.
    matched = resolve_dft_settings(
        {
            "backend": "dft",
            "solvent": "water",
            "solvent_model": "pcm",
            "dft": {"solvent": "water", "solvent_model": "pcm"},
        }
    )
    assert matched.solvent == "water"
    assert matched.solvent_model == "pcm"

    # Conflicting solvent_model raises BadParameter.
    with pytest.raises(click.BadParameter, match="calc.solvent_model"):
        resolve_dft_settings(
            {
                "backend": "dft",
                "solvent": "water",
                "solvent_model": "pcm",
                "dft": {"solvent": "water", "solvent_model": "smd"},
            }
        )

    # finalize_dft_calculator_config synchronizes top-level keys from resolved settings.
    cfg = {"backend": "dft", "solvent": "water"}
    finalize_dft_calculator_config(click.Context(click.Command("sp")), cfg)
    assert cfg["solvent"] == "water"
    assert cfg["solvent_model"] == "smd"


# ---------------------------------------------------------------------------
# Theme 3: path-search preserves outer conformer endpoints when no bond changes
# ---------------------------------------------------------------------------
def test_path_search_preserves_outer_endpoints_without_bond_changes(tmp_path, monkeypatch):
    from copy import copy
    from pdb2reaction.workflows import path_search

    class FakeGeom(SimpleNamespace):
        def copy(self):
            return copy(self)

    def make_geom(x_shift: float, energy: float):
        return FakeGeom(
            coords3d=np.array([[x_shift, 0.0, 0.0], [x_shift + 2.0, 0.0, 0.0]]),
            energy=energy,
            set_calculator=lambda _c: None,
        )

    gA = make_geom(0.0, 0.0)
    gMidL = make_geom(0.5, 0.02)
    gHei = make_geom(1.0, 0.10)
    gMidR = make_geom(1.5, 0.03)
    gB = make_geom(2.0, -0.01)

    coarse = SimpleNamespace(
        images=[gA, gMidL, gHei, gMidR, gB],
        energies=[0.0, 0.02, 0.10, 0.03, -0.01],
        hei_idx=2,
        is_converged=True,
    )
    refined = SimpleNamespace(
        images=[gMidL, gHei, gMidR],
        energies=[0.02, 0.10, 0.03],
        hei_idx=1,
        is_converged=True,
    )
    monkeypatch.setattr(path_search, "_run_mep_between", lambda *_a, **_k: coarse)
    monkeypatch.setattr(path_search, "_refine_between", lambda *_a, **_k: refined)
    monkeypatch.setattr(path_search, "_optimize_single", lambda g, *_a, **_k: (g, True))
    # Inner reactive segment has a bond change; outer left/right intervals do not.
    bond_answers = iter([True, True, False, False])
    monkeypatch.setattr(
        path_search, "has_bond_change", lambda *_a, **_k: (next(bond_answers), "C1-C2")
    )

    captured_parts = []

    def fake_stitch(parts, **_kwargs):
        captured_parts.extend(parts)
        imgs = [img for p_imgs, _ in parts for img in p_imgs]
        enes = [e for _, p_enes in parts for e in p_enes]
        return imgs, enes

    monkeypatch.setattr(path_search, "_stitch_paths", fake_stitch)

    result = path_search._build_multistep_path(
        gA, gB, None,
        geom_cfg={}, gs_cfg={}, stopt_cfg={}, single_opt_kind="lbfgs",
        single_opt_cfg={}, bond_cfg={},
        search_cfg={"max_depth": 3, "stitch_rmsd_thresh": 1e-4, "bridge_rmsd_thresh": 1e-4},
        refine_mode_kind="peak", out_dir=tmp_path, ref_pdb_path=None, depth=0,
        seg_counter=[0], branch_tag="pair_00", mep_mode_kind="gsm",
        calc_cfg={}, dmf_cfg={}, prepared_inputs=[], prepared_input=None,
    )
    assert len(captured_parts) == 3
    assert captured_parts[0][0] == [gA]
    assert captured_parts[2][0] == [gB]
    assert result.images[0] is gA
    assert result.images[-1] is gB


# ---------------------------------------------------------------------------
# Theme 4: Strict atomic composition validation for all catalog residues + HXT
# ---------------------------------------------------------------------------
def _make_pdb_structure(residue_specs):
    import io
    from Bio import PDB

    lines = []
    serial = 1
    for resseq, resname, atoms in residue_specs:
        for aname, elem in atoms:
            lines.append(
                f"ATOM  {serial:>5} {aname:<4} {resname:>3} A{resseq:>4}    "
                f"{serial * 1.1:>8.3f}{resseq * 5.0:>8.3f}{0.0:>8.3f}  1.00  0.00          {elem:>2}\n"
            )
            serial += 1
    lines.append("END\n")
    return PDB.PDBParser(QUIET=True).get_structure("test", io.StringIO("".join(lines)))


def test_residue_composition_table_covers_all_catalog_amino_acids():
    from pdb2reaction.domain.residue_data import (
        AMINO_ACIDS,
        AMINO_ACID_COMPOSITIONS,
        TERMINAL_RESNAME_BASE,
    )

    for resname in AMINO_ACIDS:
        base = TERMINAL_RESNAME_BASE.get(resname, resname)
        if base in {"NTER", "CTER"}:
            continue
        assert base in AMINO_ACID_COMPOSITIONS, f"Missing composition for {resname} (base {base})"


def test_strict_residue_composition_rejects_protonation_mismatch_and_allows_override():
    from pdb2reaction.io.charge import compute_charge_summary

    asp_atoms = [
        ("N", "N"), ("H", "H"), ("CA", "C"), ("HA", "H"), ("C", "C"), ("O", "O"),
        ("CB", "C"), ("HB2", "H"), ("HB3", "H"), ("CG", "C"), ("OD1", "O"), ("OD2", "O"),
    ]
    ash_atoms = [*asp_atoms, ("HD2", "H")]

    # Exact ASP (-1) and ASH (0) pass.
    s_ok = _make_pdb_structure([(1, "ASP", asp_atoms), (2, "ASH", ash_atoms)])
    ids_ok = {r.get_full_id() for r in s_ok.get_residues()}
    assert compute_charge_summary(s_ok, ids_ok, set())["protein_charge"] == -1.0

    # ASH atoms mislabeled as ASP -> must raise click.BadParameter.
    s_bad_asp = _make_pdb_structure([(1, "ASP", ash_atoms)])
    ids_bad_asp = {r.get_full_id() for r in s_bad_asp.get_residues()}
    with pytest.raises(click.BadParameter, match="ASP.*observed C4H5NO3, expected C4H4NO3"):
        compute_charge_summary(s_bad_asp, ids_bad_asp, set())

    # ASP atoms mislabeled as ASH -> must raise click.BadParameter.
    s_bad_ash = _make_pdb_structure([(1, "ASH", asp_atoms)])
    ids_bad_ash = {r.get_full_id() for r in s_bad_ash.get_residues()}
    with pytest.raises(click.BadParameter, match="ASH.*observed C4H4NO3, expected C4H5NO3"):
        compute_charge_summary(s_bad_ash, ids_bad_ash, set())

    # Explicit -l ASP:0 overrides the mismatch cleanly.
    summary_ov = compute_charge_summary(s_bad_asp, ids_bad_asp, set(), ligand_charge="ASP:0")
    assert summary_ov["total_charge"] == 0.0

    # Phosphorylated SEP (-2) passes with dianion atoms, fails with +1H monoanion atoms.
    sep_dianion = [
        ("N", "N"), ("H", "H"), ("CA", "C"), ("HA", "H"), ("C", "C"), ("O", "O"),
        ("CB", "C"), ("HB2", "H"), ("HB3", "H"), ("OG", "O"),
        ("P", "P"), ("O1P", "O"), ("O2P", "O"), ("O3P", "O"),
    ]
    s_sep = _make_pdb_structure([(1, "SEP", sep_dianion)])
    assert compute_charge_summary(s_sep, {r.get_full_id() for r in s_sep.get_residues()}, set())["protein_charge"] == -2.0
    s_sep_mono = _make_pdb_structure([(1, "SEP", [*sep_dianion, ("HO1P", "H")])])
    with pytest.raises(click.BadParameter, match="SEP"):
        compute_charge_summary(s_sep_mono, {r.get_full_id() for r in s_sep_mono.get_residues()}, set())


def test_protonated_c_terminus_hxt_carries_zero_terminal_correction():
    from pdb2reaction.io.charge import compute_charge_summary, infer_present_terminal_cap_ids

    ala_coo = [
        ("N", "N"), ("H", "H"), ("CA", "C"), ("HA", "H"), ("C", "C"), ("O", "O"),
        ("OXT", "O"), ("CB", "C"), ("HB1", "H"), ("HB2", "H"), ("HB3", "H"),
    ]
    ala_cooh = [*ala_coo, ("HXT", "H")]

    s_coo = _make_pdb_structure([(1, "ALA", ala_coo)])
    ids_coo = {r.get_full_id() for r in s_coo.get_residues()}
    ncap, ccap = infer_present_terminal_cap_ids(s_coo, ids_coo)
    assert ccap == ids_coo
    assert compute_charge_summary(s_coo, ids_coo, set(), keep_ncap_ids=ncap, keep_ccap_ids=ccap)["protein_charge"] == -1.0

    s_cooh = _make_pdb_structure([(1, "ALA", ala_cooh)])
    ids_cooh = {r.get_full_id() for r in s_cooh.get_residues()}
    ncap2, ccap2 = infer_present_terminal_cap_ids(s_cooh, ids_cooh)
    assert ccap2 == set()
    # Even if keep_ccap_ids is passed explicitly (as extract does), HXT makes the correction 0.
    res = compute_charge_summary(s_cooh, ids_cooh, set(), keep_ncap_ids=ncap2, keep_ccap_ids=ids_cooh)
    assert res["protein_charge"] == 0.0
    assert res["terminal_corrections"] == []


# ---------------------------------------------------------------------------
# Theme 5: Mass-weighted metric unification for TS mode overlap & --flatten
# ---------------------------------------------------------------------------
def test_ts_reference_mode_uses_mass_weighted_metric_over_soft_positive_mode():
    """Mass-weighted metric prevents PHVA Cartesian mode from matching a soft positive mode."""
    from pysisyphus.Geometry import Geometry
    from pysisyphus.normal_modes import _mw_mode_to_cart, _safe_masses_amu
    from pysisyphus.constants import AMU2AU
    from pysisyphus.tsoptimizers.RSPRFOptimizer import RSPRFOptimizer
    from pdb2reaction.workflows.tsopt import _mode_overlap_with_cartesian

    # Two NH3 units; atoms 5,6 frozen. Construct a saddle Hessian whose mass-weighted
    # lowest mode has a strong N/H mass contrast against a soft positive translation-like mode.
    atoms = ("N", "H", "H", "H", "N", "H", "H", "H")
    coords = np.array([
        [0.0, 0.0, 0.0], [1.9, 0.0, 0.0], [-0.95, 1.65, 0.0], [-0.95, -1.65, 0.0],
        [6.0, 0.0, 0.0], [7.9, 0.0, 0.0], [5.05, 0.0, 1.65], [5.05, 0.0, -1.65],
    ], dtype=float)
    geom = Geometry(atoms=atoms, coords=coords.ravel(), freeze_atoms=[5, 6])

    active_atoms = [0, 1, 2, 3, 4, 7]
    masses_amu = _safe_masses_amu(geom.atomic_numbers)
    m_act = np.repeat(masses_amu[active_atoms], 3)
    m_sqrt = np.sqrt(m_act)

    # Build a synthetic active Hessian with 1 negative mode (N+3H umbrella along z, mass-balanced)
    # and 1 very soft positive mode (N+3H z-translation).
    n = len(active_atoms) * 3
    q_rxn = np.zeros(n)
    q_rxn[2] = -3.0 / np.sqrt(masses_amu[0])
    q_rxn[5] = q_rxn[8] = q_rxn[11] = 1.0 / np.sqrt(masses_amu[1])
    # Convert to mass-weighted and orthogonalize against uniform z-translation on unit A.
    u_trans = np.zeros(n)
    u_trans[[2, 5, 8, 11]] = m_sqrt[[2, 5, 8, 11]]
    u_trans /= np.linalg.norm(u_trans)
    q_rxn = m_sqrt * q_rxn
    q_rxn -= (q_rxn @ u_trans) * u_trans
    q_rxn /= np.linalg.norm(q_rxn)

    # Complete orthonormal basis in MW space and construct H = M^{1/2} H_mw M^{1/2}.
    basis = np.eye(n)
    basis[:, 0] = q_rxn
    basis[:, 1] = u_trans
    Q, _ = np.linalg.qr(basis)
    # Ensure Q[:, 0] == q_rxn, Q[:, 1] == u_trans
    eigs_mw = np.full(n, 0.1)
    eigs_mw[0] = -0.02
    eigs_mw[1] = 1e-4
    H_mw = (Q * eigs_mw) @ Q.T
    H_act = (H_mw * m_sqrt[:, None]) * m_sqrt[None, :]
    H_act = 0.5 * (H_act + H_act.T)

    w_u, V_u = np.linalg.eigh(H_act)
    # PHVA normal mode converted to Cartesian displacement (as --flatten hands off).
    q0_full = np.zeros(len(atoms) * 3)
    for loc_i, atom_i in enumerate(active_atoms):
        q0_full[3 * atom_i:3 * atom_i + 3] = Q[3 * loc_i:3 * loc_i + 3, 0]
    c0_full = np.asarray(
        _mw_mode_to_cart(
            torch.as_tensor(q0_full, dtype=torch.float64),
            torch.as_tensor(masses_amu * AMU2AU, dtype=torch.float64),
        ),
        dtype=float,
    )
    c0_act = np.concatenate([c0_full[3 * i:3 * i + 3] for i in active_atoms])
    c0_act /= np.linalg.norm(c0_act)

    # Confirm the Euclidean overlap bug exists on this system (positive mode beats negative mode).
    ov_euclid = np.abs(V_u.T @ c0_act)
    assert w_u[int(np.argmax(ov_euclid))] > 0.0

    # With mass-weighted metric unification, TSHessianOptimizer picks the true negative root 0.
    opt = RSPRFOptimizer(geom, reference_mode=c0_full, dump=False)
    ov_mw = opt._metric_overlaps(V_u, c0_act)
    selected = opt._select_initial_reference_root(w_u, ov_mw)
    assert selected == 0
    assert w_u[selected] < 0.0

    # _mode_overlap_with_cartesian preserves exact orthonormality between PHVA modes.
    modes_t = torch.as_tensor(Q.T, dtype=torch.float64)
    assert _mode_overlap_with_cartesian(modes_t, 0, masses_amu, active_atoms, c0_full) == pytest.approx(1.0, abs=1e-12)
    assert _mode_overlap_with_cartesian(modes_t, 1, masses_amu, active_atoms, c0_full) == pytest.approx(0.0, abs=1e-12)
