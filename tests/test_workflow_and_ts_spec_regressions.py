"""Regression tests for TS mode matching vectorization and workflow specification updates in pdb2reaction."""

from __future__ import annotations

import csv
import json
import math
import time
from pathlib import Path
from types import SimpleNamespace

import click
import numpy as np
import pytest
from click.testing import CliRunner


# ---------------------------------------------------------------------------
# TS exact physical mode matching vectorization
# ---------------------------------------------------------------------------
def test_match_exact_physical_mode_batch_matches_legacy_scalar_loop():
    from functools import partial
    import torch
    from ase.data import atomic_masses
    from pysisyphus.tsoptimizers.RSIRFOptimizer import RSIRFOptimizer

    rng = np.random.default_rng(20261231)
    n_atoms = 80
    n_dof = 3 * n_atoms
    # Row i is normal mode i (shape: n_modes x n_dof), matching PHVA layout.
    raw = rng.normal(size=(n_dof, n_dof))
    modes_np, _ = np.linalg.qr(raw)
    modes = torch.as_tensor(modes_np, dtype=torch.float64)
    freqs = np.concatenate(([-320.0, -45.0], np.linspace(15.0, 3200.0, n_dof - 2)))
    neg_mask = freqs < -5.0
    # Use realistic atomic numbers (C=6, N=7, O=8, H=1) so masses vary across atoms.
    z_choices = np.array([1, 6, 7, 8], dtype=int)
    atomic_numbers = rng.choice(z_choices, size=n_atoms)
    masses = np.array([atomic_masses[int(z)] for z in atomic_numbers], dtype=float)
    mass_sqrt = np.sqrt(np.repeat(masses, 3))

    def make_opt(coord_type: str, ref_mode, ts_mode, internal=None):
        opt = RSIRFOptimizer.__new__(RSIRFOptimizer)
        opt._using_active_dofs = False
        opt._active_dof_indices = None
        opt.saddle_imaginary_threshold_cm = 5.0
        opt.roots = [0]
        opt.ts_modes = [ts_mode]
        opt.cur_H = None
        opt._last_exact_physical_mode = None
        opt.geometry = SimpleNamespace(
            coord_type=coord_type,
            atomic_numbers=atomic_numbers,
            masses_rep=np.repeat(masses, 3),
            coords=np.zeros(ts_mode.size),
            cart_coords=np.zeros(n_dof),
            freeze_atoms=[],
            internal=internal,
        )
        opt.reference_mode = ref_mode
        return opt

    projection_info = {"active_atoms": list(range(n_atoms))}
    cur_mode = rng.normal(size=n_dof)
    cur_mode /= np.linalg.norm(cur_mode)

    # 1) reference_mode=None, Cartesian: batch vs scalar loop agree to <1e-13.
    opt_cart = make_opt("cart", None, cur_mode)
    mfm_cart = partial(
        opt_cart._recovery_mode_from_mw,
        projection_info=projection_info,
        internal_jacobian=None,
        hessian_size=n_dof,
    )
    opt_cart._match_exact_physical_mode(
        freqs, modes, neg_mask, n_dof, mfm_cart,
        allow_batch=True, batch_projection_info=projection_info, batch_hessian_size=n_dof,
    )
    res_batch = (
        opt_cart._last_exact_target_mode_index,
        opt_cart._last_exact_target_mode_overlap,
        opt_cart._last_exact_target_mode_is_negative,
    )
    opt_cart._match_exact_physical_mode(
        freqs, modes, neg_mask, n_dof, mfm_cart,
        allow_batch=False,
    )
    res_loop = (
        opt_cart._last_exact_target_mode_index,
        opt_cart._last_exact_target_mode_overlap,
        opt_cart._last_exact_target_mode_is_negative,
    )
    assert res_batch[0] == res_loop[0] and res_batch[2] == res_loop[2]
    assert abs(res_batch[1] - res_loop[1]) < 1e-13

    # 2) reference_mode provided: batch vs scalar loop agree to <1e-13.
    ref_mode = modes_np[0] / mass_sqrt
    ref_mode /= np.linalg.norm(ref_mode)
    opt_ref = make_opt("cart", ref_mode, cur_mode)
    mfm_ref = partial(
        opt_ref._recovery_mode_from_mw,
        projection_info=projection_info,
        internal_jacobian=None,
        hessian_size=n_dof,
    )
    opt_ref._match_exact_physical_mode(
        freqs, modes, neg_mask, n_dof, mfm_ref,
        allow_batch=True, batch_projection_info=projection_info, batch_hessian_size=n_dof,
    )
    rb = (
        opt_ref._last_exact_target_mode_index,
        opt_ref._last_exact_target_mode_overlap,
        opt_ref._last_exact_target_mode_is_negative,
    )
    opt_ref._match_exact_physical_mode(
        freqs, modes, neg_mask, n_dof, mfm_ref,
        allow_batch=False,
    )
    rl = (
        opt_ref._last_exact_target_mode_index,
        opt_ref._last_exact_target_mode_overlap,
        opt_ref._last_exact_target_mode_is_negative,
    )
    assert (rb[0], rb[2]) == (rl[0], rl[2]) == (0, True)
    assert abs(rb[1] - rl[1]) < 1e-13

    # 3) Internal coordinates (B Jacobian): batch vs scalar loop agree to <1e-13.
    n_int = 40
    B_mat = rng.normal(size=(n_int, n_dof))
    cur_int = rng.normal(size=n_int)
    cur_int /= np.linalg.norm(cur_int)
    opt_int = make_opt("redund", None, cur_int, internal=SimpleNamespace(B=B_mat))
    mfm_int = partial(
        opt_int._recovery_mode_from_mw,
        projection_info=projection_info,
        internal_jacobian=B_mat,
        hessian_size=n_int,
    )
    opt_int._match_exact_physical_mode(
        freqs, modes, neg_mask, n_int, mfm_int,
        allow_batch=True,
        batch_projection_info=projection_info,
        batch_internal_jacobian=B_mat,
        batch_hessian_size=n_int,
    )
    ib = (
        opt_int._last_exact_target_mode_index,
        opt_int._last_exact_target_mode_overlap,
        opt_int._last_exact_target_mode_is_negative,
    )
    opt_int._match_exact_physical_mode(
        freqs, modes, neg_mask, n_int, mfm_int,
        allow_batch=False,
    )
    il = (
        opt_int._last_exact_target_mode_index,
        opt_int._last_exact_target_mode_overlap,
        opt_int._last_exact_target_mode_is_negative,
    )
    assert (ib[0], ib[2]) == (il[0], il[2])
    assert abs(ib[1] - il[1]) < 1e-13


def test_match_exact_physical_mode_batch_is_fast_at_large_dof():
    from functools import partial
    import torch
    from pysisyphus.tsoptimizers.RSIRFOptimizer import RSIRFOptimizer

    rng = np.random.default_rng(7)
    n_atoms = 300
    n_dof = 3 * n_atoms
    modes_np = rng.normal(size=(n_dof, n_dof))
    modes_np /= np.linalg.norm(modes_np, axis=1, keepdims=True)
    modes = torch.as_tensor(modes_np, dtype=torch.float64)
    freqs = np.concatenate(([-250.0], np.linspace(10.0, 3000.0, n_dof - 1)))
    neg_mask = freqs < -5.0
    cur_mode = modes_np[0].copy()
    opt = RSIRFOptimizer.__new__(RSIRFOptimizer)
    opt._using_active_dofs = False
    opt._active_dof_indices = None
    opt.saddle_imaginary_threshold_cm = 5.0
    opt.roots = [0]
    opt.ts_modes = [cur_mode]
    opt.cur_H = None
    opt._last_exact_physical_mode = None
    opt.geometry = SimpleNamespace(
        coord_type="cart",
        atomic_numbers=np.full(n_atoms, 6, dtype=int),
        masses_rep=np.full(n_dof, 12.011, dtype=float),
        coords=np.zeros(n_dof),
        cart_coords=np.zeros(n_dof),
        freeze_atoms=[],
        internal=None,
    )
    opt.reference_mode = None
    proj = {"active_atoms": list(range(n_atoms))}
    mfm = partial(opt._recovery_mode_from_mw, projection_info=proj, internal_jacobian=None, hessian_size=n_dof)

    t0 = time.perf_counter()
    opt._match_exact_physical_mode(
        freqs, modes, neg_mask, n_dof, mfm,
        allow_batch=True, batch_projection_info=proj, batch_hessian_size=n_dof,
    )
    dt = time.perf_counter() - t0
    assert opt._last_exact_target_mode_index == 0
    assert opt._last_exact_target_mode_is_negative is True
    assert opt._last_exact_target_mode_overlap > 0.999999
    assert dt < 1.0


# ---------------------------------------------------------------------------
# Reject integer atom indices on PDBs with removed altloc records
# ---------------------------------------------------------------------------
_ALTLOC_PDB = """\
ATOM      1  CA AALA A   1       0.000   0.000   0.000  0.70 10.00           C
ATOM      2  CA BALA A   1       0.100   0.000   0.000  0.30 10.00           C
ATOM      3  CB  ALA A   1       1.500   0.000   0.000  1.00 10.00           C
END
"""

_CLEAN_PDB = """\
ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 10.00           C
ATOM      2  CB  ALA A   1       1.500   0.000   0.000  1.00 10.00           C
END
"""


def test_altloc_pdb_rejects_integer_indices_but_allows_residue_selectors(tmp_path):
    from pdb2reaction.core.utils import (
        load_pdb_atom_metadata,
        parse_scan_list_quads,
        prepare_input_structure,
        reject_altloc_integer_indices,
    )

    alt_pdb = tmp_path / "alt.pdb"
    alt_pdb.write_text(_ALTLOC_PDB, encoding="utf-8")
    prep = prepare_input_structure(alt_pdb)
    try:
        assert prep.has_altloc_removed
        assert prep.altloc_removed_count == 1
        with pytest.raises(click.BadParameter, match="fix-altloc"):
            reject_altloc_integer_indices(prep, [0], option_name="--freeze-atoms")

        atom_meta = load_pdb_atom_metadata(prep.geom_path)
        with pytest.raises(click.BadParameter, match="fix-altloc"):
            parse_scan_list_quads(
                "[(1, 2, 1.0, 2.0)]",
                expected_len=1,
                one_based=True,
                atom_meta=atom_meta,
                option_name="-s",
                forbid_int_indices=prep.has_altloc_removed,
                altloc_source=str(alt_pdb),
            )
        # Residue/atom string selector remains allowed.
        quads, _ = parse_scan_list_quads(
            "[('CA ALA 1', 'CB ALA 1', 1.0, 2.0)]",
            expected_len=1,
            one_based=True,
            atom_meta=atom_meta,
            option_name="-s",
            forbid_int_indices=prep.has_altloc_removed,
            altloc_source=str(alt_pdb),
        )
        assert len(quads) == 1
    finally:
        prep.cleanup()

    clean_pdb = tmp_path / "clean.pdb"
    clean_pdb.write_text(_CLEAN_PDB, encoding="utf-8")
    prep_clean = prepare_input_structure(clean_pdb)
    try:
        assert not prep_clean.has_altloc_removed
        reject_altloc_integer_indices(prep_clean, [0], option_name="--freeze-atoms")
    finally:
        prep_clean.cleanup()


# ---------------------------------------------------------------------------
# extract warns on missing-loop termini without altering atom selection
# ---------------------------------------------------------------------------
_MISSING_LOOP_PDB = """\
ATOM      1  N   ALA A  10       0.000   0.000   0.000  1.00 10.00           N
ATOM      2  CA  ALA A  10       1.450   0.000   0.000  1.00 10.00           C
ATOM      3  C   ALA A  10       2.000   1.400   0.000  1.00 10.00           C
ATOM      4  O   ALA A  10       1.300   2.400   0.000  1.00 10.00           O
ATOM      5  H   ALA A  10      -0.500   0.850   0.000  1.00 10.00           H
ATOM      6  N   GLY A  15      12.000   0.000   0.000  1.00 10.00           N
ATOM      7  CA  GLY A  15      13.450   0.000   0.000  1.00 10.00           C
ATOM      8  C   GLY A  15      14.000   1.400   0.000  1.00 10.00           C
ATOM      9  O   GLY A  15      13.300   2.400   0.000  1.00 10.00           O
ATOM     10  OXT GLY A  15      15.250   1.500   0.000  1.00 10.00           O
ATOM     11  H   GLY A  15      11.500   0.850   0.000  1.00 10.00           H
END
"""

_CONTIGUOUS_PEPTIDE_PDB = """\
ATOM      1  N   ALA A  10       0.000   0.000   0.000  1.00 10.00           N
ATOM      2  CA  ALA A  10       1.450   0.000   0.000  1.00 10.00           C
ATOM      3  C   ALA A  10       2.000   1.400   0.000  1.00 10.00           C
ATOM      4  O   ALA A  10       1.300   2.400   0.000  1.00 10.00           O
ATOM      5  H   ALA A  10      -0.500   0.850   0.000  1.00 10.00           H
ATOM      6  N   GLY A  11       3.330   1.400   0.000  1.00 10.00           N
ATOM      7  CA  GLY A  11       4.050   2.660   0.000  1.00 10.00           C
ATOM      8  C   GLY A  11       5.550   2.660   0.000  1.00 10.00           C
ATOM      9  O   GLY A  11       6.150   3.730   0.000  1.00 10.00           O
ATOM     10  OXT GLY A  11       6.200   1.600   0.000  1.00 10.00           O
ATOM     11  H   GLY A  11       3.800   0.520   0.000  1.00 10.00           H
END
"""


def test_extract_warns_on_missing_loop_termini(tmp_path, capsys):
    from Bio.PDB import PDBParser
    from pdb2reaction.workflows.extract import (
        _detect_missing_loop_termini,
        _warn_missing_loop_termini,
    )

    parser = PDBParser(QUIET=True)
    gap_pdb = tmp_path / "missing_loop.pdb"
    gap_pdb.write_text(_MISSING_LOOP_PDB, encoding="utf-8")
    struct = parser.get_structure("gap", str(gap_pdb))
    selected = {res.get_full_id() for m in struct for c in m for res in c}

    findings = _detect_missing_loop_termini(struct, selected, {})
    assert len(findings) == 2
    assert {side for _, side, _ in findings} == {"C", "N"}
    _warn_missing_loop_termini(struct, selected, {})
    err = capsys.readouterr().err
    assert "missing-loop" in err.lower()

    contig_pdb = tmp_path / "contiguous.pdb"
    contig_pdb.write_text(_CONTIGUOUS_PEPTIDE_PDB, encoding="utf-8")
    struct_ok = parser.get_structure("ok", str(contig_pdb))
    selected_ok = {res.get_full_id() for m in struct_ok for c in m for res in c}
    assert _detect_missing_loop_termini(struct_ok, selected_ok, {}) == []


# ---------------------------------------------------------------------------
# Nonlinear symmetry number tolerance (0.01 A) and C1 vs fallback
# ---------------------------------------------------------------------------
def test_symmetry_number_pdb_rounding_and_c1_vs_fallback(monkeypatch):
    import pymsym
    from thermoanalysis.QCData import detect_point_group_and_symmetry_number

    # Rotated + PDB-rounded H2O must still be C2v (sigma=2, source="auto").
    h2o = np.array([[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]])
    theta = 0.73
    rot = np.array(
        [
            [math.cos(theta), -math.sin(theta), 0.0],
            [math.sin(theta), math.cos(theta), 0.0],
            [0.0, 0.0, 1.0],
        ]
    )
    h2o_pdb = np.round(h2o @ rot.T, 3)
    assert detect_point_group_and_symmetry_number([8, 1, 1], h2o_pdb) == (
        "C2v",
        2,
        "auto",
    )

    # Genuine asymmetric C1 molecule returns ("C1", 1, "auto"), not "auto-fallback".
    chfclbr = [
        [0.0, 0.0, 0.0],
        [1.09, 0.0, 0.0],
        [-0.45, 1.28, 0.0],
        [-0.59, -0.83, 1.44],
        [-0.64, -0.90, -1.56],
    ]
    assert detect_point_group_and_symmetry_number([6, 1, 9, 17, 35], chfclbr) == (
        "C1",
        1,
        "auto",
    )

    # Distorted H2O (0.008 A bond asymmetry) must not be over-symmetrized to C2v.
    v = h2o[1] / np.linalg.norm(h2o[1])
    h2o_dist = h2o.copy()
    h2o_dist[1] += 0.008 * v
    pg, sigma, src = detect_point_group_and_symmetry_number([8, 1, 1], h2o_dist)
    assert pg == "Cs" and sigma == 1 and src == "auto"

    # Real detector exception still maps to "auto-fallback".
    class _Broken:
        def __init__(self, *args, **kwargs):
            raise RuntimeError("boom")

    monkeypatch.setattr(pymsym, "Context", _Broken)
    assert detect_point_group_and_symmetry_number([8, 1, 1], h2o) == (
        "C1",
        1,
        "auto-fallback",
    )


# ---------------------------------------------------------------------------
# IRC gradient convergence beats predictor exhaustion (without energy rise)
# ---------------------------------------------------------------------------
def test_irc_gradient_convergence_outranks_predictor_exhaustion(tmp_path):
    from pysisyphus.Geometry import Geometry
    from pysisyphus.irc.IRC import IRC

    class _FlatStepIRC(IRC):
        def __init__(self, *args, energy_rise: bool = False, **kwargs):
            self._energy_rise = energy_rise
            super().__init__(*args, **kwargs)

        def prepare(self, direction):
            super().prepare(direction)
            self.past_inflection = True

        def step(self):
            self.integration_stop_requested = True
            self.integration_stop_reason = (
                "Predictor integration exhausted before reaching its requested step length."
            )
            if self._energy_rise:
                self.coords = self.coords + np.array([0.05, 0.0, 0.0])

    class _ShallowCalc:
        def __init__(self, rise: bool = False):
            self.rise = rise

        def get_forces(self, atoms, coords):
            e = float(coords[0]) if self.rise else 0.0
            return {"energy": e, "forces": np.array([-1.0e-5, 0.0, 0.0])}

        get_energy = get_forces

    # Without energy rise: gradient converged wins over predictor exhaustion.
    g1 = Geometry(("H",), np.zeros(3), coord_type="cart")
    g1.set_calculator(_ShallowCalc(rise=False))
    irc1 = _FlatStepIRC(g1, out_dir=tmp_path / "ok", downhill=True, energy_rise=False)
    irc1.init_hessian = np.eye(3)
    irc1.irc("downhill")
    assert irc1.converged is True

    # With energy rise: must NOT report converged.
    g2 = Geometry(("H",), np.zeros(3), coord_type="cart")
    g2.set_calculator(_ShallowCalc(rise=True))
    irc2 = _FlatStepIRC(g2, out_dir=tmp_path / "rise", downhill=True, energy_rise=True)
    irc2.init_hessian = np.eye(3)
    irc2.irc("downhill")
    assert irc2.converged is False


# ---------------------------------------------------------------------------
# IRC past_inflection uses max active gradient (no spectator dilution)
# ---------------------------------------------------------------------------
def test_irc_past_inflection_not_diluted_by_spectator_atoms():
    from pysisyphus.irc.IRC import IRC

    irc = IRC.__new__(IRC)
    irc.rms_grad_thresh = 1.0e-3
    irc._act_dofs = np.arange(3609)
    grad = np.zeros(3609, dtype=float)
    grad[0] = 0.045  # reactive atom force; RMS = 0.045/sqrt(3609) = 7.49e-4 < 1e-3
    irc.geometry = SimpleNamespace(gradient=grad)
    rms = irc.active_rms_gradient()
    assert rms < irc.rms_grad_thresh
    assert irc._past_inflection_reached(rms) is True


# ---------------------------------------------------------------------------
# Dihedral plotting unwrap (CSV stays wrapped, RBF interpolation continuous)
# ---------------------------------------------------------------------------
def test_dihedral_plot_unwrap_prevents_180_seam_artifact():
    from scipy.interpolate import Rbf
    from pdb2reaction.domain.scan_coordinates import (
        is_dihedral_axis_series,
        unwrap_dihedral_plot_values,
    )

    targets = np.array([100.0, 140.0, 180.0, 220.0, 260.0])
    wrapped = np.array([100.2, 140.1, -179.8, -140.1, -99.9])
    unwrapped = unwrap_dihedral_plot_values(wrapped, targets)
    np.testing.assert_allclose(unwrapped, [100.2, 140.1, 180.2, 219.9, 260.1], atol=1e-9)
    # Input wrapped array is untouched (CSV stays in [-180, 180]).
    assert wrapped[3] == pytest.approx(-140.1)

    # 2D RBF on unwrapped coordinates stays smooth across 180 deg.
    d1_t, d2_t = np.meshgrid(targets, [1.5, 2.0, 2.5])
    d1_w = ((d1_t + 180.0) % 360.0) - 180.0
    z = 5.0 * (1.0 - np.cos(np.deg2rad(d1_t))) + 2.0 * (d2_t - 2.0) ** 2
    d1_u = unwrap_dihedral_plot_values(d1_w.ravel(), d1_t.ravel())
    rbf = Rbf((d1_u - 100.0) / 160.0, (d2_t.ravel() - 1.5) / 1.0, z.ravel(), function="multiquadric")
    val_at_180 = float(rbf((180.0 - 100.0) / 160.0, (2.0 - 1.5) / 1.0))
    assert val_at_180 == pytest.approx(10.0, abs=0.5)

    assert is_dihedral_axis_series("d1_dihedral_1_2_3_4_deg") is True
    assert is_dihedral_axis_series("d1_angle_1_2_3_deg", "deg", [90.0, 120.0]) is False
    assert is_dihedral_axis_series(None, "deg", [170.0, 190.0]) is True


# ---------------------------------------------------------------------------
# xyz_string_with_energy writes unbiased energy only (never biased energy)
# ---------------------------------------------------------------------------
def test_xyz_string_with_energy_overwrites_biased_comment():
    from pdb2reaction.core.utils import xyz_string_with_energy

    class _BiasedGeom:
        def as_xyz(self):
            return "1\n-1.234567890000\nH 0.0 0.0 0.0\n"

    unbiased = xyz_string_with_energy(_BiasedGeom(), energy=-2.5)
    assert unbiased.splitlines()[1] == "-2.500000000000"
    nonfinite = xyz_string_with_energy(_BiasedGeom(), energy=float("nan"))
    assert nonfinite.splitlines()[1] == ""


def test_restrained_optimizer_xyz_outputs_write_unbiased_energy_only(tmp_path):
    import torch
    from pysisyphus.constants import ANG2BOHR
    from pysisyphus.Geometry import Geometry
    from pysisyphus.optimizers.LBFGS import LBFGS
    from pysisyphus.optimizers.RFOptimizer import RFOptimizer
    from pdb2reaction.io.xyz_trajectory import parse_xyz_energy_comment
    from pdb2reaction.workflows._hessian_device import HessianDeviceCalculator
    from pdb2reaction.workflows.restraints import HarmonicBiasCalculator

    class _BaseDimer:
        def __init__(self, e0: float = -1.25, r_eq_ang: float = 1.0):
            self.e0 = e0
            self.r_eq = r_eq_ang * ANG2BOHR

        def get_forces(self, atoms, coords):
            c = np.asarray(coords, dtype=float).reshape(2, 3)
            diff = c[1] - c[0]
            r = float(np.linalg.norm(diff))
            k = 0.2
            e = self.e0 + 0.5 * k * (r - self.r_eq) ** 2
            u = diff / r
            f1 = -k * (r - self.r_eq) * u
            return {"energy": e, "forces": np.concatenate((-f1, f1))}

        get_energy = get_forces

        def get_hessian(self, atoms, coords):
            res = self.get_forces(atoms, coords)
            res["hessian"] = torch.eye(6, dtype=torch.float64) * 0.2
            return res

    base = _BaseDimer(e0=-1.25, r_eq_ang=1.0)
    biased = HarmonicBiasCalculator(base, k=50.0, pairs=[(0, 1, 2.0)])
    coords0 = np.array([0.0, 0.0, 0.0, 1.4 * ANG2BOHR, 0.0, 0.0])

    # LBFGS with dump=True: final_geometry.xyz and every frame in optimization_trj.xyz
    # must carry the unbiased base energy, never the biased energy.
    geom = Geometry(("H", "H"), coords0.copy(), coord_type="cart")
    geom.set_calculator(biased)
    opt = LBFGS(geom, out_dir=tmp_path / "lbfgs", dump=True, max_cycles=10)
    opt.run()

    final_unbiased = base.get_energy(geom.atoms, geom.cart_coords)["energy"]
    assert geom.energy > final_unbiased + 1e-3  # restraint penalty is non-trivial
    final_xyz = (tmp_path / "lbfgs" / "final_geometry.xyz").read_text(encoding="utf-8")
    final_comment_e = parse_xyz_energy_comment(final_xyz.splitlines()[1])[0]
    assert final_comment_e == pytest.approx(final_unbiased, abs=1e-7)

    trj_lines = (tmp_path / "lbfgs" / "optimization_trj.xyz").read_text(encoding="utf-8").splitlines()
    assert len(trj_lines) >= 4 and len(trj_lines) % 4 == 0
    for start in range(0, len(trj_lines), 4):
        frame_e = parse_xyz_energy_comment(trj_lines[start + 1])[0]
        c0 = np.array([float(x) for x in trj_lines[start + 2].split()[1:4]]) * ANG2BOHR
        c1 = np.array([float(x) for x in trj_lines[start + 3].split()[1:4]]) * ANG2BOHR
        expected = base.get_energy(("H", "H"), np.concatenate((c0, c1)))["energy"]
        assert frame_e == pytest.approx(expected, abs=1e-7)

    # copy_all preserves unbiased XYZ energy too.
    copied_e = parse_xyz_energy_comment(geom.copy_all().as_xyz().splitlines()[1])[0]
    assert copied_e == pytest.approx(final_unbiased, abs=1e-7)

    # HessianDeviceCalculator(HarmonicBiasCalculator(...)) + RFOptimizer preserves true_energy.
    geom_rfo = Geometry(("H", "H"), coords0.copy(), coord_type="cart")
    geom_rfo.set_calculator(HessianDeviceCalculator(biased, torch.device("cpu")))
    rfo = RFOptimizer(geom_rfo, out_dir=tmp_path / "rfo", max_cycles=5)
    rfo.run()
    rfo_unbiased = base.get_energy(geom_rfo.atoms, geom_rfo.cart_coords)["energy"]
    rfo_xyz = (tmp_path / "rfo" / "final_geometry.xyz").read_text(encoding="utf-8")
    assert parse_xyz_energy_comment(rfo_xyz.splitlines()[1])[0] == pytest.approx(rfo_unbiased, abs=1e-7)

    # Exact zero base energy with positive restraint still writes 0.0 (never leaks biased).
    zero_base = _BaseDimer(e0=0.0, r_eq_ang=1.4)
    zero_biased = HarmonicBiasCalculator(zero_base, k=50.0, pairs=[(0, 1, 2.0)])
    geom_z = Geometry(("H", "H"), coords0.copy(), coord_type="cart")
    geom_z.set_calculator(zero_biased)
    assert geom_z.energy > 1e-2
    assert parse_xyz_energy_comment(geom_z.as_xyz().splitlines()[1])[0] == pytest.approx(0.0, abs=1e-8)


# ---------------------------------------------------------------------------
# summary.json.bk backup + warning; trj2fig CSV 2-column 8-digit
# ---------------------------------------------------------------------------
def test_trj2fig_and_energy_diagram_backup_existing_summary_json(tmp_path):
    from pdb2reaction.io import energy_diagram, trj2fig

    existing_payload = {"command": "all", "marker": "original-summary"}
    summary = tmp_path / "summary.json"
    summary.write_text(json.dumps(existing_payload), encoding="utf-8")

    # trj2fig --out-json backs up summary.json -> summary.json.bk with warning
    trj = tmp_path / "traj.xyz"
    trj.write_text(
        "1\n-10.12345678\nH 0.0 0.0 0.0\n1\n-10.22345678\nH 0.0 0.0 1.0\n",
        encoding="utf-8",
    )
    runner = CliRunner()
    res = runner.invoke(
        trj2fig.cli,
        ["-i", str(trj), "-o", str(tmp_path / "e.csv"), "-r", "none", "--unit", "hartree", "--out-json"],
    )
    assert res.exit_code == 0, res.output
    assert "summary.json.bk" in res.output
    assert json.loads((tmp_path / "summary.json.bk").read_text()) == existing_payload
    assert json.loads(summary.read_text())["command"] == "trj2fig"

    # -r none --unit hartree produces 2 columns with 8 decimal digits.
    with (tmp_path / "e.csv").open(newline="", encoding="utf-8") as fh:
        rows = list(csv.reader(fh))
    assert rows[0] == ["frame", "energy_hartree"]
    assert rows[1] == ["0", "-10.12345678"]
    assert rows[2] == ["1", "-10.22345678"]

    # energy-diagram --out-json also backs up summary.json -> summary.json.bk
    res2 = runner.invoke(
        energy_diagram.cli,
        ["-i", "[0.0, 10.0, -5.0]", "-o", str(tmp_path / "diag.png"), "--out-json"],
    )
    assert res2.exit_code == 0, res2.output
    assert "summary.json.bk" in res2.output
    assert json.loads((tmp_path / "summary.json.bk").read_text())["command"] == "trj2fig"
    assert json.loads(summary.read_text())["command"] == "energy-diagram"


# ---------------------------------------------------------------------------
# Force-gated TS plateau stop unification with mlmm
# ---------------------------------------------------------------------------
def test_p2r_plateau_unified_with_mlmm():
    from pdb2reaction.core.defaults import HESSIAN_DIMER_CLI_KW, OPT_BASE_KW, RSIRFO_KW
    from pdb2reaction.workflows.all import _tsopt_continuation_decision

    assert OPT_BASE_KW["energy_plateau"] is False
    assert RSIRFO_KW["energy_plateau"] is True
    assert HESSIAN_DIMER_CLI_KW["lbfgs"]["energy_plateau"] is True

    # Force-converged plateau with n_imag=1 continues to IRC.
    dec_ok = _tsopt_continuation_decision(
        {
            "optimization_status": "converged",
            "stopped_on_energy_plateau": True,
            "hessian_status": "completed",
            "saddle_validation": "first_order",
            "n_imaginary_modes": 1,
            "imaginary_frequencies_cm": [-300.0],
            "reaction_mode_index": 0,
            "reaction_mode_frequency_cm": -300.0,
        },
        skip_final_freq=False,
    )
    assert dec_ok["continue_irc"] is True
    assert dec_ok["stopped_on_energy_plateau"] is True

    # Plateau with n_imag=2 does NOT continue to IRC.
    dec_hosp = _tsopt_continuation_decision(
        {
            "optimization_status": "converged",
            "stopped_on_energy_plateau": True,
            "hessian_status": "completed",
            "saddle_validation": "higher_order",
            "n_imaginary_modes": 2,
            "imaginary_frequencies_cm": [-300.0, -50.0],
            "reaction_mode_index": 0,
            "reaction_mode_frequency_cm": -300.0,
        },
        skip_final_freq=False,
    )
    assert dec_hosp["continue_irc"] is False
    assert dec_hosp["reason"] == "plateau_not_first_order_saddle"


# ---------------------------------------------------------------------------
# UMA unused args removed + uma_inference_settings / uma_overrides YAML
# ---------------------------------------------------------------------------
def test_uma_removed_unused_args_and_yaml_passthrough(monkeypatch):
    from dataclasses import dataclass, field
    from pdb2reaction.core.defaults import UMA_CALC_KW

    for removed in ("max_neigh", "radius", "r_edges"):
        assert removed not in UMA_CALC_KW
    assert "uma_inference_settings" in UMA_CALC_KW
    assert "uma_overrides" in UMA_CALC_KW

    pytest.importorskip("fairchem.core")
    from pdb2reaction.backends import uma as uma_mod
    from pdb2reaction.backends.base import BackendError

    if uma_mod._UMAInferenceSettings is None:
        @dataclass
        class _FakeInferenceSettings:
            tf32: bool = False
            activation_checkpointing: bool = False
            merge_mole: bool = True
            compile: bool = False
            external_graph_gen: bool = False
            internal_graph_gen_version: int = 2
            base_precision_dtype: str = "float32"
            max_atoms: int | None = None
            predict_untrained_forces: set[str] = field(default_factory=set)

        monkeypatch.setattr(uma_mod, "_UMAInferenceSettings", _FakeInferenceSettings)

    settings = uma_mod._uma_inference_settings(
        "fp32",
        analytical_hessian=False,
        parallel=False,
        uma_inference_settings={"max_atoms": 512, "predict_untrained_forces": ["omol"]},
    )
    assert settings.max_atoms == 512
    assert settings.predict_untrained_forces == {"omol"}

    with pytest.raises((ValueError, BackendError), match="uma_inference_settings"):
        uma_mod._uma_inference_settings(
            "fp32",
            analytical_hessian=False,
            parallel=False,
            uma_inference_settings={"nonexistent_flag": True},
        )

    assert uma_mod._normalize_uma_predictor_overrides(None) is None
    assert uma_mod._normalize_uma_predictor_overrides({"backbone": {"cutoff": 6.0}}) == {
        "backbone": {"cutoff": 6.0}
    }
    with pytest.raises((ValueError, BackendError), match="uma_overrides must be a mapping"):
        uma_mod._normalize_uma_predictor_overrides(["bad"])


# ---------------------------------------------------------------------------
# GJF _format_like outputs at least 6 decimal places (preserving >=7)
# ---------------------------------------------------------------------------
def test_gjf_format_like_min_six_decimals():
    from pdb2reaction.core.utils import _format_like

    assert _format_like("0.", 1.523481) == "1.523481"
    assert _format_like("1.5", 1.523481) == "1.523481"
    assert _format_like("0.00000", 2.5) == "2.500000"
    assert _format_like("0.00000000", 1.23456789) == "1.23456789"
