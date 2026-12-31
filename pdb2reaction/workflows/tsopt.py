"""Transition-state optimization with Dimer and rational-function methods."""
# DOMAIN_PURE

from __future__ import annotations

from pdb2reaction.cli.completion import completion_guard, record_completion

import contextlib
import gc
from copy import deepcopy
from itertools import islice
import logging
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import click
from pdb2reaction.core.output import emit
import numpy as np
import torch
from ase import Atoms
from ase.data import atomic_masses
import ase.units as units
from ase.io import write

# ---------------- pysisyphus / pdb2reaction imports ----------------
from pysisyphus.helpers import geom_loader
from pysisyphus.optimizers.LBFGS import LBFGS
from pysisyphus.optimizers.exceptions import OptimizationError, ZeroStepLength
from pysisyphus.intcoords.exceptions import RebuiltInternalsException
from pysisyphus.constants import BOHR2ANG, AMU2AU, AU2EV
from pysisyphus._array import active_square
from pysisyphus.calculators.Dimer import Dimer  # Dimer calculator (orientation-projected forces)
from pysisyphus.tr_projection import (
    active_tr_basis,
    compact_project_hessian,
    full_cartesian_tr_basis,
    normalize_tr_projection_mode,
    project_hessian_inplace,
)

# Additional TS optimizer classes for --opt-mode trim, rsprfo
from pysisyphus.tsoptimizers.TRIM import TRIM
from pysisyphus.tsoptimizers.RSPRFOptimizer import RSPRFOptimizer

# RS-I-RFO optimizer (transition state)
from pysisyphus.tsoptimizers.RSIRFOptimizer import RSIRFOptimizer  # type: ignore

# local helpers from pdb2reaction
from pdb2reaction.backends import (
    BackendError,
    create_calculator,
    fp64_rerun_available,
    normalize_hessian_calc_mode,
)
from pdb2reaction.core.defaults import (
    GEOM_KW_DEFAULT,
    THRESH_CHOICES,
    UMA_CALC_KW,
    FREQ_KW,
    OPT_BASE_KW,
    TSOPT_MODE_ALIASES,
    TS_IMAG_SOFT_WARN_CM,
    OUT_DIR_TSOPT,
    HESSIAN_DIMER_CLI_KW,
    RSIRFO_KW,
    DEFAULT_UMA_MODEL,
    apply_backend_defaults,
)
from pdb2reaction.core.utils import (
    resolve_freeze_atoms,
    apply_yaml_overrides,
    unused_nested_yaml_sections,
    pretty_block,
    format_geom_for_echo,
    emit_dry_run_complete,
    format_elapsed,
    normalize_choice,
    prepared_cli_input,
    validate_charge_spin_for_prepared,
    set_convert_file_enabled,
    convert_xyz_like_outputs,
    strip_inherited_keys,
    resolve_shared_optimizer_value,
    yaml_section_has_key,
    cli_param_overridden,
    yaml_freeze_to_internal,
    _parse_freeze_atoms,
    merge_freeze_atom_indices,
    reject_altloc_integer_indices,
    echo_resolved_device,
    PreparedInputStructure,
    emit_optimizer_terminal_status,
    optimizer_cycle_count,
    optimizer_final_forces,
    optimizer_terminal_status,
    optional_positive_int,
)
from pdb2reaction.cli.common_options import (
    add_solvent_xtb_cmd_option,
    apply_solvent_xtb_cmd_override,
    add_ml_charge_spin_options,
    add_precision_option, add_compile_option, add_backend_model_option,
    add_calc_file_option,
    add_deterministic_option, add_allow_charge_mult_mismatch_option,
    add_coord_type_option,
    add_print_every_option,
    add_dft_calculator_options,
)
from pdb2reaction.cli.decorators import load_merged_yaml_cfg, _write_error_json, render_cli_exception
from pdb2reaction.io.path_mode_cache import read_reference_mode_candidates
from pdb2reaction.workflows._hessian_device import HessianDeviceCalculator, explicit_hessian_device
from pdb2reaction.workflows.freq import (
    _torch_device,
    _safe_masses_amu,
    _mass_weighted_hessian,
    _calc_full_hessian_torch,
    _calc_energy,
    _dump_hessian_file,
    _write_mode_trj_and_pdb,
    _frequencies_cm_and_modes,
)
from pysisyphus.normal_modes import (
    _expand_mw_mode,
    DEFAULT_FREQUENCY_ZERO_CUTOFF_CM,
    frequency_criterion_info,
    normalize_frequency_zero_cutoff_cm,
    resolved_imaginary_mask,
    _strict_negative_count,
    frequency_partition_info,
)

logger = logging.getLogger(__name__)


def _set_cartesian_flatten_coords(geom, cart_coords: np.ndarray) -> None:
    """Install a Cartesian TS trial and accept a completed internals rebuild."""

    try:
        geom.cart_coords = np.asarray(cart_coords, dtype=float).reshape(-1)
    except RebuiltInternalsException:
        # The Cartesian setter installs the requested geometry before it uses
        # this exception to report that its primitive internals were rebuilt.
        geom.clear()


# TS optimizer class map. All three classes inherit from TSHessianOptimizer
# and share the kwargs surface built by `_build_rsirfo_kwargs`, so they are
# interchangeable at construction time.
TSOPT_CLASS_MAP = {"rsirfo": RSIRFOptimizer, "trim": TRIM, "rsprfo": RSPRFOptimizer}
TSOPT_DISPLAY_NAME = {"rsirfo": "RS-I-RFO", "rsprfo": "RS-P-RFO", "trim": "TRIM"}
# A flatten displacement perturbs both the surplus mode and the saddle mode it
# must retain.  One exact retry cycle can stop before the latter is
# re-established and was observed to soften both modes together.  Reuse the
# normal three-check persistence window before advancing to another
# displacement.
FLATTEN_RETRY_HIGHER_ORDER_CHECKS = 3


def _mirrored_flatten_start(
    saddle_coords: np.ndarray,
    primary_start: np.ndarray,
) -> np.ndarray:
    """Return the opposite signed displacement about a saddle geometry."""
    saddle = np.asarray(saddle_coords, dtype=float)
    primary = np.asarray(primary_start, dtype=float)
    if saddle.shape != primary.shape:
        raise ValueError("saddle and flatten-start coordinates must have equal shapes")
    return 2.0 * saddle - primary


def _flatten_branch_needs_alternate(result: Dict[str, Any]) -> bool:
    """Whether a signed flatten trial failed the requested first-order test."""
    optimizer = result["optimizer"]
    target_negative = (
        getattr(optimizer, "_last_exact_target_mode_is_negative", None)
        is True
    )
    return result["n_imag"] != 1 or not target_negative


def _effective_flatten_iterations(
    configured: int,
    *,
    has_reference_mode: bool,
    n_imag: int,
    target_mode_is_negative: Optional[bool],
) -> Tuple[int, bool]:
    """Return the explicit flatten budget and whether path safety vetoed it."""
    iterations = max(int(configured), 0)
    vetoed = (
        iterations > 0
        and has_reference_mode
        and int(n_imag) > 1
        and target_mode_is_negative is not True
    )
    return (0 if vetoed else iterations), vetoed


def _transported_path_mode_full(
    optimizer,
    geometry,
    fallback: Optional[np.ndarray],
) -> Optional[np.ndarray]:
    """Return the latest path mode as a normalized full Cartesian vector.

    Post-Hessian flattening creates a fresh optimizer. Carrying the previous
    optimizer's PHVA/overlap-transported mode into that restart prevents the
    new instance from jumping back to a different root selected by the older
    HEI tangent. Non-Cartesian modes cannot be expanded this way and retain the
    public Cartesian fallback.
    """
    mode = None
    if geometry.coord_type in ("cart", "cartesian"):
        mode = getattr(optimizer, "_last_exact_physical_mode", None)
        if mode is None:
            mode = getattr(optimizer, "_physical_ts_mode", None)
        if mode is None:
            mode = getattr(optimizer, "_saddle_recovery_mode", None)
        if mode is None and len(getattr(optimizer, "ts_modes", ())):
            mode = optimizer.ts_modes[0]
        if isinstance(mode, torch.Tensor):
            mode = mode.detach().cpu().numpy()
        if mode is not None:
            mode = np.asarray(mode, dtype=float).reshape(-1)
            if mode.size != geometry.cart_coords.size:
                try:
                    mode = optimizer.full_from_active(mode)
                except (AttributeError, IndexError, ValueError):
                    mode = None

    if mode is None and fallback is not None:
        mode = np.asarray(fallback, dtype=float).reshape(-1)
    if mode is None or mode.size != geometry.cart_coords.size:
        return None
    norm = float(np.linalg.norm(mode))
    if not np.isfinite(norm) or norm <= 0.0:
        return None
    return mode / norm


def _mw_projected_hessian_inplace(H: torch.Tensor,
                                  coords_bohr_t: torch.Tensor,
                                  masses_au_t: torch.Tensor,
                                  freeze_idx: Optional[List[int]] = None,
                                  tr_projection: str = "constrained",
                                  projection_info: Optional[dict] = None,
                                  compact: bool = False):
    """
    Mass-weight H in-place, optionally restrict to active DOF subspace (PHVA) and
    project out TR motions (in that subspace), also in-place. Symmetrizes after TR projection.
    Returns the active Hessian to be diagonalized.  With ``compact=True``,
    diagonalization is performed in the true orthogonal complement of the
    rigid basis and ``(H_compact, lift)`` is returned.  This avoids selecting
    artificial zero eigenvectors introduced by a same-size ``P H P`` matrix.
    """
    if H.dtype != torch.float64:
        H = H.to(dtype=torch.float64)
    dtype, device = H.dtype, H.device
    with torch.no_grad():
        N = coords_bohr_t.shape[0]
        if freeze_idx is not None and len(freeze_idx) > 0:
            frozen = set(int(i) for i in freeze_idx if 0 <= int(i) < N)
            active_idx = [i for i in range(N) if i not in frozen]
            if len(active_idx) == 0:
                raise RuntimeError("All atoms are frozen; no active DOF left for TR projection.")
            # mass-weight first
            H = _mass_weighted_hessian(H, masses_au_t.to(dtype=dtype, device=device))
            # take active DOF submatrix
            mask_dof = torch.ones(3 * N, dtype=torch.bool, device=device)
            for i in frozen:
                mask_dof[3 * i:3 * i + 3] = False
            active_dof = torch.nonzero(mask_dof, as_tuple=False).flatten()
            H = active_square(H, active_dof)
            del active_dof
            Q, info = active_tr_basis(
                coords_bohr_t.to(dtype=dtype, device=device),
                masses_au_t.to(dtype=dtype, device=device),
                active_idx,
                mode=tr_projection,
            )
            if compact:
                H, lift = compact_project_hessian(H, Q)
            else:
                project_hessian_inplace(H, Q)
                lift = None
            if projection_info is not None:
                projection_info.clear()
                projection_info.update(info.as_dict())
            # Bounded-peak symmetrization (helper writes both triangles).
            from pdb2reaction.core.utils import symmetrize_inplace
            symmetrize_inplace(H)
            del Q, mask_dof, active_idx, frozen
        else:
            # Full DOF: mass-weight + TR projection in-place
            H = _mass_weighted_hessian(H, masses_au_t.to(dtype=dtype, device=device))
            coords_bohr_t = coords_bohr_t.to(dtype=dtype, device=device)
            masses_au_t = masses_au_t.to(dtype=dtype, device=device)
            Q, info = active_tr_basis(
                coords_bohr_t,
                masses_au_t,
                list(range(int(N))),
                mode=tr_projection,
            )
            if compact:
                H, lift = compact_project_hessian(H, Q)
            else:
                project_hessian_inplace(H, Q)
                lift = None
            if projection_info is not None:
                projection_info.clear()
                projection_info.update(info.as_dict())
            # Bounded-peak symmetrization (helper writes both triangles).
            from pdb2reaction.core.utils import symmetrize_inplace
            symmetrize_inplace(H)
            del Q
        if torch.cuda.is_available() and device.type == "cuda":
            torch.cuda.empty_cache()
        return (H, lift) if compact else H


def _omega2_to_freq_cm(omega2: torch.Tensor) -> float:
    """
    Convert a (possibly signed) omega^2 eigenvalue to cm^-1, matching freq.py.
    """
    s_new = (units._hbar * 1e10 / np.sqrt(units._e * units._amu) * np.sqrt(AU2EV) / BOHR2ANG)
    hnu = s_new * torch.sqrt(torch.abs(omega2))
    hnu = torch.where(omega2 < 0, -hnu, hnu)
    return float((hnu / units.invcm).item())

def _mode_direction_by_root(H: torch.Tensor,
                            coords_bohr_t: torch.Tensor,
                            masses_au_t: torch.Tensor,
                            root: int = 0,
                            freeze_idx: Optional[List[int]] = None,
                            tr_projection: str = "constrained",
                            projection_info: Optional[dict] = None) -> Tuple[np.ndarray, float]:
    """
    Get the eigenvector (Cartesian space) corresponding to the `root`-th most negative
    eigenvalue (root=0: most negative) of the mass-weighted, TR-projected Hessian.
    PHVA (active-subspace) is applied if freeze_idx is provided: frozen DOFs are zero.
    For root==0 the routine prefers LOBPCG and falls back to eigh as needed.
    """
    with torch.no_grad():
        # In-place: mass weight + (active-subspace) TR projection
        Hmw_proj, lift = _mw_projected_hessian_inplace(
            H,
            coords_bohr_t,
            masses_au_t,
            freeze_idx=freeze_idx,
            tr_projection=tr_projection,
            projection_info=projection_info,
            compact=True,
        )
        if Hmw_proj.shape[0] == 0:
            raise RuntimeError(
                "No Dimer orientation remains after rigid-null projection."
            )

        # Solve eigenproblem in the (possibly reduced) space
        if int(root) == 0:
            try:
                w, v_mw_sub = torch.lobpcg(Hmw_proj, k=1, largest=False)
                u_mw_reduced = v_mw_sub[:, 0]
                omega2 = w[0]
            except Exception:
                evals_f, evecs_f = torch.linalg.eigh(Hmw_proj)
                pick = int(torch.argmin(evals_f).item())
                u_mw_reduced = evecs_f[:, pick]
                omega2 = evals_f[pick]
                del evals_f, evecs_f
        else:
            evals, evecs_mw = torch.linalg.eigh(Hmw_proj)  # ascending
            neg = (evals < 0)
            neg_inds = torch.nonzero(neg, as_tuple=False).view(-1)
            if neg_inds.numel() == 0:
                pick = int(torch.argmin(evals).item())
            else:
                k = max(0, min(int(root), neg_inds.numel() - 1))
                pick = int(neg_inds[k].item())
            u_mw_reduced = evecs_mw[:, pick]
            omega2 = evals[pick]
            del evals, evecs_mw

        u_mw_sub = (
            lift.T @ u_mw_reduced if lift is not None else u_mw_reduced
        )

        # Embed back to full 3N (frozen DOF as zeros) if we solved in subspace
        N = coords_bohr_t.shape[0]
        if freeze_idx and len(freeze_idx) > 0:
            frozen = set(int(i) for i in freeze_idx if 0 <= int(i) < N)
            mask_dof = torch.ones(3 * N, dtype=torch.bool, device=Hmw_proj.device)
            for i in frozen:
                mask_dof[3 * i:3 * i + 3] = False
            u_mw_full = torch.zeros(3 * N, dtype=Hmw_proj.dtype, device=Hmw_proj.device)
            u_mw_full[mask_dof] = u_mw_sub
            u_mw = u_mw_full
            del mask_dof, frozen
        else:
            u_mw = u_mw_sub

        # Convert mass-weighted → Cartesian & normalize
        masses_amu_t = (masses_au_t / AMU2AU).to(dtype=Hmw_proj.dtype, device=Hmw_proj.device)
        m3 = torch.repeat_interleave(masses_amu_t, 3).clamp(min=1e-10)
        inv_sqrt_m = torch.sqrt(1.0 / m3)
        v = inv_sqrt_m * u_mw
        v = v / torch.linalg.norm(v)
        mode = v.reshape(-1, 3).detach().cpu().numpy()
        freq_cm = _omega2_to_freq_cm(omega2)

        del masses_amu_t, m3, inv_sqrt_m, v, u_mw, u_mw_sub, u_mw_reduced, omega2
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
        return mode, freq_cm


def _calc_gradient(geom, calc_kwargs: dict) -> np.ndarray:
    """
    Return true Cartesian gradient (shape 3N,) in Hartree/Bohr.
    """
    calc = create_calculator(**calc_kwargs)
    geom.set_calculator(calc)
    echo_resolved_device()
    g = np.array(geom.cart_gradient, dtype=float).reshape(-1)
    geom.set_calculator(None)
    return g


def _active_indices(N: int, freeze_idx: Optional[List[int]]) -> List[int]:
    if not freeze_idx:
        return list(range(N))
    fz = set(int(i) for i in freeze_idx if 0 <= int(i) < N)
    return [i for i in range(N) if i not in fz]


def _active_mask_dof(N: int, freeze_idx: Optional[List[int]]) -> np.ndarray:
    mask = np.ones(3 * N, dtype=bool)
    if freeze_idx:
        for i in freeze_idx:
            if 0 <= int(i) < N:
                mask[3 * int(i):3 * int(i) + 3] = False
    return mask


def _extract_active_block(H_full: torch.Tensor, mask_dof: np.ndarray) -> torch.Tensor:
    """
    Return the active-DOF block as a torch.Tensor sharing device/dtype.
    """
    idx = np.flatnonzero(np.asarray(mask_dof, dtype=bool))
    return active_square(H_full, idx)


def _representative_atoms_for_mode(mode_vec: torch.Tensor, flatten_k: int) -> np.ndarray:
    """
    Return indices of atoms with the largest displacements for a given mode.
    """
    vec = mode_vec.view(-1, 3)
    norms = torch.linalg.norm(vec, dim=1)
    k = min(int(flatten_k), vec.shape[0])
    if k <= 0:
        return np.zeros(0, dtype=int)
    topk = torch.topk(norms, k=k, largest=True)
    return topk.indices.detach().cpu().numpy()


def _select_flatten_targets_for_geom(
    freqs_cm: np.ndarray,
    modes: torch.Tensor,
    coords_bohr: np.ndarray,
    neg_freq_thresh_cm: float,
    root: int,
    flatten_sep_cutoff: float,
    flatten_k: int,
    primary_idx: Optional[int] = None,
    *,
    active_atoms: Optional[Sequence[int]] = None,
) -> List[int]:
    """
    Select a subset of imaginary modes to flatten for a geometry.
    """
    neg_idx_all = np.where(freqs_cm < -abs(neg_freq_thresh_cm))[0]
    if len(neg_idx_all) <= 1:
        return []

    order = np.argsort(freqs_cm[neg_idx_all])
    sorted_neg = neg_idx_all[order]
    if primary_idx is None or int(primary_idx) not in set(map(int, sorted_neg)):
        root_clamped = max(0, min(int(root), len(order) - 1))
        primary_idx = int(sorted_neg[root_clamped])
    else:
        primary_idx = int(primary_idx)
    candidates = [int(i) for i in sorted_neg if int(i) != int(primary_idx)]
    if not candidates:
        return []

    coords_ang = torch.as_tensor(
        coords_bohr.reshape(-1, 3) * BOHR2ANG,
        dtype=modes.dtype,
        device=modes.device,
    )

    targets: List[int] = []
    reps_list: List[np.ndarray] = []

    for idx in candidates:
        mode_mw = _expand_mw_mode(modes[idx], len(coords_ang), active_atoms)
        rep = _representative_atoms_for_mode(mode_mw, flatten_k)
        if rep.size == 0:
            continue
        rep_coords = coords_ang[rep]
        if not reps_list:
            targets.append(idx)
            reps_list.append(rep)
            continue

        accept = True
        for prev_rep in reps_list:
            prev_coords = coords_ang[prev_rep]
            dmat = torch.cdist(rep_coords, prev_coords)
            min_dist = float(torch.min(dmat).item())
            if min_dist < float(flatten_sep_cutoff):
                accept = False
                break
        if accept:
            targets.append(idx)
            reps_list.append(rep)

    return targets


def _mode_overlap_with_cartesian(modes, index, masses_amu, active_atoms, direction):
    mode_mw = _expand_mw_mode(modes[index], len(masses_amu), active_atoms)
    mode_mw_np = mode_mw.detach().cpu().numpy().reshape(-1)
    masses_sqrt = np.sqrt(np.repeat(np.asarray(masses_amu, dtype=float), 3))
    direction_mw = np.asarray(direction, dtype=float).reshape(-1) * masses_sqrt
    denom = float(np.linalg.norm(direction_mw) * np.linalg.norm(mode_mw_np))
    if not np.isfinite(denom) or denom <= 0.0:
        return 0.0
    return abs(float(np.dot(direction_mw, mode_mw_np))) / denom


def _dimer_reaction_mode(runner, freqs_cm, modes, negative_indices):
    if len(negative_indices) == 0:
        return
    index = int(negative_indices[0])
    if runner._last_dimer_direction is not None and len(negative_indices) > 1:
        active_atoms = runner.rigid_projection_info.get("active_atoms")
        index = int(max(negative_indices, key=lambda candidate: _mode_overlap_with_cartesian(
            modes, int(candidate), runner.masses_amu, active_atoms, runner._last_dimer_direction,
        )))
    runner.reaction_mode_index = index
    runner.reaction_mode_frequency = float(freqs_cm[index])


def _reuse_ts_calculator(calc_kwargs):
    # UMA can reseed edge rotations on construction, and DFT and user
    # calculators can retain state between evaluations.
    return calc_kwargs.get("backend") in {"orb", "mace", "aimnet2"}


@contextlib.contextmanager
def _flatten_energy_evaluator(geom, calc_kwargs, calculator=None):
    if not _reuse_ts_calculator(calc_kwargs):
        yield lambda: _calc_energy(geom, calc_kwargs)
        return
    owns_calculator = calculator is None
    if owns_calculator:
        calculator = create_calculator(**{**calc_kwargs, "out_hess_torch": False})
    try:
        yield lambda: _calc_energy(geom, calc_kwargs, calc=calculator)
    finally:
        if owns_calculator:
            close = getattr(calculator, "close", None)
            if callable(close):
                close()


def _flatten_once_with_modes_for_geom(
    geom,
    masses_amu: np.ndarray,
    calc_kwargs: dict,
    freqs_cm: np.ndarray,
    modes: torch.Tensor,
    neg_freq_thresh_cm: float,
    flatten_amp_ang: float,
    flatten_sep_cutoff: float,
    flatten_k: int,
    root: int,
    reference_mode: Optional[np.ndarray] = None,
    *,
    active_atoms: Optional[Sequence[int]] = None,
    primary_index: Optional[int] = None,
    calculator=None,
) -> bool:
    """
    Flatten extra imaginary modes for a geometry (single pass).
    """
    neg_idx_all = np.where(freqs_cm < -abs(neg_freq_thresh_cm))[0]
    if len(neg_idx_all) <= 1:
        return False

    m3 = np.repeat(masses_amu, 3).reshape(-1, 3)
    primary_idx = None if primary_index is None else int(primary_index)
    if primary_idx is None and reference_mode is not None:
        reference = np.asarray(reference_mode, dtype=float).reshape(-1)
        reference /= np.linalg.norm(reference)
        overlaps = []
        for idx in neg_idx_all:
            mode_mw = _expand_mw_mode(modes[int(idx)], len(masses_amu), active_atoms)
            v_mw = mode_mw.detach().cpu().numpy().reshape(-1, 3)
            v_cart = (v_mw / np.sqrt(m3)).reshape(-1)
            v_cart /= np.linalg.norm(v_cart)
            overlaps.append(abs(float(np.dot(reference, v_cart))))
        primary_idx = int(neg_idx_all[int(np.argmax(overlaps))])

    targets = _select_flatten_targets_for_geom(
        freqs_cm,
        modes,
        geom.cart_coords,
        neg_freq_thresh_cm,
        root,
        flatten_sep_cutoff,
        flatten_k,
        primary_idx=primary_idx,
        active_atoms=active_atoms,
    )
    if not targets:
        return False

    amp_bohr = float(flatten_amp_ang) / BOHR2ANG
    with _flatten_energy_evaluator(geom, calc_kwargs, calculator) as energy_at:
        E_ref = energy_at()

        for idx in targets:
            mode_mw = _expand_mw_mode(modes[idx], len(masses_amu), active_atoms)
            v_mw = mode_mw.detach().cpu().numpy().reshape(-1, 3)
            v_cart = v_mw / np.sqrt(m3)
            v_cart /= np.linalg.norm(v_cart)

            # ``modes`` are eigenvectors of the mass-weighted Hessian. Dividing by
            # sqrt(mass) above already converts the selected eigenvector to its
            # Cartesian direction. Applying a second atom-wise mass factor here
            # rotates that direction (most strongly toward H atoms), so the trial
            # is no longer guaranteed to follow the negative-curvature mode.
            disp = amp_bohr * v_cart
            ref = geom.cart_coords.reshape(-1, 3)

            plus = ref + disp
            minus = ref - disp

            _set_cartesian_flatten_coords(geom, plus)
            E_plus = energy_at()

            _set_cartesian_flatten_coords(geom, minus)
            E_minus = energy_at()

            use_plus = E_plus <= E_minus
            _set_cartesian_flatten_coords(geom, plus if use_plus else minus)
            E_keep = E_plus if use_plus else E_minus
            delta_e = E_keep - E_ref
            click.echo(
                f"[Flatten] mode={idx} freq={freqs_cm[idx]:+.2f} cm^-1 "
                f"E_disp={E_keep:.8f} Ha \u0394E={delta_e:+.8f} Ha"
            )

    if torch.cuda.is_available():
        torch.cuda.empty_cache()
    return True


def _mw_tr_project_active_inplace(H: torch.Tensor,
                                  coords_all_t: torch.Tensor,
                                  masses_all_au_t: torch.Tensor,
                                  active_idx: Sequence[int],
                                  tr_projection: str = "constrained",
                                  projection_info: Optional[dict] = None,
                                  compact: bool = False):
    """
    Mass-weight & project TR in the *active* subspace (in-place; no explicit symmetrization).
    """
    with torch.no_grad():
        # mass-weight
        masses_act_au_t = masses_all_au_t[list(active_idx)]
        masses_amu_t = (masses_act_au_t / AMU2AU).to(dtype=H.dtype, device=H.device)
        m3 = torch.repeat_interleave(masses_amu_t, 3).clamp(min=1e-10)
        inv_sqrt_m_col = torch.sqrt(1.0 / m3).view(1, -1)
        inv_sqrt_m_row = inv_sqrt_m_col.view(-1, 1)
        H.mul_(inv_sqrt_m_row)
        H.mul_(inv_sqrt_m_col)
        Q, info = active_tr_basis(
            coords_all_t.to(dtype=H.dtype, device=H.device),
            masses_all_au_t.to(dtype=H.dtype, device=H.device),
            active_idx,
            mode=tr_projection,
        )
        if compact:
            H, lift = compact_project_hessian(H, Q)
        else:
            project_hessian_inplace(H, Q)
            lift = None
        if projection_info is not None:
            projection_info.clear()
            projection_info.update(info.as_dict())
        del masses_act_au_t, masses_amu_t, m3, inv_sqrt_m_col, inv_sqrt_m_row, Q
        return (H, lift) if compact else H


def _match_dimer_eigenvector(vecs, lift, masses_act_au, active_idx, reference_mode):
    direction = np.asarray(reference_mode).reshape(-1, 3)[active_idx].reshape(-1)
    direction = torch.as_tensor(direction, dtype=vecs.dtype, device=vecs.device)
    sqrt_mass = torch.sqrt(masses_act_au.repeat_interleave(3))
    # Lift and unweight one column at a time to avoid another dense matrix.
    def overlap(vector):
        mode = (lift.T @ vector if lift is not None else vector) / sqrt_mass
        return torch.abs(torch.dot(mode, direction)) / torch.linalg.vector_norm(mode)

    return int(torch.stack([overlap(column) for column in vecs.T]).argmax().item())


def _mode_direction_by_root_from_Hact(H: torch.Tensor,
                                      coords_bohr: np.ndarray,
                                      atomic_numbers: List[int],
                                      masses_au_t: torch.Tensor,
                                      active_idx: List[int],
                                      device: torch.device,
                                      root: int = 0,
                                      tr_projection: str = "constrained",
                                      projection_info: Optional[dict] = None,
                                      *, reference_mode=None) -> Tuple[np.ndarray, float]:
    """
    TS direction from the *active* Hessian block. Mass-weighting/TR are done in the
    active space. Result is embedded back to full 3N in Cartesian space.
    """
    with torch.no_grad():
        N = len(atomic_numbers)
        coords_all = torch.as_tensor(coords_bohr.reshape(-1, 3), dtype=H.dtype, device=device)
        masses_act_au = masses_au_t[active_idx].to(device=device, dtype=H.dtype)
        # mass-weight + TR in active space
        Hmw, lift = _mw_tr_project_active_inplace(
            H.clone(),
            coords_all,
            masses_au_t,
            active_idx,
            tr_projection=tr_projection,
            projection_info=projection_info,
            compact=True,
        )
        if Hmw.shape[0] == 0:
            raise RuntimeError(
                "No Dimer orientation remains after rigid-null projection."
            )
        # Bounded-peak symmetrization (helper writes both triangles).
        from pdb2reaction.core.utils import symmetrize_inplace
        symmetrize_inplace(Hmw)

        # eigenvector for requested root
        if reference_mode is not None:
            vals, vecs = torch.linalg.eigh(Hmw)
            pick = _match_dimer_eigenvector(vecs, lift, masses_act_au, active_idx, reference_mode)
            u_mw_reduced = vecs[:, pick].clone()
            omega2 = vals[pick]
            del vals, vecs
        elif int(root) == 0:
            try:
                w, V = torch.lobpcg(Hmw, k=1, largest=False)
                u_mw_reduced = V[:, 0]
                omega2 = w[0]
            except Exception:
                vals, vecs = torch.linalg.eigh(Hmw)
                pick = int(torch.argmin(vals).item())
                u_mw_reduced = vecs[:, pick]
                omega2 = vals[pick]
                del vals, vecs
        else:
            vals, vecs = torch.linalg.eigh(Hmw)
            neg = (vals < 0)
            neg_inds = torch.nonzero(neg, as_tuple=False).view(-1)
            if neg_inds.numel() == 0:
                pick = int(torch.argmin(vals).item())
            else:
                k = max(0, min(int(root), neg_inds.numel() - 1))
                pick = int(neg_inds[k].item())
            u_mw_reduced = vecs[:, pick]
            omega2 = vals[pick]
            del vals, vecs

        u_mw = lift.T @ u_mw_reduced if lift is not None else u_mw_reduced

        # Mass un-weight to Cartesian in the active space, then embed to full 3N
        masses_act_amu = (masses_act_au / AMU2AU).to(dtype=H.dtype, device=device)
        m3 = torch.repeat_interleave(masses_act_amu, 3)
        v_cart_act = u_mw / torch.sqrt(m3)
        v_cart_act = v_cart_act / torch.linalg.norm(v_cart_act)

        full = torch.zeros(3 * N, dtype=H.dtype, device=device)
        mask_dof = _active_mask_dof(N, list(set(range(N)) - set(active_idx)))
        mask_t = torch.as_tensor(mask_dof, dtype=torch.bool, device=device)
        full[mask_t] = v_cart_act
        mode = full.reshape(-1, 3).detach().cpu().numpy()
        freq_cm = _omega2_to_freq_cm(omega2)

        del coords_all, masses_act_au, masses_act_amu, m3, v_cart_act
        del full, mask_t, Hmw, u_mw, u_mw_reduced, omega2, lift
        if torch.cuda.is_available() and H.is_cuda:
            torch.cuda.empty_cache()
        return mode, freq_cm


def _bofill_update_active(H: torch.Tensor,
                          delta_act: np.ndarray,
                          g_new_act: np.ndarray,
                          g_old_act: np.ndarray,
                          eps: float = 1e-12) -> torch.Tensor:
    """
    Memory-efficient Bofill update on the *active* Cartesian Hessian block.
    Apply symmetric rank-1/2 updates directly in place using only the upper triangle
    index set (and mirror to the lower) to avoid allocating large temporaries.
    No explicit (H+H^T)/2 symmetrization step is performed.
    """
    device = H.device
    dtype = H.dtype

    # as torch vectors
    d = torch.as_tensor(delta_act, dtype=dtype, device=device).reshape(-1)
    g0 = torch.as_tensor(g_old_act, dtype=dtype, device=device).reshape(-1)
    g1 = torch.as_tensor(g_new_act, dtype=dtype, device=device).reshape(-1)
    y = g1 - g0

    # Use current symmetric H for matvec
    Hd = H @ d
    xi = y - Hd

    d_dot_xi = torch.dot(d, xi)
    d_norm2 = torch.dot(d, d)
    xi_norm2 = torch.dot(xi, xi)

    # guards
    if torch.abs(d_dot_xi) > eps:
        denom_ms = d_dot_xi
    else:
        sign = torch.sign(d_dot_xi)
        denom_ms = (sign if sign != 0 else torch.tensor(1.0, device=device)) * eps
    denom_psb_d4 = d_norm2 * d_norm2 if d_norm2 > eps else eps
    denom_psb_d2 = d_norm2 if d_norm2 > eps else eps
    denom_phi = d_norm2 * xi_norm2 if (d_norm2 > eps and xi_norm2 > eps) else (1.0)

    phi = 1.0 - (d_dot_xi * d_dot_xi) / denom_phi
    phi = torch.clamp(phi, 0.0, 1.0)

    # coefficients for rank updates
    alpha = (1.0 - phi) / denom_ms                      # for xi xi^T
    beta = -phi * (d_dot_xi / denom_psb_d4)             # for d d^T
    gamma = phi / denom_psb_d2                          # for d xi^T + xi d^T

    n = H.shape[0]
    iu0, iu1 = torch.triu_indices(n, n, device=device)
    is_diag = (iu0 == iu1)
    off = ~is_diag

    # Diagonal contributions (i == j): alpha*xi_i^2 + beta*d_i^2 + 2*gamma*d_i*xi_i
    if is_diag.any():
        idx = iu0[is_diag]
        diag_inc = (alpha * xi[idx] * xi[idx]
                    + beta * d[idx] * d[idx]
                    + 2.0 * gamma * d[idx] * xi[idx])
        # Explicit read-modify-write preserves duplicate-index accumulation;
        # indexed ``+=`` does not provide those semantics in PyTorch.
        # CHEMISTRY-RULE:7 Bofill advanced-indexing (assignment, NOT in-place +=).
        # NOTE: use assignment so that advanced indexing actually updates H
        H[idx, idx] = H[idx, idx] + diag_inc

    # Off-diagonal (i < j): symmetric update
    if off.any():
        i = iu0[off]
        j = iu1[off]
        inc = (alpha * xi[i] * xi[j]
               + beta * d[i] * d[j]
               + gamma * (d[i] * xi[j] + xi[i] * d[j]))
        H[i, j] = H[i, j] + inc
        H[j, i] = H[j, i] + inc

    return H


def _imaginary_mode_indices_and_values(
    freqs_cm: np.ndarray,
    neg_freq_thresh_cm: float,
) -> Tuple[np.ndarray, List[float]]:
    """
    Return indices and values of frequencies regarded as imaginary under threshold.
    """
    neg_idx = np.flatnonzero(
        resolved_imaginary_mask(freqs_cm, neg_freq_thresh_cm)
    )
    ims = [float(freqs_cm[i]) for i in neg_idx]
    return neg_idx, ims


def _certified_negative_frequencies(
    freqs_cm: np.ndarray,
    neg_freq_thresh_cm: float,
) -> List[float]:
    """Imaginary frequencies under the selected classification criterion."""
    _indices, values = _imaginary_mode_indices_and_values(freqs_cm, neg_freq_thresh_cm)
    return [float(value) for value in np.sort(values)]


def _certified_saddle_order(
    freqs_cm: np.ndarray,
    neg_freq_thresh_cm: float,
) -> int:
    """Count imaginary modes under the selected classification criterion."""
    return len(_certified_negative_frequencies(freqs_cm, neg_freq_thresh_cm))


def _matching_optimizer_mode_index(optimizer, freqs_cm, projection_info, cutoff_cm):
    """Return an optimizer index only in the terminal basis used to select it."""
    source = projection_info.get("source")
    if source != "optimizer_terminal_exact_phva" and not (
        source == "tsopt_exact" and getattr(optimizer, "stopped_on_energy_plateau", False)
    ):
        return None
    if getattr(optimizer, "_last_exact_target_mode_is_negative", None) is False:
        return None
    index = getattr(optimizer, "_last_exact_target_mode_index", None)
    if index is None:
        return None
    index = int(index)
    frequencies = np.asarray(freqs_cm, dtype=float)
    if not (0 <= index < frequencies.size):
        return None
    return index if resolved_imaginary_mask(frequencies, cutoff_cm)[index] else None


def _thresholded_reaction_mode_index(
    freqs_cm: np.ndarray,
    neg_freq_thresh_cm: float,
    candidate_index: Optional[int] = None,
) -> Optional[int]:
    """Choose a reaction mode only from the threshold-certified negative set."""

    frequencies = np.asarray(freqs_cm, dtype=float)
    if candidate_index is not None:
        candidate = int(candidate_index)
        if (
            0 <= candidate < int(frequencies.size)
            and bool(
                resolved_imaginary_mask(
                    [frequencies[candidate]], neg_freq_thresh_cm
                )[0]
            )
        ):
            return candidate
    negative_indices = np.flatnonzero(
        resolved_imaginary_mask(frequencies, neg_freq_thresh_cm)
    )
    return int(negative_indices[0]) if negative_indices.size else None


def _warn_if_leading_imaginary_mode_is_soft(ims: List[float]) -> None:
    """
    Warn when the imaginary mode that certifies the saddle is very soft.

    Certification counts imaginary modes; it does not assess their character.
    The warning does not change the terminal status or counting rule.
    """
    if not ims:
        return
    leading = min(float(x) for x in ims)
    if abs(leading) >= TS_IMAG_SOFT_WARN_CM:
        return
    emit(
        f"[tsopt] WARNING: the leading imaginary mode is {leading:.2f} cm^-1, "
        f"below {TS_IMAG_SOFT_WARN_CM:.0f} cm^-1. Visualize the mode and "
        f"confirm IRC connectivity before treating this as a transition state.",
        narrative=True,
    )


def _echo_imaginary_modes(
    freqs_cm: np.ndarray,
    neg_freq_thresh_cm: float,
) -> np.ndarray:
    """
    Print and return imaginary-mode indices.
    """
    neg_idx, ims = _imaginary_mode_indices_and_values(freqs_cm, neg_freq_thresh_cm)
    emit(f"[Imaginary modes] n={len(neg_idx)} ({ims})", narrative=True)
    _warn_if_leading_imaginary_mode_is_soft(ims)
    return neg_idx


def _write_all_imaginary_modes(
    geom,
    freqs_cm: np.ndarray,
    modes: torch.Tensor,
    neg_freq_thresh_cm: float,
    masses_amu: Sequence[float],
    vib_dir: Path,
    prepared_input: Optional["PreparedInputStructure"] = None,
    ref_pdb: Optional[Path] = None,
    amplitude_ang: float = 0.8,
    n_frames: int = 20,
    active_atoms: Optional[Sequence[int]] = None,
) -> int:
    """
    Write all imaginary modes as trajectory (and optional PDB) files.
    """
    neg_idx, _ = _imaginary_mode_indices_and_values(freqs_cm, neg_freq_thresh_cm)
    if len(neg_idx) == 0:
        return 0

    vib_dir.mkdir(parents=True, exist_ok=True)
    order = neg_idx[np.argsort(freqs_cm[neg_idx])]

    masses_amu_t = torch.as_tensor(masses_amu, dtype=modes.dtype, device=modes.device)
    m3 = torch.repeat_interleave(masses_amu_t, 3)
    freq_name_counts: Dict[str, int] = {}
    n_written = 0

    for mode_idx in order:
        i = int(mode_idx)
        freq = float(freqs_cm[i])
        mode_mw = _expand_mw_mode(modes[i], len(masses_amu), active_atoms)
        v_cart = (mode_mw / torch.sqrt(m3)).detach().cpu().numpy()
        norm = np.linalg.norm(v_cart)
        if norm <= 0.0:
            click.echo(
                f"[Mode write] WARNING: Skip mode {i} ({freq:+.2f} cm^-1) due to near-zero norm.",
                err=True,
            )
            continue
        v_cart = v_cart / norm

        freq_key = f"{freq:+.2f}"
        freq_name_counts[freq_key] = freq_name_counts.get(freq_key, 0) + 1
        serial = freq_name_counts[freq_key]
        suffix = "" if serial == 1 else f"_{serial:02d}"
        stem = f"imag_{freq:+.2f}cm-1{suffix}"

        out_trj = vib_dir / f"{stem}_trj.xyz"
        out_pdb = vib_dir / f"{stem}.pdb"
        _write_mode_trj_and_pdb(
            geom,
            v_cart,
            out_trj,
            amplitude_ang=amplitude_ang,
            n_frames=n_frames,
            comment=f"imag {freq:+.2f} cm-1",
            ref_pdb=ref_pdb,
            write_pdb=ref_pdb is not None,
            prepared_input=prepared_input,
            out_pdb=out_pdb,
        )
        n_written += 1

    del masses_amu_t, m3
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
    return n_written


#                   HessianDimer (Hessian Guided Dimer)

def _tsopt_terminal_status(
    optimizer: Any,
    *,
    saddle_verified: bool,
) -> str:
    """Return numerical optimizer status independently of saddle order."""
    del saddle_verified  # retained in the signature for backward-compatible callers
    if getattr(optimizer, "is_stalled", False):
        return "stalled"
    if getattr(optimizer, "is_converged", False):
        return "converged"
    return "not_converged"


def _tsopt_terminal_outcome_message(
    *,
    numerically_converged: bool,
    hessian_ready: bool,
    n_imaginary_modes: Optional[int],
    n_negative_modes: Optional[int] = None,
    stalled: bool = False,
    suggest_fp64: bool = False,
) -> str:
    """Return one concise terminal verdict."""

    if not numerically_converged:
        if hessian_ready and n_imaginary_modes == 0:
            return "[tsopt] ERROR: No imaginary mode detected (relaxed to a minimum). Try all --refine-path."
        if stalled and hessian_ready and n_imaginary_modes is not None:
            return f"[tsopt] ERROR: Not converged (plateau stop, n_imag={int(n_imaginary_modes)})."
        return "[tsopt] ERROR: Not converged."
    if not hessian_ready or n_imaginary_modes is None:
        return "[tsopt] Converged; terminal PHVA is unavailable."

    n_imaginary = int(n_imaginary_modes)
    higher_order_hint = (
        "Try --flatten or --precision fp64."
        if suggest_fp64
        else "Try --flatten."
    )
    if n_imaginary == 1:
        return "[tsopt] Converged (n_imag=1)."
    if n_imaginary > 1:
        return (
            f"[tsopt] WARNING: Higher-order stationary point "
            f"(n_imag={n_imaginary}, n_negative={n_negative_modes}). "
            f"{higher_order_hint}"
        )
    if n_imaginary == 0:
        return "[tsopt] ERROR: No imaginary mode detected (relaxed to a minimum). Try all --refine-path."
    return (
        f"[tsopt] WARNING: Higher-order stationary point (n_imag={n_imaginary}). "
        f"{higher_order_hint}"
    )


def _hessian_postprocessing_is_ready(optimizer: Any) -> bool:
    """Whether convergence or a plateau stop authorizes terminal PHVA."""
    return bool(
        optimizer is not None
        and (getattr(optimizer, "is_converged", False)
             or getattr(optimizer, "is_stalled", False))
        and not getattr(optimizer, "_last_exact_failure_reason", None)
    )


def _hessian_result_status(
    *,
    n_imaginary: Optional[int],
    hessian_error: Optional[str],
    postprocessing_ready: bool,
) -> str:
    """Classify terminal PHVA execution independently of optimizer status."""
    if hessian_error:
        return "failed"
    if n_imaginary is not None:
        return "completed"
    if not postprocessing_ready:
        return "skipped"
    return "unavailable"


def _saddle_validation_from_count(
    n_imaginary: Optional[int], n_negative: Optional[int] = None,
) -> str:
    """Describe order under the selected criterion; raw signs are diagnostic."""
    del n_negative  # Retained for compatibility with callers reporting raw signs.
    if n_imaginary is None:
        return "unavailable"
    if int(n_imaginary) == 1:
        return "first_order"
    if int(n_imaginary) > 1:
        return "higher_order"
    return "no_imaginary"


def _optimizer_exact_frequency_data(
    optimizer: Any, geometry: Any, *,
    requested_active_atoms: Optional[Sequence[int]] = None,
    frequency_zero_cutoff_cm: float = DEFAULT_FREQUENCY_ZERO_CUTOFF_CM,
) -> Optional[Tuple[np.ndarray, torch.Tensor, Dict[str, Any], Any]]:
    """Reuse terminal exact PHVA owned by the optimizer at this geometry."""
    coords = getattr(optimizer, "_last_exact_cart_coords", None)
    freqs = getattr(optimizer, "_last_exact_frequencies_cm", None)
    modes = getattr(optimizer, "_last_exact_modes", None)
    if coords is None or freqs is None or modes is None:
        return None
    current = np.asarray(geometry.cart_coords, dtype=float).reshape(-1)
    checked = np.asarray(coords, dtype=float).reshape(-1)
    if current.shape != checked.shape or not np.allclose(
        current, checked, rtol=0.0, atol=1.0e-12
    ):
        return None
    projection = dict(getattr(optimizer, "_last_rigid_projection_info", {}) or {})
    if _strict_negative_count(freqs, projection) is None:
        return None
    n_atoms = current.size // 3
    if requested_active_atoms is None:
        frozen = set(getattr(geometry, "freeze_atoms", []))
        requested_active_atoms = [i for i in range(n_atoms) if i not in frozen]
    requested = sorted(requested_active_atoms)
    requested_frozen = sorted(set(range(n_atoms)) - set(requested))
    if (
        projection.get("active_atoms") != requested
        or projection.get("frozen_atoms") != requested_frozen
        or projection.get("treatment") != getattr(geometry, "tr_projection", "constrained")
        or projection.get("frequency_zero_cutoff_cm")
        != normalize_frequency_zero_cutoff_cm(frequency_zero_cutoff_cm)
    ):
        return None
    # An old resolved-only cache cannot supply its omitted mode vectors.
    # Let the established exact-Hessian path produce a complete PHVA instead.
    if projection.get("frequency_representation") != "complete":
        if len(projection["near_zero_frequencies_cm"]) != 0:
            return None
        projection.update(frequency_partition_info(freqs, frequency_zero_cutoff_cm))
    modes_t = (
        modes.detach().cpu().clone()
        if isinstance(modes, torch.Tensor)
        else torch.as_tensor(np.asarray(modes), dtype=torch.float64).clone()
    )
    mode_shapes = ((len(freqs), current.size), (len(freqs), 3 * len(requested)))
    if (
        tuple(modes_t.shape) not in mode_shapes
        or not bool(torch.isfinite(modes_t).all())
    ):
        return None
    projection.update({
        "source": "optimizer_terminal_exact_phva",
        "reused_without_hessian_recalculation": True,
    })
    exact_hessian = getattr(optimizer, "cur_H", None)
    if isinstance(exact_hessian, torch.Tensor):
        exact_hessian = exact_hessian.detach().cpu().clone()
    elif exact_hessian is not None:
        exact_hessian = np.array(exact_hessian, dtype=float, copy=True)
    return (
        np.asarray(freqs, dtype=float).copy(),
        modes_t,
        projection,
        exact_hessian,
    )

def _no_exported_mode_message(
    n_imaginary: int,
    neg_freq_thresh_cm: float,
    lowest_freq_cm: float,
) -> str:
    """Message for a final Hessian that exported no imaginary-mode file."""
    del neg_freq_thresh_cm, lowest_freq_cm
    if n_imaginary == 0:
        return "[tsopt] ERROR: No imaginary mode detected (relaxed to a minimum). Try all --refine-path."
    return "[tsopt] ERROR: Failed to write imaginary mode trajectory."


def _finalize_dimer_saddle_status(
    runner: Any,
    freqs_cm: np.ndarray,
    neg_freq_thresh_cm: float,
) -> np.ndarray:
    """Record the final exact-Hessian verdict on a dimer runner."""

    certified = _certified_negative_frequencies(freqs_cm, neg_freq_thresh_cm)
    runner.n_imaginary_modes = len(certified)
    runner.imaginary_frequencies_cm = certified
    runner.n_negative_modes = _strict_negative_count(
        freqs_cm, getattr(runner, "rigid_projection_info", None)
    )
    runner.saddle_order_verified = len(certified) == 1
    neg_idx, _reported = _imaginary_mode_indices_and_values(
        freqs_cm, neg_freq_thresh_cm
    )
    return neg_idx


def _load_initial_hessian_file(path, geom, calc_kwargs: Dict[str, Any]) -> Dict[str, Any]:
    """Read a ``--read-hess`` file in the basis a fresh evaluation uses."""
    from pdb2reaction.io.hessian_file import load_hessian_file

    freeze = calc_kwargs.get("freeze_atoms")
    frozen = set(int(i) for i in (geom.freeze_atoms if freeze is None else freeze))
    dofs = [
        3 * atom + axis
        for atom in range(len(geom.atomic_numbers))
        if atom not in frozen
        for axis in range(3)
    ]
    try:
        hessian = load_hessian_file(path, n_atoms=len(geom.atomic_numbers), active_dofs=dofs)
    except ValueError as exc:
        raise click.BadParameter(str(exc)) from exc
    emit(f"[tsopt] Initial Hessian read from {path}.", narrative=True)
    return {"hessian": hessian, "active_dofs": dofs}


def _dump_terminal_hessian(path, geom, calc_kwargs: Dict[str, Any]) -> Optional[Path]:
    """Write the final TS Hessian for ``--dump-hess``; ``None`` if there is none."""
    from pdb2reaction.io.hessian_cache import identity_from_context, load_matching

    entry = load_matching(
        "ts",
        identity_from_context(geom, calc_kwargs, role="ts"),
        atol=1.0e-8,
        any_run=True,
    )
    if entry is None or entry.get("hessian") is None:
        click.echo(
            "[tsopt] WARNING: no Hessian at the final geometry; "
            "the --dump-hess file was not written.",
            err=True,
        )
        return None
    dofs = entry.get("active_dofs")
    if dofs is None:
        dofs = range(int(geom.cart_coords.size))
    return _dump_hessian_file(path, entry["hessian"], geom, dofs, label="tsopt")


class _DimerPlateauLBFGS(LBFGS):
    energy_plateau_history: Sequence[float] = ()

    def _energy_plateau_range(self):
        missing = self.energy_plateau_window - len(self.energies)
        if missing <= 0:
            return super()._energy_plateau_range()
        if len(self.energy_plateau_history) >= missing:
            window = [*self.energy_plateau_history[-missing:], *self.energies]
            return float(np.ptp(window))
        return None


class HessianDimer:
    """
    Hessian Guided Dimer TS search with periodic Hessian updates.

    Extensions in this implementation:
      - `root` parameter: choose which imaginary mode to follow (0 = most negative).
      - Pass-through kwargs: `dimer_kwargs` and `lbfgs_kwargs` to tune internals.
      - Hard cap on total LBFGS steps across segments: `max_total_cycles`.
      - PHVA (active DOF subspace) + TR projection for mode picking,
        respecting `freeze_atoms`. For `root == 0` the implementation prefers LOBPCG.
      - The flatten loop can optionally use a Bofill-updated active Hessian block in the
        active DOF subspace (controlled by `flatten_loop_bofill`), but Bofill is applied
        *only* for the flatten displacements; after each dimer segment in the flatten
        loop, a fresh exact Hessian is recomputed.
      - Only **spatially separated** extra imaginary modes (based on representative
        atoms and a distance cutoff) are used for flattening to avoid overly large
        displacements when clustered imaginary modes are present.
      - Calculator kwargs accept `freeze_atoms` and `hessian_calc_mode` and
        default to returning a partial (active) Hessian when applicable.

    """

    def __init__(self,
                 fn: str,
                 out_dir: str = OUT_DIR_TSOPT,
                 thresh_loose: str = "gau_loose",
                 thresh: str = "baker",
                 update_interval_hessian: int = 500,
                 # Compatibility alias for freq.zero_cutoff_cm.
                 neg_freq_thresh_cm: float = DEFAULT_FREQUENCY_ZERO_CUTOFF_CM,
                 flatten_amp_ang: float = 0.10,
                 flatten_max_iter: int = 0,
                 mem: int = 100000,
                 uma_kwargs: Optional[dict] = None,
                 device: str = "auto",
                 dump: bool = False,
                 #
                 root: int = 0,
                 dimer_kwargs: Optional[Dict[str, Any]] = None,
                 lbfgs_kwargs: Optional[Dict[str, Any]] = None,
                 max_total_cycles: Optional[int] = None,
                 #
                 # Multi-mode flatten control
                 flatten_sep_cutoff: float = 0.0,
                 flatten_k: int = 10,
                 flatten_loop_bofill: bool = False,
                 #
                 # Propagate geometry kwargs so freeze-links and YAML geometry overrides
                 # also apply in grad mode.
                 geom_kwargs: Optional[Dict[str, Any]] = None,
                 prepared_input: Optional["PreparedInputStructure"] = None,
                 skip_final_freq: bool = False,
                 hess_device: Optional[torch.device] = None,
                 ) -> None:

        self.fn = fn
        self.out_dir = Path(out_dir)
        self.out_dir.mkdir(parents=True, exist_ok=True)
        self.vib_dir = self.out_dir / "vib"
        self.vib_dir.mkdir(parents=True, exist_ok=True)
        # Use prepared_input.source_path if available (may be overridden by --ref-pdb),
        # otherwise fall back to fn directly.
        _src = (prepared_input.source_path if prepared_input is not None else Path(fn))
        self.ref_pdb: Optional[Path] = _src if _src.suffix.lower() == ".pdb" else None
        self.prepared_input = prepared_input

        self.thresh_loose = thresh_loose
        self.thresh = thresh
        self.update_interval_hessian = int(update_interval_hessian)
        self.neg_freq_thresh_cm = normalize_frequency_zero_cutoff_cm(
            neg_freq_thresh_cm
        )
        self.flatten_amp_ang = float(flatten_amp_ang)
        self.flatten_max_iter = int(flatten_max_iter)
        self.mem = int(mem)
        self.root = int(root)
        self.dimer_kwargs = dict(dimer_kwargs or {})
        self.lbfgs_kwargs = dict(lbfgs_kwargs or {})
        self.max_total_cycles = (
            None if max_total_cycles is None else int(max_total_cycles)
        )

        # multi-mode flatten controls
        self.flatten_sep_cutoff = float(flatten_sep_cutoff)
        self.flatten_k = int(flatten_k)
        self.flatten_loop_bofill = bool(flatten_loop_bofill)
        # Skip the terminal PHVA after convergence; a plateau stop still runs it.
        self.skip_final_freq = bool(skip_final_freq)

        # Track total cycles globally across all loops/segments
        self._cycles_spent = 0
        self._plateau_history: List[float] = []

        # Real convergence state of the last optimization loop that ran.
        # True iff that loop terminated because the optimizer reported
        # convergence (not because the global cycle budget was exhausted).
        # Mirrors the RS-I-RFO branch's `last_optimizer.is_converged` so the
        # result.json status reflects whether the TS-opt actually converged.
        self.is_converged = False

        # Dimer plateaus require a separate exact saddle-order verdict.
        self.is_stalled = False
        self.stopped_on_energy_plateau = False
        self.stop_reason = ""
        # Why a requested flatten loop stopped early or never ran (result.json).
        self.flatten_skip_reason: Optional[str] = None
        self.saddle_order_verified = False
        self.n_imaginary_modes: Optional[int] = None
        self.n_negative_modes = None
        self.imaginary_frequencies_cm: List[float] = []
        self.hessian_status = "not_run"
        self.hessian_error: Optional[str] = None
        # (max, rms) force and step, and the convergence thresholds, of the
        # last LBFGS segment (result.json).
        self.final_forces: Optional[Tuple[float, float]] = None
        self.final_steps: Optional[Tuple[float, float]] = None
        self.convergence_thresholds: Optional[Dict[str, float]] = None

        # UMA settings
        self.uma_kwargs = dict(charge=0, spin=1, model=DEFAULT_UMA_MODEL,
                               task_name="omol", device="auto") if uma_kwargs is None else dict(uma_kwargs)

        # Geometry & masses (use provided geom kwargs so freeze_atoms etc. apply)
        gkw = dict(geom_kwargs or {})
        coord_type = gkw.pop("coord_type", GEOM_KW_DEFAULT["coord_type"])
        self.geom = geom_loader(fn, coord_type=coord_type, **gkw)
        self.tr_projection = self.geom.tr_projection
        self.rigid_projection_info: Dict[str, Any] = {}
        self.masses_amu = _safe_masses_amu(self.geom.atomic_numbers)
        self.masses_au_t = torch.as_tensor(self.masses_amu * AMU2AU, dtype=torch.float32)

        # Preserve freeze list (for PHVA)
        self.freeze_atoms: List[int] = [int(i) for i in self.geom.freeze_atoms]

        # Device
        self.device = hess_device or _torch_device(device)
        self.hess_device = hess_device
        self.masses_au_t = self.masses_au_t.to(self.device)

        # temp file for Dimer orientation (N_raw)
        self.mode_path = self.out_dir / ".dimer_mode.dat"

        self.dump = bool(dump)
        self.optim_all_path = self.out_dir / "optimization_all_trj.xyz"
        self._last_dimer_atom_rows: Optional[List[str]] = None

        self._raw_hessian_cache_cpu: Optional[torch.Tensor] = None
        self._raw_hessian_coords_cpu: Optional[np.ndarray] = None
        # Set from ``--read-hess``; used instead of the first Hessian evaluation.
        self.initial_hessian: Optional[Dict[str, Any]] = None

    @property
    def termination_status(self) -> str:
        """Public terminal outcome: ``stalled`` > ``converged`` > ``not_converged``."""
        if self.is_stalled:
            return "stalled"
        if self.is_converged:
            return "converged"
        return "not_converged"

    def _cache_raw_hessian_cpu(self, H: torch.Tensor) -> None:
        """
        Cache the *raw* Hessian on CPU for the current geometry.
        IMPORTANT:
          - Must be called before any in-place mass-weight / TR projection happens.
          - This cache is CPU-only by design (no persistent GPU cache).
        """
        self._raw_hessian_cache_cpu = H.detach().cpu().clone()
        self._raw_hessian_coords_cpu = self.geom.cart_coords.copy()
        self._raw_hessian_energy = getattr(self.geom, "_energy", None)

    def _sync_geom_hessian_cache(self, H: torch.Tensor) -> None:
        """
        Share a full-space raw Hessian with Geometry-level cache so RS-I-RFO/RFO
        can reuse the same Hessian on unchanged coordinates.

        Uses the CPU cache if available to avoid an extra GPU clone.
        """
        try:
            n_dof = int(self.geom.cart_coords.size)
            if tuple(H.shape) != (n_dof, n_dof):
                return
            # Prefer the CPU cache to avoid duplicating GPU memory
            if self._raw_hessian_cache_cpu is not None:
                H_cache = self._raw_hessian_cache_cpu
            else:
                H_cache = H.detach().cpu().clone()
            if hasattr(self.geom, "within_partial_hessian"):
                self.geom.within_partial_hessian = None
            self.geom.cart_hessian = H_cache
        except Exception:
            # Cache hand-off is best-effort; optimization must continue even if it fails.
            pass

    def _reuse_cached_hessian(self) -> Optional[torch.Tensor]:
        """
        If the cached geometry matches the current geometry, return the cached *raw*
        Hessian transferred to self.device. No persistent GPU caching is performed.

        Note:
          - On CPU, `.to('cpu')` can share storage; we clone to protect cache against
            later in-place ops (e.g., mass-weight/TR projection).
        """
        if self._raw_hessian_cache_cpu is None or self._raw_hessian_coords_cpu is None:
            return None
        if not np.array_equal(self.geom.cart_coords, self._raw_hessian_coords_cpu):
            return None
        H_dev = self._raw_hessian_cache_cpu.to(self.device)
        if self.device.type == "cpu":
            H_dev = H_dev.clone()
        return H_dev

    def _store_ts_hessian(self, H: torch.Tensor) -> None:
        """Publish the final raw Hessian for a following IRC/freq or ``--dump-hess``."""
        from pdb2reaction.io.hessian_cache import identity_from_context, store

        n_atoms = len(self.geom.atomic_numbers)
        active_dofs = None
        if H.shape[0] < 3 * n_atoms:
            active_dofs = [
                3 * atom + axis
                for atom in _active_indices(n_atoms, self.freeze_atoms)
                for axis in range(3)
            ]
        store(
            "ts",
            H,
            active_dofs=active_dofs,
            meta={"cart_coords": self.geom.cart_coords, "source": "tsopt_exact"},
            identity=identity_from_context(self.geom, self.uma_kwargs, role="ts"),
        )

    def _calc_full_hessian_cached(self, allow_reuse: bool) -> torch.Tensor:
        """
        Compute an exact Hessian, caching a CPU copy of the *raw* Hessian.
        If allow_reuse is True and the current geometry matches the cached one,
        reuse the cached Hessian (CPU→device transfer) instead of recalculating.
        """
        if allow_reuse:
            cached = self._reuse_cached_hessian()
            if cached is not None:
                emit(
                    "[Hessian] Reusing cached raw Hessian (0-step convergence).",
                    detail=True,
                )
                self._sync_geom_hessian_cache(cached)
                return cached
        cache_options = {"cache_on_device": True} if self.hess_device is not None else {}
        H = _calc_full_hessian_torch(self.geom, self.uma_kwargs, self.device, **cache_options)
        self._cache_raw_hessian_cpu(H)
        self._sync_geom_hessian_cache(H)
        return H

    # ----- One dimer segment for up to n_steps; returns (steps_done, converged) -----
    def _dimer_segment(self, threshold: str, n_steps: int) -> Tuple[int, bool]:
        # Dimer calculator using current mode as initial N
        calc_sp = create_calculator(**self.uma_kwargs)

        n_atoms = len(self.geom.atomic_numbers)
        active_idx = _active_indices(n_atoms, self.freeze_atoms)
        rigid_masses = self.masses_au_t.detach().to(device="cpu", dtype=torch.float64)
        projection_mode = self.tr_projection
        rigid_basis, projection = full_cartesian_tr_basis(
            torch.as_tensor(self.geom.cart_coords.reshape(-1, 3), dtype=torch.float64),
            rigid_masses,
            active_idx,
            mode=projection_mode,
        )

        def rigid_basis_at(coords_flat: np.ndarray) -> np.ndarray:
            basis, _ = full_cartesian_tr_basis(
                torch.as_tensor(coords_flat.reshape(-1, 3), dtype=torch.float64),
                rigid_masses,
                active_idx,
                mode=projection_mode,
            )
            return basis.detach().cpu().numpy()

        self.rigid_projection_info.clear()
        self.rigid_projection_info.update(projection.as_dict())

        # Merge user dimer kwargs, while enforcing the geometry's exact Cartesian
        # constraints and its selected rigid-null treatment.
        dimer_kwargs = dict(self.dimer_kwargs)
        dimer_kwargs.update({
            "calculator": calc_sp,
            "N_raw": str(self.mode_path),
            "frozen_atoms": self.freeze_atoms,
            "rigid_basis": rigid_basis.detach().cpu().numpy(),
            "rigid_basis_getter": rigid_basis_at,
            "seed": 0,
            "mem": self.mem,
            "out_dir": str(self.out_dir),
        })
        dimer = Dimer(**dimer_kwargs)

        self.geom.set_calculator(dimer)
        echo_resolved_device()

        # LBFGS kwargs: enforce thresh/max_cycles/out_dir/dump; allow others
        lbfgs_kwargs = _force_ts_reject_uphill_off(self.lbfgs_kwargs)
        lbfgs_kwargs["line_search"] = False
        # The loose prepass cannot certify a stop at the final force thresholds.
        plateau_enabled = (
            bool(lbfgs_kwargs.get("energy_plateau")) and threshold == self.thresh
        )
        lbfgs_kwargs.update({
            "max_cycles": n_steps,
            "thresh": threshold,
            "out_dir": str(self.out_dir),
            "dump": self.dump,
            "energy_plateau": plateau_enabled,
        })
        opt = LBFGS(self.geom, **lbfgs_kwargs)
        opt.energy_plateau_requires_forces = True
        if plateau_enabled:
            opt.energy_plateau_history = self._plateau_history
        opt.run()
        if plateau_enabled and opt.energy_plateau_window > 1:
            self._plateau_history = (self._plateau_history + opt.energies)[
                -(opt.energy_plateau_window - 1):
            ]
        steps = opt.cur_cycle + 1
        converged = opt.is_converged
        direction = getattr(dimer, "N", None)
        if direction is not None:
            self._last_dimer_direction = direction.copy()
        self.final_forces = optimizer_final_forces(opt)
        self.final_steps = (
            (float(opt.max_steps[-1]), float(opt.rms_steps[-1]))
            if getattr(opt, "max_steps", None)
            else None
        )
        self.convergence_thresholds = (
            {k: float(v) for k, v in opt.convergence.items()}
            if getattr(opt, "convergence", None)
            else None
        )
        # Propagate an energy-plateau stall from the child LBFGS.
        if getattr(opt, "is_stalled", False):
            self.is_stalled = True
            self.stopped_on_energy_plateau = bool(
                getattr(opt, "stopped_on_energy_plateau", False)
            )
            self.stop_reason = getattr(opt, "stop_reason", "") or self.stop_reason
        self.geom.set_calculator(None)

        # Each segment dumps its endpoints. Only the first frame can overlap
        # the previous segment, and its comment may differ at the same geometry.
        if self.dump:
            part_path = self.out_dir / "optimization_trj.xyz"
            if part_path.exists():
                first_frame = True
                with part_path.open("r", encoding="utf-8") as part, self.optim_all_path.open(
                    "a", encoding="utf-8"
                ) as combined:
                    for header in part:
                        if not header.strip():
                            continue
                        comment = part.readline()
                        atom_rows = list(islice(part, int(header)))
                        duplicate = first_frame and atom_rows == self._last_dimer_atom_rows
                        first_frame = False
                        if duplicate:
                            continue
                        combined.writelines((header, comment))
                        combined.writelines(atom_rows)
                        self._last_dimer_atom_rows = atom_rows
        return steps, converged

    # ----- Loop dimer segments, updating mode from Hessian every interval -----
    def _dimer_loop(self, threshold: str) -> Tuple[int, bool, bool]:
        """
        Run multiple LBFGS segments separated by periodic Hessian-based mode updates.
        Consumes from the global cycle budget self.max_total_cycles.

        Returns:
          (steps_in_this_call, zero_step_converged, loop_converged)
        where `zero_step_converged` is True iff the loop terminated by convergence
        without changing the geometry (i.e., 0-step convergence; used as a
        Hessian-reuse hint), and `loop_converged` is True iff the loop terminated
        because the underlying optimizer reported convergence (as opposed to the
        global cycle budget being exhausted). `loop_converged` is the honest
        convergence signal threaded out to the result.json status.
        """
        steps_in_this_call = 0
        zero_step_converged = False
        loop_converged = False
        self.is_stalled = False
        self.stopped_on_energy_plateau = False
        self.stop_reason = ""
        self._plateau_history = []
        while True:
            remaining_global = (
                None
                if self.max_total_cycles is None
                else max(0, self.max_total_cycles - self._cycles_spent)
            )
            if remaining_global == 0:
                break
            steps_this = (
                self.update_interval_hessian
                if remaining_global is None
                else min(self.update_interval_hessian, remaining_global)
            )
            coords_before = self.geom.cart_coords.copy()
            steps, ok = self._dimer_segment(threshold, steps_this)
            self._cycles_spent += steps
            steps_in_this_call += steps
            # A stalled child stops all further segments in this loop.
            if self.is_stalled:
                break
            if ok:
                loop_converged = True
                if np.array_equal(self.geom.cart_coords, coords_before):
                    zero_step_converged = True
                break
            # If budget exhausted after this segment, stop before doing a Hessian update
            if (
                self.max_total_cycles is not None
                and (self.max_total_cycles - self._cycles_spent) <= 0
            ):
                break
            # Update mode from Hessian (respect freeze atoms via PHVA)
            H = self._calc_full_hessian_cached(allow_reuse=False)
            N = len(self.geom.atomic_numbers)
            coords_bohr_t = torch.as_tensor(self.geom.cart_coords.reshape(-1, 3),
                                            dtype=H.dtype, device=H.device)
            # full vs active-block Hessian
            if H.size(0) == 3 * N:
                mode_xyz, mode_freq_cm = _mode_direction_by_root(
                    H, coords_bohr_t, self.masses_au_t,
                    root=self.root, freeze_idx=self.freeze_atoms if len(self.freeze_atoms) > 0 else None,
                    tr_projection=self.tr_projection,
                    projection_info=self.rigid_projection_info,
                )
            else:
                # partial (active) Hessian returned by UMA
                active_idx = _active_indices(N, self.freeze_atoms if len(self.freeze_atoms) > 0 else [])
                mode_xyz, mode_freq_cm = _mode_direction_by_root_from_Hact(
                    H, self.geom.cart_coords.reshape(-1, 3), self.geom.atomic_numbers,
                    self.masses_au_t, active_idx, self.device, root=self.root,
                    tr_projection=self.tr_projection,
                    projection_info=self.rigid_projection_info,
                )
            emit(f"[Dimer mode] root={self.root} freq={mode_freq_cm:+.2f} cm^-1", narrative=True)
            np.savetxt(self.mode_path, mode_xyz, fmt="%.12f")
            del H, coords_bohr_t, mode_xyz, mode_freq_cm
            if torch.cuda.is_available():
                torch.cuda.empty_cache()
        return steps_in_this_call, zero_step_converged, loop_converged

    # ----- helpers for flatten selection -----
    def _representative_atoms_for_mode(self, mode_vec: torch.Tensor) -> np.ndarray:
        """
        Return indices of atoms with the largest displacements for a given mode.
        """
        vec = mode_vec.view(-1, 3)
        norms = torch.linalg.norm(vec, dim=1)
        k = min(self.flatten_k, vec.shape[0])
        if k <= 0:
            return np.zeros(0, dtype=int)
        topk = torch.topk(norms, k=k, largest=True)
        return topk.indices.detach().cpu().numpy()

    def _select_flatten_targets(self,
                                freqs_cm: np.ndarray,
                                modes: torch.Tensor) -> List[int]:
        """
        Select a subset of imaginary modes to flatten:
          * exclude the primary (TS) mode selected by `root`,
          * from the remaining imaginary modes, greedily pick modes whose
            representative atoms are separated by at least `flatten_sep_cutoff`
            (Å) from previously selected modes.
        """
        neg_idx_all = np.where(freqs_cm < -abs(self.neg_freq_thresh_cm))[0]
        if len(neg_idx_all) <= 1:
            return []

        # sort imaginary modes (most negative first)
        order = np.argsort(freqs_cm[neg_idx_all])
        sorted_neg = neg_idx_all[order]

        # primary mode index in freqs_cm (TS mode to keep)
        root_clamped = max(0, min(self.root, len(order) - 1))
        primary_idx = sorted_neg[root_clamped]
        direction = getattr(self, "_last_dimer_direction", None)
        if direction is not None:
            active_atoms = self.rigid_projection_info.get("active_atoms")
            primary_idx = max(sorted_neg, key=lambda index: _mode_overlap_with_cartesian(
                modes, int(index), self.masses_amu, active_atoms, direction,
            ))

        # candidates = all other imaginary modes
        candidates = [int(i) for i in sorted_neg if int(i) != int(primary_idx)]
        if not candidates:
            return []

        # atomic coordinates in Å
        coords_ang = torch.as_tensor(
            self.geom.cart_coords.reshape(-1, 3) * BOHR2ANG,
            dtype=modes.dtype,
            device=modes.device,
        )

        targets: List[int] = []
        reps_list: List[np.ndarray] = []

        active_atoms = getattr(self, "rigid_projection_info", {}).get("active_atoms")
        for idx in candidates:
            mode_mw = _expand_mw_mode(modes[idx], len(coords_ang), active_atoms)
            rep = self._representative_atoms_for_mode(mode_mw)
            if rep.size == 0:
                continue
            rep_coords = coords_ang[rep]  # (k, 3)
            if not reps_list:
                targets.append(idx)
                reps_list.append(rep)
                continue

            # check distance to all previously selected representative sets
            accept = True
            for prev_rep in reps_list:
                prev_coords = coords_ang[prev_rep]  # (k, 3)
                dmat = torch.cdist(rep_coords, prev_coords)
                min_dist = float(torch.min(dmat).item())
                if min_dist < self.flatten_sep_cutoff:
                    accept = False
                    break
            if accept:
                targets.append(idx)
                reps_list.append(rep)

        return targets

    def _flatten_once_with_modes(self, freqs_cm: np.ndarray, modes: torch.Tensor) -> bool:
        """
        Flatten using precomputed mass-weighted modes.

        Only spatially separated extra imaginary modes are used, following a
        greedy selection similar to the PartialHessianDimer implementation.
        Modes are applied sequentially from the current geometry, so that each
        mode's displacement is decided from a 1D energy scan along that mode.
        """
        neg_idx_all = np.where(freqs_cm < -abs(self.neg_freq_thresh_cm))[0]
        if len(neg_idx_all) <= 1:
            return False

        # choose targets based on spatial separation
        targets = self._select_flatten_targets(freqs_cm, modes)
        if not targets:
            return False

        amp_bohr = self.flatten_amp_ang / BOHR2ANG
        with _flatten_energy_evaluator(self.geom, self.uma_kwargs) as energy_at:

            # ensure energy reference is set up
            E_ref = energy_at()

            # work in Bohr coordinates
            active_atoms = getattr(self, "rigid_projection_info", {}).get("active_atoms")
            for idx in targets:
                mode_mw = _expand_mw_mode(modes[idx], len(self.masses_amu), active_atoms)
                v_mw = mode_mw.detach().cpu().numpy().reshape(-1, 3)
                # convert to Cartesian (Å-scale amplitude, but coords are Bohr)
                m3 = np.repeat(self.masses_amu, 3).reshape(-1, 3)
                v_cart = v_mw / np.sqrt(m3)
                v_cart /= np.linalg.norm(v_cart)

                # v_cart is already the un-mass-weighted Cartesian normal mode.
                disp = amp_bohr * v_cart  # Bohr
                ref = self.geom.cart_coords.reshape(-1, 3)

                plus = ref + disp
                minus = ref - disp

                _set_cartesian_flatten_coords(self.geom, plus)
                E_plus = energy_at()

                _set_cartesian_flatten_coords(self.geom, minus)
                E_minus = energy_at()

                # keep lower-energy side and continue from there
                use_plus = E_plus <= E_minus
                _set_cartesian_flatten_coords(
                    self.geom, plus if use_plus else minus
                )
                E_keep = E_plus if use_plus else E_minus
                delta_e = E_keep - E_ref
                click.echo(
                    f"[Flatten] mode={idx} freq={freqs_cm[idx]:+.2f} cm^-1 "
                    f"E_disp={E_keep:.8f} Ha \u0394E={delta_e:+.8f} Ha"
                )

        if torch.cuda.is_available():
            torch.cuda.empty_cache()
        return True

    # ----- Run full procedure -----
    def run(self) -> None:
        if self.dump and self.optim_all_path.exists():
            self.optim_all_path.unlink()
        self._last_dimer_atom_rows = None
        self._last_dimer_direction = None
        self.reaction_mode_index = None
        self.reaction_mode_frequency = None

        N = len(self.geom.atomic_numbers)
        active_idx = _active_indices(N, self.freeze_atoms if len(self.freeze_atoms) > 0 else [])
        mask_dof = _active_mask_dof(N, self.freeze_atoms if len(self.freeze_atoms) > 0 else [])

        # (1) Initial Hessian → pick direction by `root`
        if self.initial_hessian is not None:
            H = torch.as_tensor(
                self.initial_hessian["hessian"], dtype=torch.float64, device=self.device
            )
        else:
            H = self._calc_full_hessian_cached(allow_reuse=False)
        coords_bohr_t = torch.as_tensor(self.geom.cart_coords.reshape(-1, 3),
                                        dtype=H.dtype, device=H.device)

        if H.size(0) == 3 * N:
            mode_xyz, mode_freq_cm = _mode_direction_by_root(
                H, coords_bohr_t, self.masses_au_t,
                root=self.root, freeze_idx=self.freeze_atoms if len(self.freeze_atoms) > 0 else None,
                tr_projection=self.tr_projection,
                projection_info=self.rigid_projection_info,
            )
        else:
            click.echo("[CHECK] Using active-block Hessian from UMA (partial Hessian). Skip full-space TR check.")
            mode_xyz, mode_freq_cm = _mode_direction_by_root_from_Hact(
                H, self.geom.cart_coords.reshape(-1, 3), self.geom.atomic_numbers,
                self.masses_au_t, active_idx, self.device, root=self.root,
                tr_projection=self.tr_projection,
                projection_info=self.rigid_projection_info,
            )
        emit(f"[Dimer mode] root={self.root} freq={mode_freq_cm:+.2f} cm^-1", narrative=True)
        np.savetxt(self.mode_path, mode_xyz, fmt="%.12f")
        del mode_xyz, coords_bohr_t, H, mode_freq_cm
        if torch.cuda.is_available():
            torch.cuda.empty_cache()

        # (2) Loose loop (or initial pass)
        if self.root != 0:
            click.echo("[WARNING] root != 0. Using this root only for the initial dimer loop.", err=True)
            click.echo(f"Dimer loop with initial direction from mode {self.root}...")
            self.root = 0
            self.thresh_loose = self.thresh
        else:
            click.echo("Loose dimer loop...")

        _steps_loose, zero_step_loose, conv_loose = self._dimer_loop(self.thresh_loose)
        thresholds_match = self.thresh_loose == self.thresh
        self.is_converged = bool(conv_loose and thresholds_match)

        # (3) Update mode and run the normal loop only while budget remains.
        zero_step_normal = False
        if self.is_stalled:
            click.echo("[tsopt] Optimization stalled (energy plateau); skipping the normal dimer loop.")
        elif thresholds_match and conv_loose:
            zero_step_normal = zero_step_loose
            click.echo("[tsopt] Loose and final thresholds are identical; strict pass is complete.")
        elif (
            self.max_total_cycles is None
            or (self.max_total_cycles - self._cycles_spent) > 0
        ):
            H = self._calc_full_hessian_cached(allow_reuse=zero_step_loose)
            coords_bohr_t = torch.as_tensor(self.geom.cart_coords.reshape(-1, 3),
                                            dtype=H.dtype, device=H.device)
            if H.size(0) == 3 * N:
                mode_xyz, mode_freq_cm = _mode_direction_by_root(
                    H, coords_bohr_t, self.masses_au_t,
                    root=self.root, freeze_idx=self.freeze_atoms if len(self.freeze_atoms) > 0 else None,
                    tr_projection=self.tr_projection,
                    projection_info=self.rigid_projection_info,
                )
            else:
                click.echo("[CHECK] Using active-block Hessian from UMA (partial Hessian). Skip full-space TR check.")
                mode_xyz, mode_freq_cm = _mode_direction_by_root_from_Hact(
                    H, self.geom.cart_coords.reshape(-1, 3), self.geom.atomic_numbers,
                    self.masses_au_t, active_idx, self.device, root=self.root,
                    tr_projection=self.tr_projection,
                    projection_info=self.rigid_projection_info,
                )
            emit(f"[Dimer mode] root={self.root} freq={mode_freq_cm:+.2f} cm^-1", narrative=True)
            np.savetxt(self.mode_path, mode_xyz, fmt="%.12f")
            del mode_xyz, coords_bohr_t, H, mode_freq_cm
            if torch.cuda.is_available():
                torch.cuda.empty_cache()

            click.echo("Normal dimer loop...")
            _steps_normal, zero_step_normal, conv_normal = self._dimer_loop(self.thresh)
            self.is_converged = conv_normal
        else:
            click.echo("[tsopt] Reached --max-cycles budget after loose loop; skipping normal dimer loop.")

        # (4) Flatten loop: exact Hessian each iteration while budget remains.
        if (
            self.flatten_max_iter > 0
            and (
                self.max_total_cycles is None
                or (self.max_total_cycles - self._cycles_spent) > 0
            )
        ):
            if self.flatten_loop_bofill:
                click.echo("Flatten loop with Bofill-updated active Hessian (flatten displacements only)...")
            else:
                click.echo("Flatten loop without Bofill updates (flatten displacements only)...")

            # (4.1) Evaluate one exact Hessian at the loop start and prepare the active block
            H = self._calc_full_hessian_cached(allow_reuse=zero_step_normal)
            if H.size(0) == 3 * N:
                # full → extract active
                H = _extract_active_block(H, mask_dof)  # torch (3N_act,3N_act)
            if torch.cuda.is_available():
                torch.cuda.empty_cache()

            # Flatten iterations with Hessian updates
            for _it in range(self.flatten_max_iter):
                if (
                    self.max_total_cycles is not None
                    and (self.max_total_cycles - self._cycles_spent) <= 0
                ):
                    self.flatten_skip_reason = (
                        "max-cycles budget exhausted during flattening"
                    )
                    break

                # (a) Frequencies & modes from the active Hessian
                freqs_cm, modes_mw = _frequencies_cm_and_modes(
                    H.clone(),
                    self.geom.atomic_numbers,
                    self.geom.cart_coords.reshape(-1, 3),
                    self.device,
                    freeze_idx=self.freeze_atoms if len(self.freeze_atoms) > 0 else None,
                    tr_projection=self.tr_projection,
                    projection_info=self.rigid_projection_info,
                    frequency_zero_cutoff_cm=self.neg_freq_thresh_cm,
                    expand_modes=False,
                )
                n_imag = int(np.sum(freqs_cm < -abs(self.neg_freq_thresh_cm)))
                ims = [float(x) for x in freqs_cm if x < -abs(self.neg_freq_thresh_cm)]
                emit(f"[Imaginary modes] n={n_imag} ({ims})", narrative=True)
                _warn_if_leading_imaginary_mode_is_soft(ims)
                if n_imag <= 1:
                    break

                # (b) Flatten other imaginary modes
                if self.flatten_loop_bofill:
                    x_before_flat = self.geom.cart_coords.copy().reshape(-1)
                    g_before_flat = _calc_gradient(self.geom, self.uma_kwargs).reshape(-1)

                did_flatten = self._flatten_once_with_modes(freqs_cm, modes_mw)
                if not did_flatten:
                    self.flatten_skip_reason = "no eligible extra imaginary modes"
                    break

                if self.flatten_loop_bofill:
                    x_after_flat = self.geom.cart_coords.copy().reshape(-1)
                    g_after_flat = _calc_gradient(self.geom, self.uma_kwargs).reshape(-1)

                # (c) Bofill update using UMA gradients across the flatten displacement
                if self.flatten_loop_bofill:
                    delta_flat_full = x_after_flat - x_before_flat
                    delta_flat_act = delta_flat_full[mask_dof]
                    g_old_act = g_before_flat[mask_dof]
                    g_new_act = g_after_flat[mask_dof]
                    H = _bofill_update_active(H, delta_flat_act, g_new_act, g_old_act)

                # (d) Refresh dimer direction
                mode_xyz, mode_freq_cm = _mode_direction_by_root_from_Hact(
                    H, self.geom.cart_coords.reshape(-1, 3), self.geom.atomic_numbers,
                    self.masses_au_t, active_idx, self.device, root=self.root,
                    tr_projection=self.tr_projection,
                    projection_info=self.rigid_projection_info,
                    reference_mode=self._last_dimer_direction,
                )
                emit(f"[Dimer mode] root={self.root} freq={mode_freq_cm:+.2f} cm^-1", narrative=True)
                np.savetxt(self.mode_path, mode_xyz, fmt="%.12f")

                # (e) Re-optimize with Dimer (consumes global cycle budget)
                _steps_flat, zero_step_flat, conv_flat = self._dimer_loop(self.thresh)
                self.is_converged = conv_flat

                if (
                    self.max_total_cycles is not None
                    and (self.max_total_cycles - self._cycles_spent) <= 0
                ):
                    self.flatten_skip_reason = (
                        "max-cycles budget exhausted during flattening"
                    )
                    break

                # (f) After dimer optimization, recompute an exact Hessian for the next iteration
                H = self._calc_full_hessian_cached(allow_reuse=zero_step_flat)
                if H.size(0) == 3 * N:
                    H = _extract_active_block(H, mask_dof)
                if torch.cuda.is_available():
                    torch.cuda.empty_cache()
        elif self.flatten_max_iter > 0 and self.max_total_cycles is not None:
            self.flatten_skip_reason = (
                "max-cycles budget exhausted before flattening"
            )
            click.echo("[tsopt] Reached --max-cycles budget; skipping flatten loop.")

        # (5) Final outputs
        final_xyz = self.out_dir / "final_geometry.xyz"
        atoms_final = Atoms(self.geom.atoms, positions=(self.geom.cart_coords.reshape(-1, 3) * BOHR2ANG), pbc=False)
        write(final_xyz, atoms_final)

        if not (self.is_converged or self.is_stalled):
            self.saddle_order_verified = False
            self.n_imaginary_modes = None
            self.n_negative_modes = None
            self.imaginary_frequencies_cm = []
            self.hessian_status = "skipped"
            self.hessian_error = None
            return

        if self.skip_final_freq and not self.is_stalled:
            click.echo(
                "[tsopt] WARNING: TS saddle-point order is not verified (--skip-final-freq).",
                err=True,
            )
            self.saddle_order_verified = False
            self.n_imaginary_modes = None
            self.n_negative_modes = None
            self.imaginary_frequencies_cm = []
            self.hessian_status = "skipped"
            self.hessian_error = None
            emit(f"[DONE] Saved final geometry → {final_xyz}", detail=True)
            return

        # Final Hessian → imaginary mode trajectory
        try:
            H = self._calc_full_hessian_cached(allow_reuse=True)
            self._store_ts_hessian(H)
            freqs_cm, modes = _frequencies_cm_and_modes(
                H,
                self.geom.atomic_numbers,
                self.geom.cart_coords.reshape(-1, 3),
                self.device,
                freeze_idx=self.freeze_atoms if len(self.freeze_atoms) > 0 else None,
                tr_projection=self.tr_projection,
                projection_info=self.rigid_projection_info,
                frequency_zero_cutoff_cm=self.neg_freq_thresh_cm,
                expand_modes=False,
            )

            del H
            neg_idx = _finalize_dimer_saddle_status(
                self, freqs_cm, self.neg_freq_thresh_cm
            )
            _dimer_reaction_mode(self, freqs_cm, modes, neg_idx)
            _echo_imaginary_modes(freqs_cm, self.neg_freq_thresh_cm)
            if len(neg_idx) == 0:
                del modes
            else:
                n_written = _write_all_imaginary_modes(
                    self.geom,
                    freqs_cm,
                    modes,
                    self.neg_freq_thresh_cm,
                    self.masses_amu,
                    self.vib_dir,
                    prepared_input=self.prepared_input,
                    ref_pdb=self.ref_pdb,
                    amplitude_ang=0.8,
                    n_frames=20,
                    active_atoms=self.rigid_projection_info.get("active_atoms"),
                )
                if n_written == 0:
                    click.echo(
                        _no_exported_mode_message(
                            int(self.n_imaginary_modes or 0),
                            self.neg_freq_thresh_cm,
                            float(freqs_cm.min()),
                        ),
                        err=True,
                    )
                del modes

            self.hessian_status = "completed"
            self.hessian_error = None
        except Exception as exc:
            self.hessian_status = "failed"
            self.hessian_error = f"{type(exc).__name__}: {exc}"
            self.saddle_order_verified = False
            self.n_imaginary_modes = None
            self.n_negative_modes = None
            self.imaginary_frequencies_cm = []
            emit(
                f"[tsopt] Terminal PHVA failed: {self.hessian_error}",
                detail=True,
            )
            if torch.cuda.is_available():
                torch.cuda.empty_cache()
            emit(f"[DONE] Saved final geometry → {final_xyz}", detail=True)
            return

        if torch.cuda.is_available():
            torch.cuda.empty_cache()
        emit(f"[DONE] Saved final geometry → {final_xyz}", detail=True)
        emit(f"[DONE] Mode files → {self.vib_dir}", detail=True)


# Geometry defaults
GEOM_KW = dict(GEOM_KW_DEFAULT)

CALC_KW = dict(UMA_CALC_KW)

# Optimizer base (common) — used by both RSIRFO and the inner LBFGS of Hessian Guided Dimer
OPT_BASE_KW_LOCAL = {
    **OPT_BASE_KW,
    "out_dir": OUT_DIR_TSOPT,
    "thresh": "baker",
    "check_eigval_structure": False,
}


_TS_OPT_CLI_KEYS = {
    "max_cycles": "max_cycles",
    "dump": "dump",
    "thresh": "thresh",
    "out_dir": "out_dir",
    "print_every": "print_every",
    "energy_plateau": "stop_plateau",
    "energy_plateau_thresh": "stop_plateau_thresh",
    "energy_plateau_window": "stop_plateau_window",
}


def _resolve_ts_optimizer_settings(
    kind, yaml_cfg, opt_cfg, simple_cfg, rsirfo_cfg, explicit_opt_keys,
    *, check_out_dir=True,
):
    """Resolve the selected TS optimizer's shared settings without running it."""
    def resolve(key, target, defaults, section):
        resolve_shared_optimizer_value(
            opt_cfg,
            target,
            key,
            opt_explicit=(
                key in explicit_opt_keys
                or yaml_section_has_key(yaml_cfg, (("opt",),), key)
            ),
            downstream_explicit=yaml_section_has_key(yaml_cfg, (section,), key),
            downstream_default=defaults[key],
            downstream_section=".".join(section),
        )

    if kind == "dimer":
        resolve("thresh", simple_cfg, HESSIAN_DIMER_CLI_KW, ("hessian_dimer",))
        simple_lbfgs = dict(simple_cfg.get("lbfgs", {}))
        for key in ("print_every", "energy_plateau", "energy_plateau_thresh", "energy_plateau_window"):
            resolve(key, simple_lbfgs, HESSIAN_DIMER_CLI_KW["lbfgs"], ("hessian_dimer", "lbfgs"))
        simple_cfg["lbfgs"] = simple_lbfgs
    else:
        for key in sorted(OPT_BASE_KW_LOCAL.keys() & RSIRFO_KW.keys()):
            if key != "out_dir" or check_out_dir:
                resolve(key, rsirfo_cfg, RSIRFO_KW, ("rsirfo",))

    dimer_lbfgs = (("hessian_dimer", "lbfgs"),)
    if yaml_section_has_key(yaml_cfg, dimer_lbfgs, "max_cycles"):
        raise click.BadParameter(
            "hessian_dimer.lbfgs.max_cycles is not configurable; use opt.max_cycles."
        )
    if simple_cfg.get("lbfgs", {}).get("line_search") is True:
        raise click.BadParameter(
            "hessian_dimer.lbfgs.line_search must be false because the "
            "Dimer effective force is not the gradient of the physical energy."
        )


def validate_ts_optimizer_settings(yaml_cfg, opt_mode, overrides):
    """Check the optimizer settings that all will forward to tsopt."""
    kind = normalize_choice(
        opt_mode,
        param="--opt-mode",
        alias_groups=TSOPT_MODE_ALIASES,
        allowed_hint="grad|hess|dimer|rsirfo|trim|rsprfo",
    )
    opt_cfg = dict(OPT_BASE_KW_LOCAL)
    simple_cfg = deepcopy(HESSIAN_DIMER_CLI_KW)
    rsirfo_cfg = dict(RSIRFO_KW)
    apply_yaml_overrides(yaml_cfg, [
        (opt_cfg, (("opt",),)),
        (simple_cfg, (("hessian_dimer",),)),
        (rsirfo_cfg, (("rsirfo",),)),
    ])
    shared = {
        key: overrides[name]
        for key, name in _TS_OPT_CLI_KEYS.items()
        if name in overrides and key != "out_dir"
    }
    opt_cfg.update(shared)
    # tsopt receives a concrete output directory only after segment selection.
    _resolve_ts_optimizer_settings(
        kind, yaml_cfg, opt_cfg, simple_cfg, rsirfo_cfg, shared, check_out_dir=False,
    )


def _force_ts_reject_uphill_off(kwargs: Dict[str, Any]) -> Dict[str, Any]:
    """Return TS optimizer kwargs with physical-energy rejection disabled."""
    effective = dict(kwargs)
    effective["reject_uphill"] = False
    return effective


def _build_rsirfo_kwargs(
    opt_cfg: Dict[str, Any],
    rsirfo_cfg: Dict[str, Any],
    out_dir_path: Path,
    *,
    kind: str = "rsirfo",
) -> Dict[str, Any]:
    """Return normalized kwargs for one Hessian-based TS optimizer."""
    rs_args = dict(rsirfo_cfg)
    opt_base = dict(opt_cfg)
    opt_base["out_dir"] = str(out_dir_path)
    rs_args["out_dir"] = str(out_dir_path)

    if "root" in rs_args:
        raise click.BadParameter(
            "rsirfo.root is not supported; set rsirfo.roots to a one-item list."
        )
    roots = rs_args.get("roots", None)
    if roots is None:
        roots = [0]
    try:
        normalized_roots = [int(x) for x in roots]
    except TypeError as exc:
        raise click.BadParameter(
            "rsirfo.roots must be a list containing exactly one root index."
        ) from exc
    if len(normalized_roots) != 1:
        raise click.BadParameter(
            "rsirfo.roots must contain exactly one root index for a "
            "first-order transition-state search."
        )
    rs_args["roots"] = normalized_roots

    # Keep top-level opt knobs (max_cycles/dump/thresh/...) authoritative unless
    # rsirfo.* explicitly overrides them to a non-default value.
    for k in list(rs_args.keys()):
        if k in opt_base and k in RSIRFO_KW and rs_args[k] == RSIRFO_KW[k]:
            rs_args.pop(k, None)

    rsirfo_kwargs = {**opt_base, **rs_args}

    # ``rfo_overlaps`` belongs to ordinary RFO optimization, not TS optimization.
    rsirfo_kwargs.pop("rfo_overlaps", None)

    # RSIRFO ignores these DIIS-related knobs; drop them for clarity.
    for diis_kw in ("gediis", "gdiis", "gdiis_thresh", "gediis_thresh", "gdiis_test_direction", "adapt_step_func"):
        rsirfo_kwargs.pop(diis_kw, None)

    # Only RS-P-RFO calls TSHessianOptimizer.step_and_grad_from_line_search().
    # RS-I-RFO and TRIM merely inherit the constructor arguments, so exposing
    # them there would create accepted but ineffective configuration.
    if kind == "rsprfo":
        rsirfo_kwargs["min_line_search"] = False
        rsirfo_kwargs["max_line_search"] = False
    else:
        rsirfo_kwargs.pop("min_line_search", None)
        rsirfo_kwargs.pop("max_line_search", None)

    return _force_ts_reject_uphill_off(rsirfo_kwargs)


def _validate_reference_mode_optimizer(
    mode: str,
    reference_mode_path: Optional[Path],
) -> None:
    """Reject path-mode guidance for optimizers that do not consume it."""
    if reference_mode_path is not None and mode == "dimer":
        raise click.BadParameter(
            "--ref-mode requires a Hessian TS optimizer; use "
            "--opt-mode hess, rsirfo, rsprfo, or trim.",
            param_hint="--ref-mode",
        )


@click.command(
    help="Transition state optimization (Dimer or RS-P-RFO).",
    context_settings={"help_option_names": ["-h", "--help"]},
)
@click.option(
    "-i", "--input",
    "input_path",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    required=True,
    help="Single-geometry input (.pdb, .cif, .mmcif, .xyz, or .gjf). Extract a trajectory frame to .xyz before use.",
)
@click.option(
    "--ref-mode",
    "reference_mode_path",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    default=None,
    help=(
        "Advanced/internal Cartesian reference direction(s) for Hessian TS "
        "root selection and overlap tracking. Accepts .npz path-mode caches, "
        ".npy arrays, or whitespace text containing one 3N vector or a 2-D "
        "candidate table. This guides mode identity; it does not replace the "
        "Hessian and is not supported by Dimer. The all workflow supplies it "
        "from the MEP; standalone tsopt users normally leave it unset."
    ),
)
@click.option(
    "--uma-workers",
    "--workers",
    "workers",
    type=int,
    default=CALC_KW["workers"],
    show_default=True,
    help="MLIP predictor workers; >1 spawns a parallel predictor (needs fairchem-core[ray]). With UMA, workers>1 plus an explicit Analytical Hessian request is an error; use workers=1 or FiniteDifference.",
)
@click.option(
    "--uma-workers-per-node",
    "--workers-per-node",
    "workers_per_node",
    type=int,
    default=CALC_KW["workers_per_node"],
    show_default=True,
    help="Workers per node when using a parallel MLIP predictor (workers>1).",
)
@click.option(
    "--freeze-links/--no-freeze-links",
    "freeze_links",
    default=True,
    show_default=True,
    help="Freeze parent atoms of cap hydrogens (PDB/mmCIF input or XYZ/GJF with --ref-pdb).",
)
@click.option(
    "--freeze-atoms",
    "freeze_atoms_text",
    type=str,
    default=None,
    show_default=False,
    help="Comma-separated 1-based atom indices to freeze (e.g., '1,3,5').",
)
@click.option(
    "--convert-files/--no-convert-files",
    "convert_files",
    default=True,
    show_default=True,
    help="Convert XYZ/TRJ outputs into PDB/CIF/GJF companions based on the input format.",
)
@click.option(
    "--ref-pdb",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    default=None,
    help="Reference PDB/mmCIF topology to use when the input is XYZ/GJF (keeps XYZ coordinates).",
)
@click.option("--max-cycles", type=click.IntRange(min=1), default=None, show_default="100000", help="Maximum number of optimization cycles.")
@click.option(
    "--flatten/--no-flatten",
    "flatten",
    default=False,
    show_default=True,
    help="Enable the extra-imaginary-mode flattening loop.",
)
@click.option(
    "--opt-mode",
    type=click.Choice(["grad", "hess", "dimer", "rsirfo", "trim", "rsprfo"], case_sensitive=False),
    default="hess",
    show_default=True,
    help=(
        "TS optimizer: 'grad'/'dimer' → Hessian Guided Dimer; "
        "'hess'/'rsprfo' → RS-P-RFO (Banerjee, default); 'trim' → TRIM (Helgaker); 'rsirfo' → RS-I-RFO."
    ),
)
@click.option(
    "--dump/--no-dump",
    default=False,
    show_default=True,
    help="Write the per-cycle trajectory ('optimization_trj.xyz' for RS-P-RFO/RS-I-RFO/TRIM, 'optimization_all_trj.xyz' for Dimer).",
)
@click.option("-o", "--out-dir", type=str, default=OUT_DIR_TSOPT, show_default=True, help="Output directory.")
@click.option(
    "--thresh",
    type=click.Choice(THRESH_CHOICES, case_sensitive=False),
    default=None,
    show_default="baker",
    help=(
        "Convergence preset for the active optimizer."
    ),
)
@click.option(
    "--config",
    "config_yaml",
    type=click.Path(path_type=Path, exists=True, dir_okay=False),
    default=None,
    help="Base YAML configuration file applied before explicit CLI options.",
)
@click.option(
    "--show-config/--no-show-config",
    "show_config",
    default=False,
    show_default=True,
    help="Print the loaded YAML file and its top-level keys, then continue.",
)
@click.option(
    "--dry-run/--no-dry-run",
    "dry_run",
    default=False,
    show_default=True,
    help="Validate options and inputs without running TS optimization.",
)
@click.option(
    "--skip-final-freq/--no-skip-final-freq",
    "skip_final_freq",
    default=False,
    show_default=True,
    help=(
        "Skip post-convergence frequency analysis and mode output. "
        "For RS-P-RFO/RS-I-RFO/TRIM, this also skips --flatten. "
        "The optimizer's saddle check still runs when enabled. "
        "A plateau stop still runs frequency analysis and writes the mode files. "
        "It also runs --flatten if requested. "
        "'all' stops the segment before IRC when frequency analysis is skipped."
    ),
)
@click.option(
    "--read-hess",
    "read_hess",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Start from the Hessian in this .npy file (e.g. from freq or tsopt "
         "--dump-hess) instead of computing it: the Cartesian Hessian of the "
         "input geometry in Hartree/bohr^2, for all atoms or only the movable ones.",
)
@click.option(
    "--dump-hess",
    "dump_hess",
    type=click.Path(dir_okay=False),
    default=None,
    help="Save the Hessian of the final geometry as a NumPy .npy array "
         "(Cartesian, Hartree/bohr^2; movable atoms only when atoms are frozen) "
         "for '--read-hess' in freq, tsopt, or irc, or for other programs.",
)
@click.option(
    "--out-json/--no-out-json",
    "out_json",
    default=False,
    show_default=True,
    help="Write result.json to the output directory.",
)
@click.option(
    "--hessian-calc-mode",
    type=click.Choice(["FiniteDifference", "Analytical"], case_sensitive=False),
    default=None, show_default="FiniteDifference",
    help="How the backend computes the Hessian.",
)
@click.option(
    "--hess-device",
    type=click.Choice(["auto", "cuda", "cpu"], case_sensitive=False),
    default="auto",
    show_default=True,
    help="Device for Hessian storage and matrix operations, including final "
         "frequency analysis. Does not change the calculator device.",
)
@click.option("-b", "--backend", type=click.Choice(["uma", "orb", "mace", "aimnet2", "dft"]), default="uma",
              show_default=True, help="Energy/force calculator backend.")
@click.option("--solvent", default="none", show_default=True,
              help="Optional xTB or AnySolv solvent correction for MLIP backends; dft uses native PySCF PCM/SMD. 'none' disables it. AnySolv MoE is recommended for accuracy-sensitive reaction calculations; see docs for model access and setup.")
@click.option("--solvent-model", "solvent_model", default="alpb", type=click.Choice(["alpb", "cpcmx", "anysolv", "pcm", "smd"]),
              show_default=True, help="Solvent model: ALPB or AnySolv for MLIP backends, or PCM/SMD for dft. CPCMx supports energy-only evaluation in trj2fig and is rejected here. For AnySolv, MoE is recommended; select its weights with calc.anysolv_checkpoint (see docs for model access).")
@add_solvent_xtb_cmd_option()
@add_ml_charge_spin_options()
@add_precision_option()
@add_compile_option()
@add_backend_model_option()
@add_calc_file_option()
@add_deterministic_option()
@add_allow_charge_mult_mismatch_option()
@add_coord_type_option()
@add_print_every_option()
@add_dft_calculator_options()
@click.pass_context
@click.option(
    "--stop-plateau/--no-stop-plateau",
    "stop_plateau",
    default=RSIRFO_KW["energy_plateau"],
    show_default=True,
    help=(
        "Stop a flat-energy TS optimization when both force criteria pass. "
        "An exact terminal Hessian verifies whether there is one imaginary mode."
    ),
)
@click.option(
    "--stop-plateau-thresh",
    "stop_plateau_thresh",
    type=float,
    default=None,
    show_default="1e-4",
    help="Energy range (hartree) below which --stop-plateau treats the window as flat.",
)
@click.option(
    "--stop-plateau-window",
    "stop_plateau_window",
    type=int,
    default=None,
    show_default="50",
    help="Number of consecutive cycles --stop-plateau inspects.",
)
def cli(
    ctx: click.Context,
    stop_plateau: bool,
    stop_plateau_thresh: Optional[float],
    stop_plateau_window: Optional[int],
    input_path: Path,
    reference_mode_path: Optional[Path],
    charge: Optional[int],
    ligand_charge: Optional[str],
    workers: int,
    workers_per_node: int,
    spin: Optional[int],
    freeze_links: bool,
    freeze_atoms_text: Optional[str],
    convert_files: bool,
    ref_pdb: Optional[Path],
    max_cycles: Optional[int],
    flatten: bool,
    opt_mode: str,
    dump: bool,
    out_dir: str,
    thresh: Optional[str],
    config_yaml: Optional[Path],
    show_config: bool,
    dry_run: bool,
    skip_final_freq: bool,
    read_hess: Optional[str],
    dump_hess: Optional[str],
    out_json: bool,
    hessian_calc_mode: Optional[str],
    hess_device: str,
    backend: str,
    solvent: str,
    solvent_model: str,
    precision: Optional[str],
    compile_model: Optional[bool],
    backend_model: Optional[str],
    calc_file: Optional[str],
    calc_factory: Optional[str],
    cli_coord_type: Optional[str],
    print_every: Optional[int],
) -> None:
    if dump_hess and skip_final_freq:
        raise click.BadParameter(
            "--dump-hess needs the final Hessian; drop --skip-final-freq.",
            param_hint="--dump-hess",
        )
    merged_yaml_cfg, config_layer_cfg = load_merged_yaml_cfg(config_yaml)
    from pdb2reaction.core.utils import resolve_configured_charge_spin
    charge, spin = resolve_configured_charge_spin(
        merged_yaml_cfg, charge=charge, spin=spin, ligand_charge=ligand_charge,
    )

    set_convert_file_enabled(convert_files)
    with prepared_cli_input(
        input_path,
        ref_pdb=ref_pdb,
        charge=charge,
        spin=spin,
        ligand_charge=ligand_charge,
        prefix="[tsopt]",
    ) as (prepared_input, resolved_charge, resolved_spin):
        validate_charge_spin_for_prepared(prepared_input, resolved_charge, resolved_spin)
        geom_input_path = prepared_input.geom_path
        source_path = prepared_input.source_path
        time_start = time.perf_counter()

        geom_cfg = dict(GEOM_KW)
        calc_cfg = dict(CALC_KW)
        opt_cfg = dict(OPT_BASE_KW_LOCAL)
        import copy
        simple_cfg = copy.deepcopy(HESSIAN_DIMER_CLI_KW)
        # tsopt default: keep flatten loop off unless enabled via config or explicit --flatten.
        simple_cfg["flatten_max_iter"] = 0
        rsirfo_cfg = dict(RSIRFO_KW)
        frequency_cfg = {"zero_cutoff_cm": FREQ_KW["zero_cutoff_cm"]}

        apply_yaml_overrides(
            config_layer_cfg,
            [
                (geom_cfg, (("geom",),)),
                (calc_cfg, (("calc",),)),
                (opt_cfg, (("opt",),)),
                (simple_cfg, (("hessian_dimer",),)),
                (rsirfo_cfg, (("rsirfo",),)),
                (frequency_cfg, (("freq",),)),
            ],
        )

        # resolved_charge / resolved_spin already incorporate explicit CLI
        # -q/-m, gjf metadata fill, and --ligand-charge derivation. Assign
        # directly; an earlier .get("charge", resolved) idiom silently
        # returned the UMA_CALC_KW default 0 when -q was not passed,
        # dropping the derived value.
        calc_cfg["charge"] = int(resolved_charge)
        calc_cfg["spin"] = int(resolved_spin)

        if cli_param_overridden(ctx, "workers"):
            calc_cfg["workers"] = int(workers)
        if cli_param_overridden(ctx, "workers_per_node"):
            calc_cfg["workers_per_node"] = int(workers_per_node)
        if cli_param_overridden(ctx, "backend"):
            calc_cfg["backend"] = backend
        if cli_param_overridden(ctx, "solvent"):
            calc_cfg["solvent"] = solvent
        if cli_param_overridden(ctx, "solvent_model"):
            calc_cfg["solvent_model"] = solvent_model
        apply_solvent_xtb_cmd_override(ctx, calc_cfg)
        from pdb2reaction.backends import apply_backend_model_to_calc_cfg
        # Unconditional: also pops a raw backend_model token from a --config YAML
        # (the helper no-ops when neither the CLI arg nor the YAML names one).
        apply_backend_model_to_calc_cfg(calc_cfg, backend_model)
        from pdb2reaction.backends import apply_calc_file_to_calc_cfg
        apply_calc_file_to_calc_cfg(calc_cfg, calc_file, calc_factory)
        from pdb2reaction.backends import apply_effective_precision
        apply_effective_precision(calc_cfg, precision)
        apply_backend_defaults(calc_cfg)
        from pdb2reaction.core.compile_policy import apply_compile_option
        apply_compile_option(calc_cfg, compile_model)
        if cli_param_overridden(ctx, "max_cycles") and max_cycles is not None:
            opt_cfg["max_cycles"] = int(max_cycles)
        opt_cfg["max_cycles"] = optional_positive_int(
            opt_cfg.get("max_cycles"), "opt.max_cycles"
        )
        if cli_param_overridden(ctx, "dump"):
            opt_cfg["dump"] = bool(dump)
        if cli_param_overridden(ctx, "out_dir"):
            opt_cfg["out_dir"] = out_dir
        if cli_param_overridden(ctx, "thresh") and thresh is not None:
            opt_cfg["thresh"] = str(thresh)
        # --stop-plateau* reaches every optimizer this command drives: the
        # RS-I-RFO/RS-P-RFO macro and the dimer's inner LBFGS, whose kwargs come
        # from `hessian_dimer.lbfgs` alone and inherit nothing from `opt`.
        _cli_plateau: Dict[str, Any] = {}
        if cli_param_overridden(ctx, "stop_plateau"):
            _cli_plateau["energy_plateau"] = bool(stop_plateau)
        if stop_plateau_thresh is not None:
            _cli_plateau["energy_plateau_thresh"] = float(stop_plateau_thresh)
        if stop_plateau_window is not None:
            _cli_plateau["energy_plateau_window"] = int(stop_plateau_window)
        if _cli_plateau:
            for _plateau_key, _plateau_val in _cli_plateau.items():
                opt_cfg[_plateau_key] = _plateau_val
        if cli_param_overridden(ctx, "cli_coord_type") and cli_coord_type is not None:
            geom_cfg["coord_type"] = str(cli_coord_type).lower()
        if cli_param_overridden(ctx, "hessian_calc_mode") and hessian_calc_mode is not None:
            calc_cfg["hessian_calc_mode"] = str(hessian_calc_mode)
        # CLI knobs → cfg. Downstream plumbing into rsirfo_cfg / simple_cfg
        # below already understands these keys.
        if cli_param_overridden(ctx, "print_every") and print_every is not None:
            opt_cfg["print_every"] = int(print_every)
        if cli_param_overridden(ctx, "flatten"):
            if flatten:
                # --flatten explicitly enables flattening even when defaults/config disable it.
                default_flatten_iter = int(HESSIAN_DIMER_CLI_KW.get("flatten_max_iter", 0))
                if int(simple_cfg.get("flatten_max_iter", 0)) <= 0 and default_flatten_iter > 0:
                    simple_cfg["flatten_max_iter"] = default_flatten_iter
            else:
                simple_cfg["flatten_max_iter"] = 0

        _unused_yaml = unused_nested_yaml_sections(merged_yaml_cfg)
        if _unused_yaml:
            click.echo(
                "[tsopt] NOTE: Ignoring YAML sections that tsopt does not use: "
                f"{', '.join(_unused_yaml)}."
            )

        def _yaml_has(section: str, key: str) -> bool:
            value = merged_yaml_cfg.get(section)
            return isinstance(value, dict) and key in value

        cutoff = normalize_frequency_zero_cutoff_cm(
            frequency_cfg["zero_cutoff_cm"]
        )
        cutoff_source = "freq.zero_cutoff_cm"
        cutoff_explicit = _yaml_has("freq", "zero_cutoff_cm")
        for section, key, value in (
            ("hessian_dimer", "neg_freq_thresh_cm", simple_cfg["neg_freq_thresh_cm"]),
            ("rsirfo", "saddle_imaginary_threshold_cm", rsirfo_cfg["saddle_imaginary_threshold_cm"]),
        ):
            if not _yaml_has(section, key):
                continue
            alias_value = normalize_frequency_zero_cutoff_cm(value)
            if (cutoff_explicit or cutoff_source != "freq.zero_cutoff_cm") and not np.isclose(
                alias_value, cutoff, rtol=0.0, atol=1e-12
            ):
                raise click.BadParameter(
                    f"freq.zero_cutoff_cm and {section}.{key} conflict; "
                    "set only freq.zero_cutoff_cm."
                )
            cutoff = alias_value
            cutoff_source = f"{section}.{key}"
        frequency_cfg["zero_cutoff_cm"] = cutoff
        simple_cfg["neg_freq_thresh_cm"] = cutoff
        rsirfo_cfg["saddle_imaginary_threshold_cm"] = cutoff

        kind = normalize_choice(
            opt_mode,
            param="--opt-mode",
            alias_groups=TSOPT_MODE_ALIASES,
            allowed_hint="grad|hess|dimer|rsirfo|trim|rsprfo",
        )
        _resolve_ts_optimizer_settings(
            kind, merged_yaml_cfg, opt_cfg, simple_cfg, rsirfo_cfg,
            {key for key, name in _TS_OPT_CLI_KEYS.items() if cli_param_overridden(ctx, name)},
        )
        if kind == "rsprfo":
            # RS-P-RFO does not use line searches; an explicit true falls back to false.
            for key in ("min_line_search", "max_line_search"):
                if rsirfo_cfg.get(key):
                    click.echo(
                        "[tsopt] WARNING: RS-P-RFO does not use line searches; "
                        f"rsirfo.{key} is set to false.",
                        err=True,
                    )
                    rsirfo_cfg[key] = False

        # A TS search follows a saddle-search direction, so physical energy is
        # not required to decrease. Keep this invariant after every YAML merge.
        opt_cfg["reject_uphill"] = False
        rsirfo_cfg["reject_uphill"] = False
        simple_cfg["lbfgs"] = _force_ts_reject_uphill_off(
            simple_cfg.get("lbfgs", {})
        )
        simple_cfg["lbfgs"]["line_search"] = False

        try:
            geom_cfg["tr_projection"] = normalize_tr_projection_mode(
                geom_cfg.get("tr_projection")
            )
        except ValueError as exc:
            raise click.BadParameter(str(exc)) from exc


        if "print_every" in opt_cfg:
            try:
                opt_print_every = int(opt_cfg["print_every"])
                if opt_print_every >= 1:
                    rsirfo_cfg.setdefault("print_every", opt_print_every)
                    simple_cfg.setdefault("lbfgs", {})
                    if isinstance(simple_cfg["lbfgs"], dict):
                        if cli_param_overridden(ctx, "print_every"):
                            simple_cfg["lbfgs"]["print_every"] = opt_print_every
                        else:
                            simple_cfg["lbfgs"].setdefault(
                                "print_every", opt_print_every
                            )
            except (TypeError, ValueError):
                pass

        # The neg_freq_thresh_cm controls final PHVA reporting and recovery/flatten
        # only; the optimizer's internal determination of saddle completion is
        # gated solely on all negative eigenvalues, independent of any threshold.

        # Convert 1-based YAML freeze_atoms to 0-based internal
        if geom_cfg.get("freeze_atoms"):
            geom_cfg["freeze_atoms"] = yaml_freeze_to_internal(geom_cfg["freeze_atoms"])
        # Merge CLI --freeze-atoms (already 0-based)
        try:
            freeze_atoms_cli = _parse_freeze_atoms(freeze_atoms_text)
        except click.BadParameter:
            raise
        if freeze_atoms_cli:
            merge_freeze_atom_indices(geom_cfg, freeze_atoms_cli)
        reject_altloc_integer_indices(
            prepared_input,
            geom_cfg.get("freeze_atoms"),
            option_name="--freeze-atoms / geom.freeze_atoms",
        )
        # Normalize freeze_atoms and optionally add link-parent indices for PDB inputs
        resolve_freeze_atoms(geom_cfg, source_path, freeze_links)

        # Pass freeze_atoms from geom → calc (so UMA knows active DOF for FD Hessian)
        if "freeze_atoms" in geom_cfg:
            calc_cfg["freeze_atoms"] = list(geom_cfg.get("freeze_atoms", []))
        calc_cfg["return_partial_hessian"] = True
        try:
            calc_cfg["hessian_calc_mode"] = normalize_hessian_calc_mode(
                calc_cfg.get("hessian_calc_mode", "FiniteDifference")
            )
        except BackendError as exc:
            raise click.BadParameter(str(exc)) from exc

        from pdb2reaction.core.dft_settings import finalize_dft_calculator_config
        finalize_dft_calculator_config(
            ctx, calc_cfg, output_dir=opt_cfg["out_dir"]
        )

        if kind == "dimer":
            update_interval = simple_cfg.get("update_interval_hessian", 500)
            if isinstance(update_interval, bool):
                raise click.BadParameter(
                    "hessian_dimer.update_interval_hessian must be a positive integer."
                )
            try:
                validated_interval = int(update_interval)
                if float(update_interval) != validated_interval:
                    raise ValueError
            except (TypeError, ValueError, OverflowError) as exc:
                raise click.BadParameter(
                    "hessian_dimer.update_interval_hessian must be a positive integer; "
                    f"got {update_interval!r}."
                ) from exc
            if validated_interval < 1:
                raise click.BadParameter(
                    "hessian_dimer.update_interval_hessian must be a positive integer; "
                    f"got {update_interval!r}."
                )
            simple_cfg["update_interval_hessian"] = validated_interval
        _validate_reference_mode_optimizer(kind, reference_mode_path)
        hessian_device = explicit_hessian_device(hess_device)
        out_dir_path = Path(opt_cfg["out_dir"]).resolve()

        # Default-verbosity entry summary (skipped in child mode; under -v
        # the full pretty_block dump below restores everything).
        from pdb2reaction.core.utils import calculator_run_label, echo_run_summary
        _max_cycles = opt_cfg.get("max_cycles", "?")
        echo_run_summary({
            "input": str(input_path),
            "backend": calculator_run_label(calc_cfg),
            "opt": f"{kind}, max_cycles={_max_cycles}",
            "out": str(out_dir_path),
        })

        # Pretty-print config summary
        click.echo(pretty_block("geom", format_geom_for_echo(geom_cfg)))
        click.echo(pretty_block("calc", format_geom_for_echo(calc_cfg)))
        echo_opt = {**opt_cfg, "out_dir": str(out_dir_path)}
        click.echo(pretty_block("opt", echo_opt))
        if kind == "dimer":
            sd_cfg_for_echo = dict(simple_cfg)
            sd_cfg_for_echo["dimer"] = dict(simple_cfg.get("dimer", {}))
            sd_cfg_for_echo["lbfgs"] = strip_inherited_keys(
                dict(simple_cfg.get("lbfgs", {})),
                echo_opt,
                mode="same",
            )
            click.echo(pretty_block("hessian_dimer", sd_cfg_for_echo))
        else:
            rsirfo_kwargs_for_echo = _build_rsirfo_kwargs(
                opt_cfg, rsirfo_cfg, out_dir_path, kind=kind
            )
            if read_hess and rsirfo_kwargs_for_echo.get("hessian_init", "calc") != "calc":
                raise click.BadParameter(
                    "--read-hess needs hessian_init: calc.", param_hint="--read-hess"
                )
            rsirfo_kwargs_for_echo = strip_inherited_keys(
                rsirfo_kwargs_for_echo,
                echo_opt,
                mode="same",
            )
            click.echo(pretty_block("rsirfo", rsirfo_kwargs_for_echo))

        if show_config:
            click.echo(
                pretty_block(
                    "yaml_layers",
                    {
                        "config": None if config_yaml is None else str(config_yaml),
                        "merged_keys": sorted(merged_yaml_cfg.keys()),
                    },
                force=True)
            )
        if dry_run:
            click.echo(
                pretty_block(
                    "dry_run_plan",
                    {
                        "input_geometry": str(geom_input_path),
                        "output_dir": str(out_dir_path),
                        "optimizer_mode": str(kind),
                        "convert_files": bool(convert_files),
                        "freeze_links": bool(freeze_links),
                        "tr_projection": geom_cfg["tr_projection"],
                        "flatten": int(simple_cfg.get("flatten_max_iter", 0)) > 0,
                        "will_run_tsopt": True,
                        "will_write_summary": True,
                    },
                )
            )
            emit_dry_run_complete()
            return

        owned_outputs = tuple(
            out_dir_path / name
            for name in (
                "result.json",
                "summary.json",
                "final_geometry.xyz",
                "final_geometry.pdb",
                "final_geometry.cif",
                "final_geometry.gjf",
            )
        )
        for protected in (
            input_path,
            prepared_input.original_path,
            prepared_input.source_path,
            prepared_input.geom_path,
            ref_pdb,
            reference_mode_path,
            config_yaml,
            Path(read_hess) if read_hess else None,
            Path(dump_hess) if dump_hess else None,
        ):
            if protected is None:
                continue
            protected_path = Path(protected)
            if any(
                protected_path.resolve() == output.resolve()
                or (
                    protected_path.exists()
                    and output.exists()
                    and protected_path.samefile(output)
                )
                for output in owned_outputs
            ):
                raise click.UsageError(
                    f"Input {protected_path} collides with a reserved TSOPT output "
                    f"path under {out_dir_path}."
                )

        out_dir_path.mkdir(parents=True, exist_ok=True)
        for name in (
            "final_geometry.pdb",
            "final_geometry.cif",
            "final_geometry.gjf",
            "optimization_trj.xyz",
            "optimization.pdb",
            "optimization.cif",
            "optimization_all_trj.xyz",
            "optimization_all.pdb",
            "optimization_all.cif",
        ):
            (out_dir_path / name).unlink(missing_ok=True)
        vib_dir = out_dir_path / "vib"
        if vib_dir.is_dir():
            for pattern in ("imag_*.pdb", "imag_*.cif", "imag_*_trj.xyz"):
                for mode_path in vib_dir.glob(pattern):
                    mode_path.unlink(missing_ok=True)
        if not out_json:
            for name in ("result.json", "summary.json"):
                (out_dir_path / name).unlink(missing_ok=True)
        _tsopt_result_data: Optional[Dict[str, Any]] = None

        try:
            if kind == "dimer":
                # Hessian Guided Dimer runner construction
                calc_kwargs_for_dimer = dict(calc_cfg)
                runner = HessianDimer(
                    fn=str(geom_input_path),
                    out_dir=str(out_dir_path),
                    thresh_loose=simple_cfg.get("thresh_loose", "gau_loose"),
                    thresh=simple_cfg.get("thresh", "baker"),
                    update_interval_hessian=int(simple_cfg.get("update_interval_hessian", 500)),
                    neg_freq_thresh_cm=float(simple_cfg.get("neg_freq_thresh_cm", DEFAULT_FREQUENCY_ZERO_CUTOFF_CM)),
                    flatten_amp_ang=float(simple_cfg.get("flatten_amp_ang", 0.10)),
                    flatten_max_iter=int(simple_cfg.get("flatten_max_iter", 0)),
                    mem=int(simple_cfg.get("mem", 100000)),
                    uma_kwargs=calc_kwargs_for_dimer,
                    device=str(simple_cfg.get("device", calc_cfg.get("device", "auto"))),
                    hess_device=hessian_device,
                    dump=bool(opt_cfg["dump"]),
                    root=int(simple_cfg.get("root", 0)),
                    dimer_kwargs=dict(simple_cfg.get("dimer", {})),
                    lbfgs_kwargs=dict(simple_cfg.get("lbfgs", {})),
                    max_total_cycles=opt_cfg.get("max_cycles"),
                    flatten_sep_cutoff=float(simple_cfg.get("flatten_sep_cutoff", 0.0)),
                    flatten_k=int(simple_cfg.get("flatten_k", 10)),
                    flatten_loop_bofill=bool(simple_cfg.get("flatten_loop_bofill", False)),
                    # Propagate geometry settings (freeze_atoms, coord_type, ...) to the HessianDimer runner
                    geom_kwargs=dict(geom_cfg),
                    prepared_input=prepared_input,
                    skip_final_freq=skip_final_freq,
                )
                if read_hess:
                    runner.initial_hessian = _load_initial_hessian_file(
                        read_hess, runner.geom, runner.uma_kwargs
                    )

                emit("\n====== TS optimization (Hessian Guided Dimer) ======\n", narrative=True)
                runner.run()
                emit_optimizer_terminal_status(
                    "tsopt",
                    converged=getattr(runner, "is_converged", None),
                    cycles=getattr(runner, "_cycles_spent", None),
                    max_cycles=opt_cfg.get("max_cycles"),
                    stalled=getattr(runner, "is_stalled", False),
                    stop_reason=getattr(runner, "stop_reason", None) or None,
                    converged_message="Numerical optimization converged.",
                )

                needs_pdb = source_path.suffix.lower() == ".pdb"
                needs_gjf = prepared_input.is_gjf
                ref_pdb = source_path.resolve() if needs_pdb else None

                final_xyz = out_dir_path / "final_geometry.xyz"
                if convert_xyz_like_outputs(
                    final_xyz,
                    prepared_input,
                    ref_pdb_path=ref_pdb,
                    out_pdb_path=out_dir_path / "final_geometry.pdb" if needs_pdb else None,
                    out_gjf_path=out_dir_path / "final_geometry.gjf" if needs_gjf else None,
                    context="final geometry",
                ):
                    click.echo("[convert] Wrote 'final_geometry' outputs.")

                if bool(opt_cfg.get("dump", False)) and needs_pdb:
                    all_trj = out_dir_path / "optimization_all_trj.xyz"
                    if all_trj.exists():
                        if convert_xyz_like_outputs(
                            all_trj,
                            prepared_input,
                            ref_pdb_path=ref_pdb,
                            out_pdb_path=out_dir_path / "optimization_all.pdb" if needs_pdb else None,
                            context="optimization trajectory",
                        ):
                            click.echo("[convert] Wrote 'optimization_all' outputs.")
                    else:
                        click.echo("[convert] WARNING: 'optimization_all_trj.xyz' not found; skipping conversion.", err=True)

                # Collect result data for --out-json (dimer mode)
                _dimer_energy = getattr(runner, "_raw_hessian_energy", None)
                if (
                    not _reuse_ts_calculator(calc_cfg)
                    or _dimer_energy is None
                    or not np.isfinite(_dimer_energy)
                    or not np.array_equal(runner.geom.cart_coords, runner._raw_hessian_coords_cpu)
                ):
                    _dimer_energy = _calc_energy(runner.geom, dict(calc_cfg))
                _dimer_imag = list(runner.imaginary_frequencies_cm)
                _dimer_status = _tsopt_terminal_status(
                    runner, saddle_verified=runner.saddle_order_verified
                )
                _dimer_saddle_validation = _saddle_validation_from_count(
                    runner.n_imaginary_modes, getattr(runner, "n_negative_modes", None)
                )
                _dimer_reaction_mode_index = getattr(runner, "reaction_mode_index", None)
                _dimer_reaction_mode_frequency = getattr(runner, "reaction_mode_frequency", None)
                if _dimer_reaction_mode_index is None and _dimer_imag:
                    _dimer_reaction_mode_index = 0
                    _dimer_reaction_mode_frequency = float(_dimer_imag[0])
                _tsopt_result_data = {
                    "status": _dimer_status,
                    "optimization_status": _dimer_status,
                    "saddle_validation": _dimer_saddle_validation,
                    "saddle_order_verified": bool(
                        runner.saddle_order_verified and _dimer_saddle_validation == "first_order"
                    ),
                    "hessian_status": getattr(runner, "hessian_status", "unavailable"),
                    "hessian_error": getattr(runner, "hessian_error", None),
                    "reaction_mode_index": _dimer_reaction_mode_index,
                    "reaction_mode_frequency_cm": _dimer_reaction_mode_frequency,
                    "reaction_mode_overlap": None,
                    "reaction_mode_source": (
                        "optimizer-followed"
                        if getattr(runner, "_last_dimer_direction", None) is not None
                        and _dimer_reaction_mode_index is not None
                        else "lowest-imaginary" if _dimer_reaction_mode_index is not None
                        else None
                    ),
                    "energy_hartree": _dimer_energy,
                    "n_imaginary_modes": runner.n_imaginary_modes,
                    "n_negative_modes": getattr(runner, "n_negative_modes", None),
                    **frequency_criterion_info(runner.neg_freq_thresh_cm),
                    "frequency_zero_cutoff_cm": runner.neg_freq_thresh_cm,
                    "imaginary_frequencies_cm": _dimer_imag,
                    "opt_mode": "dimer",
                    "opt_mode_requested": str(opt_mode).strip().lower(),
                    "optimizer": "dimer",
                    "n_atoms": len(runner.geom.atomic_numbers),
                    "n_opt_cycles": runner._cycles_spent,
                    "backend": calc_cfg.get("backend", backend),
                    "charge": calc_cfg["charge"],
                    "spin": calc_cfg["spin"],
                    "model": calc_cfg.get("model"),
                    "n_freeze_atoms": len(geom_cfg.get("freeze_atoms", [])),
                    "solvent": calc_cfg.get("solvent", "none"),
                    "thresh": opt_cfg.get("thresh", simple_cfg.get("thresh")),
                    "max_cycles": opt_cfg.get("max_cycles", simple_cfg.get("max_cycles")),
                    "input_file": str(input_path),
                    "reference_mode_file": None,
                    "reference_mode_candidate_count": 0,
                    "reference_mode_candidate_labels": [],
                    "reference_mode_cache": {},
                    "flatten_requested": bool(
                        int(simple_cfg.get("flatten_max_iter", 0)) > 0
                    ),
                    "flatten_enabled": bool(
                        int(simple_cfg.get("flatten_max_iter", 0)) > 0
                    ),
                    "flatten_skip_reason": runner.flatten_skip_reason,
                    "files": {"final_geometry_xyz": "final_geometry.xyz"},
                    "rigid_projection": dict(runner.rigid_projection_info),
                }
                # Additive stop_reason, present only for a non-converged or
                # zero-imaginary-mode stop so a converged TS run's JSON stays byte-compatible.
                _dimer_no_imag = (
                    getattr(runner, "hessian_status", None) == "completed"
                    and runner.n_imaginary_modes == 0
                )
                if _dimer_no_imag:
                    _tsopt_result_data["scientific_status"] = "failed"
                _dimer_stop_reason = getattr(runner, "stop_reason", "") or ""
                if not _dimer_stop_reason and _dimer_no_imag:
                    _dimer_stop_reason = (
                        "Relaxed to a minimum (no imaginary mode detected)."
                    )
                if _dimer_stop_reason:
                    _tsopt_result_data["stop_reason"] = _dimer_stop_reason
                _final_forces = getattr(runner, "final_forces", None)
                if _final_forces is not None:
                    _tsopt_result_data["final_max_force"], _tsopt_result_data["final_rms_force"] = _final_forces
                _convergence_thresholds = getattr(runner, "convergence_thresholds", None)
                if _convergence_thresholds:
                    _tsopt_result_data["convergence_thresholds"] = dict(_convergence_thresholds)
                _final_steps = getattr(runner, "final_steps", None)
                if _final_steps is not None:
                    _tsopt_result_data["final_max_step"], _tsopt_result_data["final_rms_step"] = _final_steps
                for ext in (".pdb", ".cif", ".gjf"):
                    f = out_dir_path / f"final_geometry{ext}"
                    if f.exists():
                        _tsopt_result_data["files"][f"final_geometry_{ext[1:]}"] = f.name
                # Add trajectory files if they exist
                for _trj_name in ("optimization_all_trj.xyz", "optimization_all.pdb", "optimization_all.cif"):
                    _tf = out_dir_path / _trj_name
                    if _tf.exists():
                        _key = _trj_name.replace(".", "_").replace("-", "_")
                        _tsopt_result_data["files"][_key] = _trj_name
                # List imaginary mode vib files
                _vib_dir = out_dir_path / "vib"
                if _vib_dir.is_dir():
                    _tsopt_result_data["files"]["imaginary_mode_files"] = sorted([
                        f"vib/{f.name}"
                        for pattern in ("imag_*.pdb", "imag_*.cif", "imag_*_trj.xyz")
                        for f in _vib_dir.glob(pattern)
                    ])

            else:
                # hess-family optimizer (RS-P-RFO default / RS-I-RFO / TRIM)
                # Build the geometry and attach the configured MLIP calculator.
                coord_type = geom_cfg.get("coord_type", GEOM_KW_DEFAULT["coord_type"])
                from pdb2reaction.core.utils import validate_geometry_config
                validate_geometry_config(geom_cfg)
                coord_kwargs = dict(geom_cfg)
                coord_kwargs.pop("coord_type", None)
                geometry = geom_loader(geom_input_path, coord_type=coord_type, **coord_kwargs)
                calc = create_calculator(**calc_cfg)  # includes freeze_atoms / hessian_calc_mode / partial Hessian
                if hessian_device is not None:
                    calc = HessianDeviceCalculator(calc, hessian_device)
                geometry.set_calculator(calc)
                echo_resolved_device()

                # Construct RSIRFO optimizer
                rsirfo_kwargs = _build_rsirfo_kwargs(
                    opt_cfg, rsirfo_cfg, out_dir_path, kind=kind
                )
                reference_modes: List[np.ndarray] = []
                reference_mode_labels: List[str] = []
                reference_mode_metadata: Dict[str, Any] = {}
                if reference_mode_path is not None:
                    try:
                        (
                            reference_modes,
                            reference_mode_labels,
                            reference_mode_metadata,
                        ) = read_reference_mode_candidates(
                            reference_mode_path, int(geometry.cart_coords.size)
                        )
                    except (OSError, ValueError) as exc:
                        raise click.ClickException(
                            f"Failed to read --ref-mode: {exc}"
                        ) from exc
                reference_mode = reference_modes[0] if reference_modes else None
                if reference_mode is not None:
                    rsirfo_kwargs["reference_mode"] = reference_mode
                rsirfo_kwargs["flatten_enabled"] = bool(
                    int(simple_cfg.get("flatten_max_iter", 0)) > 0
                )
                # Why a requested flatten loop stopped early or never ran (result.json).
                _flatten_skip_reason: Optional[str] = None

                if read_hess:
                    _initial = _load_initial_hessian_file(read_hess, geometry, calc_cfg)
                    _n_dof = int(geometry.cart_coords.size)
                    _dofs = _initial["active_dofs"]
                    if len(_dofs) < _n_dof:
                        geometry.within_partial_hessian = {
                            "active_atoms": np.array(sorted({d // 3 for d in _dofs}), dtype=int),
                            "active_dofs": np.array(_dofs, dtype=int),
                            "active_n_dof": len(_dofs),
                            "full_n_dof": _n_dof,
                        }
                    geometry.cart_hessian = torch.as_tensor(
                        _initial["hessian"],
                        dtype=torch.float64,
                        device=hessian_device or _torch_device(calc_cfg.get("device", "auto")),
                    )
                    rsirfo_kwargs["initial_hessian_is_guess"] = True
                    del _initial

                optimizer = TSOPT_CLASS_MAP[kind](geometry, **rsirfo_kwargs)

                emit("\n====== TS optimization (" + TSOPT_DISPLAY_NAME.get(kind, kind.upper()) + ") ======\n", narrative=True)
                optimizer.run()
                emit_optimizer_terminal_status(
                    "tsopt",
                    converged=getattr(optimizer, "is_converged", None),
                    cycles=optimizer_cycle_count(optimizer),
                    max_cycles=opt_cfg.get("max_cycles"),
                    stalled=getattr(optimizer, "is_stalled", False),
                    stop_reason=getattr(optimizer, "stop_reason", None) or None,
                    converged_message="Numerical optimization converged.",
                )
                last_optimizer = optimizer
                # Command-level --max-cycles budget shared with the flatten retries.
                heavy_cycle_limit = rsirfo_kwargs.get("max_cycles")
                heavy_cycles_spent = int(optimizer_cycle_count(optimizer) or 0)

                def _heavy_budget_left() -> bool:
                    return (
                        heavy_cycle_limit is None
                        or int(heavy_cycle_limit) - heavy_cycles_spent > 0
                    )

                # --- RSIRFO: count imaginary modes and optional flatten loop ---
                geometry.set_calculator(None)
                calc_kwargs_for_rsirfo = dict(calc_cfg)
                calc_kwargs_for_rsirfo["out_hess_torch"] = True
                device = hessian_device or _torch_device(calc_cfg.get("device", "auto"))
                cache_options = {"cache_on_device": True} if hessian_device is not None else {}

                def _attach_rsirfo_calc() -> None:
                    geometry.set_calculator(calc)

                rigid_projection_info: Dict[str, Any] = {}

                def _store_ts_hessian(
                    H: Any, *, source: str,
                    active_dofs: Optional[Sequence[int]] = None,
                ) -> None:
                    """Publish the terminal exact Hessian for the following IRC.

                    The optimizer-owned PHVA and the workflow-owned PHVA use the
                    same raw Cartesian Hessian.  Store either source through one
                    path so reusing optimizer diagnostics never drops the cache
                    artifact or triggers an otherwise redundant IRC Hessian.
                    """
                    from pdb2reaction.io.hessian_cache import (
                        store as _hess_store,
                        identity_from_context as _hess_identity,
                    )

                    freeze_atoms = list(geom_cfg.get("freeze_atoms", []))
                    if active_dofs is None and freeze_atoms and H.shape[0] < 3 * len(geometry.atomic_numbers):
                        all_dofs = set(range(3 * len(geometry.atomic_numbers)))
                        frozen_dofs = set()
                        for _fi in freeze_atoms:
                            frozen_dofs.update([3 * _fi, 3 * _fi + 1, 3 * _fi + 2])
                        active_dofs = sorted(all_dofs - frozen_dofs)
                    ts_calc_cfg = dict(calc_cfg)
                    ts_calc_cfg.setdefault("freeze_atoms", freeze_atoms)
                    _hess_store(
                        "ts",
                        H,
                        active_dofs=active_dofs,
                        meta={
                            "cart_coords": geometry.cart_coords,
                            "source": source,
                        },
                        identity=_hess_identity(geometry, ts_calc_cfg, role="ts"),
                    )

                def _calc_freqs_and_modes(cartesian_hessian=None) -> Tuple[np.ndarray, torch.Tensor]:
                    active_dofs = None
                    if cartesian_hessian is None:
                        evaluation_options = cache_options
                        if _reuse_ts_calculator(calc_kwargs_for_rsirfo):
                            evaluation_options = {**cache_options, "calculator": calc}
                        H = _calc_full_hessian_torch(
                            geometry, calc_kwargs_for_rsirfo, device, **evaluation_options
                        )
                    else:
                        H, within = cartesian_hessian
                        H = H.to(device)
                        if within is not None:
                            active_dofs = within.get("active_dofs")
                    _store_ts_hessian(H, source="tsopt_exact", active_dofs=active_dofs)
                    freqs_local, modes_local = _frequencies_cm_and_modes(
                        H,
                        geometry.atomic_numbers,
                        geometry.cart_coords.reshape(-1, 3),
                        device,
                        freeze_idx=list(geom_cfg.get("freeze_atoms", [])) if len(geom_cfg.get("freeze_atoms", [])) > 0 else None,
                        tr_projection=geom_cfg["tr_projection"],
                        projection_info=rigid_projection_info,
                        frequency_zero_cutoff_cm=neg_freq_thresh_cm,
                        expand_modes=False,
                    )
                    rigid_projection_info.update({
                        "hessian_space": (
                            "full" if H.shape[0] == 3 * len(geometry.atomic_numbers)
                            else "active"
                        ),
                        "raw_hessian_shape": list(H.shape),
                        "source": "tsopt_exact",
                    })
                    del H
                    return freqs_local, modes_local

                def _terminal_freqs_and_modes(
                    current_optimizer: Any,
                ) -> Tuple[np.ndarray, torch.Tensor]:
                    cached = _optimizer_exact_frequency_data(
                        current_optimizer, geometry,
                        requested_active_atoms=[
                            atom for atom in range(len(geometry.atomic_numbers))
                            if atom not in geom_cfg.get("freeze_atoms", [])
                        ],
                        frequency_zero_cutoff_cm=neg_freq_thresh_cm,
                    )
                    if cached is not None:
                        (
                            freqs_local,
                            modes_local,
                            projection_local,
                            exact_hessian,
                        ) = cached
                        if exact_hessian is not None:
                            _store_ts_hessian(
                                exact_hessian,
                                source="optimizer_terminal_exact_phva",
                                active_dofs=getattr(current_optimizer, "active_dof_indices", None),
                            )
                        rigid_projection_info.clear()
                        rigid_projection_info.update(projection_local)
                        emit(
                            "[hessian] Reused terminal exact PHVA; no duplicate "
                            "Hessian calculation was performed.",
                            narrative=True,
                        )
                        return freqs_local, modes_local
                    raw_hessian = getattr(current_optimizer, "_last_exact_cartesian_hessian", None)
                    if raw_hessian is not None:
                        current_optimizer._last_exact_cartesian_hessian = None
                        if getattr(current_optimizer, "is_stalled", False) or not np.array_equal(
                            geometry.cart_coords, current_optimizer._last_exact_cart_coords,
                        ):
                            raw_hessian = None
                    freqs_local, modes_local = _calc_freqs_and_modes(raw_hessian)
                    match_mode = getattr(current_optimizer, "record_plateau_target_mode", None)
                    if match_mode and (
                        geometry.internal is not None
                        or getattr(current_optimizer, "stopped_on_energy_plateau", False)
                    ):
                        # A plateau stop has no exact check of its own; name the
                        # reaction mode here so that --flatten can keep it.
                        match_mode(freqs_local, modes_local, rigid_projection_info)
                        rigid_projection_info["source"] = "optimizer_terminal_exact_phva"
                    return freqs_local, modes_local

                # Hessian-family saddle decisions must follow the threshold
                # actually configured on the optimizer, not the separate
                # Hessian-Dimer reporting threshold.
                neg_freq_thresh_cm = float(
                    last_optimizer.saddle_imaginary_threshold_cm
                )
                hessian_postprocessing_ready = _hessian_postprocessing_is_ready(
                    last_optimizer
                )
                hessian_error: Optional[str] = getattr(
                    last_optimizer, "_last_exact_failure_reason", None
                )
                # A plateau stop still needs PHVA to report n_imag.
                _plateau_stop = bool(getattr(last_optimizer, "is_stalled", False))
                _final_freq_skipped = bool(
                    skip_final_freq and hessian_postprocessing_ready and not _plateau_stop
                )
                if _final_freq_skipped:
                    click.echo(
                        "[tsopt] WARNING: Skipped post-convergence frequency analysis "
                        "(--skip-final-freq). The optimizer's saddle check still runs "
                        "when enabled.",
                        err=True,
                    )
                    hessian_postprocessing_ready = False
                # Flattening starts from the terminal Hessian; say why it is absent.
                _flatten_configured = int(simple_cfg.get("flatten_max_iter", 0)) > 0
                if _flatten_configured and _final_freq_skipped:
                    _flatten_skip_reason = "final Hessian skipped (--skip-final-freq)"
                elif (
                    _flatten_configured
                    and not getattr(last_optimizer, "is_converged", False)
                    and not _plateau_stop
                    and not _heavy_budget_left()
                ):
                    _flatten_skip_reason = (
                        "max-cycles budget exhausted before flattening"
                    )
                    click.echo("[tsopt] Reached --max-cycles budget; skipping flatten loop.")
                if hessian_postprocessing_ready:
                    try:
                        freqs_cm, modes = _terminal_freqs_and_modes(last_optimizer)
                    except Exception as exc:
                        hessian_error = f"{type(exc).__name__}: {exc}"
                        emit(
                            f"[tsopt] Terminal PHVA failed: {hessian_error}",
                            detail=True,
                        )
                        freqs_cm = np.empty(0, dtype=float)
                        modes = None
                        hessian_postprocessing_ready = False
                    if hessian_postprocessing_ready:
                        projection_block = pretty_block(
                            "rigid_projection", rigid_projection_info
                        )
                        if projection_block:
                            click.echo(projection_block)
                        neg_mask = freqs_cm < -abs(neg_freq_thresh_cm)
                        n_imag = int(np.sum(neg_mask))
                        ims = [
                            float(x)
                            for x in freqs_cm
                            if x < -abs(neg_freq_thresh_cm)
                        ]
                        emit(
                            f"[Imaginary modes] n={n_imag} ({ims})",
                            narrative=True,
                        )
                        _warn_if_leading_imaginary_mode_is_soft(ims)
                        initially_reported_ims = tuple(ims)
                if not hessian_postprocessing_ready:
                    freqs_cm = np.empty(0, dtype=float)
                    modes = None
                    n_imag = None
                    ims = []
                    initially_reported_ims = ()

                flatten_max_iter = (
                    int(simple_cfg.get("flatten_max_iter", 0))
                    if hessian_postprocessing_ready
                    else 0
                )
                target_mode_is_negative = getattr(
                    last_optimizer,
                    "_last_exact_target_mode_is_negative",
                    None,
                )
                if hessian_postprocessing_ready:
                    flatten_max_iter, flatten_vetoed = (
                        _effective_flatten_iterations(
                            flatten_max_iter,
                            has_reference_mode=reference_mode is not None,
                            n_imag=n_imag,
                            target_mode_is_negative=target_mode_is_negative,
                        )
                    )
                else:
                    flatten_vetoed = False
                if flatten_vetoed:
                    # There is no path-correlated negative mode to preserve.
                    # Flattening unrelated negatives could manufacture the
                    # wrong n_imag=1 saddle, so leave this run non-converged.
                    _flatten_skip_reason = (
                        "target mode sign never determined"
                        if target_mode_is_negative is None
                        else "target mode is not negative"
                    )
                    click.echo(
                        "[flatten] Skipping extra-mode flattening: "
                        f"{_flatten_skip_reason}.",
                        err=True,
                    )
                if flatten_max_iter > 0 and n_imag > 1 and not _heavy_budget_left():
                    _flatten_skip_reason = (
                        "max-cycles budget exhausted before flattening"
                    )
                    click.echo("[tsopt] Reached --max-cycles budget; skipping flatten loop.")
                elif flatten_max_iter > 0 and n_imag > 1:
                    click.echo("[flatten] Extra imaginary modes detected; starting RSIRFO flatten loop.")
                    masses_amu = _safe_masses_amu(geometry.atomic_numbers)
                    roots = rsirfo_kwargs.get("roots", [0])
                    main_root = int(roots[0]) if roots else 0
                    committed_trj_path = out_dir_path / "optimization_trj.xyz"
                    committed_trj_text = (
                        committed_trj_path.read_text(encoding="utf-8")
                        if bool(opt_cfg["dump"]) and committed_trj_path.is_file()
                        else ""
                    )
                    branch_trj_by_label: Dict[str, str] = {}

                    def _run_flatten_branch(
                        start_coords: np.ndarray,
                        branch_reference_mode: Optional[np.ndarray],
                        branch_label: str,
                    ) -> Dict[str, Any]:
                        """Optimize and exactly characterize one signed branch."""
                        geometry.cart_coords = np.asarray(
                            start_coords, dtype=float
                        ).copy()
                        if bool(opt_cfg["dump"]):
                            committed_trj_path.unlink(missing_ok=True)
                        _attach_rsirfo_calc()
                        retry_kwargs = dict(rsirfo_kwargs)
                        retry_kwargs.pop("initial_hessian_is_guess", None)
                        retry_kwargs["flatten_enabled"] = True
                        if heavy_cycle_limit is not None:
                            retry_kwargs["max_cycles"] = (
                                int(heavy_cycle_limit) - heavy_cycles_spent
                            )
                        if branch_reference_mode is not None:
                            retry_kwargs["reference_mode"] = (
                                branch_reference_mode
                            )
                        branch_optimizer = TSOPT_CLASS_MAP[kind](
                            geometry, **retry_kwargs
                        )
                        emit(
                            "\n====== TS optimization ("
                            + TSOPT_DISPLAY_NAME.get(kind, kind.upper())
                            + f", flatten retry {branch_label}) ======\n",
                            narrative=True,
                        )
                        branch_optimizer.run()
                        emit_optimizer_terminal_status(
                            "tsopt",
                            converged=getattr(
                                branch_optimizer, "is_converged", None
                            ),
                            cycles=optimizer_cycle_count(branch_optimizer),
                            max_cycles=retry_kwargs.get("max_cycles"),
                            stalled=getattr(branch_optimizer, "is_stalled", False),
                            stop_reason=getattr(branch_optimizer, "stop_reason", None) or None,
                            converged_message="Numerical optimization converged.",
                        )
                        geometry.set_calculator(None)
                        cycles = int(optimizer_cycle_count(branch_optimizer) or 0)
                        branch_ready = _hessian_postprocessing_is_ready(
                            branch_optimizer
                        )
                        if branch_ready:
                            branch_freqs, branch_modes = _terminal_freqs_and_modes(
                                branch_optimizer
                            )
                            branch_neg = branch_freqs < -abs(
                                neg_freq_thresh_cm
                            )
                            branch_n_imag: Optional[int] = int(np.sum(branch_neg))
                            branch_ims = [
                                float(value)
                                for value in branch_freqs
                                if value < -abs(neg_freq_thresh_cm)
                            ]
                            emit(
                                f"[Imaginary modes:{branch_label}] "
                                f"n={branch_n_imag}  ({branch_ims})",
                                narrative=True,
                            )
                        else:
                            branch_freqs = np.asarray([], dtype=float)
                            branch_modes = torch.empty(
                                (0, geometry.cart_coords.size), dtype=torch.float64
                            )
                            branch_n_imag = None
                            branch_ims = []
                        branch_trj_by_label[branch_label] = (
                            committed_trj_path.read_text(encoding="utf-8")
                            if bool(opt_cfg["dump"]) and committed_trj_path.is_file()
                            else ""
                        )
                        return {
                            "label": branch_label,
                            "optimizer": branch_optimizer,
                            "coords": geometry.cart_coords.copy(),
                            "freqs": branch_freqs.copy(),
                            "projection": deepcopy(rigid_projection_info) if branch_ready else {},
                            "modes": branch_modes.detach().cpu().clone(),
                            "n_imag": branch_n_imag,
                            "ims": branch_ims,
                            "cycles": cycles,
                        }

                    def _flatten_branch_score(
                        result: Dict[str, Any],
                    ) -> Tuple[int, int, int, float, float]:
                        """Prefer the requested n=1 saddle, then weak surplus."""
                        branch_optimizer = result["optimizer"]
                        target_negative = (
                            getattr(
                                branch_optimizer,
                                "_last_exact_target_mode_is_negative",
                                None,
                            )
                            is True
                        )
                        branch_freqs = np.asarray(result["freqs"], dtype=float)
                        negative_indices = np.flatnonzero(
                            branch_freqs < -abs(neg_freq_thresh_cm)
                        )
                        target_index = _matching_optimizer_mode_index(
                            branch_optimizer, branch_freqs,
                            result["projection"], neg_freq_thresh_cm,
                        )
                        surplus_strength = 0.0
                        for mode_index in negative_indices:
                            if (
                                target_negative
                                and target_index is not None
                                and int(mode_index) == int(target_index)
                            ):
                                continue
                            surplus_strength += abs(
                                float(branch_freqs[int(mode_index)])
                            )
                        force = (
                            branch_optimizer.forces[-1]
                            if branch_optimizer.forces
                            else np.asarray([], dtype=float)
                        )
                        if isinstance(force, torch.Tensor):
                            force = force.detach().cpu().numpy()
                        force = np.asarray(force, dtype=float).reshape(-1)
                        max_force = (
                            float(np.max(np.abs(force)))
                            if force.size
                            else float("inf")
                        )
                        return (
                            0 if (
                                getattr(branch_optimizer, "is_converged", False)
                                or (
                                    getattr(branch_optimizer, "stopped_on_energy_plateau", False)
                                    and result["n_imag"] == 1
                                )
                            ) else 1,
                            0 if target_negative else 1,
                            (
                                abs(int(result["n_imag"]) - 1)
                                if result["n_imag"] is not None
                                else 10**9
                            ),
                            surplus_strength,
                            max_force,
                        )

                    for it in range(flatten_max_iter):
                        if not _heavy_budget_left():
                            _flatten_skip_reason = (
                                "max-cycles budget exhausted during flattening"
                            )
                            click.echo("[tsopt] Reached --max-cycles budget; stopping flatten loop.")
                            break
                        click.echo(f"[flatten] RSIRFO iteration {it + 1}/{flatten_max_iter}")
                        flatten_reference_mode = _transported_path_mode_full(
                            last_optimizer,
                            geometry,
                            reference_mode,
                        )
                        pre_flatten_coords = geometry.cart_coords.copy()
                        did_flatten = _flatten_once_with_modes_for_geom(
                            geometry,
                            masses_amu,
                            calc_kwargs_for_rsirfo,
                            freqs_cm,
                            modes,
                            neg_freq_thresh_cm,
                            float(simple_cfg.get("flatten_amp_ang", 0.10)),
                            float(simple_cfg.get("flatten_sep_cutoff", 0.0)),
                            int(simple_cfg.get("flatten_k", 10)),
                            main_root,
                            reference_mode=flatten_reference_mode,
                            active_atoms=rigid_projection_info.get("active_atoms"),
                            calculator=calc,
                            # The optimizer chose this mode in its own coordinates; the
                            # Cartesian overlap can point to another one.
                            primary_index=(
                                None if geometry.coord_type == "cart"
                                else _matching_optimizer_mode_index(
                                    last_optimizer, freqs_cm,
                                    rigid_projection_info, neg_freq_thresh_cm,
                                )
                            ),
                        )
                        if not did_flatten:
                            _flatten_skip_reason = (
                                "no eligible extra imaginary modes"
                            )
                            click.echo("[flatten] No eligible modes to flatten; stopping.")
                            break
                        # ``_flatten_once`` has already chosen its lower-energy
                        # signed displacement.  Mirror that displacement about
                        # the higher-order saddle to obtain the other physical
                        # descent branch.  Energy alone cannot decide which
                        # branch retains the requested reaction mode.
                        primary_start = geometry.cart_coords.copy()
                        branch_trj_by_label.clear()
                        primary_result = _run_flatten_branch(
                            primary_start,
                            flatten_reference_mode,
                            "primary",
                        )
                        heavy_cycles_spent += primary_result["cycles"]
                        selected_result = primary_result
                        if (
                            reference_mode is not None
                            and _flatten_branch_needs_alternate(primary_result)
                            and not _heavy_budget_left()
                        ):
                            click.echo(
                                "[flatten] Skipping alternate signed branch: "
                                "--max-cycles budget exhausted."
                            )
                        elif (
                            reference_mode is not None
                            and _flatten_branch_needs_alternate(primary_result)
                        ):
                            from pdb2reaction.io.hessian_cache import (
                                load as _hess_load,
                                restore as _hess_restore,
                            )

                            # The alternate branch overwrites the cached TS Hessian.
                            primary_ts_hessian = _hess_load("ts")
                            alternate_start = _mirrored_flatten_start(
                                pre_flatten_coords,
                                primary_start,
                            )
                            alternate_result = _run_flatten_branch(
                                alternate_start,
                                flatten_reference_mode,
                                "alternate",
                            )
                            heavy_cycles_spent += alternate_result["cycles"]
                            primary_score = _flatten_branch_score(
                                primary_result
                            )
                            alternate_score = _flatten_branch_score(
                                alternate_result
                            )
                            if alternate_score < primary_score:
                                selected_result = alternate_result
                            else:
                                _hess_restore("ts", primary_ts_hessian)
                            emit(
                                "[flatten] Signed-branch probe selected "
                                f"{selected_result['label']} "
                                f"(primary={primary_score}, "
                                f"alternate={alternate_score}).",
                                narrative=True,
                            )

                        optimizer = selected_result["optimizer"]
                        geometry.cart_coords = selected_result["coords"].copy()
                        last_optimizer = optimizer
                        hessian_postprocessing_ready = _hessian_postprocessing_is_ready(
                            last_optimizer
                        )
                        freqs_cm = selected_result["freqs"]
                        modes = selected_result["modes"]
                        rigid_projection_info.clear()
                        rigid_projection_info.update(deepcopy(selected_result["projection"]))
                        n_imag = selected_result["n_imag"]
                        ims = list(selected_result["ims"])
                        if bool(opt_cfg["dump"]):
                            committed_trj_text += branch_trj_by_label.get(
                                selected_result["label"], ""
                            )
                            if committed_trj_text:
                                committed_trj_path.write_text(committed_trj_text, encoding="utf-8")
                        # Both signed trials share the same final filename.
                        # Restore it to the selected coordinates as well as the
                        # in-memory geometry.
                        selected_final = getattr(
                            optimizer, "final_fn", out_dir_path / "final_geometry.xyz"
                        )
                        Path(selected_final).write_text(
                            geometry.as_xyz(), encoding="utf-8"
                        )
                        if not hessian_postprocessing_ready:
                            if (
                                not getattr(optimizer, "is_converged", False)
                                and not getattr(optimizer, "is_stalled", False)
                                and not _heavy_budget_left()
                            ):
                                _flatten_skip_reason = (
                                    "max-cycles budget exhausted during flattening"
                                )
                            break
                        if (
                            reference_mode is not None
                            and getattr(
                                optimizer,
                                "_last_exact_target_mode_is_negative",
                                None,
                            )
                            is not True
                        ):
                            click.echo(
                                "[flatten] Path-correlated mode was lost; "
                                "stopping flatten retries without preserving "
                                "an unrelated negative mode.",
                                err=True,
                            )
                            break
                        if n_imag <= 1:
                            break

                needs_pdb = source_path.suffix.lower() == ".pdb"
                needs_gjf = prepared_input.is_gjf
                ref_pdb = source_path.resolve() if needs_pdb else None
                final_xyz_path = last_optimizer.final_fn if isinstance(last_optimizer.final_fn, Path) else Path(last_optimizer.final_fn)
                if convert_xyz_like_outputs(
                    final_xyz_path,
                    prepared_input,
                    ref_pdb_path=ref_pdb,
                    out_pdb_path=out_dir_path / "final_geometry.pdb" if needs_pdb else None,
                    out_gjf_path=out_dir_path / "final_geometry.gjf" if needs_gjf else None,
                    context="final geometry",
                ):
                    click.echo("[convert] Wrote 'final_geometry' outputs.")

                if bool(opt_cfg.get("dump", False)) and needs_pdb:
                    trj_path = out_dir_path / "optimization_trj.xyz"
                    if trj_path.exists():
                        if convert_xyz_like_outputs(
                            trj_path,
                            prepared_input,
                            ref_pdb_path=ref_pdb,
                            out_pdb_path=out_dir_path / "optimization.pdb" if needs_pdb else None,
                            context="optimization trajectory",
                        ):
                            click.echo("[convert] Wrote 'optimization' outputs.")
                    else:
                        click.echo("[convert] WARNING: 'optimization_trj.xyz' not found; skipping conversion.", err=True)

                # --- RSIRFO: write all final imaginary modes ---
                _hessian_saddle_verified = False
                _n_negative_modes = None
                if hessian_postprocessing_ready:
                    neg_idx, final_ims = _imaginary_mode_indices_and_values(
                        freqs_cm, neg_freq_thresh_cm
                    )
                    if tuple(final_ims) != initially_reported_ims:
                        neg_idx = _echo_imaginary_modes(
                            freqs_cm, neg_freq_thresh_cm
                        )
                    _saddle_order = _certified_saddle_order(
                        freqs_cm, neg_freq_thresh_cm
                    )
                    _n_negative_modes = _strict_negative_count(freqs_cm, rigid_projection_info)
                    _hessian_saddle_verified = _saddle_order == 1
                    if not _hessian_saddle_verified:
                        if _n_negative_modes is None:
                            warning = "Incomplete PHVA partition; strict saddle order unavailable"
                        else:
                            warning = (
                                f"Found {_n_negative_modes} negative frequencies "
                                f"({_saddle_order} resolved)"
                            )
                        click.echo(
                            f"[WARNING] {warning} in the final exact Hessian; "
                            "numerical optimization status is retained and "
                            "saddle order is reported separately.",
                            err=True,
                        )
                    if len(neg_idx) > 0:
                        vib_dir = out_dir_path / "vib"
                        ref_pdb_mode = (
                            source_path
                            if source_path.suffix.lower() == ".pdb"
                            else None
                        )
                        _write_all_imaginary_modes(
                            geometry,
                            freqs_cm,
                            modes,
                            neg_freq_thresh_cm,
                            _safe_masses_amu(
                                geometry.atomic_numbers
                            ).tolist(),
                            vib_dir,
                            prepared_input=prepared_input,
                            ref_pdb=ref_pdb_mode,
                            amplitude_ang=0.8,
                            n_frames=20,
                            active_atoms=rigid_projection_info.get("active_atoms"),
                        )

                if torch.cuda.is_available():
                    torch.cuda.empty_cache()

                # Collect result data for --out-json (hess-family: rsprfo/rsirfo/trim)
                _rsirfo_imag = (
                    _certified_negative_frequencies(
                        freqs_cm, neg_freq_thresh_cm
                    )
                    if hessian_postprocessing_ready
                    else None
                )
                # Frequency analysis leaves the shared Geometry intentionally
                # detached.  Evaluate the final energy through the
                # already-loaded calculator instead of dereferencing
                # ``geometry.energy`` with calculator=None.
                _rsirfo_energy = _calc_energy(
                    geometry, calc_cfg, calc=calc
                )
                _optimization_status = _tsopt_terminal_status(
                    last_optimizer, saddle_verified=_hessian_saddle_verified
                )
                _n_imaginary_modes = (
                    len(_rsirfo_imag) if _rsirfo_imag is not None else None
                )
                _exact_no_imag_stop = (
                    not hessian_postprocessing_ready
                    and not _final_freq_skipped
                    and getattr(last_optimizer, "_last_exact_validation", None) == "no_imaginary"
                    and getattr(last_optimizer, "_last_exact_n_imaginary", None) == 0
                )
                if _exact_no_imag_stop:
                    _rsirfo_imag = []
                    _n_imaginary_modes = 0
                    _n_negative_modes = getattr(
                        last_optimizer, "_last_exact_n_negative", 0
                    )
                _saddle_validation = _saddle_validation_from_count(
                    _n_imaginary_modes, _n_negative_modes
                )
                _hessian_status = (
                    "completed"
                    if _exact_no_imag_stop
                    else _hessian_result_status(
                        n_imaginary=_n_imaginary_modes,
                        hessian_error=hessian_error,
                        postprocessing_ready=hessian_postprocessing_ready,
                    )
                )
                _reaction_mode_index = None
                _reaction_mode_frequency = None
                _reaction_mode_overlap = None
                _candidate_mode_index = _matching_optimizer_mode_index(
                    last_optimizer, freqs_cm, rigid_projection_info,
                    neg_freq_thresh_cm,
                ) if hessian_postprocessing_ready else None
                _selected_mode_index = (
                    _thresholded_reaction_mode_index(
                        freqs_cm,
                        neg_freq_thresh_cm,
                        _candidate_mode_index,
                    )
                    if hessian_postprocessing_ready and freqs_cm.size
                    else None
                )
                if _selected_mode_index is not None:
                    _reaction_mode_index = _selected_mode_index
                    _reaction_mode_frequency = float(
                        freqs_cm[_reaction_mode_index]
                    )
                    if (
                        reference_mode is not None
                    ):
                        _reaction_mode_overlap = _mode_overlap_with_cartesian(
                            modes, _reaction_mode_index,
                            np.array([atomic_masses[z] for z in geometry.atomic_numbers]),
                            rigid_projection_info.get("active_atoms"), reference_mode,
                        )
                _tsopt_result_data = {
                    "status": _optimization_status,
                    "optimization_status": _optimization_status,
                    "saddle_validation": _saddle_validation,
                    "saddle_order_verified": _hessian_saddle_verified,
                    "hessian_status": _hessian_status,
                    "hessian_error": hessian_error,
                    "energy_hartree": _rsirfo_energy,
                    "n_imaginary_modes": _n_imaginary_modes,
                    "n_negative_modes": _n_negative_modes,
                    **frequency_criterion_info(neg_freq_thresh_cm),
                    "frequency_zero_cutoff_cm": neg_freq_thresh_cm,
                    "reaction_mode_index": _reaction_mode_index,
                    "reaction_mode_frequency_cm": _reaction_mode_frequency,
                    "reaction_mode_overlap": _reaction_mode_overlap,
                    "reaction_mode_source": (
                        "mep-reference-overlap"
                        if _reaction_mode_overlap is not None and _candidate_mode_index is not None
                        else "optimizer-followed" if _candidate_mode_index is not None
                        else "lowest-imaginary" if _reaction_mode_index is not None
                        else None
                    ),
                    "imaginary_frequencies_cm": (
                        [] if _final_freq_skipped else _rsirfo_imag
                    ),
                    "opt_mode": kind,
                    "opt_mode_requested": str(opt_mode).strip().lower(),
                    "optimizer": kind,
                    "n_atoms": len(geometry.atoms),
                    "n_opt_cycles": heavy_cycles_spent,
                    "backend": calc_cfg.get("backend", backend),
                    "charge": calc_cfg["charge"],
                    "spin": calc_cfg["spin"],
                    "model": calc_cfg.get("model"),
                    "n_freeze_atoms": len(geom_cfg.get("freeze_atoms", [])),
                    "solvent": calc_cfg.get("solvent", "none"),
                    "thresh": opt_cfg.get("thresh", simple_cfg.get("thresh")),
                    "max_cycles": opt_cfg.get("max_cycles", simple_cfg.get("max_cycles")),
                    "input_file": str(input_path),
                    "reference_mode_file": (
                        None
                        if reference_mode_path is None
                        else str(reference_mode_path)
                    ),
                    "reference_mode_candidate_count": len(reference_modes),
                    "reference_mode_candidate_labels": list(reference_mode_labels),
                    "reference_mode_cache": dict(reference_mode_metadata),
                    "flatten_requested": bool(
                        int(simple_cfg.get("flatten_max_iter", 0)) > 0
                    ),
                    "flatten_enabled": bool(
                        int(simple_cfg.get("flatten_max_iter", 0)) > 0
                    ),
                    "flatten_skip_reason": _flatten_skip_reason,
                    "files": {"final_geometry_xyz": str(final_xyz_path.name)},
                    "rigid_projection": dict(rigid_projection_info),
                    "safeguards": {
                        "rejected_mode_loss_trials": int(
                            getattr(last_optimizer, "rejected_mode_loss_steps", 0)
                        ),
                        "exact_saddle_checks": int(
                            getattr(last_optimizer, "exact_saddle_checks", 0)
                        ),
                        "saddle_recovery_steps": int(
                            getattr(last_optimizer, "saddle_recovery_steps", 0)
                        ),
                        "saddle_recovery_check_interval": int(
                            getattr(
                                last_optimizer,
                                "saddle_recovery_check_interval",
                                0,
                            )
                        ),
                        "saddle_recovery_max_cycles": int(
                            getattr(
                                last_optimizer,
                                "saddle_recovery_max_cycles",
                                0,
                            )
                        ),
                        "last_exact_n_imaginary": getattr(
                            last_optimizer, "_last_exact_n_imaginary", None
                        ),
                        "last_exact_n_negative": getattr(
                            last_optimizer, "_last_exact_n_negative", None
                        ),
                        "last_exact_validation": getattr(
                            last_optimizer, "_last_exact_validation", "unavailable"
                        ),
                        "last_exact_failure_reason": getattr(
                            last_optimizer, "_last_exact_failure_reason", None
                        ),
                        "last_exact_target_mode_index": getattr(
                            last_optimizer,
                            "_last_exact_target_mode_index",
                            None,
                        ),
                        "last_exact_target_mode_overlap": getattr(
                            last_optimizer,
                            "_last_exact_target_mode_overlap",
                            None,
                        ),
                        "last_exact_target_mode_is_negative": getattr(
                            last_optimizer,
                            "_last_exact_target_mode_is_negative",
                            None,
                        ),
                        "last_exact_target_mode_reanchored": bool(
                            getattr(
                                last_optimizer,
                                "_last_exact_target_mode_reanchored",
                                False,
                            )
                        ),
                        "initial_reference_root_index": getattr(
                            last_optimizer,
                            "_initial_reference_root_index",
                            None,
                        ),
                        "initial_reference_root_overlap": getattr(
                            last_optimizer,
                            "_initial_reference_root_overlap",
                            None,
                        ),
                        "initial_reference_root_eigenvalue": getattr(
                            last_optimizer,
                            "_initial_reference_root_eigenvalue",
                            None,
                        ),
                        "last_recovery_mode_curvature": getattr(
                            last_optimizer,
                            "_last_recovery_mode_curvature",
                            None,
                        ),
                        "last_recovery_mode_frequency_cm": getattr(
                            last_optimizer,
                            "_last_recovery_mode_frequency_cm",
                            None,
                        ),
                        "stop_reason": str(
                            getattr(last_optimizer, "stop_reason", "")
                        ),
                    },
                }
                _heavy_no_imag = (
                    _hessian_status == "completed" and _n_imaginary_modes == 0
                )
                if _heavy_no_imag:
                    _tsopt_result_data["scientific_status"] = "failed"
                _heavy_stop_reason = getattr(last_optimizer, "stop_reason", "") or ""
                if not _heavy_stop_reason and _heavy_no_imag:
                    _heavy_stop_reason = (
                        "Exact saddle validation found no imaginary mode (relaxed to a minimum)."
                        if _exact_no_imag_stop
                        else "Relaxed to a minimum (no imaginary mode detected)."
                    )
                if _heavy_stop_reason:
                    _tsopt_result_data["stop_reason"] = _heavy_stop_reason
                # Convergence details from optimizer
                _final_forces = optimizer_final_forces(last_optimizer)
                if _final_forces is not None:
                    _tsopt_result_data["final_max_force"], _tsopt_result_data["final_rms_force"] = _final_forces
                if hasattr(last_optimizer, 'convergence') and last_optimizer.convergence:
                    _tsopt_result_data["convergence_thresholds"] = {k: float(v) for k, v in last_optimizer.convergence.items()}
                if hasattr(last_optimizer, 'max_steps') and last_optimizer.max_steps:
                    _tsopt_result_data["final_max_step"] = float(last_optimizer.max_steps[-1])
                    _tsopt_result_data["final_rms_step"] = float(last_optimizer.rms_steps[-1])
                for ext in (".pdb", ".cif", ".gjf"):
                    f = out_dir_path / f"final_geometry{ext}"
                    if f.exists():
                        _tsopt_result_data["files"][f"final_geometry_{ext[1:]}"] = f.name
                # Add trajectory files if they exist
                for _trj_name in ("optimization_trj.xyz", "optimization.pdb", "optimization.cif"):
                    _tf = out_dir_path / _trj_name
                    if _tf.exists():
                        _key = _trj_name.replace(".", "_").replace("-", "_")
                        _tsopt_result_data["files"][_key] = _trj_name
                # List imaginary mode vib files
                _vib_dir = out_dir_path / "vib"
                if _vib_dir.is_dir():
                    _tsopt_result_data["files"]["imaginary_mode_files"] = sorted([
                        f"vib/{f.name}"
                        for pattern in ("imag_*.pdb", "imag_*.cif", "imag_*_trj.xyz")
                        for f in _vib_dir.glob(pattern)
                    ])

            if kind == "dimer":
                _terminal_optimizer = runner
                _terminal_hessian_ready = (
                    getattr(runner, "hessian_status", None) == "completed"
                )
                _terminal_n_imaginary = getattr(
                    runner, "n_imaginary_modes", None
                )
                _terminal_saddle_verified = bool(
                    getattr(runner, "saddle_order_verified", False)
                    and _terminal_n_imaginary == 1
                )
                _terminal_n_negative = getattr(runner, "n_negative_modes", None)
            else:
                _terminal_optimizer = last_optimizer
                _terminal_hessian_ready = bool(
                    hessian_postprocessing_ready or _exact_no_imag_stop
                )
                _terminal_n_imaginary = _n_imaginary_modes
                _terminal_saddle_verified = bool(_hessian_saddle_verified)
                _terminal_n_negative = _n_negative_modes

            stopped_on_energy_plateau = bool(
                getattr(_terminal_optimizer, "stopped_on_energy_plateau", False)
            )
            if (
                stopped_on_energy_plateau
                and _terminal_hessian_ready
                and _terminal_n_imaginary == 1
            ):
                _tsopt_result_data["status"] = "converged"
                _tsopt_result_data["optimization_status"] = "converged"
                emit(
                    "[tsopt] Accepted the force-converged plateau after exact saddle validation.",
                    narrative=True,
                )
            elif (
                getattr(_terminal_optimizer, "is_stalled", False)
                and not stopped_on_energy_plateau
            ):
                _terminal_saddle_verified = False
                _tsopt_result_data["saddle_order_verified"] = False
            if stopped_on_energy_plateau:
                _tsopt_result_data["stopped_on_energy_plateau"] = True

            _terminal_numerically_converged = bool(
                getattr(_terminal_optimizer, "is_converged", False)
                or (
                    stopped_on_energy_plateau
                    and _terminal_hessian_ready
                    and _terminal_n_imaginary == 1
                )
            )
            _tsopt_failed = (
                not _terminal_numerically_converged
                or (_terminal_hessian_ready and _terminal_n_imaginary == 0)
            )
            from pdb2reaction.core.utils import calculator_provenance

            _run_provenance = calculator_provenance(calc_cfg)
            click.echo(
                _tsopt_terminal_outcome_message(
                    numerically_converged=_terminal_numerically_converged,
                    hessian_ready=_terminal_hessian_ready,
                    n_imaginary_modes=_terminal_n_imaginary,
                    n_negative_modes=_terminal_n_negative,
                    stalled=bool(getattr(_terminal_optimizer, "is_stalled", False)),
                    suggest_fp64=fp64_rerun_available(
                        _run_provenance.get("mlip_backend"),
                        _run_provenance.get("mlip_precision"),
                    ),
                ),
                err=_tsopt_failed,
            )

            if dump_hess:
                _dump_hess_path = _dump_terminal_hessian(
                    dump_hess,
                    runner.geom if kind == "dimer" else geometry,
                    runner.uma_kwargs if kind == "dimer" else calc_cfg,
                )
                if _dump_hess_path is not None and _tsopt_result_data is not None:
                    _tsopt_result_data["files"]["hessian_npy"] = str(_dump_hess_path.resolve())

            # result.json (if --out-json)
            from pdb2reaction.core.utils import calculator_provenance, write_result_json
            _tsopt_result_data.update(calculator_provenance(calc_cfg))
            record_completion(_tsopt_result_data, command='tsopt')
            if out_json:
                write_result_json(
                    out_dir_path, _tsopt_result_data,
                    command="tsopt",
                    elapsed_seconds=time.perf_counter() - time_start,
                )

            # summary.md and key_* outputs are disabled.
            emit(
                format_elapsed("[time] Elapsed Time for TS Opt", time_start),
                narrative=True,
            )

        except ZeroStepLength as e:
            _write_error_json(out_dir_path, "tsopt", e, "ZeroStepLength", time_start)
            click.echo("ERROR: Proposed step length dropped below the minimum allowed (ZeroStepLength).", err=True)
            sys.exit(1)
        except OptimizationError as e:
            _write_error_json(out_dir_path, "tsopt", e, "OptimizationError", time_start)
            click.echo(f"ERROR: Optimization failed — {e}", err=True)
            sys.exit(1)
        except KeyboardInterrupt:
            click.echo("Interrupted by user.", err=True)
            sys.exit(130)
        except click.ClickException:
            raise
        except Exception as e:
            render_cli_exception(e, label="optimization", out_dir=out_dir_path, command="tsopt", time_start=time_start)
        finally:
            # Release GPU memory (model + Hessian) so subsequent stages don't OOM
            calc = geometry = optimizer = last_optimizer = None
            freqs_cm = modes = None
            gc.collect()  # break cyclic refs inside torch.nn.Module
            if torch.cuda.is_available():
                torch.cuda.empty_cache()

cli.callback = completion_guard(cli.callback)
