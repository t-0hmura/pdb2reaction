# pysisyphus/normal_modes.py

"""Dependency-free normal-mode kernels for the bundled engine.

Includes mass weighting, rigid projection, diagonalization, and bounded-peak
Hessian symmetrization.
"""

from __future__ import annotations

from typing import List, Optional, Sequence, Tuple

import numpy as np
import torch
from ase.data import atomic_masses

from pysisyphus.constants import AMU2AU
from pysisyphus.helpers_pure import eigval_to_wavenumber
from pysisyphus._array import active_square
from pysisyphus.tr_projection import (
    active_tr_basis,
    compact_project_hessian,
    project_hessian_inplace,
)


# Imaginary-mode classification is expressed directly in cm^-1.  Frequencies
# strictly below -5.00 cm^-1 are imaginary; modes in [-5.00, 0) remain visible
# as weak negative modes but do not count toward saddle order.  This is separate
# from the optimizer-coordinate small_eigval_thresh (1e-8).
DEFAULT_FREQUENCY_ZERO_CUTOFF_CM = 5.0


def normalize_frequency_zero_cutoff_cm(value) -> float:
    """Validate a configurable non-negative zero-mode cutoff."""
    cutoff = float(value)
    if not np.isfinite(cutoff) or cutoff < 0.0:
        raise ValueError("frequency zero cutoff must be finite and non-negative")
    return cutoff


def resolved_frequency_mask(
    freqs_cm, cutoff_cm=DEFAULT_FREQUENCY_ZERO_CUTOFF_CM
) -> np.ndarray:
    """Select modes outside the configured symmetric zero window."""
    cutoff = normalize_frequency_zero_cutoff_cm(cutoff_cm)
    return np.abs(np.asarray(freqs_cm, dtype=float)) > cutoff


def resolved_imaginary_mask(
    freqs_cm, cutoff_cm=DEFAULT_FREQUENCY_ZERO_CUTOFF_CM
) -> np.ndarray:
    """Select frequencies strictly below the configured negative cutoff.

    This mask classifies saddle order; it never filters the physical spectrum.
    """
    cutoff = normalize_frequency_zero_cutoff_cm(cutoff_cm)
    return np.asarray(freqs_cm, dtype=float) < -cutoff


def frequency_criterion_info(cutoff_cm=DEFAULT_FREQUENCY_ZERO_CUTOFF_CM):
    """Describe imaginary-mode classification; no physical mode is removed."""
    cutoff = normalize_frequency_zero_cutoff_cm(cutoff_cm)
    return {
        "imaginary_mode_criterion": "frequency_cutoff_cm",
        "imaginary_frequency_threshold_cm": -cutoff,
    }


def frequency_partition_info(freqs_cm, cutoff_cm=DEFAULT_FREQUENCY_ZERO_CUTOFF_CM):
    """Describe a complete signed physical spectrum without removing modes.

    Near-zero frequencies are a subset of the returned spectrum, not an
    omitted partition. The representation marker prevents double counting
    when reading legacy frequency packets that stored only resolved modes.
    """
    frequencies = np.asarray(freqs_cm, dtype=float)
    if frequencies.ndim != 1 or not np.all(np.isfinite(frequencies)):
        raise ValueError("physical frequencies must be a finite one-dimensional array")
    cutoff = normalize_frequency_zero_cutoff_cm(cutoff_cm)
    keep = resolved_frequency_mask(frequencies, cutoff)
    return {
        "frequency_representation": "complete",
        **frequency_criterion_info(cutoff),
        "frequency_zero_cutoff_cm": cutoff,
        "raw_mode_count": int(frequencies.size),
        "resolved_mode_count": int(np.count_nonzero(keep)),
        "near_zero_mode_count": int(np.count_nonzero(~keep)),
        "near_zero_frequencies_cm": frequencies[~keep].tolist(),
    }


def _strict_negative_count(freqs_cm, projection_info) -> Optional[int]:
    """Count finite negative modes in a validated complete or legacy packet.

    Complete packets include the near-zero subset in freqs_cm already.
    Unmarked legacy packets store disjoint resolved and near-zero arrays.
    Missing, inconsistent or unknown representations cannot certify curvature.
    """
    if not isinstance(projection_info, dict):
        return None
    try:
        frequencies = np.asarray(freqs_cm, dtype=float)
        near = np.asarray(projection_info["near_zero_frequencies_cm"], dtype=float)
        raw = projection_info["raw_mode_count"]
    except (KeyError, TypeError, ValueError):
        return None
    if (
        frequencies.ndim != 1 or near.ndim != 1
        or not np.all(np.isfinite(frequencies)) or not np.all(np.isfinite(near))
        or isinstance(raw, (bool, np.bool_))
        or not isinstance(raw, (int, np.integer)) or raw < 0
    ):
        return None
    representation = projection_info.get("frequency_representation")
    if representation == "complete":
        try:
            expected = frequency_partition_info(
                frequencies, projection_info["frequency_zero_cutoff_cm"]
            )
        except (KeyError, TypeError, ValueError):
            return None
        for key in ("raw_mode_count", "resolved_mode_count", "near_zero_mode_count"):
            value = projection_info.get(key)
            if (
                isinstance(value, (bool, np.bool_))
                or not isinstance(value, (int, np.integer))
                or value != expected[key]
            ):
                return None
        if not np.array_equal(near, expected["near_zero_frequencies_cm"]):
            return None
        return int(np.count_nonzero(frequencies < 0.0))
    if representation is not None:
        return None
    if (
        frequencies.size + near.size != raw
        or projection_info.get("resolved_mode_count", frequencies.size) != frequencies.size
        or projection_info.get("near_zero_mode_count", near.size) != near.size
    ):
        return None
    return int(np.count_nonzero(frequencies < 0.0) + np.count_nonzero(near < 0.0))


def filter_resolved_modes(
    freqs_cm,
    modes,
    cutoff_cm=DEFAULT_FREQUENCY_ZERO_CUTOFF_CM,
    *,
    filter_info=None,
):
    """Remove |ν| <= cutoff while preserving frequency/mode alignment."""
    frequencies = np.asarray(freqs_cm, dtype=float)
    cutoff = normalize_frequency_zero_cutoff_cm(cutoff_cm)
    keep = resolved_frequency_mask(frequencies, cutoff)
    if filter_info is not None:
        near_zero = frequencies[~keep]
        filter_info.clear()
        filter_info.update(
            {
                "frequency_zero_cutoff_cm": cutoff,
                "raw_mode_count": int(frequencies.size),
                "resolved_mode_count": int(np.count_nonzero(keep)),
                "near_zero_mode_count": int(near_zero.size),
                "near_zero_frequencies_cm": [float(value) for value in near_zero],
            }
        )
    if isinstance(modes, torch.Tensor):
        mode_keep = torch.as_tensor(keep, dtype=torch.bool, device=modes.device)
        filtered_modes = modes[mode_keep]
    else:
        filtered_modes = np.asarray(modes)[keep]
    return frequencies[keep], filtered_modes


def symmetrize_inplace(H, chunk: int = 512):
    """Symmetrize a square Hessian-like tensor in place with bounded peak VRAM.

    The chunked average writes both triangles and uses at most ``chunk**2``
    temporary elements.
    """

    if H.ndim != 2 or H.shape[0] != H.shape[1]:
        raise ValueError(
            f"symmetrize_inplace expects a square 2-D tensor, got shape {tuple(H.shape)}"
        )
    N = H.shape[0]
    if N == 0:
        return H

    if N <= chunk:
        tmp = H.T.contiguous()
        H.add_(tmp).mul_(0.5)
        del tmp
        return H

    for i in range(0, N, chunk):
        ie = min(i + chunk, N)
        diag = H[i:ie, i:ie]
        diag_tmp = diag.T.contiguous()
        # Assign out-of-place: an in-place add_ on this strided diagonal view is
        # self-overlapping when the block is 1x1 (N % chunk == 1), which torch
        # rejects with a RuntimeError. Use the same write pattern as the
        # off-diagonal blocks below.
        H[i:ie, i:ie] = diag.add(diag_tmp).mul(0.5)
        del diag_tmp
        for j in range(ie, N, chunk):
            je = min(j + chunk, N)
            upper = H[i:ie, j:je]
            lower_T = H[j:je, i:ie].T
            avg = upper.add(lower_T).mul_(0.5)
            upper.copy_(avg)
            H[j:je, i:ie].copy_(avg.T)
            del avg
    return H


def _safe_masses_amu(atomic_numbers: Sequence[int]) -> np.ndarray:
    """Look up atomic masses with a clear error for unknown atomic numbers."""
    max_z = len(atomic_masses) - 1
    bad = [z for z in atomic_numbers if z < 0 or z > max_z or atomic_masses[z] == 0.0]
    if bad:
        raise ValueError(
            f"Unknown or unsupported atomic number(s): {sorted(set(bad))}. "
            "Check that all elements in the input structure are valid."
        )
    return np.array([atomic_masses[z] for z in atomic_numbers])


def _mw_projected_hessian(H: torch.Tensor,
                          coords_bohr_t: torch.Tensor,
                          masses_au_t: torch.Tensor,
                          tr_projection: str = "constrained",
                          projection_info: Optional[dict] = None,
                          compact: bool = False):
    """
    Project out translations/rotations in mass-weighted space:
    Hmw = M^{-1/2} H M^{-1/2};  P = I - QQ^T;  Hmw_proj = P Hmw P

    To save memory, update **H in-place** (no clone) and return it.
    The output is explicitly symmetrized after TR projection.

    With ``compact=True`` the Hessian is instead diagonalized in the true
    orthogonal complement of the rigid basis and ``(H_compact, lift)`` is
    returned, so exactly the rigid rank is removed and no artificial zero
    eigenvector of a same-size ``P H P`` matrix can be selected.
    """
    if H.dtype != torch.float64:
        H = H.to(dtype=torch.float64)
    dtype, device = H.dtype, H.device
    with torch.no_grad():
        masses_amu_t = (masses_au_t / AMU2AU).to(dtype=dtype, device=device)
        m3 = torch.repeat_interleave(masses_amu_t, 3)
        inv_sqrt_m = torch.sqrt(1.0 / m3)
        inv_sqrt_m_col = inv_sqrt_m.view(1, -1)
        inv_sqrt_m_row = inv_sqrt_m.view(-1, 1)

        H.mul_(inv_sqrt_m_row)
        H.mul_(inv_sqrt_m_col)

        Q, info = active_tr_basis(
            coords_bohr_t,
            masses_au_t,
            list(range(int(coords_bohr_t.shape[0]))),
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

        symmetrize_inplace(H)

        del masses_amu_t, m3, inv_sqrt_m, inv_sqrt_m_col, inv_sqrt_m_row
        del Q

        if torch.cuda.is_available() and device.type == "cuda":
            torch.cuda.empty_cache()
        return (H, lift) if compact else H


# PHVA helper: mass-weighted Hessian without TR projection (for active subspace)
def _mass_weighted_hessian(H: torch.Tensor,
                           masses_au_t: torch.Tensor) -> torch.Tensor:
    """
    Return Hmw = M^{-1/2} H M^{-1/2} (no symmetrization/TR projection; in-place).
    """
    dtype, device = H.dtype, H.device
    with torch.no_grad():
        masses_amu_t = (masses_au_t / AMU2AU).to(dtype=dtype, device=device)
        m3 = torch.repeat_interleave(masses_amu_t, 3)
        inv_sqrt_m = torch.sqrt(1.0 / m3)
        inv_sqrt_m_col = inv_sqrt_m.view(1, -1)
        inv_sqrt_m_row = inv_sqrt_m.view(-1, 1)
        H.mul_(inv_sqrt_m_row)
        H.mul_(inv_sqrt_m_col)
        del masses_amu_t, m3, inv_sqrt_m, inv_sqrt_m_col, inv_sqrt_m_row
        return H


def _frequencies_cm_and_modes(H: torch.Tensor,
                              atomic_numbers: List[int],
                              coords_bohr: np.ndarray,
                              device: torch.device,
                              freeze_idx: Optional[List[int]] = None,
                              tr_projection: str = "constrained",
                              projection_info: Optional[dict] = None,
                              frequency_zero_cutoff_cm: float = DEFAULT_FREQUENCY_ZERO_CUTOFF_CM,
                              *, expand_modes: bool = True) -> Tuple[np.ndarray, torch.Tensor]:
    """
    Diagonalize a (possibly PHVA/active-subspace) TR-projected mass-weighted Hessian
    to obtain frequencies (cm^-1) and mass-weighted eigenvectors (modes).

    If `freeze_idx` is provided (list of 0-based atom indices), perform
    Partial Hessian Vibrational Analysis (PHVA). Supports two cases:

      A) Full Hessian given (3N×3N):
         1) mass-weight the full Hessian
         2) take the active subspace by removing DOF of frozen atoms
         3) remove only constrained-system rigid null modes represented in the active subspace
         4) diagonalize and embed eigenvectors back to 3N by zero-filling frozen DOF

      B) Already-reduced (active-block) Hessian given (3N_act×3N_act):
         1) mass-weight using only active masses
         2) apply the same constrained-system rigid-null treatment in active space
         3) diagonalize and embed back to 3N by zero-filling frozen DOF

    Returns:
      freqs_cm : (nmode,) numpy, all physical modes; negatives are imaginary
      modes    : (nmode, 3N) torch (mass-weighted eigenvectors). With
                 expand_modes=False, columns cover only the active DOFs.
    """
    with torch.no_grad():
        if H.dtype != torch.float64:
            H = H.to(dtype=torch.float64)
        Z = np.array(atomic_numbers, dtype=int)
        N = int(len(Z))
        masses_amu = _safe_masses_amu(Z)
        masses_au_t = torch.as_tensor(masses_amu * AMU2AU, dtype=H.dtype, device=device)
        coords_bohr_t = torch.as_tensor(coords_bohr.reshape(-1, 3), dtype=H.dtype, device=device)

        if freeze_idx is not None and len(freeze_idx) > 0:
            frozen_set = set(int(i) for i in freeze_idx if 0 <= int(i) < N)
            active_idx = [i for i in range(N) if i not in frozen_set]
            n_active = len(active_idx)
            if n_active == 0:
                raise ValueError("PHVA requires at least one active atom")

            expected_act_dim = 3 * n_active
            is_partial = (H.shape[0] == expected_act_dim and H.shape[1] == expected_act_dim)
            is_full = (H.shape[0] == 3 * N and H.shape[1] == 3 * N)
            if not (is_partial or is_full):
                raise ValueError(
                    "Hessian shape is inconsistent with the full and active PHVA spaces: "
                    f"got {tuple(H.shape)}, expected {(3 * N, 3 * N)} or "
                    f"{(expected_act_dim, expected_act_dim)}"
                )
            Q, info = active_tr_basis(
                coords_bohr_t,
                masses_au_t,
                active_idx,
                mode=tr_projection,
            )
            if projection_info is not None:
                projection_info.clear()
                projection_info.update(info.as_dict())

            if is_partial:
                masses_act = masses_au_t[active_idx]
                Hmw_act = _mass_weighted_hessian(H, masses_act)
                Hmw_act, lift = compact_project_hessian(Hmw_act, Q)
                symmetrize_inplace(Hmw_act)

                omega2, Vred = torch.linalg.eigh(Hmw_act)
                Vsub = Vred if lift is None else lift.T @ Vred

                del Hmw_act, Vred
                del H
                if torch.cuda.is_available():
                    torch.cuda.empty_cache()

                del Q

            else:
                H = _mass_weighted_hessian(H, masses_au_t)

                mask_dof = torch.ones(3 * N, dtype=torch.bool, device=H.device)
                for i in frozen_set:
                    mask_dof[3 * i:3 * i + 3] = False

                active_dof = torch.nonzero(mask_dof, as_tuple=False).flatten()
                H = active_square(H, active_dof)
                del active_dof
                if torch.cuda.is_available():
                    torch.cuda.empty_cache()

                H, lift = compact_project_hessian(H, Q)
                symmetrize_inplace(H)

                omega2, Vred = torch.linalg.eigh(H)
                Vsub = Vred if lift is None else lift.T @ Vred

                del H, Vred
                if torch.cuda.is_available():
                    torch.cuda.empty_cache()

                del mask_dof, Q

            modes = Vsub.T
            if expand_modes and n_active < N:
                full_modes = modes.new_zeros((modes.shape[0], 3 * N))
                full_modes.reshape(modes.shape[0], N, 3)[:, active_idx, :] = (
                    modes.reshape(modes.shape[0], n_active, 3)
                )
                modes = full_modes
            del Vsub

        else:
            H, lift = _mw_projected_hessian(
                H,
                coords_bohr_t,
                masses_au_t,
                tr_projection=tr_projection,
                projection_info=projection_info,
                compact=True,
            )
            omega2, Vred = torch.linalg.eigh(H)
            V = Vred if lift is None else lift.T @ Vred

            del H, Vred
            if torch.cuda.is_available():
                torch.cuda.empty_cache()

            modes = V.T
            del V

        # The helpers weight with amu, exactly as Geometry does. Use its
        # conversion too so classification shares the original physical units.
        freqs_cm = eigval_to_wavenumber(omega2.detach().cpu().numpy())
        frequency_info = frequency_partition_info(freqs_cm, frequency_zero_cutoff_cm)
        if projection_info is not None:
            projection_info.update(frequency_info)

        del omega2
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
        return freqs_cm, modes


def _expand_mw_mode(
    mode: torch.Tensor, n_atoms: int, active_atoms: Optional[Sequence[int]]
) -> torch.Tensor:
    """Embed one active-space eigenvector for a Cartesian consumer."""
    if mode.numel() == 3 * n_atoms:
        return mode
    if active_atoms is None or mode.numel() != 3 * len(active_atoms):
        raise ValueError("The active atoms do not match the vibrational mode.")
    full = mode.new_zeros((n_atoms, 3))
    full[list(active_atoms), :] = mode.reshape(-1, 3)
    return full.reshape(-1)


def _mw_mode_to_cart(mode_mw_3N_t: torch.Tensor,
                     masses_au_t: torch.Tensor,
                     *, active_dof_mask: Optional[torch.Tensor] = None) -> np.ndarray:
    """
    Expand an active-space mode if needed, convert to Cartesian and L2-normalize.
    """
    with torch.no_grad():
        if active_dof_mask is not None:
            full_mode = mode_mw_3N_t.new_zeros(3 * masses_au_t.numel())
            full_mode[active_dof_mask] = mode_mw_3N_t
            mode_mw_3N_t = full_mode
        masses_amu_t = (masses_au_t / AMU2AU).to(dtype=mode_mw_3N_t.dtype, device=mode_mw_3N_t.device)
        m3 = torch.repeat_interleave(masses_amu_t, 3)
        v_cart = torch.sqrt(1.0 / m3) * mode_mw_3N_t
        v_cart.div_(torch.linalg.norm(v_cart))
        arr = v_cart.detach().cpu().numpy()
        del masses_amu_t, m3, v_cart
        return arr
