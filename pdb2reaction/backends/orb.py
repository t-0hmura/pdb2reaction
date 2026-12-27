# pdb2reaction/backends/orb.py

"""
ORB (orb-models) backend for pdb2reaction.

Requires: ``pip install orb-models``.
"""

from __future__ import annotations
import click
import inspect
import warnings

from contextlib import nullcontext
from typing import Any, Callable, Dict, Optional, Sequence

import numpy as np

from .base import (
    _autograd_active_hessian,
    MLIPCalculator,
    BackendError,
    _prepare_model_for_autograd_hessian,
    _restore_model_after_autograd_hessian,
)
from pdb2reaction.backends._fd_batch import ForceBatch
from pdb2reaction.backends._orb_force_batch import orb_force_batch
from pdb2reaction.backends.model_dir import use_local_weights, weights_file_from_url
from pdb2reaction.core.compile_policy import CompileRequest, resolve_compile
from pdb2reaction.core.defaults import DEFAULT_ORB_MODEL

def _is_conservative_orb_model(model_name: str) -> bool:
    """Name-level pre-check that rejects direct-force models before loading.

    OrbMol-v2's name carries no "conservative", so the loaded regressor's class
    is checked as well (``_require_conservative_regressor``).
    """
    norm = str(model_name).replace("_", "-").lower()
    return "direct" not in norm


def _require_conservative_regressor(model_obj, model_name: str) -> None:
    if type(model_obj).__name__ != "ConservativeForcefieldRegressor":
        raise BackendError(
            f"Only conservative Orb models are supported. '{model_name}' loads "
            f"{type(model_obj).__name__}."
        )


# torch.compile's hint that TF32 tensor cores are available but unused; IEEE FP32
# ("float32-highest") leaves TF32 off on purpose, so the hint is noise there.
_TF32_HINT = r"TensorFloat32 tensor cores for float32 matrix multiplication available but not enabled"

# orb_models validates the matmul-precision string strictly ("float32-high" =
# TF32 matmul, "float32-highest" = IEEE FP32, "float64"); the bare "float32" is
# not one of them. Normalize the unified tokens and the bare "float32" to the
# canonical orb_models strings before they reach the loader, so a --config YAML
# carrying calc.precision: fp32 means IEEE FP32 as on every other backend, and
# TF32 is reached only through tf32 / float32-high.
_PRECISION_ALIASES = {
    "tf32": "float32-high",
    "float32": "float32-highest",
    "fp32": "float32-highest",
    "fp64": "float64",
}


def _normalize_orb_precision(precision: str) -> str:
    return _PRECISION_ALIASES.get(str(precision).lower(), str(precision))


def _orb_local_weights(loader: Callable[..., Any]) -> Dict[str, str]:
    """``{"weights_path": <file>}`` when PDB2REACTION_MODEL_DIR holds the file that
    ``loader`` downloads (the end of its default ``weights_path`` URL), else ``{}``."""
    try:
        parameter = inspect.signature(loader).parameters.get("weights_path")
    except (TypeError, ValueError):
        return {}
    if parameter is None:
        return {}
    local = use_local_weights("orb", weights_file_from_url(parameter.default))
    return {} if local is None else {"weights_path": str(local)}


def _autograd_hessian_with_mutation_guard(torch, energy_fn, flat0, freeze_atoms=()):
    """Run the complete Hessian forward/backward under PyTorch's mutation guard.

    Orb message-passing kernels can mutate tensors that autograd saved during the
    force backward pass.  That is harmless for the value being computed, but a
    second backward for the Hessian normally rejects the changed version counter.
    PyTorch's guard clones a saved tensor when it is mutated.  The context must
    cover both the forward and every backward performed by ``functional.hessian``.

    ``nullcontext`` keeps compatibility with older torch releases that predate
    ``allow_mutation_on_saved_tensors``; those releases retain their prior
    behaviour and still produce the original, actionable BackendError below.
    """
    graph = getattr(torch.autograd, "graph", None)
    mutation_guard = getattr(graph, "allow_mutation_on_saved_tensors", nullcontext)
    with mutation_guard():
        return _autograd_active_hessian(energy_fn, flat0, freeze_atoms)


class OrbCalculator(MLIPCalculator):
    """ORB backend via orb-models."""

    def __init__(
        self,
        *,
        model: str = DEFAULT_ORB_MODEL,
        # orb_models expects "float32-high" (TF32 matmul), "float32-highest"
        # (IEEE FP32), or "float64"; the unified tokens tf32/fp32/fp64 are
        # aliased to them.  Keep the direct API consistent with the CLI/backend
        # default: float64 avoids the TF32 force noise observed in trusted
        # finite-difference Hessians.  Callers may request "float32-high"
        # explicitly for screening.
        precision: str = "float64",
        compile_model: CompileRequest = False,
        # Base class parameters
        charge: int = 0,
        spin: int = 1,
        device: str = "auto",
        freeze_atoms: Optional[Sequence[int]] = None,
        hessian_calc_mode: str = "FiniteDifference",
        return_partial_hessian: bool = True,
        hessian_double: bool = True,
        out_hess_torch: bool = True,
        print_timing: bool = True,
        **kwargs,
    ):
        try:
            import torch
            from orb_models.forcefield import pretrained as orb_pretrained
        except Exception as exc:
            raise BackendError(
                "ORB backend requires orb-models and torch. "
                "Install it in a separate environment with: pip uninstall fairchem-core && pip install orb-models"
            ) from exc

        super().__init__(
            charge=charge,
            spin=spin,
            device=device,
            freeze_atoms=freeze_atoms,
            hessian_calc_mode=hessian_calc_mode,
            return_partial_hessian=return_partial_hessian,
            hessian_double=hessian_double,
            out_hess_torch=out_hess_torch,
            print_timing=print_timing,
            **kwargs,
        )

        self._torch = torch
        self._pretrained = orb_pretrained

        if str(device).lower() == "auto":
            device = "cuda" if torch.cuda.is_available() else "cpu"
        self.device_str = device

        self.model_name = str(model)
        self.precision = _normalize_orb_precision(precision)
        self._center_fd_coordinates = self.precision.startswith("float32")
        # Always an explicit bool: orb-models compiles when it is left None.
        self.compile_model = resolve_compile(
            compile_model,
            backend="orb",
            device=self.device_str,
            analytical_hessian=(self.hessian_calc_mode == "Analytical"),
        )

        if not _is_conservative_orb_model(self.model_name):
            raise BackendError(
                f"Only conservative Orb models are supported. Requested '{self.model_name}'."
            )

        self._loader = self._resolve_loader(self.model_name)
        self._model_obj, self._adapter = self._load_model()
        _require_conservative_regressor(self._model_obj, self.model_name)
        if self.precision == "float32-highest":
            warnings.filterwarnings("ignore", message=_TF32_HINT, category=UserWarning)
        self._ase_calc = self._build_ase_calculator()

    def _resolve_loader(self, model_name: str):
        if not _is_conservative_orb_model(model_name):
            raise BackendError(f"Only conservative Orb models are supported. Requested '{model_name}'.")

        if hasattr(self._pretrained, "ORB_PRETRAINED_MODELS"):
            model_map = getattr(self._pretrained, "ORB_PRETRAINED_MODELS")
            cands = [model_name, model_name.replace("_", "-"), model_name.replace("-", "_")]
            cands.extend([x.lower() for x in cands])
            for cand in cands:
                if cand in model_map:
                    return model_map[cand]
            lower_map = {str(k).lower(): v for k, v in model_map.items()}
            for cand in cands:
                if str(cand).lower() in lower_map:
                    return lower_map[str(cand).lower()]

        for cand in (model_name, model_name.replace("-", "_"), model_name.lower().replace("-", "_")):
            if hasattr(self._pretrained, cand):
                return getattr(self._pretrained, cand)

        if str(model_name).replace("_", "-").lower().startswith("orbmol-v2"):
            raise BackendError(
                "orbmol-v2 needs orb-models >= 0.7.0 (Python 3.12 or newer); "
                "--backend-model orb_v3_conservative_omol selects OrbMol-v1."
            )
        raise BackendError(f"Unknown Orb model '{model_name}'.")

    def _load_model(self):
        # Only the `compile` kwarg is probed-and-dropped (older orb-models lack
        # it). `precision` is NEVER dropped: a loader that fails WITH precision
        # must raise, not silently retry at orb-models' default precision — a
        # discarded precision= is exactly the silent numerical change the unified
        # --precision flag exists to prevent.
        bases = [
            {"device": self.device_str, "precision": self.precision, "compile": self.compile_model},
            {"device": self.device_str, "precision": self.precision},
        ]
        local = _orb_local_weights(self._loader)
        last_exc = None
        for attempt, kwargs in enumerate(bases):
            try:
                with warnings.catch_warnings():
                    # orb-models announces the global float64 default and
                    # suggests `precision='float32-high'`. Both describe exactly
                    # the precision this backend selects on purpose (TF32 matmul
                    # noise inflates finite-difference Hessians into spurious
                    # imaginary modes - see ORB_BACKEND_DEFAULTS), so they are
                    # noise for our users rather than a signal. Everything else
                    # orb-models warns about still reaches the log.
                    warnings.filterwarnings(
                        "ignore",
                        message=r"Setting global torch default dtype",
                        category=UserWarning,
                    )
                    warnings.filterwarnings(
                        "ignore",
                        message=r"Consider passing 'precision=float32-high'",
                        category=UserWarning,
                    )
                    out = self._loader(**kwargs, **local)
            except Exception as exc:
                if not isinstance(exc, TypeError):
                    raise BackendError(f"Failed to load Orb model '{self.model_name}': {exc}") from exc
                last_exc = exc
                continue
            # The second base drops `compile`. Loading through it means
            # `compile_model: true` was requested and silently not honoured.
            if attempt and self.compile_model:
                click.echo(
                    "[orb] WARNING: this orb-models build does not accept "
                    "`compile`; the model runs uncompiled despite "
                    f"calc.compile_model=true ({last_exc}).",
                    err=True,
                )
            if isinstance(out, tuple) and len(out) >= 2:
                return out[0], out[1]
            return out, None
        raise BackendError(f"Failed to load Orb model '{self.model_name}': {last_exc}")

    def _build_ase_calculator(self):
        def _try_construct(cls):
            arg_combos = []
            if self._adapter is not None:
                arg_combos.append(((self._model_obj, self._adapter), {"device": self.device_str}))
                arg_combos.append(((self._model_obj, self._adapter), {}))
            arg_combos.append(((self._model_obj,), {"device": self.device_str}))
            arg_combos.append(((self._model_obj,), {}))
            for args, kw in arg_combos:
                try:
                    return cls(*args, **kw)
                except TypeError:
                    continue
            return None

        try:
            from orb_models.forcefield.inference.calculator import ORBCalculator
            calc = _try_construct(ORBCalculator)
            if calc is not None:
                return calc
        except ImportError:
            pass

        try:
            from orb_models.forcefield.calculator import ORBCalculator
            calc = _try_construct(ORBCalculator)
            if calc is not None:
                return calc
        except ImportError:
            pass

        raise BackendError("Failed to build ORBCalculator.")

    def _fd_batch_fixed_size(self) -> bool:
        return bool(self.compile_model)

    def _fd_force_batch(self, elem) -> Optional[ForceBatch]:
        from ase import Atoms

        predict = orb_force_batch(self._ase_calc, self._model_obj)
        if predict is None:
            return None

        def forces(geometries):
            atoms_list = [
                Atoms(list(elem), positions=coords, info={"charge": int(self.charge), "spin": int(self.mult)})
                for coords in geometries
            ]
            return predict(atoms_list)

        return forces

    def _compute_energy_forces_ev(self, elem, coord_ang):
        from ase import Atoms

        atoms = Atoms(symbols=list(elem), positions=np.asarray(coord_ang, dtype=np.float64))
        atoms.info["charge"] = int(self.charge)
        atoms.info["spin"] = int(self.mult)
        atoms.calc = self._ase_calc

        energy = float(atoms.get_potential_energy())
        forces = np.asarray(atoms.get_forces(), dtype=np.float64)
        return energy, forces


    def _supports_analytical_hessian(self) -> bool:
        return True

    def _compute_analytical_hessian_ev(self, elem, coord_ang):
        """Compute the Hessian in eV/Å² on the active device.

        Uses ``torch.autograd.functional.hessian`` directly on a closure
        that builds a fresh Orb graph and runs ``model.predict``.  The
        model is temporarily switched to ``train(True)`` so that
        ``compute_gradient_forces_and_stress`` uses ``create_graph=True``
        and the autograd tape is retained for the second backward pass.

        Requires a conservative Orb model (enforced in ``__init__``). The
        aot_autograd donated-buffer optimization that blocks double backward
        is switched off for the duration of the Hessian (see below).

        Returns a detached torch tensor of shape ``(3N, 3N)`` on the
        model device; the base dispatcher applies unit conversion,
        active-DOF trimming, and the ``out_hess_torch`` decision.
        """
        from ase import Atoms

        torch = self._torch
        n_atoms = len(elem)

        atoms = Atoms(
            symbols=list(elem),
            positions=np.asarray(coord_ang, dtype=np.float64),
        )
        atoms.info["charge"] = int(self.charge)
        atoms.info["spin"] = int(self.mult)

        if not hasattr(self._model_obj, "predict"):
            raise BackendError(
                "Orb analytical Hessian requires a model object exposing predict()."
            )

        # ``atomic_system`` exists only in newer orb_models releases. The local
        # import keeps older adapters usable and converts absence to BackendError.
        if self._adapter is not None and hasattr(self._adapter, "from_ase_atoms"):
            base_graph = self._adapter.from_ase_atoms(
                atoms=atoms, device=self.device_str
            )
        else:
            try:
                from orb_models.forcefield import atomic_system  # type: ignore
            except ImportError as exc:
                raise BackendError(
                    "Orb analytical Hessian: could not import "
                    f"orb_models.forcefield.atomic_system: {exc}"
                ) from exc
            base_graph = atomic_system.ase_atoms_to_atom_graphs(
                atoms,
                getattr(self._model_obj, "system_config", None),
                device=self.device_str,
            )

        if not hasattr(base_graph, "node_features") or \
                "positions" not in base_graph.node_features:
            raise BackendError(
                "Unexpected Orb graph format: node_features['positions'] missing."
            )

        flat0 = (
            base_graph.node_features["positions"]
            .detach()
            .clone()
            .reshape(-1)
            .to(self.device_str)
        )

        def energy_fn(flat_pos):
            base_graph.node_features["positions"] = flat_pos.view(n_atoms, 3)
            out = self._model_obj.predict(base_graph)
            if isinstance(out, dict):
                for key in ("energy", "free_energy", "total_energy", "E"):
                    if key in out:
                        out = out[key]
                        break
                else:
                    raise BackendError(
                        f"Orb predict() output has no energy key; got {sorted(out)!r}."
                    )
            energy = out.reshape(-1)[0]
            if not energy.requires_grad:
                raise RuntimeError(
                    "The predicted energy has no autograd graph. "
                    "Retry with --hessian-calc-mode FiniteDifference."
                )
            return energy

        # Disable aot_autograd's donated-buffer optimization for the duration of
        # the Hessian's double backward. Orb's conservative model enables it, and
        # it frees intermediate buffers after the FIRST backward — the second
        # backward (for the Hessian) then raises "non-empty donated buffers
        # requires create_graph=False and retain_graph=False". It fires at every
        # precision, including float64, so force it off here. Restored in the
        # finally block.
        _prev_donated = None
        try:
            _prev_donated = torch._functorch.config.donated_buffer
            torch._functorch.config.donated_buffer = False
        except Exception:
            _prev_donated = None

        state = _prepare_model_for_autograd_hessian(self._model_obj, torch)
        try:
            H = _autograd_hessian_with_mutation_guard(
                torch, energy_fn, flat0, getattr(self, "freeze_atoms", ()),
            )
        except (torch.cuda.OutOfMemoryError, RuntimeError) as exc:
            msg = str(exc).lower()
            if "out of memory" in msg and "cuda" in msg:
                raise BackendError(
                    "Orb analytical Hessian failed due to CUDA out-of-memory. "
                    "Retry with --hessian-calc-mode FiniteDifference."
                ) from exc
            raise BackendError(f"Orb analytical Hessian failed: {exc}") from exc
        finally:
            _restore_model_after_autograd_hessian(self._model_obj, state)
            if _prev_donated is not None:
                # Best-effort restore of the process-global functorch flag toggled
                # above; non-fatal (Hessian already computed) so it must not mask
                # the result. Narrowed to AttributeError (torch without this knob).
                try:
                    torch._functorch.config.donated_buffer = _prev_donated
                except AttributeError:
                    pass
            if str(self.device_str).startswith("cuda"):
                try:
                    torch.cuda.empty_cache()
                except Exception:
                    pass

        return H.detach().reshape(n_atoms * 3, n_atoms * 3)


class OrbASECalculator:
    """Factory that returns an ORB ASE calculator for DMF."""

    def __new__(
        cls,
        *,
        model: str = DEFAULT_ORB_MODEL,
        device: str = "auto",
        precision: str = "float64",
        compile_model: CompileRequest = False,
    ):
        calc = OrbCalculator(
            model=model, device=device, precision=precision,
            compile_model=compile_model, charge=0, spin=1,
        )
        return calc._ase_calc
