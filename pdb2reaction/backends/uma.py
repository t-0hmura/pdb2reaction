# pdb2reaction/backends/uma.py

"""
UMA (fairchem) backend for pdb2reaction.

Provides ``UMACalculator`` (PySisyphus-compatible) and ``UMAASECalculator``
(ASE-compatible, for DMF path optimization).
"""

from __future__ import annotations

import importlib.util
import time
import warnings
from contextlib import contextmanager
from dataclasses import dataclass
from functools import partial
from pathlib import Path
from typing import Any, Dict, Optional, Sequence

import click
from pdb2reaction.core.output import emit
import numpy as np
import torch
import torch.nn as nn
from ase import Atoms

from fairchem.core import pretrained_mlip, FAIRChemCalculator
from fairchem.core.datasets.atomic_data import AtomicData
from fairchem.core.datasets import data_list_collater

# Optional: only needed when workers > 1
try:
    from fairchem.core.units.mlip_unit.predict import ParallelMLIPPredictUnit
except Exception:
    ParallelMLIPPredictUnit = None

# Needed only for PDB2REACTION_MODEL_DIR; _uma_serial_predictor reports its absence.
try:
    from fairchem.core.units.mlip_unit import load_predict_unit
except ImportError:
    load_predict_unit = None

# Every UMA route passes explicit InferenceSettings built from fields
# (_uma_inference_settings) instead of a preset name: fairchem-core 2.24 turned
# its named default into a TF32 mode, so relying on it changed the numerics of
# fp32 runs with the installed fairchem release.
try:
    from fairchem.core.units.mlip_unit.api.inference import InferenceSettings as _UMAInferenceSettings
except Exception:
    _UMAInferenceSettings = None

from pysisyphus.constants import BOHR2ANG, ANG2BOHR, AU2EV

from .base import MLIPCalculator, BackendError, _autograd_active_hessian, normalize_hessian_calc_mode
from pdb2reaction.backends._fd_batch import (
    batched_fd_columns, batching_allowed, deterministic_batch_budget,
)
from pdb2reaction.backends.model_dir import use_local_weights
from pdb2reaction.core.compile_policy import CompileRequest, resolve_compile
from pdb2reaction.core.defaults import DEFAULT_UMA_MODEL


# Strict deterministic-mode setup for UMA is opt-in (default no-op).
# It lives in `pdb2reaction.backends._determinism` and is enabled via the
# `--deterministic` CLI flag or `PDB2REACTION_STRICT_DETERMINISTIC=1`; the
# backend factory and the CLI option callback drive it.
# Precision controls numerical accuracy but does not guarantee determinism.
# Strict same-stack repeatability is opt-in and must be verified with the
# end-to-end two-run smoke gate on the installed software/hardware stack.


# ---- Unit conversion constants ----
EV2AU = 1.0 / AU2EV
F_EVAA_2_AU = EV2AU / ANG2BOHR
H_EVAA_2_AU = EV2AU / ANG2BOHR / ANG2BOHR


UMA_PRECISIONS = ("tf32", "fp32", "fp64")

# torch.compile's hint that TF32 tensor cores are available but unused. fp32
# leaves TF32 off on purpose (see _uma_inference_settings), so the hint is noise.
_TF32_HINT = r"TensorFloat32 tensor cores for float32 matrix multiplication available but not enabled"


def _check_uma_precision(precision: Any) -> str:
    value = str(precision or "fp32").lower()
    if value not in UMA_PRECISIONS:
        raise BackendError(
            f"UMA precision must be 'tf32', 'fp32' or 'fp64', got {precision!r}"
        )
    if _UMAInferenceSettings is None:
        raise BackendError(
            "UMA requires fairchem-core's InferenceSettings; install fairchem-core>=2.22."
        )
    return value


_UMA_SET_FIELDS = frozenset({
    "predict_untrained_forces",
    "predict_untrained_stress",
    "predict_untrained_hessian",
})


def _normalize_uma_inference_settings_overrides(
    overrides: Optional[Dict[str, Any]],
) -> Dict[str, Any]:
    """Validate and normalize user YAML overrides for FAIR-Chem InferenceSettings."""
    if overrides is None:
        return {}
    if not isinstance(overrides, dict):
        raise BackendError(
            "calc.uma_inference_settings must be a mapping of FAIR-Chem "
            f"InferenceSettings fields, got {type(overrides).__name__}."
        )
    fields = getattr(_UMAInferenceSettings, "__dataclass_fields__", None)
    if fields:
        unknown = sorted(set(overrides) - set(fields))
        if unknown:
            valid = ", ".join(sorted(fields))
            raise BackendError(
                f"Unknown FAIR-Chem InferenceSettings field(s) in "
                f"calc.uma_inference_settings: {', '.join(unknown)}. "
                f"Valid fields: {valid}."
            )
    normalized: Dict[str, Any] = {}
    for key, value in overrides.items():
        if key in _UMA_SET_FIELDS and isinstance(value, (list, tuple, set, frozenset)):
            normalized[key] = set(value)
        else:
            normalized[key] = value
    return normalized


def _normalize_uma_predictor_overrides(
    overrides: Optional[Dict[str, Any]],
) -> Optional[Dict[str, Any]]:
    """Validate optional FAIR-Chem predictor config overrides (Hydra dict)."""
    if overrides is None:
        return None
    if not isinstance(overrides, dict):
        raise BackendError(
            "calc.uma_overrides must be a mapping of FAIR-Chem predictor overrides, "
            f"got {type(overrides).__name__}."
        )
    return dict(overrides)


def _uma_inference_settings(
    precision: str,
    *,
    analytical_hessian: bool,
    parallel: bool,
    compile_model: bool = False,
    uma_inference_settings: Optional[Dict[str, Any]] = None,
):
    """Explicit FAIR-Chem InferenceSettings for a UMA precision token.

    Every route except the analytical Hessian runs the merged-MOLE fast path
    that fairchem-core 2.22/2.23 used as its default (2.24 names it
    "high-precision"), compiled only when ``compile_model`` is set:

    - ``fp64``: the fast path with float64 base precision.
    - ``fp32``: the fast path in IEEE FP32 (``tf32=False``).
    - ``tf32``: the fast path with TF32 matmul, and UMA Nitro where the
      installed fairchem-core has it (2.24+, single worker; FAIR-Chem falls back
      to the TF32 fast path for checkpoints Nitro cannot serve). Nitro does not
      use torch.compile, so ``--compile`` is ignored on the Nitro route.

    The analytical Hessian needs a double backward that the compiled model does
    not support, so that route keeps FAIR-Chem's defaults, uncompiled, at every
    precision. Any key in ``uma_inference_settings`` overrides the corresponding
    FAIR-Chem ``InferenceSettings`` field.
    """
    if _UMAInferenceSettings is None:
        raise BackendError(
            "UMA requires fairchem.core.units.mlip_unit.api.inference.InferenceSettings."
        )
    user_overrides = _normalize_uma_inference_settings_overrides(uma_inference_settings)
    tf32 = precision == "tf32"
    if analytical_hessian:
        kwargs: Dict[str, Any] = dict(
            tf32=tf32,
            compile=False,
            base_precision_dtype="float64" if precision == "fp64" else "float32",
        )
        kwargs.update(user_overrides)
        return _UMAInferenceSettings(**kwargs)
    kwargs = dict(
        tf32=tf32,
        activation_checkpointing=False,
        merge_mole=True,
        compile=bool(compile_model),
        external_graph_gen=False,
        internal_graph_gen_version=2,
    )
    if precision == "fp64":
        kwargs["base_precision_dtype"] = "float64"
    if tf32 and not parallel and "nitro" in getattr(_UMAInferenceSettings, "__dataclass_fields__", {}):
        kwargs["nitro"] = True
        kwargs["compile"] = False
    kwargs.update(user_overrides)
    return _UMAInferenceSettings(**kwargs)


def _uma_registry_entry(model: str) -> Any:
    """FAIR-Chem's registry entry for a UMA model name, or None."""
    registry = getattr(getattr(pretrained_mlip, "_MODEL_CKPTS", None), "checkpoints", {})
    return registry.get(model) if hasattr(registry, "get") else None


_UMA_REFERENCE_TYPES = ("atom_refs", "form_elem_refs")


@dataclass(frozen=True)
class _LocalUMACheckpoint:
    """A UMA checkpoint found in PDB2REACTION_MODEL_DIR and its reference energies.

    Each reference is the whole YAML file, as FAIR-Chem's
    ``get_reference_energies`` returns it, or None when the model ships none
    or the file is not beside the checkpoint.
    """

    path: str
    atom_refs: Optional[Dict[str, Any]] = None
    form_elem_refs: Optional[Dict[str, Any]] = None


def _load_local_reference(path: Path, reference_type: str) -> Dict[str, Any]:
    import yaml

    try:
        with path.open(encoding="utf-8") as handle:
            data = yaml.safe_load(handle)
    except (OSError, yaml.YAMLError) as exc:
        raise ValueError(
            f"Cannot read the UMA reference energies {path}: {exc}. "
            "Replace the file with the one from the Hugging Face repository, or remove it."
        ) from exc
    if not isinstance(data, dict) or (reference_type == "form_elem_refs" and "refs" not in data):
        raise ValueError(
            f"{path} is not a FAIR-Chem {reference_type} file. Replace it with the "
            "one from the Hugging Face repository, or remove it."
        )
    return data


def _local_uma_checkpoint(model: str) -> Optional[_LocalUMACheckpoint]:
    """The checkpoint of ``model`` in PDB2REACTION_MODEL_DIR, or None.

    The file name is the one FAIR-Chem downloads. Reference energies are read
    from where the Hugging Face repository keeps them beside ``checkpoints/``
    (``references/`` next to the checkpoint); a missing file is reported and
    left out, which matters only for a single-atom system.
    """
    entry = _uma_registry_entry(model)
    checkpoint = use_local_weights("uma", getattr(entry, "filename", None))
    if checkpoint is None:
        return None
    references: Dict[str, Optional[Dict[str, Any]]] = {}
    missing = []
    for reference_type in _UMA_REFERENCE_TYPES:
        spec = getattr(entry, reference_type, None)
        references[reference_type] = None
        if not spec:
            continue
        path = checkpoint.parent / (spec.get("subfolder") or "") / spec["filename"]
        if path.is_file():
            references[reference_type] = _load_local_reference(path, reference_type)
        else:
            missing.append(str(path))
    if missing:
        warnings.warn(
            f"UMA model {model!r} is loaded from {checkpoint} without its reference "
            f"energies ({', '.join(missing)} not found); only a single-atom system "
            "needs them.",
            UserWarning,
            stacklevel=2,
        )
    return _LocalUMACheckpoint(str(checkpoint), **references)


def _uma_serial_predictor(
    model: str, *, device: str, settings: Any, overrides: Optional[Dict[str, Any]] = None
) -> Any:
    """The in-process UMA predictor (workers=1), from PDB2REACTION_MODEL_DIR when
    the checkpoint is there and from FAIR-Chem's download otherwise."""
    extra = {"overrides": overrides} if overrides is not None else {}
    local = _local_uma_checkpoint(model)
    if local is None:
        return pretrained_mlip.get_predict_unit(
            model, device=device, workers=1, inference_settings=settings, **extra
        )
    if load_predict_unit is None:
        raise ImportError(
            "The installed fairchem-core has no fairchem.core.units.mlip_unit."
            "load_predict_unit, which loading UMA weights from PDB2REACTION_MODEL_DIR needs. "
            "Reinstall fairchem-core, or unset PDB2REACTION_MODEL_DIR to use the download."
        )
    # FAIR-Chem's get_predict_unit passes the "refs" entry of form_elem_refs.
    form_elem_refs = local.form_elem_refs
    return load_predict_unit(
        local.path,
        inference_settings=settings,
        device=device,
        atom_refs=local.atom_refs,
        form_elem_refs=None if form_elem_refs is None else form_elem_refs["refs"],
        **extra,
    )


def _uma_parallel_predictor(
    model: str,
    *,
    device: str,
    settings: Any,
    workers: int,
    workers_per_node: int,
    overrides: Optional[Dict[str, Any]] = None,
) -> Any:
    """The Ray-backed UMA predictor (workers > 1), from PDB2REACTION_MODEL_DIR when
    the checkpoint is there and from FAIR-Chem's download otherwise."""
    extra = {"overrides": overrides} if overrides is not None else {}
    local = _local_uma_checkpoint(model)
    if local is None:
        path = pretrained_mlip.pretrained_checkpoint_path_from_name(model)
        atom_refs = _uma_reference_energies(model, "atom_refs")
        form_elem_refs = _uma_reference_energies(model, "form_elem_refs")
    else:
        path, atom_refs, form_elem_refs = local.path, local.atom_refs, local.form_elem_refs
    return ParallelMLIPPredictUnit(
        inference_model_path=str(path),
        device=device,
        inference_settings=settings,
        atom_refs=atom_refs,
        form_elem_refs=form_elem_refs,
        num_workers=workers,
        num_workers_per_node=workers_per_node,
        **extra,
    )


def _uma_reference_energies(model: str, reference_type: str):
    """Reference energies for the parallel predictor, or None when the
    checkpoint ships none (e.g. uma-s-1p2p1-ft-d4rev), as FAIR-Chem's own
    loader does."""
    entry = _uma_registry_entry(model)
    if entry is not None and getattr(entry, reference_type, None) is None:
        return None
    return pretrained_mlip.get_reference_energies(model, reference_type=reference_type)


def _verify_uma_precision(
    predictor: Any, precision: str, *, expected_tf32: Optional[bool] = None
) -> None:
    """Fail if the loaded predictor does not run the requested matmul mode."""
    settings = getattr(predictor, "inference_settings", None)
    if settings is None:
        return
    loaded = bool(getattr(settings, "tf32", False))
    target_tf32 = (precision == "tf32") if expected_tf32 is None else bool(expected_tf32)
    if loaded != target_tf32:
        raise BackendError(
            f"UMA was loaded with tf32={loaded}, but --precision {precision} was "
            "requested; the run would not have the requested precision."
        )
    if precision == "fp32" and not target_tf32:
        warnings.filterwarnings("ignore", message=_TF32_HINT, category=UserWarning)


def _positive_worker_count(value: Any, name: str) -> int:
    """Return a positive integer worker count."""
    if value is None:
        return 1
    if isinstance(value, bool):
        raise BackendError(f"{name} must be a positive integer, got {value!r}.")
    try:
        count = int(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise BackendError(f"{name} must be a positive integer, got {value!r}.") from exc
    try:
        if float(value) != count:
            raise BackendError(f"{name} must be a positive integer, got {value!r}.")
    except (TypeError, ValueError, OverflowError) as exc:
        raise BackendError(f"{name} must be a positive integer, got {value!r}.") from exc
    if count < 1:
        raise BackendError(f"{name} must be a positive integer, got {value!r}.")
    return count


@contextmanager
def _uma_analytical_head_scope(model):
    """Enable UMA's EFS derivative graph without training its backbone."""
    inner = getattr(model, "module", model)
    try:
        head = inner.output_heads["energyandforcehead"].head
        backbone = inner.backbone
    except (AttributeError, KeyError, TypeError) as exc:
        raise RuntimeError(
            "UMA analytical Hessian requires the energyandforcehead EFS head; "
            "use FiniteDifference with this unsupported model layout."
        ) from exc
    modules = list(model.modules())
    if (
        not isinstance(head, nn.Module)
        or not isinstance(backbone, nn.Module)
        or not any(head is module for module in modules)
        or any(head is module for module in backbone.modules())
        or head is model
        or head is inner
    ):
        raise RuntimeError("UMA analytical Hessian requires a separate EFS head.")

    module_flags = [(module, module.training) for module in modules]
    parameter_flags = [(parameter, parameter.requires_grad) for parameter in model.parameters()]
    dropout_types = (
        nn.Dropout, nn.Dropout1d, nn.Dropout2d, nn.Dropout3d,
        nn.AlphaDropout, nn.FeatureAlphaDropout,
    )
    dropout_flags = [
        (module, module.p) for module in head.modules()
        if isinstance(module, dropout_types)
    ]
    try:
        for parameter, _ in parameter_flags:
            parameter.requires_grad_(False)
        # Keep the backbone in eval mode to disable composition dropout.
        model.eval()
        # FAIR-Chem 2.26+ detaches conservative predictions in wrapper eval mode.
        model.training = True
        head.train(True)
        for module, _ in dropout_flags:
            module.p = 0.0
            module.training = False
        yield
    finally:
        for module, probability in dropout_flags:
            module.p = probability
        # Recursive train()/eval() would overwrite saved mixed child states.
        for module, training in module_flags:
            module.training = training
        for parameter, requires_grad in parameter_flags:
            parameter.requires_grad_(requires_grad)


class UMAcore:
    """Thin wrapper around fairchem-UMA predict_unit.

    If ``workers > 1``, uses ``ParallelMLIPPredictUnit`` which does not
    expose ``predictor.model``.  Analytical Hessians are unavailable in
    that mode.
    """

    def __init__(
        self,
        elem: Sequence[str],
        *,
        charge: int = 0,
        spin: int = 1,
        model: str = DEFAULT_UMA_MODEL,
        task_name: str = "omol",
        device: str = "auto",
        workers: int = 1,
        workers_per_node: int = 1,
        precision: str = "fp32",
        analytical_hessian: bool = False,
        compile_model: bool = False,
        uma_inference_settings: Optional[Dict[str, Any]] = None,
        uma_overrides: Optional[Dict[str, Any]] = None,
    ):
        if device == "auto":
            device = "cuda" if torch.cuda.is_available() else "cpu"
        self.device_str = device
        self.device = torch.device(device)

        self.workers = _positive_worker_count(workers, "workers")
        self.workers_per_node = _positive_worker_count(
            workers_per_node, "workers_per_node"
        )
        self.parallel_predict = self.workers > 1

        # fp32 (IEEE) is the established baseline; fp64 enables full-precision
        # base inference and can change TSopt + Hessian numerics non-trivially;
        # tf32 trades matmul precision for speed (opt-in only).
        self.precision = _check_uma_precision(precision)
        predictor_overrides = _normalize_uma_predictor_overrides(uma_overrides)
        uma_settings = _uma_inference_settings(
            self.precision,
            analytical_hessian=analytical_hessian,
            parallel=self.parallel_predict,
            compile_model=compile_model,
            uma_inference_settings=uma_inference_settings,
        )

        self._AtomicData = AtomicData
        self._collater = data_list_collater

        if self.parallel_predict:
            # fairchem-core >= 2.23 imports ParallelMLIPPredictUnit without Ray.
            if ParallelMLIPPredictUnit is None or importlib.util.find_spec("ray") is None:
                raise ImportError(
                    "--uma-workers 2 or more needs fairchem's parallel predictor and Ray; "
                    'install them with `pip install "fairchem-core[ray]"`.'
                )
            self.predict = _uma_parallel_predictor(
                model,
                device=self.device_str,
                settings=uma_settings,
                workers=self.workers,
                workers_per_node=self.workers_per_node,
                overrides=predictor_overrides,
            )
        else:
            self.predict = _uma_serial_predictor(
                model,
                device=self.device_str,
                settings=uma_settings,
                overrides=predictor_overrides,
            )
        _verify_uma_precision(
            self.predict,
            self.precision,
            expected_tf32=bool(getattr(uma_settings, "tf32", self.precision == "tf32")),
        )

        self.has_torch_model = hasattr(self.predict, "model") and isinstance(
            getattr(self.predict, "model", None), nn.Module
        )
        if self.has_torch_model:
            self.predict.model.eval()
            for m in self.predict.model.modules():
                if isinstance(m, nn.Dropout):
                    m.p = 0.0

        self.elem = [e.capitalize() for e in elem]
        self.charge = charge
        self.spin = spin
        self.task_name = task_name

    @property
    def compiled(self) -> bool:
        """Whether predictions run through torch.compile (FAIR-Chem may fall back)."""
        settings = getattr(self.predict, "inference_settings", None)
        return bool(getattr(settings, "compile", False)) and not bool(getattr(settings, "nitro", False))

    def _model_backbone(self):
        if not self.has_torch_model:
            return None
        mdl = self.predict.model
        mod = getattr(mdl, "module", mdl)
        return getattr(mod, "backbone", None)

    def _atomic_data(self, atoms: Atoms):
        backbone = self._model_backbone()
        max_neigh = getattr(backbone, "max_neighbors", None) if backbone is not None else None
        radius = getattr(backbone, "cutoff", None) if backbone is not None else None
        if radius is None:
            radius = 6.0

        atoms.info.update({"charge": self.charge, "spin": self.spin if self.task_name == "omol" else 0})
        # When the inference path uses fp64, hand AtomicData the matching
        # target dtype so it does not down-cast positions to fp32 only to be
        # re-upcasted (and emit the fairchem `Upcasting atomic coordinates`
        # WARNING on every call). fp32 path keeps fairchem's default.
        target_dtype = torch.float64 if self.precision == "fp64" else torch.float32
        # `r_data_keys=["spin", "charge"]` is REQUIRED: fairchem's AtomicData.from_ase
        # only reads charge/spin from atoms.info when the key is listed here — otherwise
        # it silently defaults BOTH to 0 (see fairchem AtomicData.from_ase). Older
        # fairchem read atoms.info unconditionally; a fairchem version bump gated it on
        # r_data_keys, so omitting this makes the whole pysisyphus path run at
        # charge=0/spin=0 regardless of the user-requested charge. The ASE/DMF path
        # (FAIRChemCalculator) already passes r_data_keys, which is why only this
        # (pysisyphus) path was affected.
        data = self._AtomicData.from_ase(
            atoms,
            max_neigh=max_neigh,
            radius=radius,
            r_edges=False,
            target_dtype=target_dtype,
            r_data_keys=["spin", "charge"],
        )
        data.dataset = self.task_name
        return data

    def _ase_to_batch(self, atoms: Atoms):
        # FAIR-Chem owns the device transfer. Since 2.22 its first prediction
        # prepares the still-CPU model from this batch before moving both to
        # the execution device.
        # First-call mismatch analysis: https://github.com/t-0hmura/pdb2reaction/pull/298
        return self._collater([self._atomic_data(atoms)], otf_graph=True)

    def _forces_batch(self, geometries: list[np.ndarray]) -> torch.Tensor:
        data = [self._atomic_data(Atoms(self.elem, positions=coords)) for coords in geometries]
        batch = self._collater(data, otf_graph=True)
        return self.predict.predict(batch)["forces"].detach()

    def compute(
        self,
        coord_ang: np.ndarray,
        *,
        forces: bool = False,
        hessian: bool = False,
        freeze_atoms=(),
    ) -> Dict[str, Any]:
        atoms = Atoms(self.elem, positions=coord_ang)
        batch = self._ase_to_batch(atoms)

        if self.parallel_predict or (not self.has_torch_model):
            if hessian:
                raise RuntimeError(
                    "Analytical Hessian is not available when predictor workers > 1 "
                    "or when predictor.model is not exposed. Use FiniteDifference Hessian."
                )
            res = self.predict.predict(batch)
            energy = float(res["energy"].squeeze().detach().item())
            forces_np = res["forces"].detach().cpu().numpy() if forces else None
            return {"energy": energy, "forces": forces_np, "hessian": None}

        batch.pos.requires_grad_(True)
        res = self.predict.predict(batch)
        energy = float(res["energy"].squeeze().detach().item())
        forces_np = res["forces"].detach().cpu().numpy() if (forces or hessian) else None

        if hessian:
            try:
                with _uma_analytical_head_scope(self.predict.model):
                    def e_fn(flat):
                        batch.pos = flat.view(-1, 3)
                        energy = self.predict.predict(batch)["energy"].squeeze()
                        if not energy.requires_grad:
                            raise RuntimeError(
                                "UMA analytical Hessian requires an energy with an autograd graph. "
                                "Use --hessian-calc-mode FiniteDifference."
                            )
                        return energy

                    H = _autograd_active_hessian(e_fn, batch.pos.view(-1), freeze_atoms)
                    H = H.view(len(atoms), 3, len(atoms), 3).to(self.device).detach()
            finally:
                if self.device.type == "cuda":
                    torch.cuda.empty_cache()
        else:
            H = None

        return {"energy": energy, "forces": forces_np, "hessian": H}

    def forces_tensor(self, coord_ang: np.ndarray) -> torch.Tensor:
        """Return device-native forces (eV/Ang) for the FD Hessian assembler.

        Returns the force tensor on the model's execution device, skipping the
        ``.cpu().numpy()`` round-trip and the scalar energy ``.item()`` sync that
        ``compute()`` performs for each displacement. Only valid on the native
        torch-model path (``has_torch_model and not parallel_predict``); other
        providers must use ``compute()``. The returned values are the same tensor
        ``compute()`` would convert to NumPy, so the assembled central-difference
        Hessian is bit-identical to the NumPy round-trip path.
        """
        atoms = Atoms(self.elem, positions=coord_ang)
        batch = self._ase_to_batch(atoms)
        res = self.predict.predict(batch)
        return res["forces"].detach()


class UMACalculator(MLIPCalculator):
    """UMA (fairchem) backend.

    Extends ``MLIPCalculator`` with UMA-specific features:
    multi-worker inference and VRAM logging. Analytical Hessian
    (autograd) is also available on the other backends.
    """

    def __init__(
        self,
        *,
        model: str = DEFAULT_UMA_MODEL,
        task_name: str = "omol",
        workers: int = 1,
        workers_per_node: int = 1,
        precision: str = "fp32",
        compile_model: CompileRequest = False,
        uma_inference_settings: Optional[Dict[str, Any]] = None,
        uma_overrides: Optional[Dict[str, Any]] = None,
        out_hess_torch: bool = True,
        print_vram: bool = True,
        # Base class parameters
        charge: int = 0,
        spin: int = 1,
        device: str = "auto",
        freeze_atoms: Optional[Sequence[int]] = None,
        hessian_calc_mode: str = "FiniteDifference",
        return_partial_hessian: bool = True,
        hessian_double: bool = True,
        print_timing: bool = True,
        **kwargs,
    ):
        mode = normalize_hessian_calc_mode(hessian_calc_mode)
        worker_count = _positive_worker_count(workers, "workers")
        worker_count_per_node = _positive_worker_count(
            workers_per_node, "workers_per_node"
        )
        if worker_count > 1 and mode == "Analytical":
            raise BackendError(
                "Analytical Hessian cannot be combined with UMA workers>1: "
                "the parallel predictor exposes no autograd model. Use workers=1 "
                "or select hessian_calc_mode='FiniteDifference'."
            )
        super().__init__(
            charge=charge,
            spin=spin,
            device=device,
            freeze_atoms=freeze_atoms,
            hessian_calc_mode=mode,
            return_partial_hessian=return_partial_hessian,
            hessian_double=hessian_double,
            print_timing=print_timing,
            **kwargs,
        )
        compile_on = resolve_compile(
            compile_model,
            backend="uma",
            device=device,
            analytical_hessian=(mode == "Analytical"),
            uma_tf32_single_worker=(str(precision).lower() == "tf32" and worker_count == 1),
        )
        self._core: Optional[UMAcore] = None
        self._core_kw = dict(
            charge=charge,
            spin=spin,
            model=model,
            task_name=task_name,
            device=device,
            workers=worker_count,
            workers_per_node=worker_count_per_node,
            precision=precision,
            analytical_hessian=(mode == "Analytical"),
            compile_model=compile_on,
            uma_inference_settings=uma_inference_settings,
            uma_overrides=uma_overrides,
        )
        self.out_hess_torch = out_hess_torch
        self.print_vram = bool(print_vram)

    def _ensure_core(self, elem: Sequence[str]):
        normalized = [symbol.capitalize() for symbol in elem]
        if self._core is None or self._core.elem != normalized:
            self._core = UMAcore(elem, **self._core_kw)

    def _supports_analytical_hessian(self) -> bool:
        return True  # Analytical path available only when workers == 1 and predictor.model is accessible

    # Subclass hooks are NOT used for UMA; we override get_* directly
    # to retain the GPU FD Hessian and torch-based analytical Hessian.

    def _compute_energy_forces_ev(self, elem, coord_ang):
        self._ensure_core(elem)
        res = self._core.compute(coord_ang, forces=True, hessian=False)
        return res["energy"], res["forces"]

    # Hessian helpers (UMA-specific)

    def _emit_hessian_logs(
        self,
        *,
        core: UMAcore,
        mode_label: str,
        mode_elapsed_s: float,
        total_elapsed_s: float,
        vram_base_alloc: Optional[float] = None,
        vram_base_reserved: Optional[float] = None,
        vram_total: Optional[float] = None,
        pre_probe_peaks: tuple[int, int] = (0, 0),
    ) -> None:
        hessian_vram_summary = ""
        hessian_vram_detail = None
        if self.print_vram and core.device.type == "cuda":
            dev = core.device
            torch.cuda.synchronize(device=dev)
            base_alloc = float(vram_base_alloc or 0.0)
            base_reserved = float(vram_base_reserved or 0.0)
            peak_alloc_abs = max(torch.cuda.max_memory_allocated(device=dev), pre_probe_peaks[0])
            peak_alloc = max(peak_alloc_abs - base_alloc, 0.0) / 1e9
            peak_reserved_abs = float(max(torch.cuda.max_memory_reserved(device=dev), pre_probe_peaks[1]))
            peak_reserved = max(peak_reserved_abs - base_reserved, 0.0) / 1e9
            total_vram = float(vram_total or torch.cuda.get_device_properties(dev).total_memory) / 1e9
            remaining_vram = max((total_vram * 1e9) - peak_reserved_abs, 0.0) / 1e9
            hessian_vram_summary = f", peak VRAM {peak_alloc:.2f} GB"
            hessian_vram_detail = (
                f"[HessianVRAM] total={total_vram:.3f} GB | "
                f"peak_allocated={peak_alloc:.3f} GB | "
                f"peak_reserved={peak_reserved:.3f} GB | "
                f"remaining={remaining_vram:.3f} GB"
            )
        from pdb2reaction.core.utils import verbose_level
        if self.print_timing:
            emit(
                f"[hessian] Completed {mode_label} Hessian: {total_elapsed_s:.2f} s"
                f"{hessian_vram_summary}",
                detail=True,
            )
            if verbose_level() >= 3:
                click.echo(f"[HessianTiming] mode: {mode_label} | elapsed: {mode_elapsed_s:.2f} s")
        if hessian_vram_detail is not None and verbose_level() >= 3:
            click.echo(hessian_vram_detail)

    def _au_hessian(self, H: torch.Tensor):
        """Convert Hessian from eV/Å² to Hartree/Bohr² (torch version)."""
        n = H.size(0)
        H = H.view(n * 3, n * 3)
        if self.hessian_double:
            H = H.to(dtype=torch.float64)
        # Bounded-peak symmetrization (helper writes both triangles).
        from pdb2reaction.core.utils import symmetrize_inplace
        symmetrize_inplace(H)
        H.mul_(H_EVAA_2_AU)
        if self.out_hess_torch:
            return H.detach()
        else:
            # Convert at the public NumPy boundary; the caller releases the GPU tensor.
            return H.detach().cpu().numpy()

    def _apply_analytical_active_trim(self, H: torch.Tensor) -> torch.Tensor:
        """Extract the active-DOF sub-block (n_act×3×n_act×3) when
        ``return_partial_hessian=True``, or zero frozen rows/columns and
        return (n_atoms×3×n_atoms×3) when ``False``."""
        n_atoms = H.size(0)
        if len(self.freeze_atoms) == 0:
            return H
        _, active_dof_idx, frozen_dof_idx = self._active_and_frozen_dof_idx(n_atoms)
        H = H.view(n_atoms * 3, n_atoms * 3)
        if self.return_partial_hessian:
            idx = torch.tensor(active_dof_idx, device=H.device, dtype=torch.long)
            H_sub = H.index_select(0, idx).index_select(1, idx)
            n_act = len(active_dof_idx) // 3
            return H_sub.view(n_act, 3, n_act, 3)
        else:
            if frozen_dof_idx:
                cols = torch.tensor(frozen_dof_idx, device=H.device, dtype=torch.long)
                H.index_fill_(1, cols, 0.0)
                H.index_fill_(0, cols, 0.0)
            return H.view(n_atoms, 3, n_atoms, 3)

    def _build_fd_hessian_gpu(
        self,
        elem: Sequence[str],
        coord_ang: np.ndarray,
        *,
        eps_ang: float = 1.0e-3,
    ) -> Dict[str, Any]:
        """Assemble FD Hessian on GPU (UMA-specific)."""
        self._ensure_core(elem)
        core = self._core
        assert core is not None
        dev = core.device

        n_atoms = len(elem)
        dof = n_atoms * 3
        frozen_set = set(self.freeze_atoms)
        active_atoms = [i for i in range(n_atoms) if i not in frozen_set]
        active_dof_idx = [3 * i + j for i in active_atoms for j in range(3)]

        # On the native torch-model path, read forces directly as a
        # device tensor and assemble each column without a GPU->CPU->GPU
        # round-trip (and without the per-displacement scalar energy sync). The
        # NumPy round-trip is retained for non-native providers.
        native_tensor = getattr(core, "has_torch_model", False) and not getattr(
            core, "parallel_predict", False
        )

        can_batch = (
            native_tensor and batching_allowed(dev)
            and core.precision != "tf32" and n_atoms > 1 and bool(active_dof_idx)
        )
        budget = deterministic_batch_budget(dev) if can_batch else None

        res0 = core.compute(coord_ang, forces=True, hessian=False)
        energy0_eV = res0["energy"]
        F0 = res0["forces"]
        if getattr(core, "precision", "fp64") != "fp64" and active_dof_idx:
            coord_ang = coord_ang - 0.5 * (coord_ang.min(axis=0) + coord_ang.max(axis=0))

        force_dtype = torch.from_numpy(F0).dtype
        hessian_dtype = torch.float64 if self.hessian_double else force_dtype
        n_active = len(active_dof_idx)
        if self.return_partial_hessian and n_active < dof:
            # Compact-from-the-start: rows = active DOFs, cols = full dof.
            # Saves (dof - n_active) * dof * itemsize bytes of GPU VRAM
            # (e.g. ~7 GB at 10k atoms / 200 active). Partial Hessian is
            # preserved as-is (no upper-triangle-only tricks); row-write
            # populates both triangles of the active sub-block symmetrically
            # after the post-loop extract.
            H = torch.zeros((n_active, dof), device=dev, dtype=hessian_dtype)
            _partial_alloc = True
        else:
            H = torch.zeros((dof, dof), device=dev, dtype=hessian_dtype)
            _partial_alloc = False

        coord_plus = coord_ang.copy()
        coord_minus = coord_ang.copy()

        completed = 0
        pre_probe_peaks = (0, 0)
        if can_batch:
            if self.print_vram and dev.type == "cuda":
                pre_probe_peaks = (
                    torch.cuda.max_memory_allocated(dev),
                    torch.cuda.max_memory_reserved(dev),
                )
            for start, completed, columns in batched_fd_columns(
                coord_ang, active_dof_idx, eps_ang, dev, hessian_dtype, core._forces_batch,
                deterministic_budget=budget, fixed_batch=core.compiled,
            ):
                if _partial_alloc:
                    H[start:completed, :] = columns
                else:
                    H[:, active_dof_idx[start:completed]] = columns.T
                del columns

        for i_local, k in enumerate(active_dof_idx[completed:], start=completed):
            a = k // 3
            c = k % 3
            coord_plus[a, c] = coord_ang[a, c] + eps_ang
            coord_minus[a, c] = coord_ang[a, c] - eps_ang
            if native_tensor:
                Fp_t = core.forces_tensor(coord_plus).reshape(-1).to(dev, dtype=hessian_dtype)
                Fm_t = core.forces_tensor(coord_minus).reshape(-1).to(dev, dtype=hessian_dtype)
            else:
                Fp = core.compute(coord_plus, forces=True, hessian=False)["forces"].reshape(-1)
                Fm = core.compute(coord_minus, forces=True, hessian=False)["forces"].reshape(-1)
                Fp_t = torch.from_numpy(Fp).to(dev, dtype=hessian_dtype)
                Fm_t = torch.from_numpy(Fm).to(dev, dtype=hessian_dtype)
            col = -(Fp_t - Fm_t) / (2.0 * eps_ang)
            if _partial_alloc:
                H[i_local, :] = col
            else:
                H[:, k] = col

            coord_plus[a, c] = coord_ang[a, c]
            coord_minus[a, c] = coord_ang[a, c]

        if self.return_partial_hessian:
            n_active_atoms = len(active_atoms)
            idx = torch.tensor(active_dof_idx, device=dev, dtype=torch.long)
            if _partial_alloc:
                # H is already (n_active, dof) — single index_select(1) extracts to (n_active, n_active).
                H = H.index_select(1, idx)
            elif frozen_set:
                # Bounded row-chunk active-square extraction avoids
                # the full (n_active, dof) row temporary of the chained form.
                from pysisyphus._array import active_square

                H = active_square(H, idx)
            H = H.view(n_active_atoms, 3, n_active_atoms, 3)
        else:
            # Mirror the analytical/base path: zero frozen rows/columns so the
            # non-partial FD Hessian does not keep half-magnitude frozen-atom
            # coupling (unreachable on shipped workflows, which force partial).
            if frozen_set:
                fidx = torch.tensor(
                    [3 * i + j for i in sorted(frozen_set) for j in range(3)],
                    device=dev,
                    dtype=torch.long,
                )
                H.index_fill_(0, fidx, 0.0)
                H.index_fill_(1, fidx, 0.0)
            H = H.view(n_atoms, 3, n_atoms, 3)

        return {
            "energy": energy0_eV,
            "forces": np.asarray(F0, dtype=np.float64).reshape(-1, 3),
            "hessian": H,
            "pre_probe_peaks": pre_probe_peaks,
        }

    # PySisyphus API (override base to use GPU path + torch Hessian)

    def get_energy(self, elem, coords):
        self._ensure_core(elem)
        coord_ang = np.asarray(coords, dtype=np.float64).reshape(-1, 3) * BOHR2ANG
        res = self._core.compute(coord_ang, forces=False, hessian=False)
        return {"energy": res["energy"] * EV2AU}

    def get_forces(self, elem, coords):
        self._ensure_core(elem)
        coord_ang = np.asarray(coords, dtype=np.float64).reshape(-1, 3) * BOHR2ANG
        res = self._core.compute(coord_ang, forces=True, hessian=False)
        F_ev = self._zero_frozen_forces_ev(np.asarray(res["forces"], dtype=np.float64).reshape(-1, 3))
        return {
            "energy": res["energy"] * EV2AU,
            "forces": (F_ev * F_EVAA_2_AU).reshape(-1),
        }

    def get_hessian(self, elem, coords):
        mode = normalize_hessian_calc_mode(self.hessian_calc_mode)
        self._ensure_core(elem)
        coord_ang = np.asarray(coords, dtype=np.float64).reshape(-1, 3) * BOHR2ANG

        core = self._core
        assert core is not None
        force_fd = (core.parallel_predict or (not core.has_torch_model))

        # Parallel predictor (workers>1) has no autograd model, so an explicit
        # analytical request cannot be honoured. Fail instead of silently
        # changing the requested numerical method.
        if force_fd and mode == "Analytical":
            raise BackendError(
                "Analytical Hessian is unavailable because the UMA predictor "
                "does not expose an autograd model. Use workers=1 or select "
                "hessian_calc_mode='FiniteDifference'."
            )

        vram_base_alloc: Optional[float] = None
        vram_base_reserved: Optional[float] = None
        vram_total: Optional[float] = None
        if self.print_vram and core.device.type == "cuda":
            torch.cuda.synchronize(device=core.device)
            vram_base_alloc = float(torch.cuda.memory_allocated(device=core.device))
            vram_base_reserved = float(torch.cuda.memory_reserved(device=core.device))
            vram_total = float(torch.cuda.get_device_properties(core.device).total_memory)
            torch.cuda.reset_peak_memory_stats(device=core.device)

        hess_total_start = time.perf_counter()
        mode_elapsed_s = 0.0
        mode_label = "FiniteDifference"

        if (not force_fd) and mode == "Analytical":
            mode_label = "Analytical"
            t0 = time.perf_counter()
            try:
                kwargs = {"freeze_atoms": self.freeze_atoms} if len(self.freeze_atoms) else {}
                res = self._core.compute(coord_ang, forces=True, hessian=True, **kwargs)
            except (torch.cuda.OutOfMemoryError, RuntimeError) as e:
                msg = str(e).lower()
                if "out of memory" in msg and "cuda" in msg:
                    raise RuntimeError(
                        "Analytical Hessian computation failed due to CUDA out-of-memory. "
                        "Please switch to `--hessian-calc-mode FiniteDifference`."
                    ) from e
                raise
            mode_elapsed_s = time.perf_counter() - t0

            res_forces_ev = self._zero_frozen_forces_ev(np.asarray(res["forces"], dtype=np.float64).reshape(-1, 3))
            H = self._apply_analytical_active_trim(res["hessian"])
            out = {
                "energy": res["energy"] * EV2AU,
                "forces": (res_forces_ev * F_EVAA_2_AU).reshape(-1),
                "hessian": self._au_hessian(H),
            }
        else:
            t0 = time.perf_counter()
            res = self._build_fd_hessian_gpu(elem, coord_ang)
            mode_elapsed_s = time.perf_counter() - t0

            res_forces_ev = self._zero_frozen_forces_ev(np.asarray(res["forces"], dtype=np.float64).reshape(-1, 3))
            out = {
                "energy": res["energy"] * EV2AU,
                "forces": (res_forces_ev * F_EVAA_2_AU).reshape(-1),
                "hessian": self._au_hessian(res["hessian"]),
            }

        total_elapsed_s = time.perf_counter() - hess_total_start
        self._emit_hessian_logs(
            core=core,
            mode_label=mode_label,
            mode_elapsed_s=mode_elapsed_s,
            total_elapsed_s=total_elapsed_s,
            vram_base_alloc=vram_base_alloc,
            vram_base_reserved=vram_base_reserved,
            vram_total=vram_total,
            pre_probe_peaks=res.get("pre_probe_peaks", (0, 0)),
        )

        partial_meta = self._build_partial_hessian_meta(len(elem))
        if partial_meta is not None:
            out["within_partial_hessian"] = partial_meta

        return out


def _atomic_data_without_spin(to_graph, atoms):
    atoms = atoms.copy()
    atoms.info["spin"] = 0
    return to_graph(atoms)


class UMAASECalculator(FAIRChemCalculator):
    """UMA ASE calculator (wraps FAIRChemCalculator) for use with ASE-based path optimizers (DMF/NEB/growing-string)."""

    def __init__(
        self,
        *,
        model: str = DEFAULT_UMA_MODEL,
        device: str = "auto",
        task_name: str = "omol",
        workers: int = 1,
        workers_per_node: int = 1,
        precision: str = "fp32",
        compile_model: CompileRequest = False,
        uma_inference_settings: Optional[Dict[str, Any]] = None,
        uma_overrides: Optional[Dict[str, Any]] = None,
    ):
        if device == "auto":
            device = "cuda" if torch.cuda.is_available() else "cpu"
        num_workers = _positive_worker_count(workers, "workers")
        num_workers_per_node = _positive_worker_count(
            workers_per_node, "workers_per_node"
        )

        precision = _check_uma_precision(precision)
        predictor_overrides = _normalize_uma_predictor_overrides(uma_overrides)
        compile_on = resolve_compile(
            compile_model, backend="uma", device=device, analytical_hessian=False,
            uma_tf32_single_worker=(precision == "tf32" and num_workers == 1),
        )
        uma_settings = _uma_inference_settings(
            precision,
            analytical_hessian=False,
            parallel=num_workers > 1,
            compile_model=compile_on,
            uma_inference_settings=uma_inference_settings,
        )

        if num_workers > 1:
            if ParallelMLIPPredictUnit is None or importlib.util.find_spec("ray") is None:
                raise ImportError(
                    "--uma-workers 2 or more needs fairchem's parallel predictor and Ray; "
                    'install them with `pip install "fairchem-core[ray]"`.'
                )
            predictor = _uma_parallel_predictor(
                model,
                device=device,
                settings=uma_settings,
                workers=num_workers,
                workers_per_node=num_workers_per_node,
                overrides=predictor_overrides,
            )
        else:
            predictor = _uma_serial_predictor(
                model,
                device=device,
                settings=uma_settings,
                overrides=predictor_overrides,
            )
        expected_tf32 = (
            bool(uma_settings.tf32)
            if uma_inference_settings and "tf32" in uma_inference_settings
            else None
        )
        if expected_tf32 is None:
            _verify_uma_precision(predictor, precision)
        else:
            _verify_uma_precision(
                predictor,
                precision,
                expected_tf32=expected_tf32,
            )
        task_name = str(task_name)
        super().__init__(predictor, task_name=task_name)
        if task_name != "omol":
            self.a2g = partial(_atomic_data_without_spin, self.a2g)
