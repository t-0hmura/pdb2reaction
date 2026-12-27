"""PDB2REACTION_MODEL_DIR: MLIP weights read from shared directories."""

from __future__ import annotations

import importlib
import importlib.util
import inspect
import os
import sys
from pathlib import Path
from types import ModuleType, SimpleNamespace

import pytest

from pdb2reaction.backends.model_dir import (
    MODEL_DIR_ENV,
    find_local_weights,
    model_dir_roots,
    use_local_weights,
    weights_file_from_url,
)


def _touch(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(b"weights")
    return path


# ---------------------------------------------------------------------------
# Lookup
# ---------------------------------------------------------------------------


def test_nothing_is_found_without_the_variable(monkeypatch, tmp_path):
    _touch(tmp_path / "uma" / "uma-s-1p2p1.pt")
    monkeypatch.delenv(MODEL_DIR_ENV, raising=False)
    assert model_dir_roots() == ()
    assert find_local_weights("uma", "uma-s-1p2p1.pt") is None


def test_backend_subdirectory_is_searched_before_the_root(monkeypatch, tmp_path):
    nested = _touch(tmp_path / "uma" / "uma-s-1p2p1.pt")
    _touch(tmp_path / "uma-s-1p2p1.pt")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))
    assert find_local_weights("uma", "uma-s-1p2p1.pt") == nested


def test_a_flat_directory_is_found(monkeypatch, tmp_path):
    flat = _touch(tmp_path / "uma-s-1p2p1.pt")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))
    assert find_local_weights("uma", "uma-s-1p2p1.pt") == flat


def test_roots_are_searched_in_order(monkeypatch, tmp_path):
    first, second = tmp_path / "first", tmp_path / "second"
    in_first = _touch(first / "orb" / "w.ckpt")
    _touch(second / "w.ckpt")
    in_second = _touch(second / "x.model")
    monkeypatch.setenv(MODEL_DIR_ENV, f"{first}{os.pathsep}{second}")
    assert find_local_weights("orb", "w.ckpt") == in_first
    assert find_local_weights("mace", "x.model") == in_second


def test_a_missing_root_is_reported_and_skipped(monkeypatch, tmp_path):
    flat = _touch(tmp_path / "w.pt")
    missing = tmp_path / "missing"
    monkeypatch.setenv(MODEL_DIR_ENV, f"{missing}{os.pathsep}{os.pathsep}{tmp_path}")
    with pytest.warns(UserWarning, match="missing"):
        assert find_local_weights("uma", "w.pt") == flat


def test_a_directory_with_the_file_name_is_ignored(monkeypatch, tmp_path):
    (tmp_path / "uma" / "w.pt").mkdir(parents=True)
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))
    assert find_local_weights("uma", "w.pt") is None


def test_a_relative_root_gives_an_absolute_path(monkeypatch, tmp_path):
    _touch(tmp_path / "weights" / "w.pt")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv(MODEL_DIR_ENV, "weights")
    found = find_local_weights("uma", "w.pt")
    assert found is not None and found.is_absolute()
    assert found == tmp_path / "weights" / "w.pt"


def test_only_the_base_name_of_a_file_is_looked_up(monkeypatch, tmp_path):
    _touch(tmp_path / "outside.pt")
    root = tmp_path / "root"
    root.mkdir()
    monkeypatch.setenv(MODEL_DIR_ENV, str(root))
    assert find_local_weights("uma", "../outside.pt") is None
    assert find_local_weights("uma", None) is None
    assert find_local_weights("uma", "") is None


def test_a_symlink_to_a_file_is_found(monkeypatch, tmp_path):
    target = _touch(tmp_path / "store" / "uma-s-1p2p1.pt")
    link = tmp_path / "shared" / "uma" / "uma-s-1p2p1.pt"
    link.parent.mkdir(parents=True)
    link.symlink_to(target)
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path / "shared"))

    assert find_local_weights("uma", "uma-s-1p2p1.pt") == link


def test_a_file_missing_from_the_directory_is_reported(monkeypatch, tmp_path, capsys):
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    assert use_local_weights("orb", "orbmol-v2.ckpt") is None
    assert "orbmol-v2.ckpt is not in PDB2REACTION_MODEL_DIR" in capsys.readouterr().out


def test_nothing_is_reported_without_the_variable(capsys):
    assert use_local_weights("orb", "orbmol-v2.ckpt") is None
    assert capsys.readouterr().out == ""


def test_file_name_comes_from_the_end_of_the_url():
    url = "https://example.org/forcefields/orbmol-v2-a-2026.ckpt?download=1#x"
    assert weights_file_from_url(url) == "orbmol-v2-a-2026.ckpt"
    assert weights_file_from_url("https://example.org/") is None
    assert weights_file_from_url(None) is None


# ---------------------------------------------------------------------------
# UMA
# ---------------------------------------------------------------------------


_REFS = {
    "atom_refs": {"subfolder": "references", "filename": "iso_atom_elem_refs.yaml"},
    "form_elem_refs": {"subfolder": "references", "filename": "form_elem_refs.yaml"},
}
_REGISTRY = {
    "uma-s-1p2p1": SimpleNamespace(filename="uma-s-1p2p1.pt", **_REFS),
    "uma-s-1p2p1-ft-d4rev": SimpleNamespace(
        filename="uma-s-1p2p1-ft-d4rev.pt", atom_refs=None, form_elem_refs=None
    ),
}


class _Settings:
    def __init__(self, **kwargs):
        self.kwargs = kwargs


def _fairchem_stubs() -> dict[str, ModuleType]:
    """Just enough of FAIR-Chem to import the UMA backend where it is not installed."""
    names = ("fairchem", "fairchem.core", "fairchem.core.datasets",
             "fairchem.core.datasets.atomic_data")
    stubs = {name: ModuleType(name) for name in names}
    for module in stubs.values():
        module.__path__ = []
    stubs["fairchem.core"].pretrained_mlip = SimpleNamespace()
    stubs["fairchem.core"].FAIRChemCalculator = type("FAIRChemCalculator", (), {})
    stubs["fairchem.core.datasets"].data_list_collater = None
    stubs["fairchem.core.datasets.atomic_data"].AtomicData = object
    return stubs


@pytest.fixture
def uma(monkeypatch):
    """The UMA backend with every FAIR-Chem loader replaced by a recorder (``uma.calls``)."""
    import pdb2reaction.backends as backends

    stubbed = False
    try:
        module = importlib.import_module("pdb2reaction.backends.uma")
    except ImportError:
        stubbed = True
        for name, stub in _fairchem_stubs().items():
            monkeypatch.setitem(sys.modules, name, stub)
        module = importlib.import_module("pdb2reaction.backends.uma")

    calls: list = []

    def hub_predict_unit(*args, **kwargs):
        calls.append(("hub", args, kwargs))
        return object()

    def hub_path(*args, **kwargs):
        calls.append(("hub-path", args, kwargs))
        return Path("/hub/checkpoint.pt")

    def hub_refs(*args, **kwargs):
        calls.append(("hub-refs", args, kwargs))
        return {"refs": {}}

    def local_predict_unit(*args, **kwargs):
        calls.append(("local", args, kwargs))
        return object()

    def parallel_predict_unit(*args, **kwargs):
        calls.append(("parallel", args, kwargs))
        return object()

    monkeypatch.setattr(module, "pretrained_mlip", SimpleNamespace(
        _MODEL_CKPTS=SimpleNamespace(checkpoints=_REGISTRY),
        get_predict_unit=hub_predict_unit,
        pretrained_checkpoint_path_from_name=hub_path,
        get_reference_energies=hub_refs,
    ))
    monkeypatch.setattr(module, "load_predict_unit", local_predict_unit, raising=False)
    monkeypatch.setattr(module, "ParallelMLIPPredictUnit", parallel_predict_unit)
    monkeypatch.setattr(module, "_UMAInferenceSettings", _Settings)
    monkeypatch.setattr(
        module.FAIRChemCalculator, "__init__", lambda self, predictor, task_name: None
    )
    # The recorder stands in for the Ray-backed predictor, so Ray need not be installed.
    find_spec = importlib.util.find_spec
    monkeypatch.setattr(
        importlib.util,
        "find_spec",
        lambda name, *args: object() if name == "ray" else find_spec(name, *args),
    )
    yield SimpleNamespace(module=module, calls=calls)
    if stubbed:
        sys.modules.pop("pdb2reaction.backends.uma", None)
        del backends.uma


def _uma_core(module, **kwargs):
    return module.UMAcore(["O", "H", "H"], device="cpu", **kwargs)


def _uma_ase(module, **kwargs):
    return module.UMAASECalculator(device="cpu", **kwargs)


both_uma_classes = pytest.mark.parametrize(
    "build", [pytest.param(_uma_core, id="UMAcore"), pytest.param(_uma_ase, id="UMAASECalculator")]
)


def _write_references(directory: Path) -> None:
    references = directory / "references"
    references.mkdir(parents=True, exist_ok=True)
    (references / "iso_atom_elem_refs.yaml").write_text("omol_elem_refs:\n  1: -13.6\n")
    (references / "form_elem_refs.yaml").write_text("refs:\n  omat:\n    H: -1.0\n")


def _assert_uma_download_calls(calls: list, workers: int) -> None:
    """The FAIR-Chem calls, with every argument, that download uma-s-1p2p1."""
    model = "uma-s-1p2p1"
    settings = calls[-1][2]["inference_settings"]
    assert isinstance(settings, _Settings)
    if workers == 1:
        assert calls == [
            ("hub", (model,), {"device": "cpu", "workers": 1, "inference_settings": settings})
        ]
    else:
        assert calls == [
            ("hub-path", (model,), {}),
            ("hub-refs", (model,), {"reference_type": "atom_refs"}),
            ("hub-refs", (model,), {"reference_type": "form_elem_refs"}),
            ("parallel", (), {
                "inference_model_path": "/hub/checkpoint.pt",
                "device": "cpu",
                "inference_settings": settings,
                "atom_refs": {"refs": {}},
                "form_elem_refs": {"refs": {}},
                "num_workers": workers,
                "num_workers_per_node": 1,
            }),
        ]


@both_uma_classes
@pytest.mark.parametrize("workers", [1, 2])
def test_uma_calls_are_unchanged_without_the_variable(uma, capsys, build, workers):
    build(uma.module, workers=workers)

    _assert_uma_download_calls(uma.calls, workers)
    assert capsys.readouterr().out == ""


@both_uma_classes
def test_uma_loads_local_weights_and_references(monkeypatch, tmp_path, uma, build):
    checkpoint = _touch(tmp_path / "uma" / "uma-s-1p2p1.pt")
    _write_references(checkpoint.parent)
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    build(uma.module)

    assert [call[0] for call in uma.calls] == ["local"]
    _, args, kwargs = uma.calls[0]
    assert args == (str(checkpoint),)
    assert kwargs["device"] == "cpu"
    assert isinstance(kwargs["inference_settings"], _Settings)
    assert kwargs["atom_refs"] == {"omol_elem_refs": {1: -13.6}}
    # As fairchem's own get_predict_unit: the "refs" entry of the file.
    assert kwargs["form_elem_refs"] == {"omat": {"H": -1.0}}


@both_uma_classes
def test_uma_parallel_predictor_gets_the_local_checkpoint(monkeypatch, tmp_path, uma, build):
    checkpoint = _touch(tmp_path / "uma" / "uma-s-1p2p1.pt")
    _write_references(checkpoint.parent)
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    build(uma.module, workers=2)

    assert [call[0] for call in uma.calls] == ["parallel"]
    kwargs = uma.calls[0][2]
    assert kwargs["inference_model_path"] == str(checkpoint)
    assert kwargs["num_workers"] == 2
    assert kwargs["atom_refs"] == {"omol_elem_refs": {1: -13.6}}
    # As the download route (_uma_reference_energies): the whole file.
    assert kwargs["form_elem_refs"] == {"refs": {"omat": {"H": -1.0}}}


@both_uma_classes
@pytest.mark.parametrize("workers", [1, 2])
def test_uma_downloads_when_the_file_is_absent(monkeypatch, tmp_path, uma, build, workers):
    _touch(tmp_path / "uma" / "uma-s-1p2.pt")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    build(uma.module, workers=workers)

    _assert_uma_download_calls(uma.calls, workers)


def test_uma_checkpoint_path_is_passed_unchanged(monkeypatch, tmp_path, uma):
    own_file = _touch(tmp_path / "elsewhere" / "uma-s-1p2p1.pt")
    _touch(tmp_path / "uma" / "uma-s-1p2p1.pt")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    _uma_core(uma.module, model=str(own_file))

    assert [call[:2] for call in uma.calls] == [("hub", (str(own_file),))]


def test_uma_without_local_references_warns(monkeypatch, tmp_path, uma):
    checkpoint = _touch(tmp_path / "uma-s-1p2p1.pt")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    with pytest.warns(UserWarning, match="iso_atom_elem_refs.yaml"):
        _uma_core(uma.module)

    assert [call[:2] for call in uma.calls] == [("local", (str(checkpoint),))]
    assert uma.calls[0][2]["atom_refs"] is None
    assert uma.calls[0][2]["form_elem_refs"] is None


def test_uma_rejects_a_broken_reference_file(monkeypatch, tmp_path, uma):
    _touch(tmp_path / "uma-s-1p2p1.pt")
    _write_references(tmp_path)
    (tmp_path / "references" / "iso_atom_elem_refs.yaml").write_text("omol_elem_refs: [1,\n")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    with pytest.raises(ValueError, match="Cannot read the UMA reference energies .*iso_atom"):
        _uma_core(uma.module)


def test_uma_rejects_form_elem_refs_without_refs(monkeypatch, tmp_path, uma):
    _touch(tmp_path / "uma-s-1p2p1.pt")
    _write_references(tmp_path)
    (tmp_path / "references" / "form_elem_refs.yaml").write_text("omat:\n  H: -1.0\n")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    with pytest.raises(ValueError, match="not a FAIR-Chem form_elem_refs file"):
        _uma_core(uma.module)


def test_uma_model_without_references_loads_silently(monkeypatch, tmp_path, uma, recwarn):
    _touch(tmp_path / "uma-s-1p2p1-ft-d4rev.pt")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    _uma_core(uma.module, model="uma-s-1p2p1-ft-d4rev")

    assert [call[0] for call in uma.calls] == ["local"]
    assert not [w for w in recwarn if "references" in str(w.message)]


def test_uma_local_weights_need_load_predict_unit(monkeypatch, tmp_path, uma):
    monkeypatch.setattr(uma.module, "load_predict_unit", None)
    _touch(tmp_path / "uma-s-1p2p1-ft-d4rev.pt")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    with pytest.raises(ImportError, match="load_predict_unit"):
        _uma_core(uma.module, model="uma-s-1p2p1-ft-d4rev")


def test_uma_announces_the_local_file(monkeypatch, tmp_path, uma, capsys):
    checkpoint = _touch(tmp_path / "uma-s-1p2p1-ft-d4rev.pt")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    _uma_core(uma.module, model="uma-s-1p2p1-ft-d4rev")

    assert f"[backend] Using local weights: {checkpoint}" in capsys.readouterr().out


# ---------------------------------------------------------------------------
# ORB
# ---------------------------------------------------------------------------


class ConservativeForcefieldRegressor:
    pass


_ORB_URL = "https://example.org/forcefields/orbmol-v2-test-20260523.ckpt"


def _orbmol_v2(weights_path=_ORB_URL, device=None, precision="float32-high", compile=None):
    """The signature of an orb-models loader."""


def _orb_v3_without_weights_path(device=None, precision="float32-high", compile=None):
    """The signature of a loader that takes no weights file."""


def _install_fake_orb(monkeypatch, signature=_orbmol_v2) -> list:
    calls: list = []

    def loader(**kwargs):
        calls.append(kwargs)
        return ConservativeForcefieldRegressor()

    loader.__signature__ = inspect.signature(signature)

    names = (
        "orb_models",
        "orb_models.forcefield",
        "orb_models.forcefield.pretrained",
        "orb_models.forcefield.inference",
        "orb_models.forcefield.inference.calculator",
    )
    modules = {name: ModuleType(name) for name in names}
    modules["orb_models.forcefield.pretrained"].ORB_PRETRAINED_MODELS = {"orbmol-v2": loader}
    modules["orb_models.forcefield.inference.calculator"].ORBCalculator = (
        lambda model, *, device=None: SimpleNamespace(model=model, device=device)
    )
    for name, module in modules.items():
        parent, _, child = name.rpartition(".")
        if parent:
            setattr(modules[parent], child, module)
        monkeypatch.setitem(sys.modules, name, module)
    return calls


def _orb(name: str):
    from pdb2reaction.backends import orb

    return getattr(orb, name)(model="orbmol-v2", device="cpu")


_ORB_KWARGS = {"device": "cpu", "precision": "float64", "compile": False}


@pytest.mark.parametrize("name", ["OrbCalculator", "OrbASECalculator"])
def test_orb_passes_the_local_file_as_weights_path(monkeypatch, tmp_path, name):
    calls = _install_fake_orb(monkeypatch)
    _orb(name)
    weights = _touch(tmp_path / "orb" / "orbmol-v2-test-20260523.ckpt")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))
    _orb(name)

    # Without the variable the loader keeps its own default for weights_path.
    assert calls == [_ORB_KWARGS, {**_ORB_KWARGS, "weights_path": str(weights)}]


def test_orb_keeps_its_download_url_without_a_local_file(monkeypatch, tmp_path):
    calls = _install_fake_orb(monkeypatch)
    _touch(tmp_path / "orb" / "orbmol-v2-older.ckpt")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    _orb("OrbCalculator")

    assert calls == [_ORB_KWARGS]


def test_orb_loader_without_weights_path_is_called_as_before(monkeypatch, tmp_path):
    calls = _install_fake_orb(monkeypatch, _orb_v3_without_weights_path)
    _touch(tmp_path / "orb" / "orbmol-v2-test-20260523.ckpt")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    _orb("OrbCalculator")

    assert calls == [_ORB_KWARGS]


# ---------------------------------------------------------------------------
# MACE
# ---------------------------------------------------------------------------


_MACE_MP_URLS = {
    "medium": "https://example.org/mace_mp_0/2023-12-03-mace-128-L1_epoch-199.model",
    "medium-mpa-0": "https://example.org/mace_mpa_0/mace-mpa-0-medium.model",
}


def _install_fake_mace(monkeypatch) -> list:
    calls: list = []

    def recorder(name):
        def build(**kwargs):
            calls.append((name, kwargs))
            return object()

        return build

    package = ModuleType("mace")
    package.__path__ = []
    calculators = ModuleType("mace.calculators")
    calculators.__path__ = []
    for name in ("mace_anicc", "mace_mp", "mace_off", "mace_omol"):
        setattr(calculators, name, recorder(name))
    calculator = ModuleType("mace.calculators.mace")
    calculator.MACECalculator = recorder("MACECalculator")
    foundations = ModuleType("mace.calculators.foundations_models")
    foundations.mace_polar = recorder("mace_polar")
    foundations.mace_mp_urls = _MACE_MP_URLS
    for module in (package, calculators, calculator, foundations):
        monkeypatch.setitem(sys.modules, module.__name__, module)
    return calls


def _build_mace(spec: str, dtype: str = "float64") -> None:
    from pdb2reaction.backends.mace import MACECalculator

    calculator = object.__new__(MACECalculator)
    calculator.device_str, calculator.default_dtype = "cpu", dtype
    calculator._build_calc(spec)


@pytest.mark.parametrize(
    ("spec", "factory", "file_name", "alias"),
    [
        ("MACE-OMOL-0", "mace_omol", "MACE-omol-0-extra-large-1024.model", "extra_large"),
        ("omol:extra_large", "mace_omol", "MACE-omol-0-extra-large-1024.model", "extra_large"),
        ("omol:", "mace_omol", "MACE-omol-0-extra-large-1024.model", None),
        ("MACE-POLAR-1-M", "mace_polar", "MACE-POLAR-1-M.model", "polar-1-m"),
        ("MACE-OFF23_small", "mace_off", "MACE-OFF23_small.model", "small"),
        ("off-large", "mace_off", "MACE-OFF23_large.model", "large"),
        ("off:medium", "mace_off", "MACE-OFF23_medium.model", "medium"),
        ("off:", "mace_off", "MACE-OFF23_medium.model", None),
        # A bare size is a MACE-MP model here, as in mace-torch's mace_mp.
        ("mp:medium", "mace_mp", "2023-12-03-mace-128-L1_epoch-199.model", "medium"),
        ("mp:", "mace_mp", "mace-mpa-0-medium.model", None),
    ],
)
def test_mace_passes_the_local_file_as_model(
    monkeypatch, tmp_path, spec, factory, file_name, alias
):
    calls = _install_fake_mace(monkeypatch)

    _build_mace(spec)
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))
    _build_mace(spec)
    weights = _touch(tmp_path / "mace" / file_name)
    _build_mace(spec)

    kwargs = {"device": "cpu", "default_dtype": "float64"}
    assert calls == [
        (factory, {"model": alias, **kwargs}),  # without the variable
        (factory, {"model": alias, **kwargs}),  # without the file
        (factory, {"model": str(weights), **kwargs}),
    ]


@pytest.mark.parametrize("spec", ["small", "MEDIUM", "large"])
def test_mace_size_without_family_is_refused(monkeypatch, spec):
    from pdb2reaction.backends.base import BackendError

    calls = _install_fake_mace(monkeypatch)
    with pytest.raises(BackendError, match=f"off:{spec.lower()}.*mp:{spec.lower()}"):
        _build_mace(spec)
    assert calls == []


@pytest.mark.parametrize("spec", ["anicc", "anicc:", "ani500k"])
@pytest.mark.parametrize("dtype", ["float64", "float32"])
def test_mace_anicc_gets_the_local_file_as_model_path(monkeypatch, tmp_path, spec, dtype):
    calls = _install_fake_mace(monkeypatch)

    _build_mace(spec, dtype)
    weights = _touch(tmp_path / "mace" / "ani500k_large_CC.model")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))
    _build_mace(spec, dtype)

    raw = {} if dtype == "float64" else {"return_raw_model": True}
    assert [call for call in calls if call[0] == "mace_anicc"] == [
        ("mace_anicc", {"device": "cpu", **raw}),
        ("mace_anicc", {"device": "cpu", "model_path": str(weights), **raw}),
    ]


@pytest.mark.parametrize(
    ("prefix", "factory", "argument"),
    [
        ("", "MACECalculator", "model_paths"),
        ("mp:", "mace_mp", "model"),
        ("off:", "mace_off", "model"),
        ("omol:", "mace_omol", "model"),
        ("anicc:", "mace_anicc", "model_path"),
    ],
)
@pytest.mark.parametrize("kind", ["path", "url"])
def test_mace_path_or_url_is_passed_unchanged(
    monkeypatch, tmp_path, prefix, factory, argument, kind
):
    from pdb2reaction.backends.mace import MACECalculator

    calls = _install_fake_mace(monkeypatch)
    monkeypatch.setattr(MACECalculator, "_download_to_tmp", staticmethod(lambda url: url))
    monkeypatch.chdir(tmp_path)
    file_name = "ani500k_large_cc.model"
    own = "https://example.org/" + file_name
    if kind == "path":
        # Relative, because pdb2reaction lowercases the name after "off:".
        own = str(_touch(Path("elsewhere") / file_name))
    _touch(tmp_path / "mace" / file_name)
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    _build_mace(f"{prefix}{own}")

    assert [(name, kwargs[argument]) for name, kwargs in calls] == [(factory, own)]


# ---------------------------------------------------------------------------
# AIMNet2
# ---------------------------------------------------------------------------


def _install_fake_aimnet(monkeypatch) -> list:
    calls: list = []

    class AIMNet2Calculator:
        def __init__(self, *args, **kwargs):
            calls.append((args, kwargs))

    aimnet = ModuleType("aimnet")
    aimnet.__path__ = []
    aimnet.calculators = ModuleType("aimnet.calculators")
    aimnet.calculators.AIMNet2Calculator = AIMNet2Calculator
    monkeypatch.setitem(sys.modules, "aimnet", aimnet)
    monkeypatch.setitem(sys.modules, "aimnet.calculators", aimnet.calculators)
    return calls


@pytest.mark.parametrize("name", ["AIMNet2Calculator", "AIMNet2ASECalculator"])
@pytest.mark.parametrize(
    ("model", "file_name"),
    [
        ("aimnet2", "aimnet2_wb97m_d3_0.pt"),
        ("aimnet2-2025", "aimnet2_2025_b973c_d3_0.pt"),
        ("aimnet2-nse", "aimnet2nse_wb97m_0.pt"),
        ("aimnet2-pd", "aimnet2-pd_0.pt"),
    ],
)
def test_aimnet2_passes_the_local_file_as_model(monkeypatch, tmp_path, name, model, file_name):
    from pdb2reaction.backends import aimnet2

    calls = _install_fake_aimnet(monkeypatch)
    build = getattr(aimnet2, name)

    build(model=model, device="cpu")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))
    build(model=model, device="cpu")
    weights = _touch(tmp_path / "aimnet2" / file_name)
    build(model=model, device="cpu")

    assert calls == [
        ((model,), {"device": "cpu"}),  # without the variable
        ((model,), {"device": "cpu"}),  # without the file
        ((str(weights),), {"device": "cpu"}),
    ]


def test_aimnet2_path_is_passed_unchanged(monkeypatch, tmp_path):
    from pdb2reaction.backends import aimnet2

    calls = _install_fake_aimnet(monkeypatch)
    own_file = _touch(tmp_path / "elsewhere" / "aimnet2_wb97m_d3_0.pt")
    _touch(tmp_path / "aimnet2" / "aimnet2_wb97m_d3_0.pt")
    monkeypatch.setenv(MODEL_DIR_ENV, str(tmp_path))

    aimnet2.AIMNet2Calculator(model=str(own_file), device="cpu")

    assert calls == [((str(own_file),), {"device": "cpu"})]
