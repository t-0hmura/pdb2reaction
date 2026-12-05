"""Exercise Hessian placement through the CLI on a CPU-only host."""

from pathlib import Path
import re

import numpy as np
import pytest
import torch
import yaml
from click.testing import CliRunner

from pdb2reaction.cli import cli
from pdb2reaction.workflows import _hessian_device, all as workflow, freq, opt, tsopt
from test_all_root_summary_golden import PipelineStubs, Scenario, invoke


def _input(tmp_path):
    source = tmp_path / "he2.xyz"
    source.write_text("2\nhelium dimer\nHe 0 0 0\nHe 2.5 0 0\n", encoding="utf-8")
    return source


class _Calculator:
    def __init__(self, device, events, *, saddle):
        self.device = device
        self.events = events
        self.raw_hessian = torch.diag(torch.tensor(
            [-0.1 if saddle else 0.1, 0.2, 0.3] * 2, dtype=torch.float64
        ))
        self.freeze_atoms = []

    def get_hessian(self, atoms, coords):
        self.events.append(("hessian", self.device))
        return {"energy": -1.0, "hessian": self.raw_hessian}

    def get_forces(self, atoms, coords):
        self.events.append(("forces", self.device))
        return {"energy": -1.0, "forces": np.zeros(len(coords))}

    def get_energy(self, atoms, coords):
        self.events.append(("energy", self.device))
        return {"energy": -1.0}

    def close(self):
        self.events.append(("close", self.device))


@pytest.mark.parametrize("requested", [None, "auto", "CPU"])
@pytest.mark.parametrize("mode", ["rsprfo", "rsirfo", "trim", "hess", "dimer"])
def test_optimizer_hess_device_preserves_evaluation_and_placement(
    tmp_path, monkeypatch, mode, requested,
):
    is_ts = mode != "hess"
    is_dimer = mode == "dimer"
    mod = tsopt if is_ts else opt
    offload = requested == "CPU"
    events = []
    calc_device = "cuda:2"
    legacy_device = "cuda:1" if is_dimer else calc_device
    cpu = torch.device("cpu")
    base_calcs = []

    def create(**cfg):
        events.append(("create", cfg["device"]))
        calc = _Calculator(cfg["device"], events, saddle=is_ts)
        base_calcs.append(calc)
        return calc

    def resolve_legacy_device(device):
        events.append(("legacy placement", device))
        return cpu  # Stand in for the selected CUDA device without allocating on it.

    def place(raw, device):
        events.append(("explicit placement", device.type))
        assert device == cpu
        # Stand in for a device transfer while retaining the actual matrix and dtype.
        return raw.clone()

    def frequencies(H, numbers, coords, device, **kwargs):
        assert H.device == device == cpu
        assert H.dtype == torch.float64
        events.append(("PHVA", device.type))
        return freq._frequencies_cm_and_modes(H, numbers, coords, device, **kwargs)

    def dimer_loop(self, _thresh):
        assert self.device == cpu
        calc = create(**self.uma_kwargs)
        self.geom.set_calculator(calc)
        self.geom.cart_forces
        self.geom.set_calculator(None)
        self._cycles_spent = 1
        self.is_stalled = True
        self.stop_reason = "energy plateau"
        return 1, False, False

    class Optimizer:
        def __init__(self, geometry, **kwargs):
            self.geometry = geometry
            self.final_fn = Path(kwargs["out_dir"]) / "final_geometry.xyz"
            self.saddle_imaginary_threshold_cm = freq.DEFAULT_FREQUENCY_ZERO_CUTOFF_CM

        def run(self):
            base = base_calcs[0]
            assert (self.geometry.calculator is base) is (not offload)
            self.geometry.cart_forces
            H = self.geometry.cart_hessian
            assert (H is base.raw_hessian) is (not offload)
            assert H.device == cpu and H.dtype == torch.float64
            self.cur_cycle = 1
            self.is_converged = not is_ts
            self.is_stalled = is_ts
            self.stop_reason = "energy plateau" if is_ts else ""
            self.final_fn.write_text(self.geometry.as_xyz(), encoding="utf-8")

        def get_path_for_fn(self, name):
            return self.final_fn.parent / name

    monkeypatch.setattr(mod, "create_calculator", create)
    monkeypatch.setattr(freq, "create_calculator", create)
    monkeypatch.setattr(mod, "_torch_device", resolve_legacy_device)
    monkeypatch.setattr(mod, "_frequencies_cm_and_modes", frequencies)
    monkeypatch.setattr(_hessian_device, "place_hessian", place)
    monkeypatch.setattr(freq, "place_hessian", place)
    if is_dimer:
        monkeypatch.setattr(tsopt.HessianDimer, "_dimer_loop", dimer_loop)
    elif is_ts:
        monkeypatch.setitem(tsopt.TSOPT_CLASS_MAP, mode, Optimizer)
    else:
        monkeypatch.setattr(opt, "RFOptimizer", Optimizer)

    cfg = tmp_path / "config.yaml"
    cfg.write_text(yaml.safe_dump({
        "calc": {"device": calc_device},
        "hessian_dimer": {"device": legacy_device},
    }), encoding="utf-8")
    args = [
        "tsopt" if is_ts else "opt", "-i", str(_input(tmp_path)), "-q", "0", "-m", "1",
        "--config", str(cfg), "-o", str(tmp_path / "out"), "--opt-mode", mode,
        "--max-cycles", "10", "--no-dump",
    ]
    args += ["--skip-final-freq"] if is_ts else ["--flatten"]
    if requested is not None:
        args += ["--hess-device", requested]
    result = CliRunner().invoke(cli, args, catch_exceptions=False)

    # A TS plateau is reported as stalled and still runs PHVA.
    assert result.exit_code == (1 if is_ts else 0), result.output
    create_event = ("create", calc_device)
    forces = ("forces", calc_device)
    hessian = ("hessian", calc_device)
    close = ("close", calc_device)
    legacy = [] if offload else [("legacy placement", legacy_device)]
    transfer = [("explicit placement", "cpu")] if offload else []
    phva = ("PHVA", "cpu")
    energy = ("energy", calc_device)
    if is_dimer:
        expected = [
            *legacy, create_event, hessian, close, *transfer,
            create_event, forces, phva, create_event, energy, close,
        ]
    elif is_ts:
        expected = [
            create_event, forces, hessian, *transfer, *legacy,
            create_event, hessian, close, *transfer, phva, energy,
        ]
    else:
        expected = [
            create_event, forces, hessian, *transfer, *legacy,
            hessian, *transfer, phva, energy,
        ]
    assert events == expected, result.output


@pytest.mark.parametrize("requested, post_mode", [
    (None, "hess"), ("auto", "hess"), ("cpu", "hess"), ("cpu", "grad"),
])
def test_all_hess_device_reaches_post_stages(tmp_path, monkeypatch, requested, post_mode):
    endpoint_requests = []
    optimize_endpoint = PipelineStubs.optimize_endpoint

    def record_endpoint(self, *args, **kwargs):
        endpoint_requests.append({key: kwargs[key] for key in ("hess_device",) if key in kwargs})
        return optimize_endpoint(self, *args, **kwargs)

    monkeypatch.setattr(PipelineStubs, "optimize_endpoint", record_endpoint)
    scenario = Scenario("hess_device", (1,), ["--tsopt", "--thermo"])
    args = ["--opt-mode-post", post_mode]
    if requested is not None:
        args += ["--hess-device", requested]
    result = invoke(tmp_path, monkeypatch, scenario, extra=args)

    assert result.exit_code == 0, result.output
    assert [args[0] for args in result.children] == ["tsopt", "irc", "freq", "freq", "freq"]
    for child_args in result.children:
        if requested is None:
            assert "--hess-device" not in child_args
        else:
            assert child_args[child_args.index("--hess-device") + 1] == requested
    expected = {"hess_device": requested} if post_mode == "hess" and requested is not None else {}
    assert endpoint_requests == [expected, expected]


def test_all_endpoint_rfo_stores_hessian_and_restores_calculator(tmp_path, monkeypatch):
    geom = opt.geom_loader(_input(tmp_path), coord_type="cart")
    events = []
    base = _Calculator("cuda:2", events, saddle=False)
    geom.set_calculator(base)
    monkeypatch.setattr(_hessian_device, "place_hessian", lambda H, device: H.clone())

    class Optimizer:
        def __init__(self, geometry, **kwargs):
            self.geom = geometry
            self.final_fn = Path(kwargs["out_dir"]) / "final_geometry.xyz"

        def run(self):
            H = self.geom.cart_hessian
            assert H.device.type == "cpu" and H is not base.raw_hessian
            self.is_converged = True
            self.final_fn.write_text(self.geom.as_xyz(), encoding="utf-8")

    monkeypatch.setattr(workflow, "RFOptimizer", Optimizer)
    final, _, converged = workflow._optimize_endpoint_geom(
        geom, "hess", tmp_path, "reactant", False, None, hess_device="cpu",
    )
    assert converged
    assert final.calculator is geom.calculator is base
    assert events == [("hessian", "cuda:2"), ("energy", "cuda:2")]


@pytest.mark.parametrize("command", ["tsopt", "opt", "all"])
def test_hess_device_cli_help_and_validation(tmp_path, monkeypatch, command):
    runner = CliRunner()
    help_result = runner.invoke(cli, [command, "--help-advanced"])
    assert help_result.exit_code == 0
    option = re.search(
        r"^  --hess-device \[auto\|cuda\|cpu\].*?(?=^  \S|\Z)",
        help_result.output, flags=re.MULTILINE | re.DOTALL,
    )
    assert option is not None and "[default: auto]" in option.group()
    base = [command, "-i", str(_input(tmp_path)), "-q", "0", "-m", "1", "--dry-run",
            "--out-dir", str(tmp_path / "out")]
    if command == "all":
        base += ["--tsopt"]
    invalid = runner.invoke(cli, [*base, "--hess-device", "gpu"])
    assert invalid.exit_code == 2
    assert "Invalid value for '--hess-device'" in invalid.output
    monkeypatch.setattr(torch.cuda, "is_available", lambda: False)
    unavailable = runner.invoke(cli, [*base, "--hess-device", "cuda"])
    assert unavailable.exit_code == 1
    assert "no CUDA device is available" in unavailable.output
