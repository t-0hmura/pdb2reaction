import fcntl
import importlib
import json
from pathlib import Path

import click
import pytest
from click.testing import CliRunner

from pdb2reaction.cli.app import cli
from pdb2reaction.core.utils import load_yaml_dict

workflow = importlib.import_module("pdb2reaction.workflows.all")

from test_all_root_summary_golden import Scenario, invoke
from test_all_stopped_segments import CORRECTIONS, ENERGIES
import test_all_root_summary_golden as golden


def run(tmp_path, monkeypatch, *extra):
    monkeypatch.setattr(golden, "FRAME_ENERGIES", ENERGIES)
    monkeypatch.setattr(golden, "FRAME_G_CORRECTIONS", CORRECTIONS)
    result = invoke(tmp_path, monkeypatch, Scenario("audit", (0, 2, 4, 6), ["--tsopt"]), extra)
    return result.out, result.exit_code, result.output, [(call[0], call[1:]) for call in result.children]


def read_summary(out):
    return json.loads((out / "summary.json").read_text())


@pytest.mark.parametrize(("method", "extra"), [
    ("b3lyp/def2-svp", ()),
    ("pbe/def2-svp", ()),
    ("b3lyp/def2-svp", ("--dft-grid-level", "5")),
    ("b3lyp/def2-svp", ("--dft-max-cycle", "200")),
])
def test_resume_aggregates_only_matching_dft_settings(tmp_path, monkeypatch, method, extra):
    _, code, output, _ = run(tmp_path, monkeypatch, "--thermo", "--dft",
                            "--dft-func-basis", "b3lyp/def2-svp")
    assert code == 0, output
    out, code, output, _ = run(tmp_path, monkeypatch, "--thermo", "--dft",
                              "--dft-func-basis", method, *extra, "--resume-segment", "2")
    assert code == 0, output
    summary = read_summary(out)
    matching = method == "b3lyp/def2-svp" and "--dft-grid-level" not in extra
    assert len(summary["post_segments"]) == 3
    assert all("dft" in segment for segment in summary["post_segments"])
    assert (out / "energy_diagram_DFT_all.png").exists() is matching
    assert (out / "energy_diagram_G_DFT_plus_MLIP_all.png").exists() is matching


def test_interrupted_invalidation_can_resume_again(tmp_path, monkeypatch):
    out, code, output, _ = run(tmp_path, monkeypatch)
    assert code == 0, output
    completed = read_summary(out)["post_segments"]
    original = workflow.invalidate_from_segment

    def interrupt(*args):
        original(*args)
        raise SystemExit(130)

    with monkeypatch.context() as patch:
        patch.setattr(workflow, "invalidate_from_segment", interrupt)
        _, code, _, _ = run(tmp_path, patch, "--resume-segment", "2")
        assert code == 130
    assert read_summary(out)["post_segments"] == completed[:1]
    _, code, output, calls = run(tmp_path, monkeypatch, "--resume")
    assert code == 0, output
    assert sum(name == "tsopt" for name, _ in calls) == 2
    assert len(read_summary(out)["post_segments"]) == 3


def test_all_checks_selected_ts_optimizer_conflict_in_dry_run(tmp_path, monkeypatch):
    source = tmp_path / "input.pdb"
    source.write_text(golden.pdb_frame(0))
    config = tmp_path / "config.yaml"
    config.write_text("opt:\n  thresh: gau_loose\nhessian_dimer:\n  thresh: gau_tight\n")
    args = ["all", "-i", str(source), "-q", "0", "-m", "1", "--tsopt",
            "--dry-run", "--opt-mode-post", "grad", "--config", str(config),
            "-o", str(tmp_path / "out")]

    result = CliRunner().invoke(cli, args)
    assert result.exit_code == 2, result.output
    assert "opt.thresh and hessian_dimer.thresh conflict" in result.output


def test_locked_output_keeps_legacy_mep(tmp_path, monkeypatch):
    source = tmp_path / "input.pdb"
    source.write_text(golden.pdb_frame(0))
    out = tmp_path / "out"
    lock = out / "_work" / ".run.lock"
    lock.parent.mkdir(parents=True)
    legacy = out / "mep.pdb"
    legacy.write_text("old trajectory")
    with lock.open("w") as handle:
        fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
        result = CliRunner().invoke(cli, ["all", "-i", str(source), "-q", "0",
                                         "-m", "1", "--tsopt", "-o", str(out)])
    assert result.exit_code == 1, result.output
    assert "already using output directory" in result.output
    assert legacy.read_text() == "old trajectory"


def test_all_log_uses_command_output_default(tmp_path, monkeypatch):
    source = tmp_path / "input.pdb"
    source.write_text(golden.pdb_frame(0))
    monkeypatch.chdir(tmp_path)
    wrong = tmp_path / "elsewhere"
    config = tmp_path / "config.yaml"
    config.write_text(f"all:\n  out_dir: {wrong}\n")
    lock = tmp_path / "result_all" / "_work" / ".run.lock"
    lock.parent.mkdir(parents=True)
    with lock.open("w") as handle:
        fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
        result = CliRunner().invoke(cli, ["all", "-i", str(source), "-q", "0",
                                         "-m", "1", "--tsopt", "--config", str(config)])
    assert result.exit_code == 1, result.output
    assert "already using output directory" in result.output
    assert (lock.parent.parent / "run.log").is_file()
    assert not (wrong / "run.log").exists()


@pytest.mark.parametrize("body", ["calc:\n  spin: 3\n  spin: 1\n", "opt: {}\nopt: {}\n"])
def test_yaml_rejects_duplicate_explicit_keys(tmp_path, body):
    config = tmp_path / "config.yaml"
    config.write_text(body)
    with pytest.raises(click.BadParameter, match="duplicate key"):
        load_yaml_dict(config)


@pytest.mark.parametrize("body", ["[]", "false", "0", "null"])
def test_yaml_rejects_non_mapping_root(tmp_path, body):
    config = tmp_path / "config.yaml"
    config.write_text(body)
    with pytest.raises((ValueError, click.BadParameter), match="root.*mapping"):
        load_yaml_dict(config)


def test_yaml_keeps_empty_document_and_merge_overrides(tmp_path):
    config = tmp_path / "config.yaml"
    for empty_document in ("# empty\n", "---\n# empty\n...\n"):
        config.write_text(empty_document)
        assert load_yaml_dict(config) == {}
    config.write_text(
        "defaults: &defaults {spin: 3}\n"
        "override: &override {<<: *defaults, spin: 1}\n"
        "calc: {<<: *override}\n"
    )
    assert load_yaml_dict(config)["calc"]["spin"] == 1


def test_all_no_plot_skips_trajectory_plot_calls(tmp_path, monkeypatch):
    original = workflow.run_trj2fig
    calls = []

    def record(*args, **kwargs):
        calls.append(args)
        return original(*args, **kwargs)

    # The existing pipeline fixture installs its renderer before invoking all.
    original_invoke = CliRunner.invoke

    def invoke_with_spy(self, *args, **kwargs):
        monkeypatch.setattr(workflow, "run_trj2fig", record)
        return original_invoke(self, *args, **kwargs)

    monkeypatch.setattr(CliRunner, "invoke", invoke_with_spy)
    _, code, output, children = run(tmp_path, monkeypatch, "--no-plot")
    assert code == 0, output
    assert any(name == "irc" for name, _ in children)
    assert not calls


def test_trj2fig_no_plot_keeps_csv_and_skips_figure(tmp_path, monkeypatch):
    trj2fig = importlib.import_module("pdb2reaction.io.trj2fig")
    source = tmp_path / "irc.xyz"
    source.write_text("1\nE=-2.0 unit=hartree\nH 0 0 0\n")
    csv = tmp_path / "energy.csv"
    png = tmp_path / "energy.png"
    figures = []
    monkeypatch.setattr(trj2fig, "build_figure", lambda *args: figures.append(args))
    from pdb2reaction.core.plotting import add_plot_option

    @click.command()
    @add_plot_option()
    def plot():
        trj2fig.run_trj2fig(source, [csv, png], "kcal", "init", False)

    result = CliRunner().invoke(plot, ["--no-plot"])
    assert result.exit_code == 0, result.output
    assert "-2.00000000" in csv.read_text()
    assert not png.exists()
    assert not figures


def test_aggregate_irc_plots_reversed_energy_series_without_temporary_xyz(tmp_path, monkeypatch):
    trj2fig = importlib.import_module("pdb2reaction.io.trj2fig")
    first = tmp_path / "first.xyz"
    second = tmp_path / "second.xyz"
    for path, energies in [(first, (-2.0, -2.5)), (second, (-3.0, -3.25))]:
        path.write_text("".join(f"1\nE={energy} unit=hartree\nH 0 0 0\n" for energy in energies))
    out = tmp_path / "irc_plot_all.png"
    writes = []
    rendered = []
    write = Path.write_text

    def capture_write(path, *args, **kwargs):
        writes.append(path)
        return write(path, *args, **kwargs)

    def capture_image(fig, path, **kwargs):
        rendered.append((list(fig.data[0].y), path, kwargs))

    monkeypatch.setattr(Path, "write_text", capture_write)
    monkeypatch.setattr(trj2fig, "write_plotly_image", capture_image)
    monkeypatch.setattr(workflow, "write_plotly_image", capture_image)
    workflow._merge_irc_trajectories_to_single_plot([(first, True), (second, False)], out)
    expected, _, _ = trj2fig.transform_series([-2.5, -2.0, -3.0, -3.25], "init", "kcal", False)
    assert rendered == [(expected, out, {"scale": 2})]
    assert not writes


def test_resume_rejects_changed_custom_calculator(tmp_path, monkeypatch):
    calc = tmp_path / "calculator.py"
    calc.write_text("# original\n")
    out, code, output, _ = run(tmp_path, monkeypatch, "--calc-file", str(calc))
    assert code == 0, output
    _, code, output, calls = run(tmp_path, monkeypatch, "--calc-file", str(calc),
                                 "--resume-segment", "2")
    assert code == 0, output
    assert sum(name == "tsopt" for name, _ in calls) == 2
    prior = (out / "summary.json").read_bytes()
    calc.write_text("# changed\n")
    _, code, output, _ = run(tmp_path, monkeypatch, "--calc-file", str(calc),
                             "--resume-segment", "2")
    assert code == 2, output
    assert "calculator_identity changed" in output
    assert (out / "summary.json").read_bytes() == prior


@pytest.mark.parametrize("external", [True, False])
def test_resume_keeps_absolute_post_stage_segment_directories(tmp_path, monkeypatch, external):
    base = tmp_path / "external" if external else tmp_path / "out" / "custom"
    extra = ["--thermo", "--dft"]
    for name in ("tsopt", "freq", "dft"):
        extra.extend((f"--{name}-out-dir", str(base / name)))
    _, code, output, _ = run(tmp_path, monkeypatch, *extra)
    assert code == 0, output
    _, code, output, calls = run(tmp_path, monkeypatch, *extra, "--resume-segment", "3")
    assert code == 0, output
    for name, argv in calls:
        if name in {"tsopt", "freq"}:
            dest = Path(argv[argv.index("--out-dir") + 1])
            assert dest.is_relative_to(base / name / "seg_03")
    assert (base / "dft" / "seg_03").is_dir()


@pytest.mark.parametrize(("mode", "section", "key", "value"), [
    ("grad", "lbfgs", "keep_last", 3),
    ("hess", "rfo", "trust_radius", 0.05),
])
def test_endpoint_optimizers_receive_yaml_configuration(tmp_path, monkeypatch, mode, section, key, value):
    config = tmp_path / "config.yaml"
    config.write_text(f"opt:\n  thresh: gau_tight\n  max_cycles: 5\n{section}:\n  {key}: {value}\n")
    settings = []
    original = golden.PipelineStubs.optimize_endpoint

    def record(self, *args, **kwargs):
        settings.append(kwargs)
        return original(self, *args, **kwargs)

    monkeypatch.setattr(golden.PipelineStubs, "optimize_endpoint", record)
    _, code, output, _ = run(tmp_path, monkeypatch, "--config", str(config), "--opt-mode-post", mode)
    assert code == 0, output
    assert len(settings) == 6
    for endpoint in settings:
        assert endpoint["thresh"] == "gau_tight"
        assert endpoint["optimizer_config"]["max_cycles"] == 5
        assert endpoint["optimizer_config"][key] == value


def test_endpoint_downstream_threshold_and_explicit_cli_conflict(tmp_path, monkeypatch):
    config = tmp_path / "config.yaml"
    config.write_text("opt:\n  lbfgs:\n    thresh: gau_tight\n")
    _, code, output, _ = run(tmp_path, monkeypatch, "--config", str(config),
                             "--opt-mode-post", "grad", "--thresh-post", "baker")
    assert code == 2, output
    assert "opt.thresh and lbfgs.thresh conflict" in output


def test_endpoint_preserves_baker_and_default_cycle_budget(tmp_path, monkeypatch):
    settings = []
    original = golden.PipelineStubs.optimize_endpoint

    def record(self, *args, **kwargs):
        settings.append(kwargs)
        return original(self, *args, **kwargs)

    monkeypatch.setattr(golden.PipelineStubs, "optimize_endpoint", record)
    _, code, output, _ = run(tmp_path, monkeypatch)
    assert code == 0, output
    assert len(settings) == 6
    for endpoint in settings:
        assert endpoint["thresh"] == "baker"
        assert endpoint["optimizer_config"]["max_cycles"] == 100000



def test_endpoint_inherits_downstream_yaml_threshold(tmp_path, monkeypatch):
    config = tmp_path / "config.yaml"
    config.write_text("lbfgs:\n  thresh: gau_tight\n")
    seen = []
    original = golden.PipelineStubs.optimize_endpoint

    def record(self, *args, **kwargs):
        seen.append(kwargs["thresh"])
        return original(self, *args, **kwargs)

    monkeypatch.setattr(golden.PipelineStubs, "optimize_endpoint", record)
    _, code, output, _ = run(tmp_path, monkeypatch, "--config", str(config), "--opt-mode-post", "grad")
    assert code == 0, output
    assert seen == ["gau_tight"] * 6



def test_dft_comparison_ignores_execution_settings():
    saved = {"functional": "b3lyp", "grid_level": 3, "max_cycle": 100,
             "lowmem": True, "scf_stepwise_grid": True, "engine": "pyscf(cpu)"}
    current = {**saved, "max_cycle": 200, "lowmem": False,
               "scf_stepwise_grid": False, "engine": "gpu4pyscf"}
    assert workflow._common_dft_settings([saved, current]) is saved
    assert workflow._common_dft_settings([saved, {**current, "grid_level": 5}]) is None
    assert workflow._common_dft_settings([saved, {}]) is None



@pytest.mark.parametrize(
    ("config_text", "extra", "keep"),
    [
        ("opt:\n  dump: true\n", (), True),
        ("rfo:\n  dump: true\n", (), True),
        ("opt:\n  dump: true\n", ("--no-dump",), False),
        ("{}\n", (), False),
    ],
)
def test_endpoint_dump_controls_output_retention(tmp_path, monkeypatch, config_text, extra, keep):
    config = tmp_path / "config.yaml"
    config.write_text(config_text)
    original = golden.PipelineStubs.optimize_endpoint

    def emit_trajectory(self, geom, mode, out_dir, tag, *, dump=False, **kwargs):
        result = original(self, geom, mode, out_dir, tag, dump=dump, **kwargs)
        if dump:
            result[1].with_name("optimization_trj.xyz").write_text(geom.as_xyz())
        return result

    monkeypatch.setattr(golden.PipelineStubs, "optimize_endpoint", emit_trajectory)
    out, code, output, _ = run(tmp_path, monkeypatch, "--config", str(config), *extra)
    assert code == 0, output
    segments = list((out / "segments").glob("seg_*"))
    assert len(segments) == 3
    for directory in segments:
        endpoint_dir = directory / "endpoint_opt"
        assert endpoint_dir.is_dir() is keep
        assert len(list(endpoint_dir.glob("*/optimization_trj.xyz"))) == (2 if keep else 0)


@pytest.mark.parametrize("plot", [True, False])
def test_path_search_dmf_respects_plot_option(tmp_path, monkeypatch, plot):
    from types import SimpleNamespace

    from ase import Atoms
    from pdb2reaction.core.plotting import add_plot_option
    from pdb2reaction.workflows import path_search

    images = [Atoms("H2", positions=[[0, 0, 0], [0, 0, bond]]) for bond in (0.75, 1.0, 1.1)]
    dmf = SimpleNamespace(images=images, energies=[-1.0, -0.9, -1.0], hei_idx=1)
    monkeypatch.setattr(path_search, "_run_dmf_mep", lambda **kwargs: dmf)
    calls = []

    def render(_trajectory, outputs, **kwargs):
        calls.append(outputs[0])
        outputs[0].write_bytes(b"PNG")

    monkeypatch.setattr(path_search, "run_trj2fig", render)

    @click.command()
    @add_plot_option()
    def command():
        geom = SimpleNamespace(coord_type="cart", freeze_atoms=[])
        result = path_search._run_dmf_between(
            geom, geom, {}, tmp_path, "seg", None, 3, [], None, {},
        )
        assert len(result.images) == 3

    result = CliRunner().invoke(command, [] if plot else ["--no-plot"])
    assert result.exit_code == 0, result.output
    image = tmp_path / "seg_mep" / "mep_plot.png"
    assert calls == ([image] if plot else [])
    assert image.exists() is plot
    assert image.with_name("final_geometries_trj.xyz").is_file()
