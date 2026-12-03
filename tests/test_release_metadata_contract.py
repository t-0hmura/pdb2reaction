"""Contract tests for release metadata, landing substitution, and licensing."""

from __future__ import annotations

import importlib.util
import sys
import tomllib
from pathlib import Path

import yaml

from _repo_files import require_repo_files

REPO_ROOT = Path(__file__).resolve().parents[1]


def _load(name: str):
    path = Path(__file__).parents[1] / ".github" / "scripts" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


require_repo_files(".github/scripts/check_release_versions.py")
rel = _load("check_release_versions")


# --- landing-page release substitution ------------------------------- #
def test_real_landing_pages_use_release_substitution() -> None:
    assert rel.check_landing_pages() == []
    for page in rel.LANDING_PAGES:
        assert rel.LANDING_SUBSTITUTION in page.read_text(encoding="utf-8")


def test_hardcoded_landing_literal_is_rejected(tmp_path, monkeypatch) -> None:
    page = tmp_path / "index.md"
    page.write_text("# Title\n\n*Version: v0.4.14*\n", encoding="utf-8")
    monkeypatch.setattr(rel, "LANDING_PAGES", (page,))
    errors = rel.check_landing_pages()
    assert errors
    assert any("hardcoded" in e or "must use" in e for e in errors)


def test_misspelled_substitution_is_rejected(tmp_path, monkeypatch) -> None:
    page = tmp_path / "index.md"
    page.write_text("# Title\n\n*Version: v{{ relese }}*\n", encoding="utf-8")
    monkeypatch.setattr(rel, "LANDING_PAGES", (page,))
    errors = rel.check_landing_pages()
    assert errors and any("must use" in e for e in errors)


# --- CFF <-> pyproject license identity ---------------------------------- #
def test_real_license_metadata_matches_exact_spdx() -> None:
    assert rel.check_license_metadata() == []
    assert rel._cff_license() == "GPL-3.0-only"
    assert rel._pyproject_license() == "GPL-3.0-only"


def test_license_mismatch_is_rejected(monkeypatch) -> None:
    monkeypatch.setattr(rel, "_cff_license", lambda: "GPL-3.0")
    errors = rel.check_license_metadata()
    assert errors and "GPL-3.0" in errors[0]


def test_cffconvert_validates_citation_when_available() -> None:
    # cffconvert is optional. When available, validate the CFF against its
    # schema; exact SPDX identity above is enforced independently.
    try:
        from cffconvert.cli.create_citation import create_citation
    except ImportError:
        return
    create_citation(str(rel.REPO_ROOT / "CITATION.cff"), None).validate()


# --- whole-checker positive control on the real repo ---------------------- #
def test_release_checker_passes_on_real_repo(monkeypatch) -> None:
    monkeypatch.setattr(sys, "argv", ["check_release_versions.py"])
    assert rel.main() == 0


def test_pyscf_lower_bound_has_a_cpu_test_job() -> None:
    workflow_path = ".github/workflows/test.yml"
    require_repo_files(workflow_path)
    workflow = yaml.load((REPO_ROOT / workflow_path).read_text(), Loader=yaml.BaseLoader)
    job = workflow["jobs"]["pyscf-minimum"]
    pin = job["env"]["PYSCF_VERSION"]
    project = tomllib.loads((REPO_ROOT / "pyproject.toml").read_text())
    for extra in ("dft", "dft-cuda12"):
        pyscf = [req for req in project["project"]["optional-dependencies"][extra] if req.startswith("pyscf")]
        assert pyscf == [f"pyscf>={pin}"]

    assert "pull_request" in workflow["on"]
    assert job["env"]["CUDA_VISIBLE_DEVICES"] == ""
    scripts = "\n".join(step.get("run", "") for step in job["steps"])
    assert 'pyscf==${PYSCF_VERSION}' in scripts
    assert "python -m pytest tests/" in scripts


def test_docs_quality_builds_html_like_deploy() -> None:
    quality_path = ".github/workflows/docs_quality.yml"
    deploy_path = ".github/workflows/docs.yml"
    require_repo_files(quality_path, deploy_path)
    quality = yaml.load((REPO_ROOT / quality_path).read_text(), Loader=yaml.BaseLoader)
    deploy = yaml.load((REPO_ROOT / deploy_path).read_text(), Loader=yaml.BaseLoader)
    assert "pull_request" in quality["on"]
    deployment_scripts = [step.get("run", "") for step in deploy["jobs"]["build"]["steps"]]
    quality_scripts = [
        step.get("run", "")
        for job in quality["jobs"].values()
        for step in job["steps"]
    ]
    install = next(script for script in deployment_scripts if "docs/requirements_docs.txt" in script)
    build = next(script for script in deployment_scripts if "make html" in script)
    assert "-W" in build
    assert install in quality_scripts
    assert build in quality_scripts
