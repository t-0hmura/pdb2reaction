"""The Gaussian 16 and ORCA ``--calc-file`` templates in ``examples/calc_file/``.

Each template is loaded the way ``--calc-file`` loads it, and the input file it
writes is checked without running Gaussian or ORCA.
"""

from __future__ import annotations

from pathlib import Path

from ase import Atoms

from pdb2reaction.backends.custom import load_ase_calculator

TEMPLATES = Path(__file__).resolve().parents[1] / "examples" / "calc_file"
G16_VARS = ("G16_COMMAND", "G16_ROUTE", "G16_NPROCS", "G16_MEM", "G16_WORKDIR")
ORCA_VARS = ("ORCA_COMMAND", "ORCA_SIMPLE_INPUT", "ORCA_NPROCS", "ORCA_MAXCORE", "ORCA_WORKDIR")


def _water() -> Atoms:
    return Atoms("OH2", positions=[[0.0, 0.0, 0.0], [0.0, 0.757, 0.587], [0.0, -0.757, 0.587]])


def _load(name: str, **kwargs):
    return load_ase_calculator(str(TEMPLATES / name), **kwargs)


def _g16_input(calc) -> list[str]:
    # Energy only is requested: the route must still ask for forces.
    calc.write_input(_water(), properties=["energy"])
    return (Path(calc.directory) / "Gaussian.com").read_text().splitlines()


def test_g16_template_reads_environment(tmp_path, monkeypatch) -> None:
    monkeypatch.setenv("G16_COMMAND", "/opt/g16/g16")
    monkeypatch.setenv("G16_ROUTE", "PBE1PBE/6-31G(d) SCF=XQC")
    monkeypatch.setenv("G16_NPROCS", "16")
    monkeypatch.setenv("G16_MEM", "32GB")
    monkeypatch.setenv("G16_WORKDIR", str(tmp_path / "work"))

    first = _load("g16_calc.py", charge=-1, spin=2)
    second = _load("g16_calc.py", charge=-1, spin=2)

    assert first.command == "/opt/g16/g16 < PREFIX.com > PREFIX.log"
    assert Path(first.directory).parent == tmp_path / "work"
    assert first.directory != second.directory
    lines = _g16_input(first)
    for expected in ("%nprocshared=16", "%mem=32GB", "force", "PBE1PBE/6-31G(d) SCF=XQC", "-1 2"):
        assert expected in lines
    assert lines.count("force") == 1


def test_g16_template_defaults(tmp_path, monkeypatch) -> None:
    for name in G16_VARS:
        monkeypatch.delenv(name, raising=False)
    monkeypatch.chdir(tmp_path)

    calc = _load("g16_calc.py", charge=0, spin=1)

    assert calc.command == "g16 < PREFIX.com > PREFIX.log"
    assert Path(calc.directory).parent == tmp_path / "g16_runs"
    lines = _g16_input(calc)
    for expected in (
        "%nprocshared=4",
        "%mem=8GB",
        "force",
        "B3LYP/def2SVP EmpiricalDispersion=GD3BJ",
        "0 1",
    ):
        assert expected in lines


def _orca_input(calc) -> list[str]:
    calc.write_inputfiles(_water(), ["energy", "forces"])
    return [line.rstrip() for line in (Path(calc.directory) / "orca.inp").read_text().splitlines()]


def test_orca_template_reads_environment(tmp_path, monkeypatch) -> None:
    monkeypatch.setenv("ORCA_COMMAND", "/opt/orca/orca")
    monkeypatch.setenv("ORCA_SIMPLE_INPUT", "PBE0 D4 def2-TZVP")
    monkeypatch.setenv("ORCA_NPROCS", "8")
    monkeypatch.setenv("ORCA_MAXCORE", "3000")
    monkeypatch.setenv("ORCA_WORKDIR", str(tmp_path / "work"))

    first = _load("orca_calc.py", charge=1, spin=3)
    second = _load("orca_calc.py", charge=1, spin=3)

    assert first.profile.command == "/opt/orca/orca"
    assert Path(first.directory).parent == tmp_path / "work"
    assert first.directory != second.directory
    lines = _orca_input(first)
    assert lines[:3] == ["! PBE0 D4 def2-TZVP EnGrad", "%pal nprocs 8 end", "%maxcore 3000"]
    assert lines[3] == "*xyz 1 3"
    assert len(lines) == 4 + 3 + 1  # header, three atoms, closing "*"


def test_orca_template_defaults(tmp_path, monkeypatch) -> None:
    for name in ORCA_VARS:
        monkeypatch.delenv(name, raising=False)
    monkeypatch.setenv("PATH", str(tmp_path))  # no orca on PATH
    monkeypatch.chdir(tmp_path)

    calc = _load("orca_calc.py", charge=0, spin=1)

    assert calc.profile.command == "orca"
    assert Path(calc.directory).parent == tmp_path / "orca_runs"
    lines = _orca_input(calc)
    assert lines[:4] == ["! B3LYP D3BJ def2-SVP EnGrad", "%pal nprocs 4 end", "%maxcore 2000", "*xyz 0 1"]
