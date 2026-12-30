"""CPU regressions for the DFT calculator and workflow."""

import numpy as np
import pytest
from click import BadParameter
from click.testing import CliRunner

from pdb2reaction.core.dft_settings import resolve_dft_settings


def _run_dft(tmp_path, config, method, *, atom="He", spin=1):
    from pdb2reaction.cli import cli

    xyz = tmp_path / "molecule.xyz"
    xyz.write_text(f"1\n\n{atom} 0 0 0\n")
    yaml = tmp_path / "config.yaml"
    yaml.write_text(config)
    return CliRunner().invoke(cli, [
        "dft", "-i", str(xyz), "-q", "0", "-m", str(spin), "--engine", "cpu",
        "--func-basis", method, "--config", str(yaml),
        "--out-dir", str(tmp_path / "result"),
    ])


def test_dft_freezes_last_yaml_atom(tmp_path):
    pytest.importorskip("pyscf")
    result = _run_dft(tmp_path, "geom:\n  freeze_atoms: [1]\n", "hf/sto-3g")
    assert result.exit_code == 0, result.output


def test_dft_factory_forwards_charge_and_spin():
    from pdb2reaction.backends import create_calculator

    calc = create_calculator(
        backend="dft", charge=1, spin=2,
        dft_settings={"func_basis": "hf/sto-3g", "engine": "cpu"},
    )
    assert (calc.settings.charge, calc.settings.multiplicity) == (1, 2)


def test_explicit_func_basis_overrides_yaml_split_fields():
    config = {"dft": {"functional": "pbe", "basis": "def2-svp"}}
    settings = resolve_dft_settings(config, cli_values={"func_basis": "hf/sto-3g"})
    assert settings.func_basis == "hf/sto-3g"


def test_conflicting_explicit_basis_still_fails():
    with pytest.raises(BadParameter, match="conflicts.*basis"):
        resolve_dft_settings({}, cli_values={"func_basis": "hf/sto-3g", "basis": "def2-svp"})


def test_standalone_func_basis_overrides_yaml_split_fields(tmp_path):
    pytest.importorskip("pyscf")
    result = _run_dft(tmp_path, "dft:\n  functional: pbe\n  basis: def2-svp\n", "hf/sto-3g")
    assert result.exit_code == 0, result.output


@pytest.mark.parametrize(("method", "atom", "spin"), [("rhf", "He", 1), ("uhf", "H", 2)])
def test_standalone_dft_hf_aliases(tmp_path, method, atom, spin):
    pytest.importorskip("pyscf")
    result = _run_dft(tmp_path, "{}", f"{method}/sto-3g", atom=atom, spin=spin)
    assert result.exit_code == 0, result.output


def test_open_shell_vv10_disables_analytical_hessian():
    pytest.importorskip("pyscf")
    from pdb2reaction.backends import create_calculator

    def supports(functional, spin):
        calc = create_calculator(backend="dft", dft_settings={
            "func_basis": f"{functional}/sto-3g", "engine": "cpu", "multiplicity": spin,
        })
        return calc._supports_analytical_hessian()

    assert supports("wb97m-v", 1)
    assert supports("pbe", 2)
    assert not supports("wb97m-v", 2)


def test_pyscf_attribute_accepts_yaml_exponent():
    scf = pytest.importorskip("pyscf.scf")
    gto = pytest.importorskip("pyscf.gto")
    import yaml

    from pdb2reaction.backends.pyscf_dft import _apply_attributes

    mf = scf.RHF(gto.M(atom="He 0 0 0", basis="sto-3g", verbose=0))
    values = yaml.safe_load("conv_tol: 1e-8\ninit_guess: '1e-8'\n")
    _apply_attributes(mf, values, "pyscf.mf")
    assert mf.conv_tol == 1e-8
    assert mf.init_guess == "1e-8"


@pytest.mark.parametrize("quantity", ["charge", "spin"])
def test_open_shell_iao_conserves_charge_and_spin(quantity):
    dft = pytest.importorskip("pyscf.dft")
    gto = pytest.importorskip("pyscf.gto")
    from pdb2reaction.workflows.dft import _compute_atomic_charges, _compute_atomic_spin_densities

    mol = gto.M(atom="O 0 0 0; H 0 0 0.97", basis="def2-svp", spin=1, verbose=0)
    mf = dft.UKS(mol, xc="b3lyp")
    mf.grids.level = 1
    mf.kernel()
    assert mf.converged
    populations = _compute_atomic_charges if quantity == "charge" else _compute_atomic_spin_densities
    np.testing.assert_allclose(sum(populations(mol, mf)["iao"]), getattr(mol, quantity), atol=1e-8, rtol=0.0)


def test_yaml_pyscf_exponent_survives_backend_settings_roundtrip():
    import yaml

    config = yaml.safe_load("dft: {pyscf: {mf: {conv_tol: 1e-8}}}")
    settings = resolve_dft_settings(config)
    reloaded = resolve_dft_settings({"dft_settings": settings.to_dict()})
    assert reloaded.conv_tol == 1e-8
