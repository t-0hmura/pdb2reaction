from __future__ import annotations

import json
from unittest.mock import Mock

import pandas as pd
import pytest
from click.testing import CliRunner


@pytest.mark.parametrize("plot", [True, False])
def test_plot_only_csv_does_not_claim_calculator_provenance(tmp_path, monkeypatch, plot) -> None:
    from pdb2reaction.cli import cli as root_cli
    from pdb2reaction.workflows import scan3d

    rows = []
    for i, d1 in enumerate((1.0, 2.0)):
        for j, d2 in enumerate((1.5, 2.5)):
            for k, d3 in enumerate((2.0, 3.0)):
                rows.append(
                    {
                        "i": i,
                        "j": j,
                        "k": k,
                        "d1_A": d1,
                        "d2_A": d2,
                        "d3_A": d3,
                        "energy_hartree": float(i + 2 * j + 4 * k) / 1000.0,
                    }
                )
    csv_path = tmp_path / "surface.csv"
    pd.DataFrame(rows).to_csv(csv_path, index=False)

    monkeypatch.setattr(scan3d, "_VOLUME_GRID_N", 3)
    support = Mock(wraps=scan3d._rbf_support_3d)
    monkeypatch.setattr(scan3d, "_rbf_support_3d", support)
    out_dir = tmp_path / "out"
    result = CliRunner().invoke(
        root_cli,
        [
            "scan3d",
            "--csv",
            str(csv_path),
            "--out-json",
            "--out-dir",
            str(out_dir),
            "--plot" if plot else "--no-plot",
        ],
    )

    assert result.exit_code == 0, result.output
    assert support.call_count == int(plot)
    assert (out_dir / "scan3d_density.html").is_file() is plot
    payload = json.loads((out_dir / "result.json").read_text(encoding="utf-8"))
    assert payload["scientific_status"] == "success"
    assert payload["backend"] is None
    assert payload["model"] is None
    assert payload["mlip_backend"] is None
    assert payload["mlip_model"] is None
    assert payload["mlip_model_label"] is None
    assert payload["mlip_task"] is None
    assert payload["mlip_precision"] is None
    assert payload["charge"] is None
    assert payload["spin"] is None
    assert payload["solvent"] is None


def test_fresh_scan3d_preserves_calculator_and_solvent_provenance() -> None:
    from pdb2reaction.workflows.scan3d import _result_calculator_fields

    fields = _result_calculator_fields(
        {
            "backend": "orb",
            "model": "orb_v3_conservative_omol",
            "precision": "float64",
            "solvent": "water",
        },
        backend="uma",
        charge=-1,
        spin=2,
        plot_only=False,
    )

    assert fields == {
        "charge": -1,
        "spin": 2,
        "backend": "orb",
        "model": "orb_v3_conservative_omol",
        "mlip_backend": "orb",
        "mlip_model": "orb_v3_conservative_omol",
        "mlip_model_label": "ORB-v3-conservative-OMol",
        "mlip_task": None,
        "mlip_precision": "fp64",
        "mlip_compiled": False,
        "primary_method": "mlip",
        "primary_method_label": "MLIP",
        "solvent": "water",
    }
