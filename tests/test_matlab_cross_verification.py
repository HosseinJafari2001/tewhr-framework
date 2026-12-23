"""Optional cross-verification tests against MATLAB R2025b benchmark CSVs.

Automatically skipped if the MATLAB-generated CSVs are absent so the
open-source Python framework remains 100% independent of proprietary software.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from tewhr.electrothermal import solve_module
from tewhr.materials import get_material_preset
from tewhr.power_electronics import ConverterUnit

ROOT = Path(__file__).resolve().parents[1]
ET_CSV = ROOT / "outputs" / "results" / "matlab_electrothermal_benchmark.csv"
PE_CSV = ROOT / "outputs" / "results" / "converter_eff_map.csv"


@pytest.mark.skipif(not ET_CSV.exists(), reason="MATLAB electrothermal benchmark CSV not generated.")
def test_python_vs_matlab_electrothermal_12_cases() -> None:
    df = pd.read_csv(ET_CSV)
    assert len(df) == 12

    max_rel_errs: dict[str, float] = {
        "T_h_K": 0.0,
        "T_c_K": 0.0,
        "I_A": 0.0,
        "P_elec_W": 0.0,
        "Q_h_W": 0.0,
        "Q_c_W": 0.0,
    }

    for row in df.itertuples(index=False):
        mat = get_material_preset(str(row.material_key))
        sol = solve_module(
            mat,
            T_hot_fluid=float(row.T_hot_fluid_K),
            T_cold_fluid=float(row.T_cold_fluid_K),
            R_th_h=float(row.R_th_h_K_W),
            R_th_c=float(row.R_th_c_K_W),
            load_ratio=float(row.load_ratio_m),
        )
        pairs = {
            "T_h_K": (sol.T_h_K, float(row.T_h_K)),
            "T_c_K": (sol.T_c_K, float(row.T_c_K)),
            "I_A": (sol.current_A, float(row.I_A)),
            "P_elec_W": (sol.P_elec_gross_W, float(row.P_elec_W)),
            "Q_h_W": (sol.Q_h_W, float(row.Q_h_W)),
            "Q_c_W": (sol.Q_c_W, float(row.Q_c_W)),
        }
        for field, (py_val, ml_val) in pairs.items():
            rel_err = abs(py_val - ml_val) / max(abs(ml_val), 1e-12)
            max_rel_errs[field] = max(max_rel_errs[field], rel_err)
            assert rel_err < 1e-3, (
                f"Case {row.case_id} ({row.material_key}) {field}: "
                f"Python={py_val:.8f}, MATLAB={ml_val:.8f}, rel_err={rel_err:.4%}"
            )

    assert max(max_rel_errs.values()) < 1e-3


@pytest.mark.skipif(not PE_CSV.exists(), reason="MATLAB converter efficiency map CSV not generated.")
def test_matlab_converter_eff_map_csv_loader() -> None:
    unit = ConverterUnit.from_efficiency_map_csv(
        PE_CSV, p_rated_W=3455.0, v_nom_V=81.14, eta_mppt=0.985, v_min_V=5.0, p_min_fraction=0.02
    )

    df = pd.read_csv(PE_CSV)
    assert not df["efficiency"].isna().any()
    assert float(df["efficiency"].max()) <= 0.97

    # Efficiency bounds & realistic part-load drop-off at 80 V
    r_10 = unit.evaluate(0.10 * 3455.0, 80.0)
    r_75 = unit.evaluate(0.75 * 3455.0, 80.0)
    assert r_10.is_active and r_75.is_active
    assert 0.0 <= r_10.eta_conv < 1.0
    assert 0.0 <= r_75.eta_conv < 1.0
    assert r_10.eta_conv < r_75.eta_conv

    # Cut-in shutdown thresholds
    r_low_v = unit.evaluate(1500.0, 4.0)
    r_low_p = unit.evaluate(40.0, 80.0)
    assert not r_low_v.is_active and r_low_v.p_out_W == 0.0
    assert not r_low_p.is_active and r_low_p.p_out_W == 0.0
