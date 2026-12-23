"""Unit tests for DC-DC converter loss model, MPPT, cut-in, and CSV map loader."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from tewhr.power_electronics import ConverterUnit, ModularConverterBank


def test_converter_efficiency_bounds_and_part_load_dropoff() -> None:
    unit = ConverterUnit.from_per_unit(
        p_rated_W=3500.0,
        v_nom_V=80.0,
        c0=0.008,
        c1=0.022,
        c2=0.015,
        eta_mppt=0.985,
        v_min_V=15.0,
        p_min_fraction=0.02,
    )
    etas = []
    for frac in (0.05, 0.10, 0.25, 0.50, 0.75, 1.00):
        res = unit.evaluate(frac * 3500.0, 80.0)
        assert res.is_active
        assert 0.0 <= res.eta_conv < 1.0
        assert res.eta_conv <= 0.97  # Montecucco empirical peak upper bound
        etas.append(res.eta_conv)

    # Part-load drop-off at 10% vs 75%
    assert etas[1] < etas[4]
    # Also strictly less at 5% than 10%
    assert etas[0] < etas[1]


def test_converter_cut_in_thresholds() -> None:
    unit = ConverterUnit.from_per_unit(
        p_rated_W=3500.0, v_nom_V=80.0, c0=0.008, c1=0.022, c2=0.015,
        eta_mppt=0.985, v_min_V=15.0, p_min_fraction=0.02,
    )
    low_v = unit.evaluate(1000.0, 10.0)
    assert not low_v.is_active and low_v.p_out_W == 0.0

    low_p = unit.evaluate(40.0, 80.0)
    assert not low_p.is_active and low_p.p_out_W == 0.0


def test_per_unit_scaling_invariance() -> None:
    u_small = ConverterUnit.from_per_unit(1000.0, 60.0, 0.008, 0.022, 0.015)
    u_large = ConverterUnit.from_per_unit(5000.0, 120.0, 0.008, 0.022, 0.015)
    r_small = u_small.evaluate(600.0, 60.0)
    r_large = u_large.evaluate(3000.0, 120.0)
    assert r_small.eta_conv == pytest.approx(r_large.eta_conv, rel=1e-9)


def test_modular_bank_sizing() -> None:
    bank = ModularConverterBank.size_bank(
        p_array_nom_W=45000.0,
        v_string_nom_V=85.0,
        target_unit_power_W=3500.0,
        sizing_margin=1.15,
        c0=0.008,
        c1=0.022,
        c2=0.015,
    )
    assert bank.n_converters >= 15
    assert bank.total_rated_power_W == pytest.approx(45000.0 * 1.15, rel=1e-6)
    res = bank.evaluate_array(45000.0, 85.0)
    assert 0.90 < res.eta_conv <= 0.97


def test_from_efficiency_map_csv(tmp_path: Path) -> None:
    csv_file = tmp_path / "simulink_eff_map.csv"
    df = pd.DataFrame(
        [
            {"p_in_frac": 0.1, "v_in_V": 40.0, "efficiency": 0.85},
            {"p_in_frac": 0.5, "v_in_V": 40.0, "efficiency": 0.94},
            {"p_in_frac": 1.0, "v_in_V": 40.0, "efficiency": 0.92},
            {"p_in_frac": 0.1, "v_in_V": 80.0, "efficiency": 0.88},
            {"p_in_frac": 0.5, "v_in_V": 80.0, "efficiency": 0.96},
            {"p_in_frac": 1.0, "v_in_V": 80.0, "efficiency": 0.95},
        ]
    )
    df.to_csv(csv_file, index=False)
    unit = ConverterUnit.from_efficiency_map_csv(csv_file, p_rated_W=2000.0, v_nom_V=80.0, eta_mppt=1.0)
    res = unit.evaluate(1000.0, 80.0)
    assert res.eta_conv == pytest.approx(0.96, abs=1e-4)
    res_mid = unit.evaluate(1000.0, 60.0)
    assert res_mid.eta_conv == pytest.approx(0.95, abs=1e-4)
