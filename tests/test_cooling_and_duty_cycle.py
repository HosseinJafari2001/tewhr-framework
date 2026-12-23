"""Unit tests for coupled auxiliary cooling and duty-cycle energy integration."""

from __future__ import annotations

import pytest

from tewhr.cooling import (
    auxiliary_cooling_power,
    cold_side_thermal_resistance,
    compute_net_power,
    hot_side_fan_power,
)
from tewhr.duty_cycle import DutyCycleProfile, OperatingState, StateEvaluation, evaluate_duty_cycle


def test_cooling_resistance_monotonic_and_cubic_law() -> None:
    r_low = cold_side_thermal_resistance(0.5, 0.08, 0.20, 0.8)
    r_nom = cold_side_thermal_resistance(1.0, 0.08, 0.20, 0.8)
    r_hi = cold_side_thermal_resistance(2.0, 0.08, 0.20, 0.8)
    assert r_low > r_nom > r_hi > 0.08

    p_nom = auxiliary_cooling_power(1.0, 2500.0)
    p_2x = auxiliary_cooling_power(2.0, 2500.0)
    assert p_2x == pytest.approx(8.0 * p_nom, rel=1e-12)


def test_net_power_non_negative_and_fan_scaling() -> None:
    res_neg = compute_net_power(p_conv_out_W=2000.0, p_aux_cool_W=1500.0, p_aux_hot_W=1000.0)
    assert res_neg.p_net_W == 0.0

    p_fan = hot_side_fan_power(15.63, 30.0, 11.111111, 0.70, gas_flow_scale=1.0)
    # Matches Araiz Table 3 (S=10 mm, delta=0.24): ~7440 W
    assert p_fan == pytest.approx(7440.0, rel=0.01)


def test_energy_weighted_duty_cycle_efficiency() -> None:
    profile = DutyCycleProfile(
        name="two_state",
        states=(
            OperatingState("full", 4000.0, 500.0, 1.0, 286.15),
            OperatingState("idle", 1000.0, 320.0, 0.2, 286.15),
        ),
    )

    def _eval(st: OperatingState) -> StateEvaluation:
        if st.name == "full":
            return StateEvaluation(50000.0, 48000.0, 8000.0, 40000.0, 1_000_000.0, 950_000.0, 0.96, 0.95)
        # Tiny flow creates artificially huge instantaneous eta if improperly averaged
        return StateEvaluation(500.0, 400.0, 100.0, 300.0, 500.0, 200.0, 0.80, 0.90)

    res = evaluate_duty_cycle(profile, _eval)
    expected_e_net = (4000.0 * 40000.0 + 1000.0 * 300.0) / 1000.0
    expected_qh = (4000.0 * 1_000_000.0 + 1000.0 * 500.0) / 1000.0
    assert res.annual_net_energy_kWh == pytest.approx(expected_e_net, rel=1e-9)
    assert res.weighted_system_efficiency == pytest.approx(expected_e_net / expected_qh, rel=1e-9)
    assert res.annual_net_energy_kWh < res.nominal_steady_energy_kWh
    assert res.yield_ratio_vs_steady < 1.0
