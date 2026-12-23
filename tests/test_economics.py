"""Unit tests for DCF economics, CRF identity, anti-double-counting, and Araiz audit."""

from __future__ import annotations

import pytest

from tewhr.config import load_baseline_config, load_literature_params
from tewhr.economics import (
    CapexBreakdown,
    capital_recovery_factor,
    compute_capex_breakdown,
    evaluate_dcf,
    present_value_factor,
)
from tewhr.system import evaluate_system, run_waterfall_decomposition


def test_lcoe_closed_form_crf_identity() -> None:
    cfg = load_baseline_config()
    capex = CapexBreakdown(288000.0, 7560.0, 120000.0, 20000.0, 4000.0, 0.0, 87912.0, 527472.0)
    e_annual = 300_000.0  # kWh/yr
    res = evaluate_dcf(
        capex, e_annual, cfg.economics,
        capex_timing="t0", enable_replacements=False, degradation_rate_override=0.0,
    )
    crf = capital_recovery_factor(cfg.economics.discount_rate, cfg.economics.project_lifetime_yr)
    om = cfg.economics.om_fraction * capex.total_capex_eur
    lcoe_closed = (capex.total_capex_eur * crf + om) / e_annual
    assert res.lcoe_eur_per_kWh == pytest.approx(lcoe_closed, rel=1e-10)
    assert res.tco_eur == pytest.approx(
        capex.total_capex_eur + om * present_value_factor(cfg.economics.discount_rate, cfg.economics.project_lifetime_yr),
        rel=1e-10,
    )


def test_double_counting_guard() -> None:
    cfg = load_baseline_config()
    with pytest.raises(ValueError, match="Double-counting guard"):
        compute_capex_breakdown(
            14400, 20.0, 280, 30.0, 1.4e6, 7440.0, 50000.0, cfg.economics,
            duct_area_m2=96.0, include_bop=True, include_araiz_extra=True,
        )


def test_araiz_table4_literature_audit() -> None:
    """Reproduce exact dual-convention audit flagged in configs/literature_params.yaml."""
    cfg = load_baseline_config()
    lit = load_literature_params()
    targets = lit["benchmark_validation_case"]["published_validation_targets"]

    for key in ("optimal_min_cost_delta_0p24", "optimal_max_power_delta_0p40"):
        case = targets[key]
        inv = float(case["total_investment"]["value"])
        w_net = float(case["net_power_Wnet"]["value"])
        e_yr_exact = w_net * 7920.0 / 1000.0
        capex = CapexBreakdown(inv, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, inv)

        # Literal Eq. (10) (t=1, M=0)
        res_t1 = evaluate_dcf(
            capex, e_yr_exact, cfg.economics,
            capex_timing="t1", enable_replacements=False, om_fraction_override=0.0, degradation_rate_override=0.0,
        )
        assert res_t1.lcoe_ceur_per_kWh == pytest.approx(float(case["lcoe_recomputed_eq10_t1"]["value"]), abs=0.02)

        # Standard t=0 DCF (M=0)
        res_t0 = evaluate_dcf(
            capex, e_yr_exact, cfg.economics,
            capex_timing="t0", enable_replacements=False, om_fraction_override=0.0, degradation_rate_override=0.0,
        )
        assert res_t0.lcoe_ceur_per_kWh == pytest.approx(float(case["lcoe_recomputed_t0_m0"]["value"]), abs=0.02)

        # Implied ~2%/yr O&M matches Table 4 printed LCOE
        res_om2 = evaluate_dcf(
            capex, e_yr_exact, cfg.economics,
            capex_timing="t0", enable_replacements=False, om_fraction_override=0.02, degradation_rate_override=0.0,
        )
        assert res_om2.lcoe_ceur_per_kWh == pytest.approx(float(case["lcoe_reported"]["value"]), abs=0.05)


def test_araiz_benchmark_physics_reproduction() -> None:
    """Verify pure Araiz (2020) benchmark mode tracks Table 3-4 within +-12%."""
    cfg = load_baseline_config()
    lit = load_literature_params()
    t24 = lit["benchmark_validation_case"]["published_validation_targets"]["optimal_min_cost_delta_0p24"]

    res = evaluate_system(cfg, material_name="bi2te3", mode="araiz_benchmark")
    assert res.nominal_p_aux_cool_W == 0.0
    assert res.economics.capex.capex_bop_install_eur == 0.0
    assert res.economics.capex.capex_extra_eur > 0.0
    assert res.economics.pv_replacements_eur == 0.0

    assert res.nominal_array.P_ideal_W == pytest.approx(float(t24["gross_power_Wgen"]["value"]), rel=0.12)
    assert res.nominal_p_aux_hot_W == pytest.approx(float(t24["aux_fan_power_Waux"]["value"]), rel=0.05)
    assert res.nominal_p_net_W == pytest.approx(float(t24["net_power_Wnet"]["value"]), rel=0.12)
    assert (res.nominal_duct.T_hot_out_K - 273.15) == pytest.approx(float(t24["gas_outlet_temp"]["value"]), abs=12.0)
    assert res.economics.capex.total_capex_eur == pytest.approx(float(t24["total_investment"]["value"]), rel=0.12)


def test_waterfall_stage4_no_teg_replacement_leakage() -> None:
    """Stage 4 TCO jump must equal ONLY capex_pe + pv_repl_pe (no TEG replacement)."""
    cfg = load_baseline_config()
    stages = run_waterfall_decomposition(cfg, material_name="bi2te3")
    res_s4 = evaluate_system(
        cfg, material_name="bi2te3", mode="industrial_system",
        use_mismatch=True, use_power_electronics=True, use_active_cooling=False, use_duty_cycle=False,
    )
    capex_pe = res_s4.economics.capex.capex_pe_eur
    ec = cfg.economics
    pv_repl_pe = sum(
        capex_pe / ((1.0 + ec.discount_rate) ** y)
        for y in range(ec.pe_lifetime_yr, ec.project_lifetime_yr, ec.pe_lifetime_yr)
    )
    delta_tco_eur = (stages[3].tco_kEUR - stages[2].tco_kEUR) * 1000.0
    assert delta_tco_eur == pytest.approx(capex_pe + pv_repl_pe, abs=1.0)
    # Confirm Year-15 TEG replacement (~90.8 kEUR) did NOT leak into Stage 4
    assert delta_tco_eur < 50_000.0
