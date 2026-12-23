"""Run baseline TE-WHR case study, Araiz audit, waterfall, materials, Sobol & surrogate."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
from scipy.stats import spearmanr

from tewhr.config import load_baseline_config, load_literature_params
from tewhr.economics import CapexBreakdown, evaluate_dcf
from tewhr.sensitivity_surrogate import run_sobol_analysis, run_surrogate_sobol_analysis, train_surrogate_model
from tewhr.system import evaluate_system, run_waterfall_decomposition

ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT / "outputs" / "results"


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    cfg = load_baseline_config()
    lit = load_literature_params()

    # 1. Araiz et al. (2020) Benchmark Validation Audit
    t24 = lit["benchmark_validation_case"]["published_validation_targets"]["optimal_min_cost_delta_0p24"]
    bench_res = evaluate_system(cfg, material_name="bi2te3", mode="araiz_benchmark")
    inv_pub = float(t24["total_investment"]["value"])
    e_pub = float(t24["net_power_Wnet"]["value"]) * 7920.0 / 1000.0
    cap_pub = CapexBreakdown(inv_pub, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, inv_pub)
    eq10_t1 = evaluate_dcf(cap_pub, e_pub, cfg.economics, capex_timing="t1", enable_replacements=False, om_fraction_override=0.0, degradation_rate_override=0.0)
    dcf_t0 = evaluate_dcf(cap_pub, e_pub, cfg.economics, capex_timing="t0", enable_replacements=False, om_fraction_override=0.0, degradation_rate_override=0.0)
    dcf_om2 = evaluate_dcf(cap_pub, e_pub, cfg.economics, capex_timing="t0", enable_replacements=False, om_fraction_override=0.02, degradation_rate_override=0.0)

    # 2. Unified Industrial Baseline Case (230 degC Bi2Te3)
    base_res = evaluate_system(cfg, material_name="bi2te3", mode="industrial_system")

    # 3. 6-Stage Waterfall Decomposition
    waterfall = run_waterfall_decomposition(cfg, material_name="bi2te3")
    wf_df = pd.DataFrame([w.__dict__ for w in waterfall])
    wf_df.to_csv(RESULTS_DIR / "waterfall.csv", index=False)

    # 4. Panel A (230 C Oven) & Panel B (450 C Furnace) Material Comparison
    mat_rows: list[dict[str, object]] = []
    for panel_label, is_panel_b in (("Panel A: 230 C Curing Oven", False), ("Panel B: 450 C Furnace", True)):
        for mat_key in ("bi2te3", "mg2si_hms", "half_heusler"):
            r = evaluate_system(cfg, material_name=mat_key, mode="industrial_system", panel_b_furnace=is_panel_b)
            cap = r.economics.capex
            mat_rows.append(
                {
                    "panel": panel_label,
                    "material_key": mat_key,
                    "material_name": r.material.name,
                    "T_max_C": r.material.T_max_K - 273.15,
                    "max_T_h_C": r.nominal_array.max_T_h_K - 273.15,
                    "barrier_R_th_K_W": r.nominal_duct.barrier_R_th_K_W,
                    "n_active_blocks": r.nominal_duct.n_active_blocks,
                    "occupied_length_m": r.nominal_duct.occupied_length_m,
                    "mismatch_factor": r.nominal_array.mismatch_factor,
                    "nominal_p_gross_kW": r.nominal_array.P_mppt_W / 1000.0,
                    "nominal_p_net_kW": r.nominal_p_net_W / 1000.0,
                    "annual_net_energy_MWh": r.duty_cycle.annual_net_energy_MWh,
                    "capex_teg_kEUR": cap.capex_teg_eur / 1000.0,
                    "capex_hx_kEUR": (cap.capex_hot_hx_eur + cap.capex_cold_hx_eur) / 1000.0,
                    "capex_pe_kEUR": cap.capex_pe_eur / 1000.0,
                    "capex_aux_kEUR": cap.capex_aux_hw_eur / 1000.0,
                    "capex_bop_kEUR": cap.capex_bop_install_eur / 1000.0,
                    "pv_om_kEUR": r.economics.pv_om_eur / 1000.0,
                    "pv_repl_kEUR": r.economics.pv_replacements_eur / 1000.0,
                    "tco_kEUR": r.economics.tco_eur / 1000.0,
                    "lcoe_eur_MWh": r.economics.lcoe_eur_per_MWh,
                    "npv_kEUR": r.economics.npv_eur / 1000.0,
                    "payback_yr": r.economics.discounted_payback_yr,
                }
            )
    mat_df = pd.DataFrame(mat_rows)
    mat_df.to_csv(RESULTS_DIR / "materials_comparison.csv", index=False)

    # 5. Surrogate Model (GaussianProcessRegressor, LHS N = 300, seed = 42, parallel)
    surr_res = train_surrogate_model(cfg, material_name="bi2te3", n_samples=300, seed=42, model_type="gp", n_jobs=-1)
    parity_df = pd.DataFrame({"y_true_eur_MWh": surr_res.y_test_true, "y_pred_eur_MWh": surr_res.y_test_pred})
    parity_df.to_csv(RESULTS_DIR / "surrogate_parity.csv", index=False)

    # 6. Converged GP-Surrogate Sobol GSA (N_base = 4096 -> 49,152 evals, seed = 42)
    sobol_surr = run_surrogate_sobol_analysis(surr_res, n_base=4096, seed=42)
    sobol_surr.lcoe_df.to_csv(RESULTS_DIR / "sobol_indices_lcoe.csv", index=False)
    sobol_surr.lcoe_df.to_csv(RESULTS_DIR / "sobol_indices_lcoe_surrogate_4096.csv", index=False)

    # 7. Direct-Physics Cross-Check Sobol GSA (N_base = 256 -> 3,072 evals, seed = 42, parallel)
    sobol_phys = run_sobol_analysis(cfg, material_name="bi2te3", n_base=256, seed=42, n_jobs=-1)
    sobol_phys.lcoe_df.to_csv(RESULTS_DIR / "sobol_indices_lcoe_physics_256.csv", index=False)
    sobol_phys.energy_df.to_csv(RESULTS_DIR / "sobol_indices_energy.csv", index=False)

    # Cross-check alignment (surrogate N_base=2048 vs direct physics N_base=256)
    cmp = sobol_surr.lcoe_df[["parameter", "S1", "S1_conf", "ST", "ST_conf"]].merge(
        sobol_phys.lcoe_df[["parameter", "S1", "S1_conf", "ST", "ST_conf"]],
        on="parameter",
        suffixes=("_surr", "_phys"),
    )
    max_abs_diff_st = float((cmp["ST_surr"] - cmp["ST_phys"]).abs().max())
    rho_st = float(spearmanr(cmp["ST_surr"], cmp["ST_phys"]).statistic)
    s1_le_st_ci = bool((sobol_surr.lcoe_df["S1"] - sobol_surr.lcoe_df["S1_conf"] <= sobol_surr.lcoe_df["ST"] + sobol_surr.lcoe_df["ST_conf"]).all())
    s1_le_st_raw = bool((sobol_surr.lcoe_df["S1"] <= sobol_surr.lcoe_df["ST"] + 0.01).all())

    summary = {
        "araiz_benchmark_audit": {
            "published_W_gen": float(t24["gross_power_Wgen"]["value"]),
            "simulated_W_gen": bench_res.nominal_array.P_ideal_W,
            "published_W_aux": float(t24["aux_fan_power_Waux"]["value"]),
            "simulated_W_aux": bench_res.nominal_p_aux_hot_W,
            "published_W_net": float(t24["net_power_Wnet"]["value"]),
            "simulated_W_net": bench_res.nominal_p_net_W,
            "published_T_out_C": float(t24["gas_outlet_temp"]["value"]),
            "simulated_T_out_C": bench_res.nominal_duct.T_hot_out_K - 273.15,
            "published_capex_eur": inv_pub,
            "simulated_capex_eur": bench_res.economics.capex.total_capex_eur,
            "simulated_lcoe_t0_m0_ceur_kWh": bench_res.economics.lcoe_ceur_per_kWh,
            "audit_published_data_eq10_t1_ceur_kWh": eq10_t1.lcoe_ceur_per_kWh,
            "audit_published_data_t0_m0_ceur_kWh": dcf_t0.lcoe_ceur_per_kWh,
            "audit_published_data_t0_om2_ceur_kWh": dcf_om2.lcoe_ceur_per_kWh,
            "paper_reported_lcoe_ceur_kWh": float(t24["lcoe_reported"]["value"]),
        },
        "industrial_baseline_bi2te3": {
            "n_modules": base_res.n_modules,
            "n_converters": base_res.converter_bank.n_converters,
            "converter_unit_rated_W": base_res.converter_bank.unit.p_rated_W,
            "nominal_v_string_V": base_res.nominal_v_string_V,
            "nominal_i_per_converter_A": base_res.nominal_i_converter_A,
            "nominal_mismatch_factor": base_res.nominal_array.mismatch_factor,
            "nominal_eta_conv": base_res.nominal_eta_conv,
            "nominal_p_gross_kW": base_res.nominal_array.P_mppt_W / 1000.0,
            "nominal_p_net_kW": base_res.nominal_p_net_W / 1000.0,
            "annual_net_energy_MWh": base_res.duty_cycle.annual_net_energy_MWh,
            "yield_ratio_vs_steady": base_res.duty_cycle.yield_ratio_vs_steady,
            "weighted_system_efficiency_pct": base_res.duty_cycle.weighted_system_efficiency * 100.0,
            "total_capex_kEUR": base_res.economics.capex.total_capex_eur / 1000.0,
            "tco_kEUR": base_res.economics.tco_eur / 1000.0,
            "lcoe_eur_MWh": base_res.economics.lcoe_eur_per_MWh,
            "npv_kEUR": base_res.economics.npv_eur / 1000.0,
            "discounted_payback_yr": base_res.economics.discounted_payback_yr,
        },
        "surrogate_metrics": {
            "model_type": surr_res.model_type,
            "n_samples": surr_res.n_samples,
            "cv_r2_mean": surr_res.cv_r2_mean,
            "cv_r2_std": surr_res.cv_r2_std,
            "cv_rmse_eur_MWh": surr_res.cv_rmse_mean,
            "test_r2": surr_res.test_r2,
            "test_rmse_eur_MWh": surr_res.test_rmse,
            "test_mae_eur_MWh": surr_res.test_mae,
            "physics_ms_per_eval": surr_res.physics_ms_per_eval,
            "surrogate_ms_per_eval": surr_res.surrogate_ms_per_eval,
            "speedup_factor": surr_res.speedup_factor,
        },
        "sobol_surrogate_4096_n_evaluations": sobol_surr.n_evaluations,
        "sobol_physics_256_n_evaluations": sobol_phys.n_evaluations,
        "sobol_crosscheck": {
            "max_abs_diff_ST": max_abs_diff_st,
            "spearman_rank_corr_ST": rho_st,
            "surrogate_s1_le_st_within_95ci": s1_le_st_ci,
            "surrogate_s1_le_st_plus_0p01": s1_le_st_raw,
        },
    }
    (RESULTS_DIR / "baseline_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    # Clean console report
    print("=== ARAIZ ET AL. (2020) BENCHMARK AUDIT (S=10 mm, phi=0.24) ===")
    a = summary["araiz_benchmark_audit"]
    print(f"  Gross Power : sim {a['simulated_W_gen']:,.0f} W  vs pub {a['published_W_gen']:,.0f} W")
    print(f"  Fan Aux     : sim {a['simulated_W_aux']:,.0f} W  vs pub {a['published_W_aux']:,.0f} W")
    print(f"  Net Power   : sim {a['simulated_W_net']:,.0f} W  vs pub {a['published_W_net']:,.0f} W")
    print(f"  T_hot_out   : sim {a['simulated_T_out_C']:.1f} C   vs pub {a['published_T_out_C']:.1f} C")
    print(f"  CAPEX       : sim {a['simulated_capex_eur']:,.0f} EUR vs pub {a['published_capex_eur']:,.0f} EUR")
    print(f"  LCOE Audit  : Eq10(t=1,M=0)={a['audit_published_data_eq10_t1_ceur_kWh']:.2f} | "
          f"t=0(M=0)={a['audit_published_data_t0_m0_ceur_kWh']:.2f} | "
          f"t=0(2% OM)={a['audit_published_data_t0_om2_ceur_kWh']:.2f} | "
          f"Paper={a['paper_reported_lcoe_ceur_kWh']:.1f} cEUR/kWh")

    print("\n=== UNIFIED INDUSTRIAL BASELINE (Bi2Te3, 230 C, 4-State Cycle) ===")
    b = summary["industrial_baseline_bi2te3"]
    print(f"  Modules/PE  : {b['n_modules']:,} TEMs | {b['n_converters']} x {b['converter_unit_rated_W']:,.0f} W converters "
          f"({b['nominal_v_string_V']:.1f} V, {b['nominal_i_per_converter_A']:.1f} A/conv)")
    print(f"  Efficiency  : mismatch={b['nominal_mismatch_factor']:.3f}, eta_conv={b['nominal_eta_conv']:.3f}, "
          f"sys_eff={b['weighted_system_efficiency_pct']:.2f}%")
    print(f"  Yield/Econ  : {b['annual_net_energy_MWh']:.1f} MWh/yr (CF_duty={b['yield_ratio_vs_steady']:.3f}) | "
          f"TCO={b['tco_kEUR']:.1f} kEUR | LCOE={b['lcoe_eur_MWh']:.1f} EUR/MWh")

    print("\n=== WATERFALL DECOMPOSITION ===")
    for w in waterfall:
        lbl = w.stage.replace("\n", " ")
        print(f"  {lbl:<28s}: {w.annual_net_energy_MWh:7.1f} MWh/yr ({w.delta_energy_MWh:+7.1f}) | "
              f"TCO = {w.tco_kEUR:6.2f} kEUR | LCOE = {w.lcoe_eur_per_MWh:6.1f} EUR/MWh")

    print("\n=== MATERIALS COMPARISON (Panel A vs Panel B) ===")
    print(mat_df[["panel", "material_name", "max_T_h_C", "barrier_R_th_K_W", "annual_net_energy_MWh", "tco_kEUR", "lcoe_eur_MWh"]].to_string(index=False))

    print("\n=== CONVERGED SOBOL DRIVERS (LCOE — GP Surrogate N_base=4096) ===")
    print(sobol_surr.lcoe_df.to_string(index=False))

    print("\n=== DIRECT-PHYSICS SOBOL CROSS-CHECK (LCOE — N_base=256) ===")
    print(sobol_phys.lcoe_df.to_string(index=False))
    print(f"  Cross-check: max |ΔS_T| = {max_abs_diff_st:.4f} | Spearman ρ = {rho_st:.4f} | "
          f"S1<=ST (95% CI): {s1_le_st_ci} | S1<=ST+0.01: {s1_le_st_raw}")

    print("\n=== SURROGATE METRICS (GaussianProcessRegressor) ===")
    s = summary["surrogate_metrics"]
    print(f"  CV R2 = {s['cv_r2_mean']:.4f} +/- {s['cv_r2_std']:.4f} | CV RMSE = {s['cv_rmse_eur_MWh']:.2f} EUR/MWh")
    print(f"  Test R2 = {s['test_r2']:.4f} | Test RMSE = {s['test_rmse_eur_MWh']:.2f} EUR/MWh | Speedup = {s['speedup_factor']:,.0f}x")
    print(f"\nSaved all result files to: {RESULTS_DIR}")


if __name__ == "__main__":
    main()
