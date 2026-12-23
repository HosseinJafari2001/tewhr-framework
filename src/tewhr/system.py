"""End-to-end coupled TE-WHR system evaluator and waterfall loss decomposition."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from tewhr.config import SystemConfig
from tewhr.cooling import (
    auxiliary_cooling_power,
    cold_side_thermal_resistance,
    compute_net_power,
    hot_side_fan_power,
)
from tewhr.duty_cycle import DutyCycleProfile, DutyCycleResult, OperatingState, StateEvaluation, evaluate_duty_cycle
from tewhr.economics import EconomicsResult, compute_capex_breakdown, evaluate_dcf
from tewhr.electrothermal import (
    ArrayMismatchResult,
    DuctSolution,
    solve_array_mismatch,
    solve_axial_duct,
    solve_barrier_resistance_for_Tmax,
    solve_module,
)
from tewhr.materials import ThermoelectricMaterial, get_material_preset
from tewhr.power_electronics import ConverterUnit, ModularConverterBank


@dataclass(frozen=True)
class SystemEvaluationResult:
    """Complete system-level electrothermal, PE, duty-cycle, and DCF result."""

    material: ThermoelectricMaterial
    mode: str
    n_modules: int
    flow_ratio: float
    nominal_duct: DuctSolution
    nominal_array: ArrayMismatchResult
    converter_bank: ModularConverterBank
    duty_cycle: DutyCycleResult
    economics: EconomicsResult
    nominal_p_aux_cool_W: float
    nominal_p_aux_hot_W: float
    nominal_p_conv_out_W: float
    nominal_p_net_W: float
    nominal_eta_conv: float
    nominal_eta_pe_total: float
    nominal_v_string_V: float
    nominal_i_converter_A: float


@dataclass(frozen=True)
class WaterfallStage:
    """Single progressive stage in the Idealized -> Coupled System waterfall."""

    stage: str
    annual_net_energy_MWh: float
    delta_energy_MWh: float
    avg_net_power_kW: float
    lcoe_eur_per_MWh: float
    tco_kEUR: float
    note: str


def _resolve_material(config: SystemConfig, material_name: str, cost_override: float | None = None) -> ThermoelectricMaterial:
    mat = get_material_preset(material_name)
    if cost_override is not None:
        return mat.with_unit_cost(cost_override)
    if mat.key in config.economics.teg_costs_eur_per_module:
        return mat.with_unit_cost(config.economics.teg_costs_eur_per_module[mat.key])
    return mat


def _build_profile(
    config: SystemConfig,
    *,
    T_hot_in_nom_K: float,
    use_duty_cycle: bool,
    panel_b_mode: bool,
) -> DutyCycleProfile:
    hours = config.waste_heat.annual_operating_hours
    t_amb = config.waste_heat.T_amb_K
    if not use_duty_cycle:
        return DutyCycleProfile.steady_profile(hours=hours, T_hot_in_K=T_hot_in_nom_K, T_amb_K=t_amb)

    if panel_b_mode:
        dt_nom = T_hot_in_nom_K - t_amb
        factors = config.furnace_panel_b.state_delta_T_factors
        tuples = tuple(
            (st.name, st.fraction_of_hours, t_amb + dt_nom * f, st.gas_flow_scale)
            for st, f in zip(config.duty_cycle.states, factors)
        )
        return DutyCycleProfile.industrial_from_config(
            name="Industrial 4-State Furnace Profile (450 C)",
            total_hours=hours,
            T_amb_K=t_amb,
            state_tuples=tuples,
        )

    tuples = tuple(
        (st.name, st.fraction_of_hours, st.T_hot_in_K, st.gas_flow_scale)
        for st in config.duty_cycle.states
    )
    return DutyCycleProfile.industrial_from_config(
        name=config.duty_cycle.name,
        total_hours=hours,
        T_amb_K=t_amb,
        state_tuples=tuples,
    )


def evaluate_system(
    config: SystemConfig,
    material_name: str = "bi2te3",
    *,
    mode: str = "industrial_system",
    flow_ratio: float | None = None,
    n_modules_override: int | None = None,
    panel_b_furnace: bool = False,
    teg_unit_cost_override: float | None = None,
    enforce_Tmax: bool = True,
    use_mismatch: bool | None = None,
    use_power_electronics: bool | None = None,
    use_active_cooling: bool | None = None,
    use_duty_cycle: bool | None = None,
    converter_eff_map_csv: str | Path | None = None,
) -> SystemEvaluationResult:
    """Evaluate a complete TE-WHR system end-to-end.

    Modes:
        - ``"industrial_system"``: Full unified framework (HX resistance, axial
          mismatch, modular DC-DC MPPT, active cooling + ID fan, 4-state duty
          cycle, unified BoP/O&M/replacement DCF).
        - ``"araiz_benchmark"``: Pure Araiz et al. (2020) reproduction (no active
          cold-side cooling, no PE, no mismatch, steady 7920 h/yr, Araiz C_extra,
          no BoP double-counting, no mid-life replacements).
    """
    if mode not in ("industrial_system", "araiz_benchmark"):
        raise ValueError(f"Unknown mode '{mode}'.")

    is_bench = mode == "araiz_benchmark"
    flag_mismatch = (not is_bench) if use_mismatch is None else use_mismatch
    flag_pe = (not is_bench) if use_power_electronics is None else use_power_electronics
    flag_active_cool = (not is_bench) if use_active_cooling is None else use_active_cooling
    flag_duty_cycle = (not is_bench) if use_duty_cycle is None else use_duty_cycle

    mat = _resolve_material(config, material_name, teg_unit_cost_override)
    wh = config.waste_heat
    hx = config.hx
    cl = config.cooling
    pe_cfg = config.power_electronics
    ec = config.economics

    f_ratio = cl.flow_ratio_nom if flow_ratio is None else float(flow_ratio)
    n_blocks = wh.n_axial_blocks
    n_modules = config.total_modules if n_modules_override is None else max(n_blocks, int(round(n_modules_override / n_blocks)) * n_blocks)
    mods_per_block = n_modules // n_blocks

    t_hot_nom = config.furnace_panel_b.T_hot_in_K if panel_b_furnace else wh.T_hot_in_K
    t_out_min = config.furnace_panel_b.T_hot_out_min_K if panel_b_furnace else wh.T_hot_out_min_K

    r_th_c = cold_side_thermal_resistance(
        f_ratio, cl.R_th_c_fixed_K_W, cl.R_th_c_conv_nom_K_W, cl.nusselt_exponent
    )
    r_th_h = hx.R_th_h_per_module_K_W

    # 1. Nominal design-point axial duct solution (solves physical T_max barrier if needed)
    nom_duct = solve_axial_duct(
        mat,
        T_hot_in=t_hot_nom,
        T_cold_fluid=wh.T_amb_K,
        m_dot_gas=wh.m_dot_gas_kg_s,
        n_blocks=n_blocks,
        modules_per_block=mods_per_block,
        R_th_h=r_th_h,
        R_th_c=r_th_c,
        duct_length_max_m=wh.duct_length_max_m,
        T_hot_out_min=t_out_min if not panel_b_furnace else t_out_min,
        enforce_Tmax=enforce_Tmax and (not is_bench),
    )

    # 2. Nominal array electrical solution (with or without axial single-MPPT mismatch)
    if flag_mismatch:
        nom_array = solve_array_mismatch(
            mat,
            nom_duct.block_T_hot_fluids_K,
            wh.T_amb_K,
            nom_duct.R_th_h_eff_K_W,
            r_th_c,
            modules_per_block=mods_per_block,
            modules_per_zone_in_series=pe_cfg.modules_per_zone_in_series,
            ideal_solutions=nom_duct.block_solutions,
        )
        # Strictly enforce T_max at the actual single-MPPT string current (reduced Peltier cooling
        # at common I_str can raise zone 0 T_h by a few K compared to local-MPP solution).
        if enforce_Tmax and (not is_bench) and nom_array.max_T_h_K > mat.T_max_K:
            from scipy.optimize import brentq

            cur_barrier = nom_duct.barrier_R_th_K_W
            for _ in range(5):
                if nom_array.max_T_h_K <= mat.T_max_K:
                    break
                t_hot_0 = nom_duct.block_T_hot_fluids_K[0]
                i_str = nom_array.I_string_mpp_A
                r_base_eff = nom_duct.R_th_h_eff_K_W

                def _th_excess(dr: float) -> float:
                    return solve_module(
                        mat, t_hot_0, wh.T_amb_K, r_base_eff + dr, r_th_c, current=i_str
                    ).T_h_K - (mat.T_max_K - 0.5)

                if _th_excess(0.0) <= 0.0:
                    delta_r = solve_barrier_resistance_for_Tmax(
                        mat, t_hot_0, wh.T_amb_K, r_base_eff, r_th_c, margin_K=1.0
                    )
                else:
                    hi = max(r_base_eff, 0.2)
                    while _th_excess(hi) > 0.0 and hi < 1e4:
                        hi *= 2.0
                    delta_r = float(brentq(_th_excess, 0.0, hi, xtol=1e-5)) if _th_excess(hi) <= 0.0 else hi

                cur_barrier += max(delta_r, 0.0)
                nom_duct = solve_axial_duct(
                    mat,
                    T_hot_in=t_hot_nom,
                    T_cold_fluid=wh.T_amb_K,
                    m_dot_gas=wh.m_dot_gas_kg_s,
                    n_blocks=n_blocks,
                    modules_per_block=mods_per_block,
                    R_th_h=r_th_h,
                    R_th_c=r_th_c,
                    duct_length_max_m=wh.duct_length_max_m,
                    T_hot_out_min=t_out_min,
                    enforce_Tmax=False,
                    fixed_barrier_R_th_K_W=cur_barrier,
                )
                nom_array = solve_array_mismatch(
                    mat,
                    nom_duct.block_T_hot_fluids_K,
                    wh.T_amb_K,
                    nom_duct.R_th_h_eff_K_W,
                    r_th_c,
                    modules_per_block=mods_per_block,
                    modules_per_zone_in_series=pe_cfg.modules_per_zone_in_series,
                    ideal_solutions=nom_duct.block_solutions,
                )
        p_array_nom = nom_array.P_mppt_W
    else:
        nom_array = ArrayMismatchResult(
            P_ideal_W=nom_duct.P_elec_ideal_total_W,
            P_mppt_W=nom_duct.P_elec_ideal_total_W,
            mismatch_factor=1.0,
            V_string_mpp_V=sum(s.V_term_V for s in nom_duct.block_solutions) * pe_cfg.modules_per_zone_in_series,
            I_string_mpp_A=(sum(s.current_A for s in nom_duct.block_solutions) / max(len(nom_duct.block_solutions), 1)),
            Q_h_total_W=nom_duct.Q_h_total_W,
            Q_c_total_W=nom_duct.Q_c_total_W,
            max_T_h_K=nom_duct.max_T_h_K,
            n_bypassed_blocks=0,
            block_solutions=nom_duct.block_solutions,
        )
        p_array_nom = nom_duct.P_elec_ideal_total_W

    # 3. Size modular DC-DC MPPT converter bank at nominal design point (fixed for duty cycle)
    bank = ModularConverterBank.size_bank(
        p_array_nom_W=max(p_array_nom, 100.0),
        v_string_nom_V=max(nom_array.V_string_mpp_V, pe_cfg.v_min_V + 1.0),
        target_unit_power_W=pe_cfg.target_converter_power_W,
        sizing_margin=pe_cfg.sizing_margin,
        c0=pe_cfg.c0_quiescent,
        c1=pe_cfg.c1_switching,
        c2=pe_cfg.c2_conduction,
        eta_mppt=pe_cfg.eta_mppt,
        v_min_V=pe_cfg.v_min_V,
        p_min_fraction=pe_cfg.p_min_fraction,
    )
    if converter_eff_map_csv is not None:
        csv_unit = ConverterUnit.from_efficiency_map_csv(
            csv_path=converter_eff_map_csv,
            p_rated_W=bank.unit.p_rated_W,
            v_nom_V=bank.unit.v_nom_V,
            eta_mppt=pe_cfg.eta_mppt,
            v_min_V=pe_cfg.v_min_V,
            p_min_fraction=pe_cfg.p_min_fraction,
        )
        bank = ModularConverterBank(n_converters=bank.n_converters, unit=csv_unit)

    if flag_pe:
        nom_pe = bank.evaluate_array(p_array_nom, nom_array.V_string_mpp_V)
        p_conv_nom = nom_pe.p_out_W
        eta_conv_nom = nom_pe.eta_conv
        eta_pe_nom = nom_pe.eta_pe_total
    else:
        p_conv_nom = p_array_nom
        eta_conv_nom = 1.0
        eta_pe_nom = 1.0

    # 4. Nominal parasitic loads
    p_aux_cool_nom = auxiliary_cooling_power(f_ratio, cl.P_aux_cool_nom_W) if flag_active_cool else 0.0
    p_aux_hot_nom = hot_side_fan_power(
        cl.delta_p_fan_per_m_Pa,
        nom_duct.occupied_length_m,
        wh.V_dot_gas_m3_s,
        cl.fan_efficiency,
        gas_flow_scale=1.0,
    )
    nom_net = compute_net_power(p_conv_nom, p_aux_cool_nom, p_aux_hot_nom)

    # 5. Annual duty-cycle evaluation with fixed installed converter bank and barrier R_th
    profile = _build_profile(config, T_hot_in_nom_K=t_hot_nom, use_duty_cycle=flag_duty_cycle, panel_b_mode=panel_b_furnace)

    def _eval_state(st: OperatingState) -> StateEvaluation:
        if abs(st.T_hot_in_K - t_hot_nom) < 1e-6 and abs(st.gas_flow_scale - 1.0) < 1e-6:
            return StateEvaluation(
                p_elec_gross_W=p_array_nom,
                p_conv_out_W=p_conv_nom,
                p_aux_total_W=nom_net.p_aux_total_W,
                p_net_W=nom_net.p_net_W,
                q_h_total_W=nom_array.Q_h_total_W,
                q_c_total_W=nom_array.Q_c_total_W,
                eta_conv=eta_conv_nom,
                mismatch_factor=nom_array.mismatch_factor,
            )

        st_duct = solve_axial_duct(
            mat,
            T_hot_in=st.T_hot_in_K,
            T_cold_fluid=st.T_amb_K,
            m_dot_gas=wh.m_dot_gas_kg_s * st.gas_flow_scale,
            n_blocks=max(1, nom_duct.n_active_blocks),
            modules_per_block=mods_per_block,
            R_th_h=r_th_h,
            R_th_c=r_th_c,
            duct_length_max_m=max(nom_duct.occupied_length_m, wh.duct_length_max_m / n_blocks),
            T_hot_out_min=None,  # Physical duct length already fixed by nominal design
            enforce_Tmax=False,
            fixed_barrier_R_th_K_W=nom_duct.barrier_R_th_K_W,
        )
        if flag_mismatch:
            st_arr = solve_array_mismatch(
                mat,
                st_duct.block_T_hot_fluids_K,
                st.T_amb_K,
                st_duct.R_th_h_eff_K_W,
                r_th_c,
                modules_per_block=mods_per_block,
                modules_per_zone_in_series=pe_cfg.modules_per_zone_in_series,
                ideal_solutions=st_duct.block_solutions,
            )
            p_arr = st_arr.P_mppt_W
            v_str = st_arr.V_string_mpp_V
            q_h_s = st_arr.Q_h_total_W
            q_c_s = st_arr.Q_c_total_W
            mm_f = st_arr.mismatch_factor
        else:
            p_arr = st_duct.P_elec_ideal_total_W
            v_str = sum(s.V_term_V for s in st_duct.block_solutions) * pe_cfg.modules_per_zone_in_series
            q_h_s = st_duct.Q_h_total_W
            q_c_s = st_duct.Q_c_total_W
            mm_f = 1.0

        if flag_pe:
            pe_res = bank.evaluate_array(p_arr, v_str)
            p_conv = pe_res.p_out_W
            eta_c = pe_res.eta_conv
        else:
            p_conv = p_arr
            eta_c = 1.0

        p_cool = auxiliary_cooling_power(f_ratio, cl.P_aux_cool_nom_W) if flag_active_cool else 0.0
        p_hot = hot_side_fan_power(
            cl.delta_p_fan_per_m_Pa,
            nom_duct.occupied_length_m,
            wh.V_dot_gas_m3_s,
            cl.fan_efficiency,
            gas_flow_scale=st.gas_flow_scale,
        )
        net_s = compute_net_power(p_conv, p_cool, p_hot)
        return StateEvaluation(
            p_elec_gross_W=p_arr,
            p_conv_out_W=p_conv,
            p_aux_total_W=net_s.p_aux_total_W,
            p_net_W=net_s.p_net_W,
            q_h_total_W=q_h_s,
            q_c_total_W=q_c_s,
            eta_conv=eta_c,
            mismatch_factor=mm_f,
        )

    nom_state = OperatingState("nominal", wh.annual_operating_hours, t_hot_nom, 1.0, wh.T_amb_K)
    dc_res = evaluate_duty_cycle(profile, _eval_state, nominal_state=nom_state)

    # 6. Unified DCF Economics (strictly zero double-counting between C_extra and BoP)
    capex = compute_capex_breakdown(
        n_modules=n_modules,
        teg_unit_cost_eur=mat.unit_cost_eur,
        n_fins=hx.n_fins,
        occupied_length_m=nom_duct.occupied_length_m,
        q_rejected_nom_W=nom_array.Q_c_total_W,
        p_aux_nom_W=nom_net.p_aux_total_W,
        p_pe_rated_W=bank.total_rated_power_W if flag_pe else 0.0,
        econ=ec,
        duct_area_m2=4.0 * wh.duct_side_m * nom_duct.occupied_length_m,
        include_pe=flag_pe,
        include_bop=not is_bench,
        include_araiz_extra=is_bench,
    )
    econ_res = evaluate_dcf(
        capex=capex,
        annual_net_energy_kWh=dc_res.annual_net_energy_kWh,
        econ=ec,
        nominal_net_power_W=nom_net.p_net_W,
        capex_timing="t0",
        enable_replacements=not is_bench,
        om_fraction_override=0.0 if is_bench else None,
        degradation_rate_override=0.0 if is_bench else None,
    )

    i_conv_nom = (p_array_nom / bank.n_converters) / max(nom_array.V_string_mpp_V, 1e-6)
    return SystemEvaluationResult(
        material=mat,
        mode=mode,
        n_modules=n_modules,
        flow_ratio=f_ratio,
        nominal_duct=nom_duct,
        nominal_array=nom_array,
        converter_bank=bank,
        duty_cycle=dc_res,
        economics=econ_res,
        nominal_p_aux_cool_W=p_aux_cool_nom,
        nominal_p_aux_hot_W=p_aux_hot_nom,
        nominal_p_conv_out_W=p_conv_nom,
        nominal_p_net_W=nom_net.p_net_W,
        nominal_eta_conv=eta_conv_nom,
        nominal_eta_pe_total=eta_pe_nom,
        nominal_v_string_V=nom_array.V_string_mpp_V,
        nominal_i_converter_A=i_conv_nom,
    )


def run_waterfall_decomposition(
    config: SystemConfig,
    material_name: str = "bi2te3",
) -> list[WaterfallStage]:
    """Run progressive 6-stage Idealized-to-Coupled System waterfall analysis.

    Deterministically isolates impacts of:
      1. Idealized Module-Only (negligible HX R_th, uniform T_hot, ideal load)
      2. + HX Thermal Resistance & Axial Exhaust Cooling
      3. + Array Thermal-Electrical Mismatch (single-MPPT strings)
      4. + DC-DC Converter & MPPT Losses (+ PE CAPEX/replacements)
      5. + Parasitic Cooling & Exhaust Fan Loads (+ Aux/BoP/O&M)
      6. + Industrial Multi-State Part-Load Duty Cycle
    """
    mat = _resolve_material(config, material_name)
    wh = config.waste_heat
    ec = config.economics
    n_mod = config.total_modules
    hours = wh.annual_operating_hours

    stages: list[WaterfallStage] = []

    # Stage 1: Idealized Module-Only (fixed face delta-T = T_hot_in - T_amb, matched m=1)
    # Use tiny HX resistance (1e-4 K/W) to approach isothermal boundary with strict conservation
    mod_ideal = solve_module(
        mat, wh.T_hot_in_K, wh.T_amb_K, 1e-4, 1e-4, load_ratio=1.0
    )
    p1_W = mod_ideal.P_elec_gross_W * n_mod
    e1_MWh = p1_W * hours / 1e6
    capex_s1 = compute_capex_breakdown(
        n_mod, mat.unit_cost_eur, 0, 0.0, 0.0, 0.0, 0.0, ec,
        include_pe=False, include_bop=False, include_araiz_extra=False,
    )
    econ_s1 = evaluate_dcf(
        capex_s1, e1_MWh * 1000.0, ec, nominal_net_power_W=p1_W,
        enable_replacements=False, om_fraction_override=0.0, degradation_rate_override=0.0,
    )
    stages.append(
        WaterfallStage(
            "1. Idealized\nModule-Only", e1_MWh, 0.0, p1_W / 1000.0,
            econ_s1.lcoe_eur_per_MWh, econ_s1.tco_eur / 1000.0,
            "Isothermal faces (R_th->0), steady 7920 h, TEG-only CAPEX",
        )
    )

    # Helper to compute progressive stage from evaluate_system flags
    # (label, mm, pe, cool, dc, bop_om_deg, repl_pe, repl_aux, repl_teg, note)
    specs = [
        ("2. + HX Thermal\nResistance", False, False, False, False, False, False, False, False,
         "Adds hot/cold HX R_th, axial gas cooling, HX CAPEX"),
        ("3. + Array\nMismatch", True, False, False, False, False, False, False, False,
         "Single-MPPT series strings across 10 axial zones"),
        ("4. + DC-DC &\nMPPT Losses", True, True, False, False, False, True, False, False,
         "Modular Buck-Boost/SEPIC loss curve + PE CAPEX/repl."),
        ("5. + Parasitics,\nBoP/O&M & Repl.", True, True, True, False, True, True, True, True,
         "ID-fan + cooling pump loads, BoP, O&M, TEG/aux repl. & aging"),
        ("6. + Part-Load\nDuty Cycle", True, True, True, True, True, True, True, True,
         "4-state industrial profile (fixed converter rating)"),
    ]

    prev_e = e1_MWh
    for label, f_mm, f_pe, f_cool, f_dc, f_bop_om, f_rpe, f_raux, f_rteg, note in specs:
        res = evaluate_system(
            config,
            material_name=material_name,
            mode="industrial_system",
            use_mismatch=f_mm,
            use_power_electronics=f_pe,
            use_active_cooling=f_cool,
            use_duty_cycle=f_dc,
        )
        # Recompute stage-specific CAPEX/DCF so each step adds its own cost & load cleanly
        p_aux_stage = (res.nominal_p_aux_cool_W + res.nominal_p_aux_hot_W) if f_cool else 0.0
        if f_cool:
            e_mwh = res.duty_cycle.annual_net_energy_MWh
            p_kw = res.duty_cycle.weighted_avg_net_power_W / 1000.0
        else:
            e_mwh = res.duty_cycle.annual_conv_out_energy_kWh / 1000.0
            p_kw = (e_mwh * 1000.0) / res.duty_cycle.total_hours

        capex_s = compute_capex_breakdown(
            n_modules=res.n_modules,
            teg_unit_cost_eur=res.material.unit_cost_eur,
            n_fins=config.hx.n_fins,
            occupied_length_m=res.nominal_duct.occupied_length_m,
            q_rejected_nom_W=res.nominal_array.Q_c_total_W,
            p_aux_nom_W=p_aux_stage,
            p_pe_rated_W=res.converter_bank.total_rated_power_W if f_pe else 0.0,
            econ=ec,
            include_pe=f_pe,
            include_bop=f_bop_om,
            include_araiz_extra=False,
        )
        econ_s = evaluate_dcf(
            capex=capex_s,
            annual_net_energy_kWh=e_mwh * 1000.0,
            econ=ec,
            nominal_net_power_W=p_kw * 1000.0,
            enable_replacements=False,
            enable_pe_replacements=f_rpe,
            enable_aux_replacements=f_raux,
            enable_teg_replacements=f_rteg,
            om_fraction_override=None if f_bop_om else 0.0,
            degradation_rate_override=None if f_bop_om else 0.0,
        )
        stages.append(
            WaterfallStage(
                label, e_mwh, e_mwh - prev_e, p_kw,
                econ_s.lcoe_eur_per_MWh, econ_s.tco_eur / 1000.0, note,
            )
        )
        prev_e = e_mwh

    return stages
