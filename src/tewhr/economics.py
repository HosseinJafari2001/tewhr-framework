"""Unified Discounted Cash Flow (DCF) techno-economic model (LCOE, TCO, NPV, Payback).

Implements Araiz et al. (2020) Eqs. (5)-(10) for benchmark validation alongside
the unified industrial TCO formulation including power electronics, non-overlapping
BoP/installation, annual O&M, scheduled component replacements, and module degradation.
"""

from __future__ import annotations

from dataclasses import dataclass

import pandas as pd

from tewhr.config import EconomicsConfig


@dataclass(frozen=True)
class CapexBreakdown:
    """Granular initial capital expenditure breakdown (EUR)."""

    capex_teg_eur: float
    capex_hot_hx_eur: float
    capex_cold_hx_eur: float
    capex_pe_eur: float
    capex_aux_hw_eur: float
    capex_extra_eur: float
    capex_bop_install_eur: float
    total_capex_eur: float

    def as_dict(self) -> dict[str, float]:
        """Return dictionary representation of CAPEX components."""
        return {
            "TEG Modules": self.capex_teg_eur,
            "Hot HX (Fins)": self.capex_hot_hx_eur,
            "Cold HX (TSP/Cooler)": self.capex_cold_hx_eur,
            "Power Electronics": self.capex_pe_eur,
            "Aux Fans/Pumps": self.capex_aux_hw_eur,
            "Extra (Insul/TIM/Fast.)": self.capex_extra_eur,
            "BoP & Installation": self.capex_bop_install_eur,
            "Total CAPEX": self.total_capex_eur,
        }


@dataclass(frozen=True)
class EconomicsResult:
    """Discounted cash-flow metrics and lifetime cost breakdown."""

    capex: CapexBreakdown
    pv_om_eur: float
    pv_replacements_eur: float
    pv_energy_kWh: float
    tco_eur: float
    lcoe_eur_per_kWh: float
    lcoe_eur_per_MWh: float
    lcoe_ceur_per_kWh: float
    npv_eur: float
    discounted_payback_yr: float
    specific_capex_eur_per_W: float
    cashflow_table: pd.DataFrame


def present_value_factor(discount_rate: float, lifetime_yr: int) -> float:
    """Return annuity present-value factor PVF(r, N)."""
    if lifetime_yr <= 0:
        raise ValueError(f"lifetime_yr must be positive, got {lifetime_yr}")
    if abs(discount_rate) < 1e-12:
        return float(lifetime_yr)
    return float((1.0 - (1.0 + discount_rate) ** (-lifetime_yr)) / discount_rate)


def capital_recovery_factor(discount_rate: float, lifetime_yr: int) -> float:
    """Return capital recovery factor CRF(r, N) = 1 / PVF(r, N)."""
    return 1.0 / present_value_factor(discount_rate, lifetime_yr)


def compute_capex_breakdown(
    n_modules: int,
    teg_unit_cost_eur: float,
    n_fins: int,
    occupied_length_m: float,
    q_rejected_nom_W: float,
    p_aux_nom_W: float,
    p_pe_rated_W: float,
    econ: EconomicsConfig,
    *,
    duct_area_m2: float = 0.0,
    include_pe: bool = True,
    include_bop: bool = True,
    include_araiz_extra: bool = False,
) -> CapexBreakdown:
    """Compute granular CAPEX breakdown with strict anti-double-counting guard.

    In pure Araiz benchmark mode, set ``include_araiz_extra=True`` and
    ``include_bop=False``. In unified industrial mode, set
    ``include_araiz_extra=False`` and ``include_bop=True`` so insulation, TIM,
    fasteners, piping, cabling, and EPC are folded cleanly into ``bop_install_fraction``.
    """
    if include_araiz_extra and include_bop:
        raise ValueError(
            "Double-counting guard: do not enable both 'include_araiz_extra' and 'include_bop' simultaneously."
        )

    c_teg = float(n_modules) * float(teg_unit_cost_eur)
    c_hot_hx = econ.hot_hx_fin_cost_eur_per_m * float(n_fins) * float(occupied_length_m)
    c_cold_hx = econ.cold_hx_cost_eur_per_W_th * max(0.0, float(q_rejected_nom_W))
    c_aux = econ.aux_hw_cost_eur_per_W_el * max(0.0, float(p_aux_nom_W))
    c_pe = (econ.pe_cost_eur_per_W_rated * max(0.0, float(p_pe_rated_W))) if include_pe else 0.0

    c_extra = 0.0
    if include_araiz_extra:
        c_extra = (
            (econ.insulation_cost_eur_per_m2 + econ.tim_cost_eur_per_m2) * max(0.0, float(duct_area_m2))
            + econ.assembly_element_cost_eur * econ.assembly_elements_per_module * float(n_modules)
        )

    equip_subtotal = c_teg + c_hot_hx + c_cold_hx + c_pe + c_aux
    c_bop = (econ.bop_install_fraction * equip_subtotal) if include_bop else 0.0
    total = equip_subtotal + c_extra + c_bop

    return CapexBreakdown(
        capex_teg_eur=c_teg,
        capex_hot_hx_eur=c_hot_hx,
        capex_cold_hx_eur=c_cold_hx,
        capex_pe_eur=c_pe,
        capex_aux_hw_eur=c_aux,
        capex_extra_eur=c_extra,
        capex_bop_install_eur=c_bop,
        total_capex_eur=total,
    )


def evaluate_dcf(
    capex: CapexBreakdown,
    annual_net_energy_kWh: float,
    econ: EconomicsConfig,
    *,
    nominal_net_power_W: float = 0.0,
    capex_timing: str = "t0",
    enable_replacements: bool = True,
    enable_pe_replacements: bool | None = None,
    enable_aux_replacements: bool | None = None,
    enable_teg_replacements: bool | None = None,
    om_fraction_override: float | None = None,
    degradation_rate_override: float | None = None,
) -> EconomicsResult:
    """Evaluate Discounted Cash Flow metrics (TCO, LCOE, NPV, Discounted Payback).

    Args:
        capex: Initial capital expenditure breakdown.
        annual_net_energy_kWh: Year-1 net electrical energy output (kWh/yr).
        econ: Economics configuration dataclass.
        nominal_net_power_W: Nominal net power used for specific CAPEX (EUR/W).
        capex_timing: ``"t0"`` (standard undiscounted investment at year 0) or
            ``"t1"`` (literal Araiz et al. 2020 Eq. 10 discounted at year 1).
        enable_replacements: Include scheduled PE, aux, and TEG replacements.
        om_fraction_override: Optional override for annual O&M fraction of CAPEX.
        degradation_rate_override: Optional override for annual TEG degradation rate.

    Returns:
        ``EconomicsResult`` including full annual cashflow DataFrame.
    """
    if capex_timing not in ("t0", "t1"):
        raise ValueError(f"capex_timing must be 't0' or 't1', got '{capex_timing}'")

    r = econ.discount_rate
    n_life = econ.project_lifetime_yr
    om_frac = econ.om_fraction if om_fraction_override is None else om_fraction_override
    deg_rate = econ.teg_annual_degradation if degradation_rate_override is None else degradation_rate_override

    annual_om = om_frac * capex.total_capex_eur
    pv_capex = capex.total_capex_eur if capex_timing == "t0" else capex.total_capex_eur / (1.0 + r)

    pv_om = 0.0
    pv_repl = 0.0
    pv_energy = 0.0
    pv_revenue = 0.0
    cum_dcf = -pv_capex
    payback_yr = float("inf")
    rows: list[dict[str, float]] = []

    repl_pe = enable_replacements if enable_pe_replacements is None else enable_pe_replacements
    repl_aux = enable_replacements if enable_aux_replacements is None else enable_aux_replacements
    repl_teg = enable_replacements if enable_teg_replacements is None else enable_teg_replacements

    teg_age = 0
    for y in range(1, n_life + 1):
        df = 1.0 / ((1.0 + r) ** y)
        deg_factor = max(0.5, 1.0 - deg_rate * teg_age)
        e_y = max(0.0, annual_net_energy_kWh * deg_factor)

        repl_y = 0.0
        if y < n_life:
            if repl_pe and econ.pe_lifetime_yr > 0 and y % econ.pe_lifetime_yr == 0:
                repl_y += capex.capex_pe_eur
            if repl_aux and econ.aux_lifetime_yr > 0 and y % econ.aux_lifetime_yr == 0:
                repl_y += capex.capex_aux_hw_eur
            if repl_teg and econ.teg_lifetime_yr > 0 and y % econ.teg_lifetime_yr == 0:
                repl_y += capex.capex_teg_eur
                teg_age = 0
            else:
                teg_age += 1
        else:
            teg_age += 1

        rev_y = e_y * econ.electricity_tariff_eur_per_kWh
        net_cf_y = rev_y - annual_om - repl_y
        prev_cum = cum_dcf
        disc_cf_y = net_cf_y * df
        cum_dcf += disc_cf_y

        if payback_yr == float("inf") and prev_cum < 0.0 and cum_dcf >= 0.0 and disc_cf_y > 0.0:
            payback_yr = (y - 1) + (-prev_cum / disc_cf_y)

        pv_om += annual_om * df
        pv_repl += repl_y * df
        pv_energy += e_y * df
        pv_revenue += rev_y * df

        rows.append(
            {
                "year": float(y),
                "discount_factor": df,
                "energy_kWh": e_y,
                "om_eur": annual_om,
                "replacement_eur": repl_y,
                "revenue_eur": rev_y,
                "discounted_net_cf_eur": disc_cf_y,
                "cumulative_dcf_eur": cum_dcf,
            }
        )

    tco = pv_capex + pv_om + pv_repl
    if pv_energy > 1e-12:
        lcoe_kwh = tco / pv_energy
    else:
        lcoe_kwh = float("inf")
    lcoe_mwh = lcoe_kwh * 1000.0
    lcoe_ckwh = lcoe_kwh * 100.0
    npv = pv_revenue - tco
    spec_capex = (capex.total_capex_eur / nominal_net_power_W) if nominal_net_power_W > 1e-9 else float("inf")

    return EconomicsResult(
        capex=capex,
        pv_om_eur=pv_om,
        pv_replacements_eur=pv_repl,
        pv_energy_kWh=pv_energy,
        tco_eur=tco,
        lcoe_eur_per_kWh=lcoe_kwh,
        lcoe_eur_per_MWh=lcoe_mwh,
        lcoe_ceur_per_kWh=lcoe_ckwh,
        npv_eur=npv,
        discounted_payback_yr=payback_yr,
        specific_capex_eur_per_W=spec_capex,
        cashflow_table=pd.DataFrame(rows),
    )
