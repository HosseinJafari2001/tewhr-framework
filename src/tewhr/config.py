"""Typed configuration schemas and YAML loaders for the TE-WHR framework."""

from __future__ import annotations

from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

import yaml

DEFAULT_BASELINE_CONFIG_PATH = Path(__file__).resolve().parents[2] / "configs" / "baseline_industrial_case.yaml"
DEFAULT_LITERATURE_PARAMS_PATH = Path(__file__).resolve().parents[2] / "configs" / "literature_params.yaml"


def _val(node: Any) -> Any:
    """Extract numeric/string value from a provenance-tagged YAML leaf."""
    if isinstance(node, dict) and "value" in node:
        return node["value"]
    return node


@dataclass(frozen=True)
class WasteHeatConfig:
    """Exhaust gas stream and duct geometry configuration (SI units)."""

    T_hot_in_K: float
    T_hot_out_min_K: float
    V_dot_gas_m3_s: float
    m_dot_gas_kg_s: float
    T_amb_K: float
    duct_length_max_m: float
    duct_side_m: float
    n_axial_blocks: int
    annual_operating_hours: float


@dataclass(frozen=True)
class FurnacePanelBConfig:
    """Mid-temperature industrial furnace configuration for Panel B comparison."""

    T_hot_in_K: float
    T_hot_out_min_K: float
    state_delta_T_factors: tuple[float, ...]


@dataclass(frozen=True)
class HXConfig:
    """Hot-side heat exchanger and module packing configuration."""

    fin_spacing_m: float
    n_fins: int
    occupancy_ratio: float
    module_area_m2: float
    R_th_h_per_module_K_W: float

    @property
    def duct_area_per_m_m2(self) -> float:
        """Placeholder overwritten by WasteHeatConfig helper if needed."""
        raise NotImplementedError("Use SystemConfig.total_modules() instead.")


@dataclass(frozen=True)
class CoolingConfig:
    """Cold-side convective resistance and auxiliary parasitic load parameters."""

    R_th_c_fixed_K_W: float
    R_th_c_conv_nom_K_W: float
    nusselt_exponent: float
    delta_p_fan_per_m_Pa: float
    fan_efficiency: float
    P_aux_cool_nom_W: float
    flow_ratio_nom: float = 1.0


@dataclass(frozen=True)
class PowerElectronicsConfig:
    """Modular multi-converter DC-DC MPPT configuration (per-unit loss model)."""

    modules_per_zone_in_series: int
    target_converter_power_W: float
    sizing_margin: float
    c0_quiescent: float
    c1_switching: float
    c2_conduction: float
    eta_mppt: float
    v_min_V: float
    p_min_fraction: float


@dataclass(frozen=True)
class DutyCycleStateConfig:
    """Single discrete operating state in a multi-state duty cycle."""

    name: str
    fraction_of_hours: float
    T_hot_in_K: float
    gas_flow_scale: float


@dataclass(frozen=True)
class DutyCycleConfig:
    """Stationary industrial multi-state duty-cycle specification."""

    name: str
    states: tuple[DutyCycleStateConfig, ...]


@dataclass(frozen=True)
class EconomicsConfig:
    """Unified DCF, CAPEX unit cost, replacement, and tariff parameters."""

    teg_costs_eur_per_module: dict[str, float]
    hot_hx_fin_cost_eur_per_m: float
    cold_hx_cost_eur_per_W_th: float
    aux_hw_cost_eur_per_W_el: float
    pe_cost_eur_per_W_rated: float
    insulation_cost_eur_per_m2: float
    tim_cost_eur_per_m2: float
    assembly_element_cost_eur: float
    assembly_elements_per_module: int
    bop_install_fraction: float
    om_fraction: float
    discount_rate: float
    project_lifetime_yr: int
    pe_lifetime_yr: int
    aux_lifetime_yr: int
    teg_lifetime_yr: int
    electricity_tariff_eur_per_kWh: float
    teg_annual_degradation: float


@dataclass(frozen=True)
class SystemConfig:
    """Complete system-level configuration bundle."""

    waste_heat: WasteHeatConfig
    furnace_panel_b: FurnacePanelBConfig
    hx: HXConfig
    cooling: CoolingConfig
    power_electronics: PowerElectronicsConfig
    duty_cycle: DutyCycleConfig
    economics: EconomicsConfig

    @property
    def total_duct_area_m2(self) -> float:
        """Total outer duct surface area available for TEM mounting (m^2)."""
        return 4.0 * self.waste_heat.duct_side_m * self.waste_heat.duct_length_max_m

    @property
    def total_modules(self) -> int:
        """Total number of TEM modules implied by occupancy ratio (rounded to axial blocks)."""
        raw_n = self.hx.occupancy_ratio * self.total_duct_area_m2 / self.hx.module_area_m2
        n_blocks = self.waste_heat.n_axial_blocks
        # Round to nearest integer multiple of n_blocks for clean axial distribution
        return max(n_blocks, int(round(raw_n / n_blocks)) * n_blocks)

    @property
    def modules_per_block(self) -> int:
        """Number of TEM modules placed in each axial duct block."""
        return self.total_modules // self.waste_heat.n_axial_blocks

    def with_overrides(self, **kwargs: Any) -> SystemConfig:
        """Return a copy with top-level dataclass fields replaced."""
        return replace(self, **kwargs)


def load_baseline_config(path: str | Path | None = None) -> SystemConfig:
    """Load the executable baseline industrial case YAML configuration.

    Args:
        path: Optional path to YAML config file. Defaults to
            ``configs/baseline_industrial_case.yaml``.

    Returns:
        Typed ``SystemConfig`` object containing all SI parameters.
    """
    cfg_path = Path(path) if path is not None else DEFAULT_BASELINE_CONFIG_PATH
    with cfg_path.open("r", encoding="utf-8") as f:
        raw = yaml.safe_load(f)

    wh_raw = raw["waste_heat"]
    wh = WasteHeatConfig(
        T_hot_in_K=float(_val(wh_raw["T_hot_in_K"])),
        T_hot_out_min_K=float(_val(wh_raw["T_hot_out_min_K"])),
        V_dot_gas_m3_s=float(_val(wh_raw["V_dot_gas_m3_s"])),
        m_dot_gas_kg_s=float(_val(wh_raw["m_dot_gas_kg_s"])),
        T_amb_K=float(_val(wh_raw["T_amb_K"])),
        duct_length_max_m=float(_val(wh_raw["duct_length_max_m"])),
        duct_side_m=float(_val(wh_raw["duct_side_m"])),
        n_axial_blocks=int(_val(wh_raw["n_axial_blocks"])),
        annual_operating_hours=float(_val(wh_raw["annual_operating_hours"])),
    )

    fb_raw = raw["furnace_case_panel_b"]
    fb = FurnacePanelBConfig(
        T_hot_in_K=float(_val(fb_raw["T_hot_in_K"])),
        T_hot_out_min_K=float(_val(fb_raw["T_hot_out_min_K"])),
        state_delta_T_factors=tuple(float(x) for x in _val(fb_raw["state_delta_T_factors"])),
    )

    hx_raw = raw["heat_exchanger"]
    hx = HXConfig(
        fin_spacing_m=float(_val(hx_raw["fin_spacing_m"])),
        n_fins=int(_val(hx_raw["n_fins"])),
        occupancy_ratio=float(_val(hx_raw["occupancy_ratio"])),
        module_area_m2=float(_val(hx_raw["module_area_m2"])),
        R_th_h_per_module_K_W=float(_val(hx_raw["R_th_h_per_module_K_W"])),
    )

    cl_raw = raw["cooling"]
    cl = CoolingConfig(
        R_th_c_fixed_K_W=float(_val(cl_raw["R_th_c_fixed_K_W"])),
        R_th_c_conv_nom_K_W=float(_val(cl_raw["R_th_c_conv_nom_K_W"])),
        nusselt_exponent=float(_val(cl_raw["nusselt_exponent"])),
        delta_p_fan_per_m_Pa=float(_val(cl_raw["delta_p_fan_per_m_Pa"])),
        fan_efficiency=float(_val(cl_raw["fan_efficiency"])),
        P_aux_cool_nom_W=float(_val(cl_raw["P_aux_cool_nom_W"])),
        flow_ratio_nom=float(_val(cl_raw["flow_ratio_nom"])),
    )

    pe_raw = raw["power_electronics"]
    pe = PowerElectronicsConfig(
        modules_per_zone_in_series=int(_val(pe_raw["modules_per_zone_in_series"])),
        target_converter_power_W=float(_val(pe_raw["target_converter_power_W"])),
        sizing_margin=float(_val(pe_raw["sizing_margin"])),
        c0_quiescent=float(_val(pe_raw["c0_quiescent"])),
        c1_switching=float(_val(pe_raw["c1_switching"])),
        c2_conduction=float(_val(pe_raw["c2_conduction"])),
        eta_mppt=float(_val(pe_raw["eta_mppt"])),
        v_min_V=float(_val(pe_raw["v_min_V"])),
        p_min_fraction=float(_val(pe_raw["p_min_fraction"])),
    )

    dc_raw = raw["duty_cycle"]
    states = tuple(
        DutyCycleStateConfig(
            name=str(s["name"]),
            fraction_of_hours=float(s["fraction_of_hours"]),
            T_hot_in_K=float(s["T_hot_in_K"]),
            gas_flow_scale=float(s["gas_flow_scale"]),
        )
        for s in dc_raw["states"]
    )
    dc = DutyCycleConfig(name=str(_val(dc_raw["name"])), states=states)

    ec_raw = raw["economics"]
    teg_costs = {k: float(_val(v)) for k, v in ec_raw["teg_costs_eur_per_module"].items()}
    ec = EconomicsConfig(
        teg_costs_eur_per_module=teg_costs,
        hot_hx_fin_cost_eur_per_m=float(_val(ec_raw["hot_hx_fin_cost_eur_per_m"])),
        cold_hx_cost_eur_per_W_th=float(_val(ec_raw["cold_hx_cost_eur_per_W_th"])),
        aux_hw_cost_eur_per_W_el=float(_val(ec_raw["aux_hw_cost_eur_per_W_el"])),
        pe_cost_eur_per_W_rated=float(_val(ec_raw["pe_cost_eur_per_W_rated"])),
        insulation_cost_eur_per_m2=float(_val(ec_raw["insulation_cost_eur_per_m2"])),
        tim_cost_eur_per_m2=float(_val(ec_raw["tim_cost_eur_per_m2"])),
        assembly_element_cost_eur=float(_val(ec_raw["assembly_element_cost_eur"])),
        assembly_elements_per_module=int(_val(ec_raw["assembly_elements_per_module"])),
        bop_install_fraction=float(_val(ec_raw["bop_install_fraction"])),
        om_fraction=float(_val(ec_raw["om_fraction"])),
        discount_rate=float(_val(ec_raw["discount_rate"])),
        project_lifetime_yr=int(_val(ec_raw["project_lifetime_yr"])),
        pe_lifetime_yr=int(_val(ec_raw["pe_lifetime_yr"])),
        aux_lifetime_yr=int(_val(ec_raw["aux_lifetime_yr"])),
        teg_lifetime_yr=int(_val(ec_raw["teg_lifetime_yr"])),
        electricity_tariff_eur_per_kWh=float(_val(ec_raw["electricity_tariff_eur_per_kWh"])),
        teg_annual_degradation=float(_val(ec_raw["teg_annual_degradation"])),
    )

    return SystemConfig(
        waste_heat=wh,
        furnace_panel_b=fb,
        hx=hx,
        cooling=cl,
        power_electronics=pe,
        duty_cycle=dc,
        economics=ec,
    )


def load_literature_params(path: str | Path | None = None) -> dict[str, Any]:
    """Load the immutable literature parameter audit YAML (read-only).

    Args:
        path: Optional path override. Defaults to ``configs/literature_params.yaml``.

    Returns:
        Parsed dictionary from ``literature_params.yaml``.
    """
    cfg_path = Path(path) if path is not None else DEFAULT_LITERATURE_PARAMS_PATH
    with cfg_path.open("r", encoding="utf-8") as f:
        return yaml.safe_load(f)
