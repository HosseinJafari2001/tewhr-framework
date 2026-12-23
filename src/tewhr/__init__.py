"""Open-source system-level TE-WHR modeling framework (SUSTENET CA24120)."""

from tewhr.config import SystemConfig, load_baseline_config, load_literature_params
from tewhr.cooling import (
    auxiliary_cooling_power,
    cold_side_thermal_resistance,
    compute_net_power,
    hot_side_fan_power,
)
from tewhr.duty_cycle import DutyCycleProfile, evaluate_duty_cycle
from tewhr.economics import capital_recovery_factor, compute_capex_breakdown, evaluate_dcf, present_value_factor
from tewhr.electrothermal import find_module_mpp, solve_array_mismatch, solve_axial_duct, solve_module
from tewhr.materials import ThermoelectricMaterial, get_material_preset, list_material_presets
from tewhr.power_electronics import ConverterUnit, ModularConverterBank
from tewhr.sensitivity_surrogate import run_sobol_analysis, run_surrogate_sobol_analysis, train_surrogate_model
from tewhr.system import evaluate_system, run_waterfall_decomposition

__version__ = "0.1.0"

__all__ = [
    "__version__",
    "SystemConfig",
    "load_baseline_config",
    "load_literature_params",
    "ThermoelectricMaterial",
    "get_material_preset",
    "list_material_presets",
    "solve_module",
    "find_module_mpp",
    "solve_axial_duct",
    "solve_array_mismatch",
    "ConverterUnit",
    "ModularConverterBank",
    "cold_side_thermal_resistance",
    "auxiliary_cooling_power",
    "hot_side_fan_power",
    "compute_net_power",
    "DutyCycleProfile",
    "evaluate_duty_cycle",
    "present_value_factor",
    "capital_recovery_factor",
    "compute_capex_breakdown",
    "evaluate_dcf",
    "evaluate_system",
    "run_waterfall_decomposition",
    "run_sobol_analysis",
    "run_surrogate_sobol_analysis",
    "train_surrogate_model",
]
