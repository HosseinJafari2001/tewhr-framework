"""Unit tests for the coupled electrothermal solver, axial duct, and mismatch."""

from __future__ import annotations

import numpy as np
import pytest

from tewhr.electrothermal import (
    find_module_mpp,
    solve_array_mismatch,
    solve_axial_duct,
    solve_module,
)
from tewhr.materials import get_material_preset


@pytest.mark.parametrize("key", ["bi2te3", "mg2si_hms", "half_heusler"])
@pytest.mark.parametrize("load_ratio", [0.0, 0.5, 1.0, 1.3, 2.5, 10.0])
def test_first_law_energy_conservation_load_ratio(key: str, load_ratio: float) -> None:
    mat = get_material_preset(key)
    t_hot = min(mat.T_max_K + 20.0, 650.0)
    t_cold = 290.0
    sol = solve_module(mat, t_hot, t_cold, R_th_h=0.45, R_th_c=0.30, load_ratio=load_ratio)
    assert abs(sol.Q_h_W - sol.Q_c_W - sol.P_elec_gross_W) < 1e-6
    assert t_hot > sol.T_h_K > sol.T_c_K > t_cold


def test_imposed_current_and_bypass_diode_conservation() -> None:
    mat = get_material_preset("bi2te3")
    # High current forces bypass diode on a cooler module
    sol = solve_module(mat, 380.0, 290.0, R_th_h=0.42, R_th_c=0.28, current=8.0, use_bypass_diode=True)
    assert sol.bypassed
    assert sol.V_term_V == pytest.approx(0.0, abs=1e-9)
    assert sol.P_elec_gross_W == pytest.approx(0.0, abs=1e-9)
    assert abs(sol.Q_h_W - sol.Q_c_W - sol.P_elec_gross_W) < 1e-6


def test_peltier_coupling_reduces_delta_t_under_load() -> None:
    mat = get_material_preset("bi2te3")
    sol_oc = solve_module(mat, 503.15, 286.15, 0.42, 0.28, load_ratio=1e5)
    sol_mpp = find_module_mpp(mat, 503.15, 286.15, 0.42, 0.28)
    assert (sol_mpp.T_h_K - sol_mpp.T_c_K) < (sol_oc.T_h_K - sol_oc.T_c_K)
    assert sol_mpp.load_ratio > 1.0  # Peltier coupling shifts m* > 1


def test_power_monotonic_with_delta_t() -> None:
    mat = get_material_preset("bi2te3")
    t_cold = 286.15
    powers = [
        find_module_mpp(mat, t_cold + dt, t_cold, 0.42, 0.28).P_elec_gross_W
        for dt in (40.0, 80.0, 120.0, 160.0, 200.0, 240.0)
    ]
    assert all(p2 > p1 for p1, p2 in zip(powers, powers[1:]))


def test_array_mismatch_uniform_vs_gradient() -> None:
    mat = get_material_preset("bi2te3")
    uniform_t = [480.0] * 10
    res_uni = solve_array_mismatch(mat, uniform_t, 286.15, 0.42, 0.28, modules_per_block=1440)
    assert res_uni.mismatch_factor == pytest.approx(1.0, abs=1e-3)

    grad_t = list(np.linspace(500.0, 380.0, 10))
    res_grad = solve_array_mismatch(mat, grad_t, 286.15, 0.42, 0.28, modules_per_block=1440)
    assert 0.5 < res_grad.mismatch_factor < 1.0
    assert res_grad.P_mppt_W < res_grad.P_ideal_W


def test_bi2te3_panel_b_physical_tmax_enforcement() -> None:
    mat = get_material_preset("bi2te3")
    duct = solve_axial_duct(
        mat,
        T_hot_in=723.15,  # 450 degC furnace!
        T_cold_fluid=286.15,
        m_dot_gas=14.2,
        n_blocks=10,
        modules_per_block=1440,
        R_th_h=0.42,
        R_th_c=0.28,
        duct_length_max_m=30.0,
        T_hot_out_min=423.15,
        enforce_Tmax=True,
    )
    assert duct.barrier_R_th_K_W > 0.0
    assert duct.max_T_h_K <= mat.T_max_K
    for sol in duct.block_solutions:
        assert sol.T_h_K <= mat.T_max_K
        assert abs(sol.Q_h_W - sol.Q_c_W - sol.P_elec_gross_W) < 1e-6


def test_bi2te3_panel_b_tmax_at_single_mppt_string_current() -> None:
    from tewhr.config import load_baseline_config
    from tewhr.system import evaluate_system

    cfg = load_baseline_config()
    res = evaluate_system(cfg, material_name="bi2te3", mode="industrial_system", panel_b_furnace=True)
    assert res.nominal_duct.barrier_R_th_K_W > 0.0
    assert res.nominal_array.max_T_h_K <= res.material.T_max_K
    for sol in res.nominal_array.block_solutions:
        assert sol.T_h_K <= res.material.T_max_K
        assert abs(sol.Q_h_W - sol.Q_c_W - sol.P_elec_gross_W) < 1e-6
