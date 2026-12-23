"""Coupled nonlinear electrothermal solver, axial duct model, and array mismatch.

Solves the coupled junction/face temperatures (T_h, T_c) for each TEG module
linked to hot- and cold-side heat-exchanger thermal resistances:
    Q_h = (T_hot_fluid - T_h) / R_th,h = S_m*I*T_h + K_m*(T_h - T_c) - 0.5*I^2*R_m
    Q_c = (T_c - T_cold_fluid) / R_th,c = S_m*I*T_c + K_m*(T_h - T_c) + 0.5*I^2*R_m

Honors the coupled Peltier at-load delta-T principle (Montecucco et al. 2017)
and enforces strict first-law energy conservation (|Q_h - Q_c - P_elec| < 1e-6 W).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np
from scipy.optimize import brentq, minimize_scalar, root

from tewhr.materials import ModuleEffectiveParams, ThermoelectricMaterial


@dataclass(frozen=True)
class ModuleSolution:
    """Solved steady-state electrothermal operating point for a single TEM."""

    T_hot_fluid_K: float
    T_cold_fluid_K: float
    T_h_K: float
    T_c_K: float
    R_th_h_K_W: float
    R_th_c_K_W: float
    Q_h_W: float
    Q_c_W: float
    current_A: float
    V_oc_V: float
    V_term_V: float
    P_elec_gross_W: float
    eta_module: float
    load_ratio: float
    bypassed: bool
    energy_balance_err_W: float
    params: ModuleEffectiveParams


@dataclass(frozen=True)
class DuctSolution:
    """Axial duct discretization solution (Araiz et al. 2020, Eqs. 3-4)."""

    T_hot_in_K: float
    T_hot_out_K: float
    R_th_h_base_K_W: float
    R_th_h_eff_K_W: float
    barrier_R_th_K_W: float
    occupied_length_m: float
    n_active_blocks: int
    block_T_hot_fluids_K: tuple[float, ...]
    block_T_in_K: tuple[float, ...]
    block_T_out_K: tuple[float, ...]
    block_solutions: tuple[ModuleSolution, ...]
    Q_h_total_W: float
    Q_c_total_W: float
    P_elec_ideal_total_W: float
    max_T_h_K: float


@dataclass(frozen=True)
class ArrayMismatchResult:
    """Comparison of ideal distributed-MPPT vs. single-MPPT mismatched array."""

    P_ideal_W: float
    P_mppt_W: float
    mismatch_factor: float
    V_string_mpp_V: float
    I_string_mpp_A: float
    Q_h_total_W: float
    Q_c_total_W: float
    max_T_h_K: float
    n_bypassed_blocks: int
    block_solutions: tuple[ModuleSolution, ...]


def flue_gas_cp(T_K: float) -> float:
    """Dry-air / lean flue-gas specific heat capacity c_p(T) in J/(kg*K).

    Polynomial correlation valid over ~250-1000 K (Cengel / NIST dry air).
    """
    t = 250.0 if T_K < 250.0 else (1200.0 if T_K > 1200.0 else float(T_K))
    return 1005.0 + 0.025 * (t - 300.0) + 1.8e-4 * (t - 300.0) ** 2


def _eval_at_temps(
    material: ThermoelectricMaterial,
    T_h: float,
    T_c: float,
    T_hot_fluid: float,
    T_cold_fluid: float,
    R_th_h: float,
    R_th_c: float,
    *,
    load_ratio: float | None,
    current: float | None,
) -> tuple[float, float, float, float, float, float, float, float, ModuleEffectiveParams]:
    """Evaluate residual components and electrical state at candidate (T_h, T_c)."""
    params = material.effective_module_params(T_h, T_c)
    s_m, r_m, k_m = params.S_m, params.R_m, params.K_m
    dt_j = T_h - T_c
    v_oc = s_m * dt_j

    if load_ratio is not None:
        i_val = v_oc / (r_m * (1.0 + load_ratio)) if dt_j > 0.0 else 0.0
        m_val = float(load_ratio)
    else:
        assert current is not None
        i_val = float(current)
        v_t = v_oc - i_val * r_m
        m_val = (v_t / (i_val * r_m)) if abs(i_val) > 1e-12 else float("inf")

    v_term = v_oc - i_val * r_m
    p_elec = v_term * i_val

    q_h_hx = (T_hot_fluid - T_h) / R_th_h
    q_c_hx = (T_c - T_cold_fluid) / R_th_c
    q_h_mod = s_m * i_val * T_h + k_m * dt_j - 0.5 * (i_val**2) * r_m
    q_c_mod = s_m * i_val * T_c + k_m * dt_j + 0.5 * (i_val**2) * r_m
    return q_h_hx - q_h_mod, q_c_hx - q_c_mod, q_h_mod, q_c_mod, i_val, v_oc, v_term, p_elec, params


def _linear_initial_guess(
    material: ThermoelectricMaterial,
    T_hot_fluid: float,
    T_cold_fluid: float,
    R_th_h: float,
    R_th_c: float,
) -> np.ndarray:
    """Compute thermal-divider initial guess for (T_h, T_c)."""
    t_mid = 0.5 * (T_hot_fluid + T_cold_fluid)
    k_m = material.effective_module_params(t_mid, t_mid).K_m
    r_mod = 1.0 / k_m
    r_tot = R_th_h + r_mod + R_th_c
    q0 = (T_hot_fluid - T_cold_fluid) / r_tot
    th0 = T_hot_fluid - q0 * R_th_h
    tc0 = T_cold_fluid + q0 * R_th_c
    return np.array([th0, tc0], dtype=float)


def _solve_raw_pair(
    material: ThermoelectricMaterial,
    T_hot_fluid: float,
    T_cold_fluid: float,
    R_th_h: float,
    R_th_c: float,
    *,
    load_ratio: float | None,
    current: float | None,
    x0: np.ndarray | None = None,
) -> tuple[float, float]:
    """Solve coupled 2x2 nonlinear energy balance for (T_h, T_c).

    Uses fast damped 2x2 fixed-point iteration initialized from ``x0`` (or linear
    thermal divider), verified and polished by ``scipy.optimize.root('hybr')``
    whenever residual exceeds ``1e-8 W``.
    """
    if x0 is not None:
        th, tc = float(x0[0]), float(x0[1])
    else:
        g = _linear_initial_guess(material, T_hot_fluid, T_cold_fluid, R_th_h, R_th_c)
        th, tc = float(g[0]), float(g[1])

    inv_rh = 1.0 / R_th_h
    inv_rc = 1.0 / R_th_c
    th_f_rh = T_hot_fluid * inv_rh
    tc_f_rc = T_cold_fluid * inv_rc
    omega = 0.65

    for _ in range(45):
        params = material.effective_module_params(th, tc)
        s_m, r_m, k_m = params.S_m, params.R_m, params.K_m
        dt_j = th - tc
        if load_ratio is not None:
            i_val = (s_m * dt_j / (r_m * (1.0 + load_ratio))) if dt_j > 0.0 else 0.0
        else:
            assert current is not None
            i_val = float(current)

        half_joule = 0.5 * i_val * i_val * r_m
        a11 = inv_rh + s_m * i_val + k_m
        a22 = inv_rc - s_m * i_val + k_m
        b1 = th_f_rh + half_joule
        b2 = tc_f_rc + half_joule
        det = a11 * a22 - k_m * k_m
        if abs(det) < 1e-18:
            break
        th_new = (b1 * a22 + b2 * k_m) / det
        tc_new = (a11 * b2 + k_m * b1) / det
        dth = abs(th_new - th)
        dtc = abs(tc_new - tc)
        th = th + omega * (th_new - th)
        tc = tc + omega * (tc_new - tc)
        if dth < 1e-9 and dtc < 1e-9:
            r1_s, r2_s, *_ = _eval_at_temps(
                material, th, tc, T_hot_fluid, T_cold_fluid, R_th_h, R_th_c,
                load_ratio=load_ratio, current=current,
            )
            if abs(r1_s) < 1e-7 and abs(r2_s) < 1e-7:
                return th, tc
            break

    # Primary/polish nonlinear solver via scipy.optimize.root
    def _residual(x: np.ndarray) -> np.ndarray:
        r1, r2, *_ = _eval_at_temps(
            material, float(x[0]), float(x[1]), T_hot_fluid, T_cold_fluid, R_th_h, R_th_c,
            load_ratio=load_ratio, current=current,
        )
        return np.array([r1, r2], dtype=float)

    sol = root(_residual, np.array([th, tc], dtype=float), method="hybr", tol=1e-10)
    if sol.success:
        return float(sol.x[0]), float(sol.x[1])
    return th, tc


def solve_module(
    material: ThermoelectricMaterial,
    T_hot_fluid: float,
    T_cold_fluid: float,
    R_th_h: float,
    R_th_c: float,
    *,
    load_ratio: float | None = None,
    current: float | None = None,
    use_bypass_diode: bool = True,
    x0: tuple[float, float] | None = None,
    assert_conservation: bool = True,
) -> ModuleSolution:
    """Solve coupled module-to-HX steady-state energy balance for (T_h, T_c).

    Exactly one of ``load_ratio`` or ``current`` must be provided.

    Args:
        material: Thermoelectric material/module preset.
        T_hot_fluid: Hot-side fluid temperature (K).
        T_cold_fluid: Cold-side sink fluid temperature (K).
        R_th_h: Hot-side HX + contact thermal resistance per module (K/W).
        R_th_c: Cold-side HX + contact thermal resistance per module (K/W).
        load_ratio: Electrical load ratio ``m = R_load / R_m`` (>= 0).
        current: Imposed electrical current ``I`` (A).
        use_bypass_diode: In imposed-current mode, if a cooler module becomes
            reverse-biased (``V_term < 0``), clamp it to ideal bypass (``m = 0``).
        x0: Optional initial guess ``(T_h, T_c)`` in K.
        assert_conservation: Enforce strict first-law residual and temperature ordering.

    Returns:
        ``ModuleSolution`` with conserved heat fluxes and junction temperatures.
    """
    if (load_ratio is None) == (current is None):
        raise ValueError("Provide exactly one of 'load_ratio' or 'current'.")
    if R_th_h <= 0.0 or R_th_c <= 0.0:
        raise ValueError("Thermal resistances R_th_h and R_th_c must be strictly positive.")
    if load_ratio is not None and load_ratio < 0.0:
        raise ValueError(f"load_ratio must be >= 0, got {load_ratio}")

    # Degenerate zero/negative delta-T case: no generation
    if T_hot_fluid <= T_cold_fluid + 1e-6:
        t_eq = 0.5 * (T_hot_fluid + T_cold_fluid)
        params = material.effective_module_params(t_eq, t_eq)
        return ModuleSolution(
            T_hot_fluid_K=float(T_hot_fluid),
            T_cold_fluid_K=float(T_cold_fluid),
            T_h_K=t_eq,
            T_c_K=t_eq,
            R_th_h_K_W=float(R_th_h),
            R_th_c_K_W=float(R_th_c),
            Q_h_W=0.0,
            Q_c_W=0.0,
            current_A=0.0,
            V_oc_V=0.0,
            V_term_V=0.0,
            P_elec_gross_W=0.0,
            eta_module=0.0,
            load_ratio=float(load_ratio) if load_ratio is not None else 0.0,
            bypassed=False,
            energy_balance_err_W=0.0,
            params=params,
        )

    guess = np.array(x0, dtype=float) if x0 is not None else None
    th, tc = _solve_raw_pair(
        material, T_hot_fluid, T_cold_fluid, R_th_h, R_th_c,
        load_ratio=load_ratio, current=current, x0=guess,
    )
    r1, r2, q_h, q_c, i_val, v_oc, v_term, p_elec, params = _eval_at_temps(
        material, th, tc, T_hot_fluid, T_cold_fluid, R_th_h, R_th_c,
        load_ratio=load_ratio, current=current,
    )

    bypassed = False
    if current is not None and use_bypass_diode and v_term < 0.0:
        # Ideal bypass diode shunts excess string current around the weak module;
        # module runs at short-circuit (V_term = 0, P_elec = 0) and strictly conserves energy.
        bypassed = True
        th, tc = _solve_raw_pair(
            material, T_hot_fluid, T_cold_fluid, R_th_h, R_th_c,
            load_ratio=0.0, current=None, x0=np.array([th, tc]),
        )
        r1, r2, q_h, q_c, i_val, v_oc, v_term, p_elec, params = _eval_at_temps(
            material, th, tc, T_hot_fluid, T_cold_fluid, R_th_h, R_th_c,
            load_ratio=0.0, current=None,
        )

    err = abs(q_h - q_c - p_elec)
    m_eff = (
        float(load_ratio)
        if load_ratio is not None
        else (0.0 if bypassed else (v_term / (i_val * params.R_m) if abs(i_val) > 1e-12 else float("inf")))
    )
    eta = (p_elec / q_h) if q_h > 1e-12 and p_elec > 0.0 else 0.0

    if assert_conservation:
        if err >= 1e-6:
            raise AssertionError(
                f"First-law conservation violated: |Q_h - Q_c - P| = {err:.3e} W (res={r1:.2e}, {r2:.2e})"
            )
        if abs(r1) >= 1e-5 or abs(r2) >= 1e-5:
            raise AssertionError(
                f"Thermal network balance failed to converge: r1={r1:.3e} W, r2={r2:.3e} W"
            )
        if load_ratio is not None or bypassed:
            if not (T_hot_fluid > th > tc > T_cold_fluid):
                raise AssertionError(
                    f"Temperature ordering violated: T_hf={T_hot_fluid:.3f}, T_h={th:.3f}, "
                    f"T_c={tc:.3f}, T_cf={T_cold_fluid:.3f}"
                )

    return ModuleSolution(
        T_hot_fluid_K=float(T_hot_fluid),
        T_cold_fluid_K=float(T_cold_fluid),
        T_h_K=float(th),
        T_c_K=float(tc),
        R_th_h_K_W=float(R_th_h),
        R_th_c_K_W=float(R_th_c),
        Q_h_W=float(q_h),
        Q_c_W=float(q_c),
        current_A=float(i_val),
        V_oc_V=float(v_oc),
        V_term_V=float(v_term),
        P_elec_gross_W=float(p_elec),
        eta_module=float(eta),
        load_ratio=float(m_eff),
        bypassed=bypassed,
        energy_balance_err_W=float(err),
        params=params,
    )


def find_module_mpp(
    material: ThermoelectricMaterial,
    T_hot_fluid: float,
    T_cold_fluid: float,
    R_th_h: float,
    R_th_c: float,
    *,
    m_guess: float | None = None,
    x0: tuple[float, float] | None = None,
) -> ModuleSolution:
    """Find maximum power point of a thermally coupled single module.

    Accounts for Peltier thermal coupling (optimal load ratio m* > 1).
    """
    if T_hot_fluid <= T_cold_fluid + 1e-6:
        return solve_module(material, T_hot_fluid, T_cold_fluid, R_th_h, R_th_c, load_ratio=1.0)

    def _neg_power(m: float) -> float:
        sol = solve_module(material, T_hot_fluid, T_cold_fluid, R_th_h, R_th_c, load_ratio=m, x0=x0, assert_conservation=False)
        return -sol.P_elec_gross_W

    if m_guess is not None:
        lo = max(0.8, m_guess - 0.35)
        hi = min(3.0, m_guess + 0.35)
    else:
        lo, hi = 0.8, 2.5

    opt = minimize_scalar(_neg_power, bounds=(lo, hi), method="bounded", options={"xatol": 5e-3})
    return solve_module(material, T_hot_fluid, T_cold_fluid, R_th_h, R_th_c, load_ratio=float(opt.x), x0=x0)


def _solve_axial_pass(
    material: ThermoelectricMaterial,
    T_hot_in: float,
    T_cold_fluid: float,
    m_dot_gas: float,
    n_blocks: int,
    modules_per_block: int,
    R_th_h: float,
    R_th_c: float,
    duct_length_max_m: float,
    T_hot_out_min: float | None,
    load_ratio: float | None,
) -> DuctSolution:
    """Perform one axial duct marching pass with fixed effective R_th_h."""
    block_length = duct_length_max_m / n_blocks
    t_in_curr = float(T_hot_in)

    block_t_fluids: list[float] = []
    block_t_in: list[float] = []
    block_t_out: list[float] = []
    block_sols: list[ModuleSolution] = []

    q_h_total = 0.0
    q_c_total = 0.0
    p_ideal_total = 0.0
    active_blocks = 0

    for _ in range(n_blocks):
        if T_hot_out_min is not None and t_in_curr <= T_hot_out_min + 0.25:
            break

        # Iterate Eqs. (3)-(4) from Araiz et al. (2020) for block mean temperature.
        # Compute local MPP load ratio once at inlet estimate, march to convergence,
        # then polish MPP once at the converged block mean temperature.
        t_out = t_in_curr - 5.0
        sol: ModuleSolution | None = None
        x_prev: tuple[float, float] | None = None
        if load_ratio is None:
            sol_init = find_module_mpp(material, t_in_curr - 2.5, T_cold_fluid, R_th_h, R_th_c)
            m_use = sol_init.load_ratio
            x_prev = (sol_init.T_h_K, sol_init.T_c_K)
        else:
            m_use = load_ratio

        for _it in range(20):
            t_mean = 0.5 * (t_in_curr + t_out)
            sol = solve_module(material, t_mean, T_cold_fluid, R_th_h, R_th_c, load_ratio=m_use, x0=x_prev, assert_conservation=False)
            x_prev = (sol.T_h_K, sol.T_c_K)
            q_block = sol.Q_h_W * modules_per_block
            cp_g = flue_gas_cp(t_mean)
            t_out_new = t_in_curr - q_block / max(m_dot_gas * cp_g, 1e-6)
            t_out_new = max(t_out_new, T_cold_fluid + 0.5)
            if abs(t_out_new - t_out) < 5e-3:
                t_out = t_out_new
                break
            t_out = 0.5 * t_out + 0.5 * t_out_new

        t_mean_final = 0.5 * (t_in_curr + t_out)
        if load_ratio is None:
            sol = find_module_mpp(material, t_mean_final, T_cold_fluid, R_th_h, R_th_c, m_guess=m_use, x0=x_prev)
            q_block = sol.Q_h_W * modules_per_block
            t_out = max(t_in_curr - q_block / max(m_dot_gas * flue_gas_cp(t_mean_final), 1e-6), T_cold_fluid + 0.5)
            t_mean_final = 0.5 * (t_in_curr + t_out)
            sol = solve_module(material, t_mean_final, T_cold_fluid, R_th_h, R_th_c, load_ratio=sol.load_ratio, x0=(sol.T_h_K, sol.T_c_K), assert_conservation=True)
        else:
            sol = solve_module(material, t_mean_final, T_cold_fluid, R_th_h, R_th_c, load_ratio=load_ratio, x0=x_prev, assert_conservation=True)

        assert sol is not None
        if T_hot_out_min is not None and t_out < T_hot_out_min and active_blocks >= 1:
            # Stop installing additional blocks to respect release temperature limit
            break

        t_mean_final = 0.5 * (t_in_curr + t_out)
        active_blocks += 1
        block_t_in.append(t_in_curr)
        block_t_out.append(t_out)
        block_t_fluids.append(t_mean_final)
        block_sols.append(sol)
        q_h_total += sol.Q_h_W * modules_per_block
        q_c_total += sol.Q_c_W * modules_per_block
        p_ideal_total += sol.P_elec_gross_W * modules_per_block
        t_in_curr = t_out

    if not block_sols:
        # Degenerate case where inlet gas is already below T_hot_out_min
        sol0 = solve_module(material, T_hot_in, T_cold_fluid, R_th_h, R_th_c, load_ratio=1.0)
        return DuctSolution(
            T_hot_in_K=float(T_hot_in),
            T_hot_out_K=float(T_hot_in),
            R_th_h_base_K_W=float(R_th_h),
            R_th_h_eff_K_W=float(R_th_h),
            barrier_R_th_K_W=0.0,
            occupied_length_m=0.0,
            n_active_blocks=0,
            block_T_hot_fluids_K=(),
            block_T_in_K=(),
            block_T_out_K=(),
            block_solutions=(),
            Q_h_total_W=0.0,
            Q_c_total_W=0.0,
            P_elec_ideal_total_W=0.0,
            max_T_h_K=sol0.T_h_K,
        )

    return DuctSolution(
        T_hot_in_K=float(T_hot_in),
        T_hot_out_K=float(block_t_out[-1]),
        R_th_h_base_K_W=float(R_th_h),
        R_th_h_eff_K_W=float(R_th_h),
        barrier_R_th_K_W=0.0,
        occupied_length_m=float(active_blocks * block_length),
        n_active_blocks=active_blocks,
        block_T_hot_fluids_K=tuple(block_t_fluids),
        block_T_in_K=tuple(block_t_in),
        block_T_out_K=tuple(block_t_out),
        block_solutions=tuple(block_sols),
        Q_h_total_W=float(q_h_total),
        Q_c_total_W=float(q_c_total),
        P_elec_ideal_total_W=float(p_ideal_total),
        max_T_h_K=max(s.T_h_K for s in block_sols),
    )


def solve_barrier_resistance_for_Tmax(
    material: ThermoelectricMaterial,
    T_hot_fluid: float,
    T_cold_fluid: float,
    R_th_h_base: float,
    R_th_c: float,
    *,
    margin_K: float = 0.5,
    load_ratio: float | None = None,
) -> float:
    """Find minimum added hot-side thermal barrier resistance so T_h <= T_max.

    Enforces material thermal survival physically (preserving 1st-law energy
    conservation) instead of clipping T_h post-hoc.

    Returns:
        Additional thermal resistance ``delta_R_th_h >= 0`` (K/W).
    """
    t_target = material.T_max_K - margin_K

    def _eval_th(delta_r: float) -> float:
        r_eff = R_th_h_base + delta_r
        if load_ratio is None:
            sol = find_module_mpp(material, T_hot_fluid, T_cold_fluid, r_eff, R_th_c)
        else:
            sol = solve_module(material, T_hot_fluid, T_cold_fluid, r_eff, R_th_c, load_ratio=load_ratio)
        return sol.T_h_K - t_target

    if _eval_th(0.0) <= 0.0:
        return 0.0

    # Expand upper bracket until T_h drops below t_target
    hi = max(R_th_h_base, 0.5)
    while _eval_th(hi) > 0.0 and hi < 1e4:
        hi *= 2.0

    if _eval_th(hi) > 0.0:
        return float(hi)

    return float(brentq(_eval_th, 0.0, hi, xtol=1e-5))


def solve_axial_duct(
    material: ThermoelectricMaterial,
    T_hot_in: float,
    T_cold_fluid: float,
    m_dot_gas: float,
    n_blocks: int,
    modules_per_block: int,
    R_th_h: float,
    R_th_c: float,
    duct_length_max_m: float = 30.0,
    T_hot_out_min: float | None = None,
    enforce_Tmax: bool = False,
    load_ratio: float | None = None,
    fixed_barrier_R_th_K_W: float | None = None,
) -> DuctSolution:
    """Solve coupled axial exhaust-duct TE-WHR array with optional T_max barrier.

    Args:
        material: Thermoelectric material/module preset.
        T_hot_in: Exhaust inlet temperature (K).
        T_cold_fluid: Cold-side coolant/ambient temperature (K).
        m_dot_gas: Exhaust mass flow rate (kg/s).
        n_blocks: Number of axial discretization blocks.
        modules_per_block: Number of TEM modules per axial block.
        R_th_h: Base hot-side HX resistance per module (K/W).
        R_th_c: Cold-side HX resistance per module (K/W).
        duct_length_max_m: Maximum duct length (m).
        T_hot_out_min: Optional minimum allowed gas release temperature (K).
        enforce_Tmax: If True, solve physical hot-side thermal barrier resistance
            via ``brentq`` so ``T_h <= material.T_max_K`` across all blocks.
        load_ratio: If provided, fix module load ratio; otherwise track local MPP.
        fixed_barrier_R_th_K_W: Optional pre-sized thermal barrier resistance (K/W)
            for part-load states sharing hardware sized at nominal load.

    Returns:
        ``DuctSolution`` with axial profiles and total heat/power sums.
    """
    barrier = float(fixed_barrier_R_th_K_W) if fixed_barrier_R_th_K_W is not None else 0.0
    r_eff = R_th_h + barrier
    sol = _solve_axial_pass(
        material, T_hot_in, T_cold_fluid, m_dot_gas, n_blocks, modules_per_block,
        r_eff, R_th_c, duct_length_max_m, T_hot_out_min, load_ratio,
    )

    if enforce_Tmax and sol.n_active_blocks > 0 and sol.max_T_h_K > material.T_max_K:
        # Solve barrier against hottest block fluid temperature, then re-solve entire duct
        # iteratively so gas cooling coupling keeps max_T_h <= T_max_K tightly.
        extra_total = 0.0
        for _ in range(5):
            if sol.max_T_h_K <= material.T_max_K:
                break
            t_hot_max = sol.block_T_hot_fluids_K[0]
            delta_r = solve_barrier_resistance_for_Tmax(
                material, t_hot_max, T_cold_fluid, R_th_h + barrier + extra_total, R_th_c,
                margin_K=0.5, load_ratio=load_ratio,
            )
            extra_total += max(delta_r, 0.0)
            sol = _solve_axial_pass(
                material, T_hot_in, T_cold_fluid, m_dot_gas, n_blocks, modules_per_block,
                R_th_h + barrier + extra_total, R_th_c, duct_length_max_m, T_hot_out_min, load_ratio,
            )
        barrier += extra_total

    return DuctSolution(
        T_hot_in_K=sol.T_hot_in_K,
        T_hot_out_K=sol.T_hot_out_K,
        R_th_h_base_K_W=float(R_th_h),
        R_th_h_eff_K_W=float(R_th_h + barrier),
        barrier_R_th_K_W=float(barrier),
        occupied_length_m=sol.occupied_length_m,
        n_active_blocks=sol.n_active_blocks,
        block_T_hot_fluids_K=sol.block_T_hot_fluids_K,
        block_T_in_K=sol.block_T_in_K,
        block_T_out_K=sol.block_T_out_K,
        block_solutions=sol.block_solutions,
        Q_h_total_W=sol.Q_h_total_W,
        Q_c_total_W=sol.Q_c_total_W,
        P_elec_ideal_total_W=sol.P_elec_ideal_total_W,
        max_T_h_K=sol.max_T_h_K,
    )


def solve_array_mismatch(
    material: ThermoelectricMaterial,
    block_T_hot_fluids: Sequence[float],
    T_cold_fluid: float,
    R_th_h_eff: float,
    R_th_c: float,
    modules_per_block: int,
    modules_per_zone_in_series: int = 3,
    use_bypass_diodes: bool = True,
    ideal_solutions: Sequence[ModuleSolution] | None = None,
) -> ArrayMismatchResult:
    """Quantify series-string single-MPPT mismatch under an axial temperature gradient.

    Models identical parallel strings each spanning all active axial zones, with
    ``modules_per_zone_in_series`` modules per zone wired in series. Enforces a
    common string current ``I_str`` across all zones while re-solving each zone's
    coupled electrothermal equilibrium (including Peltier feedback and optional
    ideal bypass diodes).

    Args:
        material: Thermoelectric material/module preset.
        block_T_hot_fluids: Hot-side fluid temperature for each active axial zone (K).
        T_cold_fluid: Cold-side sink temperature (K).
        R_th_h_eff: Effective hot-side thermal resistance per module (K/W).
        R_th_c: Cold-side thermal resistance per module (K/W).
        modules_per_block: Total TEM modules installed per axial zone.
        modules_per_zone_in_series: Modules wired in series per zone within each string.
        use_bypass_diodes: Bypass reverse-biased cool modules (``V_term < 0``).

    Returns:
        ``ArrayMismatchResult`` comparing ideal distributed-MPPT vs. string single-MPPT.
    """
    n_zones = len(block_T_hot_fluids)
    if n_zones == 0:
        return ArrayMismatchResult(0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, float(T_cold_fluid), 0, ())

    n_parallel_strings = modules_per_block / float(modules_per_zone_in_series)

    # Ideal distributed-MPPT benchmark (each zone at its own coupled MPP)
    if ideal_solutions is not None and len(ideal_solutions) == n_zones:
        ideal_sols = list(ideal_solutions)
    else:
        ideal_sols = [
            find_module_mpp(material, t_hf, T_cold_fluid, R_th_h_eff, R_th_c)
            for t_hf in block_T_hot_fluids
        ]
    p_ideal_total = sum(s.P_elec_gross_W for s in ideal_sols) * modules_per_block

    if p_ideal_total <= 1e-9:
        return ArrayMismatchResult(
            0.0, 0.0, 1.0, 0.0, 0.0,
            sum(s.Q_h_W for s in ideal_sols) * modules_per_block,
            sum(s.Q_c_W for s in ideal_sols) * modules_per_block,
            max(s.T_h_K for s in ideal_sols),
            0,
            tuple(ideal_sols),
        )

    # Determine upper search bracket for common string current I_str (fast estimate from I_mpp)
    i_mpp_max = max(s.current_A for s in ideal_sols)
    i_upper = max(i_mpp_max * 2.15, 0.1)

    def _eval_string(i_str: float, check: bool = True) -> tuple[float, float, list[ModuleSolution]]:
        sols: list[ModuleSolution] = []
        v_str = 0.0
        for t_hf, s0 in zip(block_T_hot_fluids, ideal_sols):
            sol = solve_module(
                material, t_hf, T_cold_fluid, R_th_h_eff, R_th_c,
                current=i_str,
                use_bypass_diode=use_bypass_diodes,
                x0=(s0.T_h_K, s0.T_c_K),
                assert_conservation=check,
            )
            sols.append(sol)
            v_str += modules_per_zone_in_series * sol.V_term_V
        p_str = max(0.0, v_str * i_str)
        return p_str, v_str, sols

    # Coarse grid search avoids trapping near bypass-diode knee discontinuities
    i_grid = np.linspace(0.05 * i_upper, 0.95 * i_upper, 13)
    best_i = float(i_grid[0])
    best_p = -1.0
    for i_cand in i_grid:
        p_c, _, _ = _eval_string(float(i_cand), check=False)
        if p_c > best_p:
            best_p = p_c
            best_i = float(i_cand)

    lo = max(1e-4, best_i - 0.10 * i_upper)
    hi = min(i_upper, best_i + 0.10 * i_upper)
    opt = minimize_scalar(
        lambda x: -_eval_string(float(x), check=False)[0],
        bounds=(lo, hi),
        method="bounded",
        options={"xatol": 5e-3},
    )
    i_mpp = float(opt.x)
    p_str_mpp, v_str_mpp, mpp_sols = _eval_string(i_mpp, check=True)

    p_mppt_total = p_str_mpp * n_parallel_strings
    # Guard against tiny numerical overshoot (<1e-4) in uniform-gradient case
    if p_mppt_total > p_ideal_total:
        mismatch_factor = 1.0
        p_mppt_total = p_ideal_total
    else:
        mismatch_factor = p_mppt_total / p_ideal_total

    q_h_total = sum(s.Q_h_W for s in mpp_sols) * modules_per_block
    q_c_total = sum(s.Q_c_W for s in mpp_sols) * modules_per_block
    max_th = max(s.T_h_K for s in mpp_sols)
    n_bypassed = sum(1 for s in mpp_sols if s.bypassed)

    return ArrayMismatchResult(
        P_ideal_W=float(p_ideal_total),
        P_mppt_W=float(p_mppt_total),
        mismatch_factor=float(mismatch_factor),
        V_string_mpp_V=float(v_str_mpp),
        I_string_mpp_A=float(i_mpp),
        Q_h_total_W=float(q_h_total),
        Q_c_total_W=float(q_c_total),
        max_T_h_K=float(max_th),
        n_bypassed_blocks=n_bypassed,
        block_solutions=tuple(mpp_sols),
    )
