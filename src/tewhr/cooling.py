"""Coupled auxiliary cooling and hot-side fan parasitic power models.

Links cold-side thermal resistance R_th,c to coolant mass flow ratio
(m_dot / m_dot_nom) via turbulent convective Nusselt scaling and computes
cubic pump/fan affinity losses alongside Araiz et al. (2020) Eq. (1)
exhaust-gas fan parasitic power.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class NetPowerResult:
    """Breakdown of electrical output and parasitic auxiliary power (W)."""

    p_conv_out_W: float
    p_aux_cool_W: float
    p_aux_hot_W: float
    p_aux_total_W: float
    p_net_W: float
    parasitic_fraction: float


def cold_side_thermal_resistance(
    flow_ratio: float,
    R_th_c_fixed_K_W: float,
    R_th_c_conv_nom_K_W: float,
    nusselt_exponent: float = 0.8,
) -> float:
    """Compute cold-side HX thermal resistance per module as a function of flow.

    Uses ``R_th,c = R_th,c,fixed + R_th,c,conv,nom * (m_dot_nom / m_dot)^n_c``.

    Args:
        flow_ratio: Normalized coolant mass flow rate ``m_dot / m_dot_nom`` (> 0).
        R_th_c_fixed_K_W: Flow-independent conductive + contact resistance (K/W).
        R_th_c_conv_nom_K_W: Nominal convective resistance at ``flow_ratio = 1`` (K/W).
        nusselt_exponent: Convective scaling exponent ``n_c`` (default 0.8).

    Returns:
        Cold-side thermal resistance per module (K/W).
    """
    if flow_ratio <= 0.0:
        raise ValueError(f"flow_ratio must be strictly positive, got {flow_ratio}")
    if R_th_c_fixed_K_W < 0.0 or R_th_c_conv_nom_K_W < 0.0:
        raise ValueError("Thermal resistance components must be non-negative.")
    return float(R_th_c_fixed_K_W + R_th_c_conv_nom_K_W * (flow_ratio ** (-nusselt_exponent)))


def auxiliary_cooling_power(
    flow_ratio: float,
    P_aux_cool_nom_W: float,
) -> float:
    """Compute cold-side fan/pump parasitic power via cubic affinity law.

    ``P_aux,cool = P_aux,cool,nom * (m_dot / m_dot_nom)^3``.

    Args:
        flow_ratio: Normalized coolant mass flow rate ``m_dot / m_dot_nom`` (>= 0).
        P_aux_cool_nom_W: Nominal cooling fan/pump power at ``flow_ratio = 1`` (W).

    Returns:
        Auxiliary cooling electrical power consumption (W).
    """
    if flow_ratio < 0.0:
        raise ValueError(f"flow_ratio must be non-negative, got {flow_ratio}")
    if P_aux_cool_nom_W < 0.0:
        raise ValueError(f"P_aux_cool_nom_W must be non-negative, got {P_aux_cool_nom_W}")
    return float(P_aux_cool_nom_W * (flow_ratio**3))


def hot_side_fan_power(
    delta_p_per_m_Pa: float,
    occupied_length_m: float,
    V_dot_gas_m3_s: float,
    fan_efficiency: float,
    gas_flow_scale: float = 1.0,
) -> float:
    """Compute hot-side exhaust fan parasitic power (Araiz et al. 2020, Eq. 1).

    Applies SI-corrected volumetric flow and quadratic pressure-drop scaling
    with flow velocity: ``P_aux,hot = (dP_nom * L_occ * s^2) * (V_dot * s) / eta_fan``.

    Args:
        delta_p_per_m_Pa: Nominal pressure drop per meter of finned duct (Pa/m).
        occupied_length_m: Duct length occupied by heat exchanger fins (m).
        V_dot_gas_m3_s: Nominal exhaust volumetric flow rate (m^3/s).
        fan_efficiency: Overall fan wire-to-air efficiency (0 < eta <= 1).
        gas_flow_scale: Ratio of current to nominal gas volumetric flow (>= 0).

    Returns:
        Exhaust ID-fan auxiliary electric power (W).
    """
    if not (0.0 < fan_efficiency <= 1.0):
        raise ValueError(f"fan_efficiency must be in (0, 1], got {fan_efficiency}")
    if gas_flow_scale < 0.0:
        raise ValueError(f"gas_flow_scale must be non-negative, got {gas_flow_scale}")
    if delta_p_per_m_Pa < 0.0 or occupied_length_m < 0.0 or V_dot_gas_m3_s < 0.0:
        raise ValueError("Pressure drop, length, and flow rate must be non-negative.")

    delta_p = delta_p_per_m_Pa * occupied_length_m * (gas_flow_scale**2)
    v_dot = V_dot_gas_m3_s * gas_flow_scale
    return float(delta_p * v_dot / fan_efficiency)


def compute_net_power(
    p_conv_out_W: float,
    p_aux_cool_W: float,
    p_aux_hot_W: float,
) -> NetPowerResult:
    """Compute true net electrical output power after subtracting parasitic loads.

    Args:
        p_conv_out_W: Post-converter electrical output power (W).
        p_aux_cool_W: Cold-side pump/fan auxiliary power (W).
        p_aux_hot_W: Hot-side exhaust ID-fan auxiliary power (W).

    Returns:
        ``NetPowerResult`` with ``p_net_W = max(0.0, p_conv_out_W - p_aux_total_W)``.
    """
    p_aux_total = max(0.0, float(p_aux_cool_W)) + max(0.0, float(p_aux_hot_W))
    p_net = max(0.0, float(p_conv_out_W) - p_aux_total)
    frac = (p_aux_total / p_conv_out_W) if p_conv_out_W > 1e-12 else (1.0 if p_aux_total > 0.0 else 0.0)
    return NetPowerResult(
        p_conv_out_W=float(p_conv_out_W),
        p_aux_cool_W=float(p_aux_cool_W),
        p_aux_hot_W=float(p_aux_hot_W),
        p_aux_total_W=p_aux_total,
        p_net_W=p_net,
        parasitic_fraction=min(frac, 1.0),
    )
