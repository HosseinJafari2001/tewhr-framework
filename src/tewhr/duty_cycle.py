"""Industrial waste-heat duty-cycle profiles and energy-weighted yield integration.

Implements the corrected energy-weighted cycle integration principle from
Luo et al. (2025) Sec. 3 Eq. (6): integrate numerator and denominator energies
over the full operating profile before dividing (never arithmetically average
instantaneous efficiencies).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import pandas as pd


@dataclass(frozen=True)
class OperatingState:
    """Single representative stationary operating state."""

    name: str
    hours_per_yr: float
    T_hot_in_K: float
    gas_flow_scale: float
    T_amb_K: float


@dataclass(frozen=True)
class StateEvaluation:
    """Result returned by a system evaluator for one duty-cycle state."""

    p_elec_gross_W: float
    p_conv_out_W: float
    p_aux_total_W: float
    p_net_W: float
    q_h_total_W: float
    q_c_total_W: float
    eta_conv: float
    mismatch_factor: float


@dataclass(frozen=True)
class DutyCycleResult:
    """Integrated annual performance metrics over an operating duty cycle."""

    profile_name: str
    total_hours: float
    annual_gross_energy_kWh: float
    annual_conv_out_energy_kWh: float
    annual_aux_energy_kWh: float
    annual_net_energy_kWh: float
    annual_heat_input_kWh_th: float
    weighted_system_efficiency: float
    weighted_avg_net_power_W: float
    nominal_steady_energy_kWh: float
    yield_ratio_vs_steady: float
    state_results: tuple[tuple[OperatingState, StateEvaluation], ...]

    @property
    def annual_net_energy_MWh(self) -> float:
        """Annual net electrical energy yield in MWh/yr."""
        return self.annual_net_energy_kWh / 1000.0


@dataclass(frozen=True)
class DutyCycleProfile:
    """Multi-state or discretized hourly industrial operating profile."""

    name: str
    states: tuple[OperatingState, ...]

    @property
    def total_hours(self) -> float:
        """Total operating hours per year represented by the profile."""
        return sum(s.hours_per_yr for s in self.states)

    @classmethod
    def steady_profile(
        cls,
        hours: float,
        T_hot_in_K: float,
        T_amb_K: float,
        gas_flow_scale: float = 1.0,
        name: str = "Steady Nominal",
    ) -> DutyCycleProfile:
        """Create a single-state steady-nominal operating profile."""
        return cls(
            name=name,
            states=(
                OperatingState(
                    name="nominal",
                    hours_per_yr=float(hours),
                    T_hot_in_K=float(T_hot_in_K),
                    gas_flow_scale=float(gas_flow_scale),
                    T_amb_K=float(T_amb_K),
                ),
            ),
        )

    @classmethod
    def industrial_from_config(
        cls,
        name: str,
        total_hours: float,
        T_amb_K: float,
        state_tuples: tuple[tuple[str, float, float, float], ...],
    ) -> DutyCycleProfile:
        """Construct a multi-state profile from ``(name, frac, T_hot_in_K, flow_scale)`` tuples."""
        states = tuple(
            OperatingState(
                name=s_name,
                hours_per_yr=float(total_hours * frac),
                T_hot_in_K=float(t_in),
                gas_flow_scale=float(f_scale),
                T_amb_K=float(T_amb_K),
            )
            for s_name, frac, t_in, f_scale in state_tuples
        )
        return cls(name=name, states=states)

    @classmethod
    def from_hourly_dataframe(
        cls,
        df: pd.DataFrame,
        name: str = "Hourly Industrial Profile",
        default_T_amb_K: float = 286.15,
    ) -> DutyCycleProfile:
        """Construct a profile from an hourly time-series DataFrame.

        Required columns: ``T_hot_in_K``, ``gas_flow_scale``.
        Optional columns: ``hours`` (default 1.0), ``T_amb_K``, ``name``.
        """
        states: list[OperatingState] = []
        for idx, row in df.iterrows():
            states.append(
                OperatingState(
                    name=str(row["name"]) if "name" in df.columns else f"h_{idx}",
                    hours_per_yr=float(row["hours"]) if "hours" in df.columns else 1.0,
                    T_hot_in_K=float(row["T_hot_in_K"]),
                    gas_flow_scale=float(row["gas_flow_scale"]),
                    T_amb_K=float(row["T_amb_K"]) if "T_amb_K" in df.columns else default_T_amb_K,
                )
            )
        return cls(name=name, states=tuple(states))


def evaluate_duty_cycle(
    profile: DutyCycleProfile,
    state_evaluator_fn: Callable[[OperatingState], StateEvaluation],
    nominal_state: OperatingState | None = None,
) -> DutyCycleResult:
    """Integrate annual energy yield over a duty cycle using true energy weighting.

    Args:
        profile: Duty-cycle operating profile.
        state_evaluator_fn: Callable mapping an ``OperatingState`` to ``StateEvaluation``.
        nominal_state: Optional nominal state used to compute ``yield_ratio_vs_steady``.
            Defaults to the first state in ``profile.states``.

    Returns:
        ``DutyCycleResult`` containing annual energy yields and energy-weighted efficiency.
    """
    e_gross = 0.0
    e_conv = 0.0
    e_aux = 0.0
    e_net = 0.0
    e_qh = 0.0
    paired: list[tuple[OperatingState, StateEvaluation]] = []

    for st in profile.states:
        ev = state_evaluator_fn(st)
        paired.append((st, ev))
        h = st.hours_per_yr
        e_gross += h * ev.p_elec_gross_W / 1000.0
        e_conv += h * ev.p_conv_out_W / 1000.0
        e_aux += h * ev.p_aux_total_W / 1000.0
        e_net += h * ev.p_net_W / 1000.0
        e_qh += h * ev.q_h_total_W / 1000.0

    total_h = profile.total_hours
    eta_weighted = (e_net / e_qh) if e_qh > 1e-12 else 0.0
    p_avg = (e_net * 1000.0 / total_h) if total_h > 0.0 else 0.0

    nom = nominal_state if nominal_state is not None else profile.states[0]
    nom_eval = paired[0][1] if (nominal_state is None and paired) else state_evaluator_fn(nom)
    e_steady = total_h * nom_eval.p_net_W / 1000.0
    yield_ratio = (e_net / e_steady) if e_steady > 1e-12 else 0.0

    return DutyCycleResult(
        profile_name=profile.name,
        total_hours=total_h,
        annual_gross_energy_kWh=e_gross,
        annual_conv_out_energy_kWh=e_conv,
        annual_aux_energy_kWh=e_aux,
        annual_net_energy_kWh=e_net,
        annual_heat_input_kWh_th=e_qh,
        weighted_system_efficiency=eta_weighted,
        weighted_avg_net_power_W=p_avg,
        nominal_steady_energy_kWh=e_steady,
        yield_ratio_vs_steady=yield_ratio,
        state_results=tuple(paired),
    )
