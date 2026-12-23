"""Global Sensitivity Analysis (SALib Sobol) and ML surrogate modeling.

Computes first-order (S1) and total-order (ST) Sobol indices over key physical,
power-electronic, cooling, duty-cycle, and economic parameters (including TEG
module cost +-40%), and trains a Latin-Hypercube-sampled scikit-learn surrogate
with transparent 5-fold CV and held-out test R^2 / RMSE metrics.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, replace
from typing import Any

from joblib import Parallel, delayed
import numpy as np
import pandas as pd
from SALib.analyze import sobol as sobol_analyze
from SALib.sample import sobol as sobol_sample
from scipy.stats import qmc
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import ConstantKernel, Matern
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.model_selection import KFold, train_test_split
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from tewhr.config import DutyCycleConfig, DutyCycleStateConfig, SystemConfig
from tewhr.system import evaluate_system


@dataclass(frozen=True)
class ParameterRange:
    """Uncertain input parameter definition for Sobol GSA and LHS sampling."""

    name: str
    label: str
    low: float
    high: float


@dataclass(frozen=True)
class SobolResult:
    """Sobol first-order and total-order sensitivity indices."""

    problem: dict[str, Any]
    labels: tuple[str, ...]
    lcoe_df: pd.DataFrame
    energy_df: pd.DataFrame
    n_evaluations: int
    seed: int


@dataclass(frozen=True)
class SurrogateResult:
    """Surrogate training metrics and held-out parity-plot predictions."""

    model_type: str
    n_samples: int
    seed: int
    cv_r2_mean: float
    cv_r2_std: float
    cv_rmse_mean: float
    test_r2: float
    test_rmse: float
    test_mae: float
    y_test_true: np.ndarray
    y_test_pred: np.ndarray
    physics_ms_per_eval: float
    surrogate_ms_per_eval: float
    speedup_factor: float
    fitted_model: Any = None
    params: tuple[ParameterRange, ...] = ()


def default_gsa_parameters(base_config: SystemConfig, material_name: str = "bi2te3") -> tuple[ParameterRange, ...]:
    """Build default 10-parameter uncertainty specification anchored to config."""
    ec = base_config.economics
    mat_cost = ec.teg_costs_eur_per_module.get(material_name.lower(), 20.0)
    return (
        ParameterRange("T_hot_in_K", "Gas Inlet Temp (T_h,in)", base_config.waste_heat.T_hot_in_K - 25.0, base_config.waste_heat.T_hot_in_K + 25.0),
        ParameterRange("R_th_h", "Hot HX Resistance (R_th,h)", base_config.hx.R_th_h_per_module_K_W * 0.65, base_config.hx.R_th_h_per_module_K_W * 1.45),
        ParameterRange("flow_ratio", "Coolant Flow Ratio (m_dot)", 0.60, 1.50),
        ParameterRange("P_aux_cool_nom", "Cooling Aux Power (P_cool)", base_config.cooling.P_aux_cool_nom_W * 0.40, base_config.cooling.P_aux_cool_nom_W * 1.80),
        ParameterRange("c0_quiescent", "Converter No-Load (c_0)", 0.004, 0.020),
        ParameterRange("eta_mppt", "MPPT Efficiency (eta_MPPT)", 0.94, 0.995),
        ParameterRange("duty_temp_scale", "Duty-Cycle Load Factor", 0.78, 1.00),
        ParameterRange("teg_unit_cost", "TEG Module Cost (±40%)", mat_cost * 0.60, mat_cost * 1.40),
        ParameterRange("om_fraction", "Annual O&M Fraction", 0.01, 0.04),
        ParameterRange("discount_rate", "Discount Rate (r_d)", 0.04, 0.12),
    )


def _eval_param_vector(
    x: np.ndarray,
    params: tuple[ParameterRange, ...],
    base_config: SystemConfig,
    material_name: str,
) -> tuple[float, float]:
    """Map one normalized parameter vector to (LCOE_EUR_per_MWh, E_net_MWh)."""
    p = {spec.name: float(val) for spec, val in zip(params, x)}

    t_in_new = p["T_hot_in_K"]
    t_amb = base_config.waste_heat.T_amb_K
    t_scale_dc = p["duty_temp_scale"]
    dt_in_nom = t_in_new - t_amb

    # Scale duty cycle state temperatures consistently with sampled inlet temp & load factor
    orig_dt_nom = base_config.waste_heat.T_hot_in_K - t_amb
    new_states = tuple(
        DutyCycleStateConfig(
            name=st.name,
            fraction_of_hours=st.fraction_of_hours,
            T_hot_in_K=(
                t_in_new if i == 0 else t_amb + dt_in_nom * ((st.T_hot_in_K - t_amb) / orig_dt_nom) * t_scale_dc
            ),
            gas_flow_scale=st.gas_flow_scale,
        )
        for i, st in enumerate(base_config.duty_cycle.states)
    )

    cfg = replace(
        base_config,
        waste_heat=replace(base_config.waste_heat, T_hot_in_K=t_in_new),
        hx=replace(base_config.hx, R_th_h_per_module_K_W=p["R_th_h"]),
        cooling=replace(base_config.cooling, P_aux_cool_nom_W=p["P_aux_cool_nom"]),
        power_electronics=replace(
            base_config.power_electronics,
            c0_quiescent=p["c0_quiescent"],
            eta_mppt=p["eta_mppt"],
        ),
        duty_cycle=DutyCycleConfig(name=base_config.duty_cycle.name, states=new_states),
        economics=replace(
            base_config.economics,
            om_fraction=p["om_fraction"],
            discount_rate=p["discount_rate"],
        ),
    )

    res = evaluate_system(
        cfg,
        material_name=material_name,
        mode="industrial_system",
        flow_ratio=p["flow_ratio"],
        teg_unit_cost_override=p["teg_unit_cost"],
        enforce_Tmax=True,
    )
    lcoe = res.economics.lcoe_eur_per_MWh
    e_mwh = res.duty_cycle.annual_net_energy_MWh
    if not np.isfinite(lcoe):
        lcoe = 2500.0
    return float(lcoe), float(e_mwh)


def _evaluate_batch(
    samples: np.ndarray,
    params: tuple[ParameterRange, ...],
    base_config: SystemConfig,
    material_name: str,
    n_jobs: int = -1,
) -> tuple[np.ndarray, np.ndarray]:
    """Evaluate a matrix of parameter vectors deterministically (optionally parallel)."""
    if n_jobs != 1 and samples.shape[0] >= 32:
        pairs = Parallel(n_jobs=n_jobs, prefer="processes")(
            delayed(_eval_param_vector)(x, params, base_config, material_name) for x in samples
        )
    else:
        pairs = [_eval_param_vector(x, params, base_config, material_name) for x in samples]

    arr = np.asarray(pairs, dtype=float)
    return arr[:, 0], arr[:, 1]


def run_sobol_analysis(
    base_config: SystemConfig,
    material_name: str = "bi2te3",
    *,
    params: tuple[ParameterRange, ...] | None = None,
    n_base: int = 128,
    seed: int = 42,
    n_jobs: int = -1,
) -> SobolResult:
    """Run Sobol global sensitivity analysis using SALib (Saltelli sequence).

    Args:
        base_config: Baseline system configuration.
        material_name: Material preset key.
        params: Optional custom parameter ranges.
        n_base: Base sample size ``N`` (total evaluations = ``N * (D + 2)`` for
            ``calc_second_order=False``).
        seed: Fixed random seed for reproducibility.
        n_jobs: Number of worker processes (``-1`` uses all cores; order-preserving).

    Returns:
        ``SobolResult`` with DataFrames for LCOE and Annual Net Energy indices.
    """
    p_spec = params if params is not None else default_gsa_parameters(base_config, material_name)
    problem = {
        "num_vars": len(p_spec),
        "names": [p.name for p in p_spec],
        "bounds": [[p.low, p.high] for p in p_spec],
    }

    samples = sobol_sample.sample(problem, n_base, calc_second_order=False, seed=seed)
    y_lcoe, y_energy = _evaluate_batch(samples, p_spec, base_config, material_name, n_jobs=n_jobs)

    si_lcoe = sobol_analyze.analyze(problem, y_lcoe, calc_second_order=False, seed=seed)
    si_energy = sobol_analyze.analyze(problem, y_energy, calc_second_order=False, seed=seed)

    labels = tuple(p.label for p in p_spec)
    lcoe_df = pd.DataFrame(
        {
            "parameter": problem["names"],
            "label": labels,
            "S1": si_lcoe["S1"],
            "S1_conf": si_lcoe["S1_conf"],
            "ST": si_lcoe["ST"],
            "ST_conf": si_lcoe["ST_conf"],
        }
    ).sort_values("ST", ascending=False).reset_index(drop=True)

    energy_df = pd.DataFrame(
        {
            "parameter": problem["names"],
            "label": labels,
            "S1": si_energy["S1"],
            "S1_conf": si_energy["S1_conf"],
            "ST": si_energy["ST"],
            "ST_conf": si_energy["ST_conf"],
        }
    ).sort_values("ST", ascending=False).reset_index(drop=True)

    return SobolResult(
        problem=problem,
        labels=labels,
        lcoe_df=lcoe_df,
        energy_df=energy_df,
        n_evaluations=int(samples.shape[0]),
        seed=seed,
    )


def run_surrogate_sobol_analysis(
    surrogate: SurrogateResult,
    *,
    n_base: int = 2048,
    seed: int = 42,
) -> SobolResult:
    """Run high-N converged Sobol GSA using a trained surrogate model.

    Args:
        surrogate: ``SurrogateResult`` returned by ``train_surrogate_model``
            (must include ``fitted_model`` and ``params``).
        n_base: Base Saltelli sample size ``N`` (total evaluations = ``N * (D + 2)``).
        seed: Fixed random seed for reproducibility.

    Returns:
        ``SobolResult`` containing converged ``lcoe_df`` indices (``energy_df`` mirrors
        empty placeholder schema when surrogate predicts LCOE only).
    """
    if surrogate.fitted_model is None or not surrogate.params:
        raise ValueError("SurrogateResult must contain a fitted_model and params.")

    p_spec = surrogate.params
    problem = {
        "num_vars": len(p_spec),
        "names": [p.name for p in p_spec],
        "bounds": [[p.low, p.high] for p in p_spec],
    }

    samples = sobol_sample.sample(problem, n_base, calc_second_order=False, seed=seed)
    y_lcoe = np.asarray(surrogate.fitted_model.predict(samples), dtype=float)
    si_lcoe = sobol_analyze.analyze(problem, y_lcoe, calc_second_order=False, seed=seed)

    labels = tuple(p.label for p in p_spec)
    lcoe_df = pd.DataFrame(
        {
            "parameter": problem["names"],
            "label": labels,
            "S1": si_lcoe["S1"],
            "S1_conf": si_lcoe["S1_conf"],
            "ST": si_lcoe["ST"],
            "ST_conf": si_lcoe["ST_conf"],
        }
    ).sort_values("ST", ascending=False).reset_index(drop=True)

    return SobolResult(
        problem=problem,
        labels=labels,
        lcoe_df=lcoe_df,
        energy_df=pd.DataFrame(columns=["parameter", "label", "S1", "S1_conf", "ST", "ST_conf"]),
        n_evaluations=int(samples.shape[0]),
        seed=seed,
    )


def train_surrogate_model(
    base_config: SystemConfig,
    material_name: str = "bi2te3",
    *,
    params: tuple[ParameterRange, ...] | None = None,
    n_samples: int = 250,
    seed: int = 42,
    model_type: str = "gp",
    n_jobs: int = -1,
) -> SurrogateResult:
    """Train and cross-validate a fast ML surrogate for system LCOE (€/MWh).

    Args:
        base_config: Baseline system configuration.
        material_name: Material preset key.
        params: Optional custom parameter ranges.
        n_samples: Number of Latin Hypercube samples (LHS).
        seed: Fixed random seed for reproducibility.
        model_type: ``"gp"`` (GaussianProcessRegressor with deterministic jitter)
            or ``"gbr"`` (HistGradientBoostingRegressor).
        n_jobs: Number of worker processes for LHS physics evaluation.

    Returns:
        ``SurrogateResult`` containing CV/test R^2, RMSE, parity predictions,
        speedup, and a full-data ``fitted_model`` for surrogate-accelerated Sobol.
    """
    p_spec = params if params is not None else default_gsa_parameters(base_config, material_name)
    lows = np.array([p.low for p in p_spec], dtype=float)
    highs = np.array([p.high for p in p_spec], dtype=float)

    sampler = qmc.LatinHypercube(d=len(p_spec), seed=seed)
    u = sampler.random(n=n_samples)
    X = qmc.scale(u, lows, highs)

    # Measure honest single-core physics evaluation time on a small representative subset
    n_time = min(5, n_samples)
    t_seq = time.perf_counter()
    for i in range(n_time):
        _eval_param_vector(X[i], p_spec, base_config, material_name)
    physics_ms = (time.perf_counter() - t_seq) * 1000.0 / n_time

    y, _ = _evaluate_batch(X, p_spec, base_config, material_name, n_jobs=n_jobs)

    def _make_model():
        if model_type == "gp":
            kernel = ConstantKernel(1.0, (1e-3, 1e3)) * Matern(
                nu=2.5,
                length_scale=np.ones(len(p_spec)),
                length_scale_bounds=(1e-2, 1e5),
            )
            return make_pipeline(
                StandardScaler(),
                GaussianProcessRegressor(
                    kernel=kernel,
                    alpha=1e-6,  # fixed tiny jitter for deterministic computer experiment
                    random_state=seed,
                    normalize_y=True,
                    n_restarts_optimizer=1,
                ),
            )
        return HistGradientBoostingRegressor(
            max_iter=250,
            max_depth=6,
            min_samples_leaf=5,
            learning_rate=0.06,
            l2_regularization=0.1,
            random_state=seed,
        )

    # 5-fold cross-validation
    kf = KFold(n_splits=5, shuffle=True, random_state=seed)
    cv_r2s: list[float] = []
    cv_rmses: list[float] = []
    for tr_idx, va_idx in kf.split(X):
        m = _make_model()
        m.fit(X[tr_idx], y[tr_idx])
        pred_va = m.predict(X[va_idx])
        cv_r2s.append(float(r2_score(y[va_idx], pred_va)))
        cv_rmses.append(float(np.sqrt(mean_squared_error(y[va_idx], pred_va))))

    # Held-out 80/20 split for parity plot
    X_tr, X_te, y_tr, y_te = train_test_split(X, y, test_size=0.20, random_state=seed)
    model = _make_model()
    model.fit(X_tr, y_tr)

    t1 = time.perf_counter()
    # Measure inference across test batch repeated for stable timing
    for _ in range(20):
        y_pred = model.predict(X_te)
    surr_ms = (time.perf_counter() - t1) * 1000.0 / (20 * len(X_te))
    speedup = physics_ms / max(surr_ms, 1e-9)

    # Fit final full-dataset surrogate for downstream converged Sobol GSA
    full_model = _make_model()
    full_model.fit(X, y)

    return SurrogateResult(
        model_type=model_type,
        n_samples=n_samples,
        seed=seed,
        cv_r2_mean=float(np.mean(cv_r2s)),
        cv_r2_std=float(np.std(cv_r2s)),
        cv_rmse_mean=float(np.mean(cv_rmses)),
        test_r2=float(r2_score(y_te, y_pred)),
        test_rmse=float(np.sqrt(mean_squared_error(y_te, y_pred))),
        test_mae=float(mean_absolute_error(y_te, y_pred)),
        y_test_true=y_te,
        y_test_pred=y_pred,
        physics_ms_per_eval=float(physics_ms),
        surrogate_ms_per_eval=float(surr_ms),
        speedup_factor=float(speedup),
        fitted_model=full_model,
        params=p_spec,
    )
