"""Unit tests for Sobol GSA determinism, surrogate Sobol convergence, and zero-warning GP."""

from __future__ import annotations

import warnings

import numpy as np
from sklearn.exceptions import ConvergenceWarning

from tewhr.config import load_baseline_config
from tewhr.sensitivity_surrogate import (
    run_sobol_analysis,
    run_surrogate_sobol_analysis,
    train_surrogate_model,
)


def test_sobol_reproducibility_and_bounds() -> None:
    cfg = load_baseline_config()
    r1 = run_sobol_analysis(cfg, n_base=16, seed=42, n_jobs=1)
    r2 = run_sobol_analysis(cfg, n_base=16, seed=42, n_jobs=1)

    np.testing.assert_allclose(r1.lcoe_df["S1"].to_numpy(), r2.lcoe_df["S1"].to_numpy(), rtol=0, atol=1e-12)
    np.testing.assert_allclose(r1.lcoe_df["ST"].to_numpy(), r2.lcoe_df["ST"].to_numpy(), rtol=0, atol=1e-12)
    assert r1.lcoe_df["ST"].sum() > 0.5
    assert (r1.lcoe_df["ST"] >= r1.lcoe_df["S1"] - 0.15).all()


def test_surrogate_reproducibility_zero_warnings_and_sobol() -> None:
    cfg = load_baseline_config()
    with warnings.catch_warnings():
        warnings.simplefilter("error", ConvergenceWarning)
        s1 = train_surrogate_model(cfg, n_samples=120, seed=42, model_type="gp", n_jobs=-1)
        s2 = train_surrogate_model(cfg, n_samples=120, seed=42, model_type="gp", n_jobs=-1)

    np.testing.assert_allclose(s1.y_test_pred, s2.y_test_pred, rtol=0, atol=1e-12)
    assert s1.test_r2 > 0.90
    assert s1.test_rmse > 0.0
    assert s1.speedup_factor > 10.0

    # Converged surrogate Sobol: S1 <= ST within tight confidence bounds
    sobol_s = run_surrogate_sobol_analysis(s1, n_base=512, seed=42)
    df = sobol_s.lcoe_df
    assert (df["S1"] <= df["ST"] + 0.02).all()
    assert (df["S1"] - df["S1_conf"] <= df["ST"] + df["ST_conf"]).all()
    assert df["ST_conf"].max() < 0.06
