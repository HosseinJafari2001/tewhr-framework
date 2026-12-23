"""Load-dependent DC-DC converter, MPPT, and modular converter bank models.

Implements the physics-grounded parametric loss model:
    P_loss(P_in, V_in) = P_0 + k_1 * P_in + k_2 * (P_in / V_in)^2
parameterized in per-unit form (c_0, c_1, c_2) so converter capacity scales
cleanly with system size while staying fixed during part-load duty cycles.

Also supports importing external efficiency maps from CSV (e.g., future
MATLAB/Simulink verification runs) via ``from_efficiency_map_csv``.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator, interp1d


@dataclass(frozen=True)
class ConverterResult:
    """Operating point result for a converter unit or modular converter bank."""

    p_array_in_W: float
    p_in_tracked_W: float
    p_loss_W: float
    p_out_W: float
    eta_conv: float
    eta_pe_total: float
    is_active: bool


@dataclass
class ConverterUnit:
    """Single low-voltage DC-DC converter with MPPT tracking and cut-in thresholds."""

    p_rated_W: float
    v_nom_V: float
    p0_W: float
    k1: float
    k2_ohm: float
    eta_mppt: float
    v_min_V: float
    p_min_W: float
    _eff_map_fn: Callable[[float, float], float] | None = None

    def __post_init__(self) -> None:
        if self.p_rated_W <= 0.0:
            raise ValueError(f"p_rated_W must be > 0, got {self.p_rated_W}")
        if self.v_nom_V <= 0.0:
            raise ValueError(f"v_nom_V must be > 0, got {self.v_nom_V}")
        if not (0.0 < self.eta_mppt <= 1.0):
            raise ValueError(f"eta_mppt must be in (0, 1], got {self.eta_mppt}")

    @classmethod
    def from_per_unit(
        cls,
        p_rated_W: float,
        v_nom_V: float,
        c0: float,
        c1: float,
        c2: float,
        eta_mppt: float = 0.985,
        v_min_V: float = 15.0,
        p_min_fraction: float = 0.02,
    ) -> ConverterUnit:
        """Construct a converter unit from dimensionless per-unit loss coefficients.

        At nominal rating (``P_in = P_rated, V_in = V_nom``):
            ``P_loss / P_rated = c0 + c1 + c2``.

        Args:
            p_rated_W: Converter rated input power (W).
            v_nom_V: Nominal string input voltage (V).
            c0: Quiescent/core loss fraction ``P_0 / P_rated``.
            c1: Proportional switching loss coefficient ``k_1``.
            c2: Conduction loss fraction ``k_2 * I_rated^2 / P_rated``.
            eta_mppt: MPPT tracking efficiency (Montecucco bound: <= 0.99 static).
            v_min_V: Startup cut-in voltage threshold (V).
            p_min_fraction: Startup cut-in power threshold as fraction of ``p_rated_W``.

        Returns:
            Configured ``ConverterUnit``.
        """
        p0_W = c0 * p_rated_W
        k1 = c1
        k2_ohm = c2 * (v_nom_V**2) / p_rated_W
        p_min_W = p_min_fraction * p_rated_W
        return cls(
            p_rated_W=float(p_rated_W),
            v_nom_V=float(v_nom_V),
            p0_W=float(p0_W),
            k1=float(k1),
            k2_ohm=float(k2_ohm),
            eta_mppt=float(eta_mppt),
            v_min_V=float(v_min_V),
            p_min_W=float(p_min_W),
        )

    @classmethod
    def from_efficiency_map_csv(
        cls,
        csv_path: str | Path,
        p_rated_W: float,
        v_nom_V: float,
        eta_mppt: float = 0.985,
        v_min_V: float = 15.0,
        p_min_fraction: float = 0.02,
    ) -> ConverterUnit:
        """Create a converter unit backed by a CSV lookup-table efficiency map.

        Supports either:
          - 2D grid CSV with columns ``(p_in_frac | p_in_W, v_in_V, efficiency)``
          - 1D load-curve CSV with columns ``(p_in_frac | p_in_W, efficiency)``

        Args:
            csv_path: Path to CSV efficiency map.
            p_rated_W: Converter rated input power (W).
            v_nom_V: Nominal input voltage (V).
            eta_mppt: MPPT tracking efficiency.
            v_min_V: Minimum startup input voltage (V).
            p_min_fraction: Minimum startup input power fraction.

        Returns:
            ``ConverterUnit`` interpolating efficiency from the CSV table.
        """
        df = pd.read_csv(csv_path)
        if "efficiency" not in df.columns:
            raise ValueError("CSV efficiency map must contain an 'efficiency' column.")

        if "p_in_frac" in df.columns:
            p_col = "p_in_frac"
            p_scale = 1.0
        elif "p_in_W" in df.columns:
            p_col = "p_in_W"
            p_scale = 1.0 / p_rated_W
        else:
            raise ValueError("CSV efficiency map must contain 'p_in_frac' or 'p_in_W'.")

        if "v_in_V" in df.columns and df["v_in_V"].nunique() > 1:
            pivot = df.pivot_table(index=p_col, columns="v_in_V", values="efficiency", aggfunc="mean")
            pivot = pivot.sort_index(axis=0).sort_index(axis=1)
            p_grid = pivot.index.to_numpy(dtype=float) * p_scale
            v_grid = pivot.columns.to_numpy(dtype=float)
            eff_grid = pivot.to_numpy(dtype=float)
            interp2d = RegularGridInterpolator(
                (p_grid, v_grid), eff_grid, method="linear", bounds_error=False, fill_value=None
            )

            def _map_fn(p_in_W: float, v_in_V: float) -> float:
                p_f = float(np.clip(p_in_W / p_rated_W, p_grid.min(), p_grid.max()))
                v_c = float(np.clip(v_in_V, v_grid.min(), v_grid.max()))
                eta = float(interp2d([[p_f, v_c]])[0])
                return float(np.clip(eta, 0.0, 0.999999))
        else:
            grouped = df.groupby(p_col, as_index=True)["efficiency"].mean().sort_index()
            p_grid = grouped.index.to_numpy(dtype=float) * p_scale
            eff_grid = grouped.to_numpy(dtype=float)
            interp1d_fn = interp1d(p_grid, eff_grid, kind="linear", bounds_error=False, fill_value="extrapolate")

            def _map_fn(p_in_W: float, v_in_V: float) -> float:  # noqa: ARG001
                p_f = float(np.clip(p_in_W / p_rated_W, p_grid.min(), p_grid.max()))
                return float(np.clip(float(interp1d_fn(p_f)), 0.0, 0.999999))

        return cls(
            p_rated_W=float(p_rated_W),
            v_nom_V=float(v_nom_V),
            p0_W=0.0,
            k1=0.0,
            k2_ohm=0.0,
            eta_mppt=float(eta_mppt),
            v_min_V=float(v_min_V),
            p_min_W=float(p_min_fraction * p_rated_W),
            _eff_map_fn=_map_fn,
        )

    def evaluate(self, p_in_W: float, v_in_V: float) -> ConverterResult:
        """Evaluate converter electrical output and loss at a given operating point.

        Args:
            p_in_W: Raw electrical power available from TEG sub-array (W).
            v_in_V: DC input voltage presented to converter (V).

        Returns:
            ``ConverterResult`` respecting cut-in thresholds and ``0 <= eta < 1``.
        """
        if p_in_W <= 0.0 or v_in_V <= 0.0:
            return ConverterResult(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, False)

        p_tracked = self.eta_mppt * p_in_W
        if v_in_V < self.v_min_V or p_tracked < self.p_min_W:
            return ConverterResult(
                p_array_in_W=float(p_in_W),
                p_in_tracked_W=float(p_tracked),
                p_loss_W=float(p_tracked),
                p_out_W=0.0,
                eta_conv=0.0,
                eta_pe_total=0.0,
                is_active=False,
            )

        if self._eff_map_fn is not None:
            eta_conv = float(np.clip(self._eff_map_fn(p_tracked, v_in_V), 0.0, 0.999999))
            p_out = p_tracked * eta_conv
            p_loss = p_tracked - p_out
        else:
            current_in = p_tracked / v_in_V
            p_loss = self.p0_W + self.k1 * p_tracked + self.k2_ohm * (current_in**2)
            p_out = max(0.0, p_tracked - p_loss)
            eta_conv = min(p_out / p_tracked, 0.999999) if p_tracked > 0.0 else 0.0

        eta_total = (p_out / p_in_W) if p_in_W > 0.0 else 0.0
        return ConverterResult(
            p_array_in_W=float(p_in_W),
            p_in_tracked_W=float(p_tracked),
            p_loss_W=float(p_loss),
            p_out_W=float(p_out),
            eta_conv=float(eta_conv),
            eta_pe_total=float(eta_total),
            is_active=p_out > 0.0,
        )


@dataclass(frozen=True)
class ModularConverterBank:
    """Bank of ``n_converters`` identical parallel DC-DC MPPT converter units."""

    n_converters: int
    unit: ConverterUnit

    @property
    def total_rated_power_W(self) -> float:
        """Total installed converter bank power rating (W)."""
        return self.n_converters * self.unit.p_rated_W

    @classmethod
    def size_bank(
        cls,
        p_array_nom_W: float,
        v_string_nom_V: float,
        target_unit_power_W: float,
        sizing_margin: float,
        c0: float,
        c1: float,
        c2: float,
        eta_mppt: float = 0.985,
        v_min_V: float = 15.0,
        p_min_fraction: float = 0.02,
    ) -> ModularConverterBank:
        """Size a modular converter bank for a nominal array operating point.

        Ensures realistic per-unit power (avoiding kA single-converter currents)
        and scales installed capacity smoothly with system size.

        Args:
            p_array_nom_W: Nominal array MPP electrical power (W).
            v_string_nom_V: Nominal string voltage at MPP (V).
            target_unit_power_W: Target rating per converter module (W).
            sizing_margin: Headroom multiplier (e.g., 1.15 for +15%).
            c0: Per-unit quiescent loss coefficient.
            c1: Per-unit switching loss coefficient.
            c2: Per-unit conduction loss coefficient.
            eta_mppt: MPPT tracking efficiency.
            v_min_V: Startup minimum voltage (V).
            p_min_fraction: Startup minimum power fraction.

        Returns:
            Sized ``ModularConverterBank`` ready for fixed-capacity duty-cycle evaluation.
        """
        p_total_req = max(1.0, p_array_nom_W * sizing_margin)
        n_conv = max(1, int(math.ceil(p_total_req / max(target_unit_power_W, 1.0))))
        p_unit_rated = p_total_req / n_conv
        v_nom = max(v_string_nom_V, v_min_V + 1.0)
        unit = ConverterUnit.from_per_unit(
            p_rated_W=p_unit_rated,
            v_nom_V=v_nom,
            c0=c0,
            c1=c1,
            c2=c2,
            eta_mppt=eta_mppt,
            v_min_V=v_min_V,
            p_min_fraction=p_min_fraction,
        )
        return cls(n_converters=n_conv, unit=unit)

    def evaluate_array(self, p_array_W: float, v_string_V: float) -> ConverterResult:
        """Evaluate total bank output assuming equal load sharing across parallel units."""
        p_per_unit = p_array_W / self.n_converters
        res = self.unit.evaluate(p_per_unit, v_string_V)
        n = float(self.n_converters)
        return ConverterResult(
            p_array_in_W=res.p_array_in_W * n,
            p_in_tracked_W=res.p_in_tracked_W * n,
            p_loss_W=res.p_loss_W * n,
            p_out_W=res.p_out_W * n,
            eta_conv=res.eta_conv,
            eta_pe_total=res.eta_pe_total,
            is_active=res.is_active,
        )
