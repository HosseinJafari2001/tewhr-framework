"""Compare Python parametric PE loss model vs. MATLAB switching-level SiC converter map."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from tewhr.config import load_baseline_config
from tewhr.system import evaluate_system

ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT / "outputs" / "results"
EFF_MAP_CSV = RESULTS_DIR / "converter_eff_map.csv"


def _metrics_row(label: str, res) -> dict[str, object]:
    dc = res.duty_cycle
    e_tracked_MWh = sum(st.hours_per_yr * ev.p_elec_gross_W * res.converter_bank.unit.eta_mppt for st, ev in dc.state_results) / 1e6
    e_conv_out_MWh = dc.annual_conv_out_energy_kWh / 1000.0
    e_conv_loss_MWh = e_tracked_MWh - e_conv_out_MWh
    eta_conv_weighted_pct = (100.0 * e_conv_out_MWh / e_tracked_MWh) if e_tracked_MWh > 1e-9 else 0.0
    return {
        "pe_model": label,
        "annual_net_energy_MWh": dc.annual_net_energy_MWh,
        "weighted_avg_eta_conv_pct": eta_conv_weighted_pct,
        "annual_conv_loss_MWh": e_conv_loss_MWh,
        "tco_kEUR": res.economics.tco_eur / 1000.0,
        "lcoe_eur_MWh": res.economics.lcoe_eur_per_MWh,
    }


def main() -> None:
    if not EFF_MAP_CSV.exists():
        raise FileNotFoundError(
            f"Missing MATLAB efficiency map: {EFF_MAP_CSV}. "
            "Run matlab_verification/run_all_verification.m first."
        )

    cfg = load_baseline_config()
    res_param = evaluate_system(cfg, material_name="bi2te3", mode="industrial_system")
    res_matlab = evaluate_system(
        cfg, material_name="bi2te3", mode="industrial_system", converter_eff_map_csv=EFF_MAP_CSV
    )

    row_p = _metrics_row("Python Parametric PE", res_param)
    row_m = _metrics_row("MATLAB SiC Boost Map", res_matlab)
    row_diff = {"pe_model": "Rel. Diff. (MATLAB vs Param, %)"}
    for col in ("annual_net_energy_MWh", "weighted_avg_eta_conv_pct", "annual_conv_loss_MWh", "tco_kEUR", "lcoe_eur_MWh"):
        base = float(row_p[col])
        val = float(row_m[col])
        row_diff[col] = 100.0 * (val - base) / base if abs(base) > 1e-12 else 0.0

    df = pd.DataFrame([row_p, row_m, row_diff])
    out_csv = RESULTS_DIR / "pe_model_comparison.csv"
    df.to_csv(out_csv, index=False)

    print("=== PARAMETRIC VS. MATLAB SWITCHING-LEVEL PE MODEL COMPARISON ===")
    print(df.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    print(f"\nSaved: {out_csv}")


if __name__ == "__main__":
    main()
