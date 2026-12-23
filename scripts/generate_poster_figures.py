"""Generate 4 publication-grade A0-poster figures (SVG + PDF, 300 DPI).

Figures saved to ``outputs/figures/``:
  1. ``fig1_waterfall.{svg,pdf}``           : Idealized -> Coupled System Yield & LCOE Waterfall
  2. ``fig2_materials_comparison.{svg,pdf}``: Panel A (230 C) vs Panel B (450 C) TCO & LCOE
  3. ``fig3_optimal_sizing_shift.{svg,pdf}``: Module count & coolant flow optimal sizing shift
  4. ``fig4_sobol_surrogate.{svg,pdf}``     : Sobol GSA (S1, ST) + Surrogate Parity Plot
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from tewhr.config import load_baseline_config
from tewhr.system import evaluate_system

ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT / "outputs" / "results"
FIGURES_DIR = ROOT / "outputs" / "figures"

# Colorblind-safe Okabe-Ito palette
OKABE = {
    "blue": "#0072B2",
    "sky": "#56B4E9",
    "orange": "#E69F00",
    "vermilion": "#D55E00",
    "green": "#009E73",
    "purple": "#CC79A7",
    "yellow": "#F0E442",
    "grey": "#7F8C8D",
    "dark": "#2C3E50",
}


def _configure_poster_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 12,
            "axes.titlesize": 14,
            "axes.titleweight": "bold",
            "axes.labelsize": 12.5,
            "axes.labelweight": "bold",
            "xtick.labelsize": 10.5,
            "ytick.labelsize": 10.5,
            "legend.fontsize": 10.5,
            "figure.titlesize": 16,
            "figure.titleweight": "bold",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.alpha": 0.25,
            "grid.linestyle": "--",
            "savefig.dpi": 300,
            "svg.fonttype": "none",
        }
    )


def _save_both(fig: plt.Figure, stem: str) -> None:
    for ext in ("svg", "pdf"):
        out = FIGURES_DIR / f"{stem}.{ext}"
        fig.savefig(out, format=ext, bbox_inches="tight")
    plt.close(fig)


def plot_fig1_waterfall() -> None:
    df = pd.read_csv(RESULTS_DIR / "waterfall.csv")
    labels = df["stage"].tolist()
    energies = df["annual_net_energy_MWh"].to_numpy(dtype=float)
    deltas = df["delta_energy_MWh"].to_numpy(dtype=float)
    lcoes = df["lcoe_eur_per_MWh"].to_numpy(dtype=float)
    x_lcoe = np.arange(len(labels))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16.5, 6.5), gridspec_kw={"wspace": 0.25})

    # Left panel: 7-bar closing Annual Net Energy Waterfall (MWh/yr)
    # Bar 0: Idealized | Bars 1..5: Drops (incl. Stage 6 duty-cycle drop!) | Bar 6: Final Net Yield
    wf_labels = [lbl.replace("Thermal\nResistance", "Therm.\nResistance") for lbl in labels] + ["7. Final\nNet Yield"]
    n_wf = len(wf_labels)
    x_wf = np.arange(n_wf)
    bottoms = np.zeros(n_wf)
    heights = np.zeros(n_wf)
    colors: list[str] = []
    # Top levels for horizontal connector lines
    level_after = np.append(energies, energies[-1])

    for i in range(n_wf):
        if i == 0:
            bottoms[i] = 0.0
            heights[i] = energies[0]
            colors.append(OKABE["blue"])
        elif i == n_wf - 1:
            bottoms[i] = 0.0
            heights[i] = energies[-1]
            colors.append(OKABE["green"])
        else:
            prev = energies[i - 1]
            curr = energies[i]
            bottoms[i] = min(prev, curr)
            heights[i] = abs(curr - prev)
            colors.append(OKABE["vermilion"] if curr < prev else OKABE["green"])

    ax1.bar(x_wf, heights, bottom=bottoms, width=0.64, color=colors, edgecolor="white", linewidth=1.2)
    for i in range(n_wf - 1):
        ax1.plot([x_wf[i] + 0.32, x_wf[i + 1] - 0.32], [level_after[i], level_after[i]], color=OKABE["dark"], lw=1.0, ls=":")

    for i in range(n_wf):
        if i == 0:
            ax1.text(x_wf[i], energies[0] + energies[0] * 0.02, f"{energies[0]:.0f}", ha="center", va="bottom", fontweight="bold", fontsize=10.2)
        elif i == n_wf - 1:
            ax1.text(x_wf[i], energies[-1] + energies[0] * 0.02, f"{energies[-1]:.0f}", ha="center", va="bottom", fontweight="bold", fontsize=10.2, color=OKABE["green"])
        else:
            y_pos = bottoms[i] + heights[i] + energies[0] * 0.02
            if i == 1:  # -1673 sits above tall bar
                ax1.text(x_wf[i], y_pos, f"{deltas[i]:+.0f}", ha="center", va="bottom", fontweight="bold", fontsize=9.8, color=OKABE["vermilion"])

    # Clean inset zoom highlighting Stages 3-7 (makes -8, -24, -79, -97, 205 crisp at A0 scale)
    ax_in = ax1.inset_axes([0.39, 0.44, 0.58, 0.50])
    z_idx = np.arange(2, n_wf)
    ax_in.bar(z_idx, heights[2:], bottom=bottoms[2:], width=0.62, color=colors[2:], edgecolor="white", linewidth=1.0)
    for j in range(2, n_wf - 1):
        ax_in.plot([z_idx[j - 2] + 0.31, z_idx[j - 1] - 0.31], [level_after[j], level_after[j]], color=OKABE["dark"], lw=0.9, ls=":")
    for j in range(2, n_wf):
        if j == n_wf - 1:
            ax_in.text(j, energies[-1] + 12, f"{energies[-1]:.0f}", ha="center", va="bottom", fontweight="bold", fontsize=9.3, color=OKABE["green"])
        else:
            ax_in.text(j, bottoms[j] + heights[j] + 10, f"{deltas[j]:+.0f}", ha="center", va="bottom", fontweight="bold", fontsize=9.2, color=OKABE["vermilion"])
    ax_in.set_xlim(1.5, n_wf - 0.45)
    ax_in.set_ylim(0, 480)
    ax_in.set_xticks(z_idx)
    ax_in.set_xticklabels(["3. Mismatch", "4. PE/MPPT", "5. Paras./BoP", "6. Duty Cycle", "7. Net"], rotation=18, ha="right", fontsize=8.0)
    ax_in.tick_params(axis="y", labelsize=8.2)
    ax_in.set_title("Zoom: Stages 3–7 (0–480 MWh/yr)", fontsize=9.2, fontweight="bold", pad=4)
    ax_in.spines["top"].set_visible(True)
    ax_in.spines["right"].set_visible(True)
    for sp in ("top", "right", "left", "bottom"):
        ax_in.spines[sp].set_color(OKABE["grey"])
        ax_in.spines[sp].set_linewidth(0.9)
    ax_in.set_facecolor("#FAFBFC")

    ax1.set_xticks(x_wf)
    ax1.set_xticklabels(wf_labels, rotation=24, ha="right", fontsize=9.4)
    ax1.set_ylabel("Annual Net Electrical Energy (MWh/yr)")
    ax1.set_title("A. Progressive Yield Loss Waterfall")
    ax1.set_ylim(0, energies[0] * 1.18)

    # Right panel: System-Level LCOE Escalation (€/MWh)
    display_labels = [lbl.replace("Thermal\nResistance", "Therm.\nResistance") for lbl in labels]
    bar_colors = [OKABE["blue"]] + [OKABE["orange"]] * (len(labels) - 2) + [OKABE["vermilion"]]
    ax2.bar(x_lcoe, lcoes, width=0.62, color=bar_colors, edgecolor="white", linewidth=1.2)
    for i, val in enumerate(lcoes):
        ax2.text(x_lcoe[i], val + max(lcoes) * 0.02, f"{val:.0f}", ha="center", va="bottom", fontweight="bold", fontsize=10.5)
    ax2.axhline(150.0, color=OKABE["dark"], ls="--", lw=1.5, label="EU Ind. Tariff Ref. (150 €/MWh)")
    ratio_ideal = lcoes[-1] / max(lcoes[0], 1e-6)
    ratio_hx = lcoes[-1] / max(lcoes[1], 1e-6)
    callout = (
        "Total LCOE Escalation:\n"
        f"• {ratio_ideal:.1f}× vs. idealized module-only\n"
        f"  ({lcoes[0]:.0f} → {lcoes[-1]:.0f} €/MWh)\n"
        f"• {ratio_hx:.1f}× vs. HX-coupled steady-state\n"
        f"  ({lcoes[1]:.1f} → {lcoes[-1]:.1f} €/MWh)"
    )
    ax2.text(
        0.03,
        0.84,
        callout,
        transform=ax2.transAxes,
        va="top",
        ha="left",
        fontsize=9.1,
        color=OKABE["dark"],
        bbox=dict(boxstyle="round,pad=0.35", fc="#FFF8E7", ec=OKABE["orange"], lw=1.1, alpha=0.96),
        zorder=6,
    )
    # Route dashed 3.7x arc cleanly BELOW the callout box (never touching box or labels)
    ax2.annotate(
        "",
        xy=(x_lcoe[-1] - 0.30, lcoes[-1] - 32.0),
        xytext=(x_lcoe[1] + 0.15, lcoes[1] + 32.0),
        arrowprops=dict(arrowstyle="->", color=OKABE["vermilion"], lw=1.4, ls="--", connectionstyle="arc3,rad=-0.16"),
        zorder=4,
    )
    ax2.text(
        3.05,
        208.0,
        f"{ratio_hx:.1f}×",
        ha="center",
        va="center",
        fontsize=9.6,
        fontweight="bold",
        color=OKABE["vermilion"],
        bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=OKABE["vermilion"], lw=0.9, alpha=0.95),
        zorder=6,
    )
    ax2.set_xticks(x_lcoe)
    ax2.set_xticklabels(display_labels, rotation=24, ha="right", fontsize=9.4)
    ax2.set_ylabel("LCOE (€/MWh)")
    ax2.set_title("B. Coupled System-Level LCOE Escalation")
    ax2.set_ylim(0, max(max(lcoes) * 1.24, 180.0))
    ax2.legend(loc="upper left", frameon=True)

    ratio = energies[0] / max(energies[-1], 1e-6)
    fig.suptitle(f"Idealized Module-Only vs. Coupled System-Level TE-WHR (Bi₂Te₃, 230 °C) — {ratio:.1f}× Yield Gap", y=1.02)
    _save_both(fig, "fig1_waterfall")


def plot_fig2_materials_comparison() -> None:
    df = pd.read_csv(RESULTS_DIR / "materials_comparison.csv")
    panels = ["Panel A: 230 C Curing Oven", "Panel B: 450 C Furnace"]
    mat_order = ["bi2te3", "mg2si_hms", "half_heusler"]
    short_names = {"bi2te3": "Bi₂Te₃\n(Commercial)", "mg2si_hms": "Mg₂Si / HMS\n(Sustainable)", "half_heusler": "Half-Heusler\n(Sustainable HT)"}

    cost_cols = [
        ("capex_teg_kEUR", "TEG Modules", OKABE["blue"]),
        ("capex_hx_kEUR", "Hot & Cold HX", OKABE["sky"]),
        ("capex_pe_kEUR", "Power Electronics", OKABE["orange"]),
        ("capex_aux_kEUR", "Aux Fans/Pumps", OKABE["yellow"]),
        ("capex_bop_kEUR", "BoP & Install.", OKABE["grey"]),
        ("pv_om_kEUR", "PV O&M (30 yr)", OKABE["green"]),
        ("pv_repl_kEUR", "PV Replacements", OKABE["purple"]),
    ]

    fig, axes = plt.subplots(1, 2, figsize=(15.5, 6.4), sharey=False, gridspec_kw={"wspace": 0.30})
    for idx, (ax, panel_name) in enumerate(zip(axes, panels)):
        sub = df[df["panel"] == panel_name].set_index("material_key").loc[mat_order]
        x = np.arange(len(mat_order))
        bottom = np.zeros(len(mat_order))
        for col, lbl, clr in cost_cols:
            vals = sub[col].to_numpy(dtype=float)
            ax.bar(x, vals, bottom=bottom, width=0.56, label=lbl if idx == 0 else None, color=clr, edgecolor="white", linewidth=0.8)
            bottom += vals

        # Secondary axis for LCOE markers
        ax2 = ax.twinx()
        ax2.spines["top"].set_visible(False)
        ax2.axhline(
            150.0,
            color=OKABE["dark"],
            ls="--",
            lw=1.4,
            alpha=0.85,
            label="EU Ind. Tariff Ref. (150 €/MWh)" if idx == 0 else None,
            zorder=3,
        )
        lcoes = sub["lcoe_eur_MWh"].to_numpy(dtype=float)
        ax2.plot(x, lcoes, color=OKABE["vermilion"], marker="D", markersize=9, linewidth=2.2, label="LCOE (€/MWh)" if idx == 0 else None, zorder=5)
        for i, (lv, t_row) in enumerate(zip(lcoes, sub.itertuples())):
            has_barrier = idx == 1 and t_row.barrier_R_th_K_W > 0.0
            y_offset = -max(lcoes) * 0.075 if has_barrier else max(lcoes) * 0.055
            va_mode = "top" if has_barrier else "bottom"
            ax2.text(
                x[i],
                lv + y_offset,
                f"{lv:.0f} €/MWh\n({t_row.annual_net_energy_MWh:.0f} MWh/yr)",
                ha="center",
                va=va_mode,
                fontsize=9.0,
                fontweight="bold",
                color=OKABE["vermilion"],
                bbox=dict(boxstyle="round,pad=0.18", fc="white", alpha=0.88, ec="none"),
                zorder=6,
            )
            if has_barrier:
                ax.annotate(
                    f"Thermal barrier\nΔR = {t_row.barrier_R_th_K_W:.2f} K/W\n($T_h \\leq 250\\,^\\circ$C)",
                    xy=(x[i], bottom[i] * 1.01),
                    xytext=(x[i], bottom[i] * 1.24),
                    ha="center",
                    va="center",
                    fontsize=8.8,
                    color=OKABE["dark"],
                    bbox=dict(boxstyle="round,pad=0.28", fc="#FFF3CD", ec=OKABE["orange"], lw=1.0),
                    arrowprops=dict(arrowstyle="->", color=OKABE["dark"], lw=1.1),
                    zorder=7,
                )
            if idx == 1 and t_row.Index == "mg2si_hms" and t_row.npv_kEUR > 0.0:
                ax.annotate(
                    f"NPV: +{t_row.npv_kEUR:.0f} k€\nPayback: {t_row.payback_yr:.1f} yr",
                    xy=(x[i], bottom[i] * 1.01),
                    xytext=(x[i], bottom[i] * 1.38),
                    ha="center",
                    va="center",
                    fontsize=8.8,
                    fontweight="bold",
                    color=OKABE["green"],
                    bbox=dict(boxstyle="round,pad=0.28", fc="#E8F8F5", ec=OKABE["green"], lw=1.1),
                    arrowprops=dict(arrowstyle="->", color=OKABE["green"], lw=1.1),
                    zorder=7,
                )

        ax.set_xticks(x)
        ax.set_xticklabels([short_names[m] for m in mat_order])
        ax.set_ylabel("Present-Value TCO Breakdown (k€)")
        ax2.set_ylabel("LCOE (€/MWh)", color=OKABE["vermilion"])
        ax2.tick_params(axis="y", labelcolor=OKABE["vermilion"])
        ax.set_ylim(0, max(bottom) * (1.44 if idx == 1 else 1.32))
        ax2.set_ylim(0, max(lcoes) * (1.62 if idx == 1 else 1.45))
        ax.set_title(panel_name.replace("C ", "°C "))

    handles1, labels1 = axes[0].get_legend_handles_labels()
    handles2, labels2 = axes[0].figure.axes[2].get_legend_handles_labels()
    fig.legend(handles1 + handles2, labels1 + labels2, loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.14), frameon=True)
    fig.suptitle("TCO Breakdown & LCOE Across Thermoelectric Material Presets", y=1.01)
    _save_both(fig, "fig2_materials_comparison")


def plot_fig3_optimal_sizing_shift() -> None:
    cfg = load_baseline_config()

    # Left sweep: Occupancy / Module count (Idealized no-PE/no-cool vs Full Coupled System)
    n_grid = [4800, 7200, 9600, 12000, 14400, 19200, 24000, 28800, 33600]
    lcoe_simple: list[float] = []
    lcoe_coupled: list[float] = []
    e_coupled: list[float] = []

    for n_mod in n_grid:
        r_simp = evaluate_system(
            cfg, material_name="bi2te3", mode="industrial_system",
            n_modules_override=n_mod,
            use_mismatch=False, use_power_electronics=False, use_active_cooling=False, use_duty_cycle=False,
        )
        r_full = evaluate_system(cfg, material_name="bi2te3", mode="industrial_system", n_modules_override=n_mod)
        lcoe_simple.append(r_simp.economics.lcoe_eur_per_MWh)
        lcoe_coupled.append(r_full.economics.lcoe_eur_per_MWh)
        e_coupled.append(r_full.duty_cycle.annual_net_energy_MWh)

    # Right sweep: Coolant flow ratio (R_th,c vs cubic P_aux)
    f_grid = np.linspace(0.4, 2.0, 17)
    p_net_flow: list[float] = []
    lcoe_flow: list[float] = []
    for fr in f_grid:
        rf = evaluate_system(cfg, material_name="bi2te3", mode="industrial_system", flow_ratio=float(fr))
        p_net_flow.append(rf.duty_cycle.weighted_avg_net_power_W / 1000.0)
        lcoe_flow.append(rf.economics.lcoe_eur_per_MWh)

    n_arr = np.array(n_grid) / 1000.0
    i_opt_s = int(np.argmin(lcoe_simple))
    i_opt_c = int(np.argmin(lcoe_coupled))
    i_opt_f = int(np.argmin(lcoe_flow))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.5, 6.2), gridspec_kw={"wspace": 0.30})

    # Left subplot
    ax1.plot(n_arr, lcoe_simple, color=OKABE["sky"], marker="s", lw=2.3, ls="--", label="No PE / No Active Cool / Steady")
    ax1.plot(n_arr, lcoe_coupled, color=OKABE["vermilion"], marker="o", lw=2.5, label="Full Coupled System (Duty Cycle)")
    ax1.scatter([n_arr[i_opt_s]], [lcoe_simple[i_opt_s]], s=150, color=OKABE["blue"], zorder=5, edgecolors="white")
    ax1.scatter([n_arr[i_opt_c]], [lcoe_coupled[i_opt_c]], s=150, color=OKABE["vermilion"], zorder=5, edgecolors="white")
    ax1.axvline(14.4, color=OKABE["grey"], ls=":", lw=1.5, zorder=2)
    ax1.text(14.7, max(lcoe_coupled) * 0.96, "Baseline\n(N = 14.4k)", ha="left", va="top", fontsize=9.2, color=OKABE["dark"],
             bbox=dict(boxstyle="round,pad=0.18", fc="white", alpha=0.85, ec="none"))
    ax1.annotate(f"N*={n_grid[i_opt_s]:,}", (n_arr[i_opt_s], lcoe_simple[i_opt_s]), xytext=(10, -20), textcoords="offset points", ha="left", fontweight="bold", color=OKABE["blue"])
    ax1.annotate(
        f"N*={n_grid[i_opt_c]:,}",
        (n_arr[i_opt_c], lcoe_coupled[i_opt_c]),
        xytext=(24, -30),
        textcoords="offset points",
        ha="left",
        va="center",
        fontweight="bold",
        color=OKABE["vermilion"],
        bbox=dict(boxstyle="round,pad=0.22", fc="white", alpha=0.92, ec=OKABE["vermilion"], lw=0.9),
        arrowprops=dict(arrowstyle="->", color=OKABE["vermilion"], lw=1.0),
        zorder=7,
    )

    ax1b = ax1.twinx()
    ax1b.spines["top"].set_visible(False)
    ax1b.plot(n_arr, e_coupled, color=OKABE["green"], marker="^", lw=2.0, alpha=0.85, label="Coupled Net Yield (MWh/yr)")
    ax1b.set_ylabel("Annual Net Yield (MWh/yr)", color=OKABE["green"])
    ax1b.tick_params(axis="y", labelcolor=OKABE["green"])
    ax1.set_ylim(120, max(lcoe_coupled) * 1.08)
    ax1.set_xlabel("Installed TEG Modules, N (thousands)")
    ax1.set_ylabel("LCOE (€/MWh)")
    ax1.set_title("A. Module-Count Sizing Shift")
    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax1b.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, loc="lower right", fontsize=9.5, frameon=True)

    # Right subplot
    ax2.plot(f_grid, lcoe_flow, color=OKABE["vermilion"], marker="o", lw=2.5, label="LCOE (€/MWh)")
    ax2.scatter([f_grid[i_opt_f]], [lcoe_flow[i_opt_f]], s=150, color=OKABE["vermilion"], zorder=5, edgecolors="white")
    ax2.annotate(
        f"Opt. $\\dot{{m}}/\\dot{{m}}_{{\\mathrm{{nom}}}}$ = {f_grid[i_opt_f]:.2f}\n({lcoe_flow[i_opt_f]:.0f} €/MWh)",
        (f_grid[i_opt_f], lcoe_flow[i_opt_f]),
        xytext=(0, 26),
        textcoords="offset points",
        ha="center",
        fontweight="bold",
        color=OKABE["vermilion"],
        fontsize=9.5,
    )
    ax2b = ax2.twinx()
    ax2b.spines["top"].set_visible(False)
    ax2b.plot(f_grid, p_net_flow, color=OKABE["blue"], marker="s", lw=2.2, label="Cycle-Avg Net Power (kW)")
    ax2b.set_ylabel("Cycle-Avg Net Power (kW)", color=OKABE["blue"])
    ax2b.tick_params(axis="y", labelcolor=OKABE["blue"])
    ax2.set_ylim(310, max(lcoe_flow) * 1.15)
    ax2b.set_ylim(12.5, 29.5)
    ax2.set_xlabel(r"Normalized Coolant Mass Flow Rate ($\dot{m} / \dot{m}_{\mathrm{nom}}$)")
    ax2.set_ylabel("LCOE (€/MWh)", color=OKABE["vermilion"])
    ax2.tick_params(axis="y", labelcolor=OKABE["vermilion"])
    ax2.set_title(r"B. Cooling Flow Trade-Off ($R_{\mathrm{th,c}}$ vs. $P_{\mathrm{aux}} \propto \dot{m}^3$)")
    h3, l3 = ax2.get_legend_handles_labels()
    h4, l4 = ax2b.get_legend_handles_labels()
    ax2.legend(h3 + h4, l3 + l4, loc="upper left", fontsize=9.5, frameon=True)

    fig.suptitle("Optimal System Sizing Shifts Under Coupled Power-Electronic & Parasitic Constraints", y=1.02)
    _save_both(fig, "fig3_optimal_sizing_shift")


def plot_fig4_sobol_surrogate() -> None:
    import json

    sobol_df = pd.read_csv(RESULTS_DIR / "sobol_indices_lcoe.csv").sort_values("ST", ascending=True)
    phys_path = RESULTS_DIR / "sobol_indices_lcoe_physics_256.csv"
    phys_df = pd.read_csv(phys_path).set_index("parameter") if phys_path.exists() else None
    parity_df = pd.read_csv(RESULTS_DIR / "surrogate_parity.csv")
    summary = json.loads((RESULTS_DIR / "baseline_summary.json").read_text(encoding="utf-8"))
    sm = summary["surrogate_metrics"]
    sc = summary.get("sobol_crosscheck", {})

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16.0, 6.6), gridspec_kw={"wspace": 0.30})

    # Left: Converged Sobol S1 & ST tornado horizontal bar chart (95% CI) + physics cross-check
    y = np.arange(len(sobol_df))
    h = 0.38
    ax1.barh(y + h / 2, sobol_df["ST"], height=h, xerr=sobol_df["ST_conf"], color=OKABE["blue"],
             capsize=3, error_kw={"lw": 1.1}, label="Total-Order $S_T$ (GP, $N_b$=4096)", edgecolor="white")
    ax1.barh(y - h / 2, np.maximum(0.0, sobol_df["S1"]), height=h, xerr=sobol_df["S1_conf"], color=OKABE["orange"],
             capsize=3, error_kw={"lw": 1.1}, label="First-Order $S_1$ (GP, $N_b$=4096)", edgecolor="white")
    if phys_df is not None:
        phys_st = [float(phys_df.loc[p, "ST"]) for p in sobol_df["parameter"]]
        phys_err = [float(phys_df.loc[p, "ST_conf"]) for p in sobol_df["parameter"]]
        ax1.errorbar(
            phys_st,
            y + h / 2,
            xerr=phys_err,
            fmt="D",
            color=OKABE["dark"],
            markerfacecolor="white",
            markeredgewidth=1.4,
            markersize=5.5,
            capsize=2.5,
            elinewidth=0.9,
            label="Physics Cross-Check ($S_T$, $N_b$=256)",
            zorder=5,
        )
    label_map = {
        "T_hot_in_K": r"Gas Inlet Temp ($T_{\mathrm{h,in}}$)",
        "flow_ratio": r"Coolant Flow Ratio ($\dot{m}/\dot{m}_{\mathrm{nom}}$)",
        "teg_unit_cost": "TEG Module Cost (±40%)",
        "discount_rate": r"Discount Rate ($r_d$)",
        "P_aux_cool_nom": r"Cooling Aux Power ($P_{\mathrm{cool}}$)",
        "R_th_h": r"Hot HX Resistance ($R_{\mathrm{th,h}}$)",
        "om_fraction": "Annual O&M Fraction",
        "duty_temp_scale": "Duty-Cycle Load Factor",
        "eta_mppt": r"MPPT Efficiency ($\eta_{\mathrm{MPPT}}$)",
        "c0_quiescent": r"Converter No-Load ($c_0$)",
    }
    pretty_labels = [label_map.get(k, fallback) for k, fallback in zip(sobol_df["parameter"], sobol_df["label"])]
    ax1.set_yticks(y)
    ax1.set_yticklabels(pretty_labels)
    ax1.set_xlabel("Sobol Sensitivity Index for LCOE (–)")
    ax1.set_title("A. Sobol GSA (GP-accelerated, $N_b$=4096, 95% CI)", fontsize=12.8)
    x_max = max(float((sobol_df["ST"] + sobol_df["ST_conf"]).max()), 0.35)
    if phys_df is not None:
        x_max = max(x_max, float((phys_df["ST"] + phys_df["ST_conf"]).max()))
    ax1.set_xlim(0, min(max(x_max * 1.15, 0.40), 0.70))
    if sc:
        ax1.text(
            0.98,
            0.24,
            f"Physics check ($N_b$=256):\nρ = {sc['spearman_rank_corr_ST']:.3f} | max|Δ$S_T$| = {sc['max_abs_diff_ST']:.3f}",
            transform=ax1.transAxes,
            ha="right",
            va="bottom",
            fontsize=8.8,
            color=OKABE["dark"],
            bbox=dict(boxstyle="round,pad=0.25", fc="#F8F9FA", ec=OKABE["grey"], lw=0.9),
        )
    ax1.legend(loc="lower right", frameon=True, fontsize=9.1)

    # Right: Surrogate Parity Plot
    yt = parity_df["y_true_eur_MWh"].to_numpy(dtype=float)
    yp = parity_df["y_pred_eur_MWh"].to_numpy(dtype=float)
    lo = min(yt.min(), yp.min()) * 0.96
    hi = max(yt.max(), yp.max()) * 1.04

    ax2.scatter(yt, yp, s=46, alpha=0.80, color=OKABE["green"], edgecolors="white", linewidth=0.6, label="Held-out Test Points (20%)")
    ax2.plot([lo, hi], [lo, hi], color=OKABE["dark"], ls="--", lw=1.8, label="1:1 Parity Line")
    ax2.set_xlim(lo, hi)
    ax2.set_ylim(lo, hi)
    ax2.set_xlabel("Physics-Model LCOE (€/MWh)")
    ax2.set_ylabel("Surrogate-Predicted LCOE (€/MWh)")
    model_lbl = "Gaussian Process" if sm.get("model_type") == "gp" else "HistGradientBoosting"
    ax2.set_title(f"B. Surrogate Model Parity ({model_lbl})")
    text_box = (
        f"LHS Samples: N = {sm['n_samples']}\n"
        f"5-Fold CV R²: {sm['cv_r2_mean']:.3f} ± {sm['cv_r2_std']:.3f}\n"
        f"Test R²: {sm['test_r2']:.3f}\n"
        f"Test RMSE: {sm['test_rmse_eur_MWh']:.1f} €/MWh\n"
        f"Eval Speedup: {sm['speedup_factor']:,.0f}×"
    )
    ax2.text(
        0.04, 0.95, text_box, transform=ax2.transAxes, va="top", ha="left",
        fontsize=10.2, bbox=dict(boxstyle="round,pad=0.4", fc="#F8F9FA", ec=OKABE["grey"], lw=1.0),
    )
    ax2.legend(loc="lower right", frameon=True)

    fig.suptitle("Uncertainty Quantification & Fast Surrogate Acceleration for System-Level TE-WHR", y=1.02)
    _save_both(fig, "fig4_sobol_surrogate")


def main() -> None:
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    _configure_poster_style()
    plot_fig1_waterfall()
    print("Generated fig1_waterfall.{svg,pdf}")
    plot_fig2_materials_comparison()
    print("Generated fig2_materials_comparison.{svg,pdf}")
    plot_fig3_optimal_sizing_shift()
    print("Generated fig3_optimal_sizing_shift.{svg,pdf}")
    plot_fig4_sobol_surrogate()
    print("Generated fig4_sobol_surrogate.{svg,pdf}")
    print(f"All 4 poster figures saved to: {FIGURES_DIR}")


if __name__ == "__main__":
    main()
