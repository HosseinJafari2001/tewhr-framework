# `tewhr-framework` — Open-Source System-Level Modeling of Sustainable Thermoelectric Waste Heat Recovery

[![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue.svg)](https://www.python.org/downloads/)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)
[![CI](https://github.com/HosseinJafari2001/tewhr-framework/actions/workflows/ci.yml/badge.svg)](https://github.com/HosseinJafari2001/tewhr-framework/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25549961.svg)](https://doi.org/10.5281/zenodo.25549961)

**An Open-Source Python Framework for System-Level Techno-Economic and Power-Electronic Modeling of Sustainable Thermoelectric Applications**  
*Presented at the SUSTENET (COST Action CA24120) Research, Innovation and Networking Workshop, Istanbul, 27–28 February 2027.*

---

## Overview

`tewhr-framework` (`v0.1.0`) is a zero-proprietary-dependency Python toolkit built to close the gap between idealized thermoelectric module datasheets and realistic industrial waste-heat recovery (TE-WHR) plant economics. It couples temperature-dependent material presets (`Bi2Te3`, earth-abundant `Mg2Si / HMS`, and `Half-Heusler`), nonlinear module-to-heat-exchanger energy balancing with strict first-law conservation (`< 1e-6 W`), axial string-level single-MPPT thermal-electrical mismatch, modular multi-converter DC-DC/MPPT loss curves with cut-in thresholds, Nusselt-scaled auxiliary cooling and exhaust fan parasitics, multi-state industrial duty cycles, unified discounted cash-flow (DCF) economics (`LCOE`, `TCO`, `NPV`, discounted payback), and Gaussian-Process-accelerated Sobol global sensitivity analysis.

### System Architecture

```mermaid
flowchart LR
    A["Waste Heat Stream<br/>& 4-State Duty Cycle"] --> B["Electrothermal Axial Solver<br/>& String-Level Mismatch<br/>(T_h <= T_max barrier)"]
    B --> C["Modular DC-DC Boost<br/>& MPPT Loss Model<br/>(or CSV Eff. Map)"]
    C --> D["Coupled Cooling & Fan<br/>Parasitic Loads<br/>(R_th,c(ṁ), P_aux ∝ ṁ³)"]
    D --> E["Unified DCF Model<br/>(CAPEX, BoP, O&M,<br/>Repl. → LCOE / TCO)"]
    E --> F["SALib Sobol GSA<br/>& GP Surrogate<br/>(CV R² > 0.996)"]
```

---

## Key Visual Previews

### 1. Idealized Module-Only vs. Coupled System-Level Waterfall (`Bi₂Te₃`, 230 °C)

![Progressive yield loss waterfall and coupled system-level LCOE escalation](docs/images/fig1_waterfall.png)

### 2. Sustainable Materials Reversal: 230 °C Oven vs. 450 °C Furnace

![TCO breakdown and LCOE comparison across Bi2Te3, Mg2Si/HMS, and Half-Heusler](docs/images/fig2_materials_comparison.png)

*(Full vector `SVG` and `PDF` A0-poster figures — including Fig. 3 optimal sizing shifts and Fig. 4 Sobol GSA / GP surrogate parity — are generated deterministically into `outputs/figures/` by `scripts/generate_poster_figures.py`.)*

---

## Verified Key Results Summary

### 1. Industrial Benchmark Audit — Araiz et al. (2020) (`S = 10 mm`, `φ = 0.24`, pure mode)

| Metric | Simulated | Published (Table 3–4) |
| :--- | :---: | :---: |
| Gross electrical power | `52.0 kW` | `48.3 kW` |
| Exhaust ID-fan auxiliary power | `7.44 kW` | `7.44 kW` |
| Net electrical power | `44.6 kW` | `40.9 kW` |
| Exhaust outlet temperature | `128.3 °C` | `129.0 °C` |
| Total equipment CAPEX | `432.7 k€` | `434.5 k€` |
| LCOE audit (`t=0`, `2%/yr` O&M) | `14.60 c€/kWh` | `14.6 c€/kWh` |

*(See [`docs/literature_equations.md`](docs/literature_equations.md) for the documented Table 4 DCF convention audit: literal Eq. (10) `t=1, M=0` gives `11.04 c€/kWh`, standard `t=0, M=0` gives `11.92 c€/kWh`, and adding `2%/yr` O&M reproduces `14.60 c€/kWh`.)*

### 2. Progressive Waterfall Loss & LCOE Escalation (`Bi₂Te₃`, 230 °C, `14,400` modules)

| Stage | Annual Net Yield (MWh/yr) | Δ Yield (MWh/yr) | TCO (k€) | LCOE (€/MWh) |
| :--- | :---: | :---: | :---: | :---: |
| 1. Idealized Module-Only | `2,084.7` | — | `288.00` | `12.3` |
| 2. + HX Thermal Resistance | `412.1` | `−1,672.6` | `422.55` | `91.1` |
| 3. + Array Mismatch | `404.5` | `−7.6` | `422.61` | `92.8` |
| 4. + DC-DC & MPPT Losses (`PE CAPEX + repl.`) | `380.8` | `−23.7` | `454.57` | `106.0` |
| 5. + Parasitics, BoP/O&M & TEG/Aux Repl. | `302.1` | `−78.7` | `762.27` | `230.6` |
| **6. + Part-Load Duty Cycle (4-state)** | **`205.2`** | **`−96.9`** | **`762.27`** | **`339.5`** |

Total LCOE escalates **`27.7×`** vs. idealized module-only (`12.3 → 339.5 €/MWh`) and **`3.7×`** vs. steady-state HX-coupled baseline (`91.1 → 339.5 €/MWh`).

### 3. Material Presets — Panel A (`230 °C` Oven) vs. Panel B (`450 °C` Furnace)

| Case | Material | Max `T_h` (°C) | Barrier `ΔR` (K/W) | Yield (MWh/yr) | TCO (k€) | LCOE (€/MWh) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **Panel A (`230 °C`)** | `Bi₂Te₃` (Commercial) | `169.2` | `0.000` | `205.2` | `762.3` | **`339.5`** |
| Panel A (`230 °C`) | `Mg₂Si / HMS` (Sustainable) | `172.4` | `0.000` | `122.6` | `589.0` | `438.9` |
| Panel A (`230 °C`) | `Half-Heusler` (Sustainable HT) | `171.5` | `0.000` | `113.0` | `949.5` | `768.0` |
| Panel B (`450 °C`) | `Bi₂Te₃` (Commercial, throttled) | `249.7` | `0.545` | `563.9` | `926.6` | `150.2` |
| **Panel B (`450 °C`)** | **`Mg₂Si / HMS` (Sustainable)** | `335.2` | `0.000` | **`639.0`** | **`845.2`** | **`120.9`** |
| Panel B (`450 °C`) | `Half-Heusler` (Sustainable HT) | `332.4` | `0.000` | `616.6` | `1,208.6` | `179.1` |

At `450 °C`, sustainable earth-abundant `Mg₂Si / HMS` reverses the ranking and outperforms the `150 €/MWh` EU industrial tariff reference (**`NPV: +204 k€`, discounted payback: `12.7 yr`**), whereas `Bi₂Te₃` requires a physical thermal barrier (`ΔR = 0.545 K/W`) to hold `T_h ≤ 250 °C` at single-MPPT string current.

### 4. Independent Verification & Global Sensitivity Summary

| Check | Result |
| :--- | :--- |
| **Python vs. MATLAB R2025b electrothermal (12 cases)** | Max rel. error **`1.85 × 10⁻¹⁰ %`** (`P_elec`), `< 1.2 × 10⁻¹⁰ %` (`Q_h, Q_c`), MATLAB residual `4.3 × 10⁻¹⁴ W` |
| **Parametric PE vs. MATLAB 2-phase SiC Boost map (`3.455 kW`)** | Peak `η_conv = 96.90%`, nominal `95.15%`, dynamic `η_MPPT = 99.18%`; system diff: **`−0.94%`** yield / **`+0.95%`** LCOE (`339.5` vs `342.8 €/MWh`) |
| **GP Surrogate (`N_lhs = 300`, 10D space)** | 5-fold CV **`R² = 0.9968 ± 0.0022`**, held-out Test **`R² = 0.9979`**, RMSE `6.92 €/MWh`, **`16,832×`** speedup |
| **Converged Sobol GSA (`N_base = 4,096` GP vs `N_base = 256` physics)** | Exact rank match (**`Spearman ρ = 1.000`**), `max |ΔS_T| = 0.030`, top drivers: `T_h,in`, `TEG cost (±40%)`, `r_d` |

---

## Quickstart & Reproducibility

Requires **Python 3.11+**. All core dependencies are open-source (`numpy`, `scipy`, `pandas`, `matplotlib`, `scikit-learn`, `SALib`, `pyyaml`, `pytest`).

```bash
# 1. Create and activate a virtual environment, then install editable with dev deps
python -m venv .venv
# Linux/macOS: source .venv/bin/activate
# Windows PowerShell: .\.venv\Scripts\Activate.ps1
pip install -e ".[dev]"

# 2. Run the full verification suite (45 pure-OSS tests; 2 optional MATLAB tests auto-skip if CSVs absent)
pytest -v

# 3. Reproduce baseline study, benchmark audit, waterfall, materials, Sobol GSA & GP surrogate
python scripts/run_baseline_case.py

# 4. Regenerate all 4 vector-format A0-poster figures (SVG + PDF, 300 DPI) in outputs/figures/
python scripts/generate_poster_figures.py
```

### Optional MATLAB Verification (`matlab_verification/`)

The `matlab_verification/` directory provides an **optional**, standalone MATLAB independent electrothermal cross-check and switching-level 2-phase interleaved SiC Boost + P&O MPPT simulation. It is **not required** to install, test, or run the Python framework. See [`matlab_verification/README.md`](matlab_verification/README.md) for usage instructions and `scripts/compare_parametric_vs_matlab_pe.py` to compare imported CSV efficiency maps.

---

## Repository Structure

```text
├── configs/
│   ├── literature_params.yaml         # Audited literature extraction & benchmark targets
│   └── baseline_industrial_case.yaml  # Executable SI baseline config with provenance tiers
├── docs/
│   ├── literature_equations.md        # Harmonized governing equations & errata audit
│   └── images/                        # Lightweight web previews embedded in README
├── src/tewhr/                         # Modular Python package (materials, electrothermal, PE, cooling, DCF, GSA)
├── scripts/                           # Reproducible baseline, figure generation & PE comparison scripts
├── tests/                             # pytest suite (45 OSS core + 2 optional MATLAB cross-checks)
├── matlab_verification/               # Optional standalone MATLAB benchmark & SiC converter suite
├── .github/workflows/ci.yml           # GitHub Actions CI (Python 3.11 & 3.12)
├── CITATION.cff                       # Machine-readable citation metadata (Zenodo-ready)
└── LICENSE                            # GNU GPL v3.0
```

---

## Authors & Contributors

- **Hossein Jafari** — Department of Electrical, Electronic, and Information Engineering (DEI), University of Bologna ([`@HosseinJafari2001`](https://github.com/HosseinJafari2001)) — Framework architecture, coupled electrothermal & power-electronic modeling, techno-economics, UQ/surrogate modeling.
- **Mohsen Jafari** — Faculty of Mechanical Engineering, Babol Noshirvani University of Technology, Babol, Iran ([`@mohsen0510`](https://github.com/mohsen0510)) — Mechanical & thermal-modeling verification and review.

## Citation

If you use `tewhr-framework` in your research, please cite [`CITATION.cff`](CITATION.cff) (or the BibTeX entry below).

**Plain text:**
> Jafari, H., & Jafari, M. (2026). *An Open-Source Python Framework for System-Level Techno-Economic and Power-Electronic Modeling of Sustainable Thermoelectric Applications* (v0.1.0). University of Bologna. https://doi.org/10.5281/zenodo.25549961

**BibTeX:**
```bibtex
@software{jafari_2026_tewhr,
  author       = {Jafari, Hossein and Jafari, Mohsen},
  title        = {An Open-Source Python Framework for System-Level Techno-Economic and Power-Electronic Modeling of Sustainable Thermoelectric Applications},
  year         = {2026},
  version      = {0.1.0},
  institution  = {Department of Electrical, Electronic, and Information Engineering (DEI), University of Bologna},
  url          = {https://github.com/HosseinJafari2001/tewhr-framework},
  doi          = {10.5281/zenodo.25549961},
  license      = {GPL-3.0-or-later}
}
```

---

## Acknowledgements

This work is carried out in the framework of **COST Action CA24120 — SUSTENET** (*Sustainable Thermoelectricity Network*), supported by COST (European Cooperation in Science and Technology).

## License

Released under the [GNU General Public License v3.0 or later](LICENSE) (`GPL-3.0-or-later`).
