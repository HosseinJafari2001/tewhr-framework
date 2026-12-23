# Literature Governing Equations, Variable Harmonization & Verification Audit

**Project:** An Open-Source Python Framework for System-Level Techno-Economic and Power-Electronic Modeling of Sustainable Thermoelectric Applications  
**Author Context:** Hossein Jafari, Department of Electrical, Electronic, and Information Engineering (DEI), University of Bologna, Italy (COST Action CA24120 — SUSTENET 2027 Workshop, Istanbul, 27–28 February 2027)  
**Extraction Policy:** Every equation, symbol, table, parameter, and erratum in this document was verified visually from high-resolution PDF page renders and cross-checked against `pymupdf` (`fitz`) and `pdfplumber` text/table dumps. No equations or numerical values are guessed or fabricated. Missing submodels and parameters absent from the three core PDFs are explicitly tagged `NEEDS_EXTERNAL_CITATION`.

---

## 1. Framework Scope & Source-to-Module Harmonization

### 1.1 Primary Source Inventory

| Key | Full Citation | Role in Framework | Local PDF Filename (`local_papers/`) |
| :--- | :--- | :--- | :--- |
| **Jafari (2027)** | Jafari, H. (2027). *An Open-Source Python Framework for System-Level Techno-Economic and Power-Electronic Modeling of Sustainable Thermoelectric Applications*. SUSTENET 2027 Research, Innovation and Networking Workshop, Istanbul, 27–28 Feb 2027, p. 1. | Defines overall framework architecture, scope, and research gap. | `Hossein Jafari - Abstract.pdf` |
| **Araiz et al. (2020)** | Araiz, M., Casi, Á., Catalán, L., Martínez, Á., & Astrain, D. (2020). *Prospects of waste-heat recovery from a real industry using thermoelectric generators: Economic and power output analysis*. Energy Conversion and Management, 205, 112376. DOI: `10.1016/j.enconman.2019.112376`. | Industrial stationary waste-heat thermal resistance network, axial duct balance, HX/BoP CAPEX correlations, parasitic fan power, baseline discounted LCOE, and code-validation benchmark. | `Prospects of waste-heat recovery from a real industry using thermoelectric generators Economic and power output analysis.pdf` |
| **Luo et al. (2025)** | Luo, D., Li, Z., Chen, H., Li, X., Bao, Z., & Ji, Z. (2025). *Thermoelectric waste heat recovery in different internal combustion engine vehicles: A comparative analysis of energy, exergy and economic*. Applied Thermal Engineering, 280, 128407. DOI: `10.1016/j.applthermaleng.2025.128407`. | Transient / part-load duty-cycle integration & averaging methodology; quantifies peak-vs-average distortion in energy yield, efficiency, and payback (automotive boundary conditions flagged non-transferable). | `Thermoelectric waste heat recovery in different internal combustion engine.pdf` |
| **Montecucco et al. (2017)** | Montecucco, A., Siviter, J., & Knox, A. R. (2017). *Combined heat and power system for stoves with thermoelectric generators*. Applied Energy, 185, 1336–1342. DOI: `10.1016/j.apenergy.2015.10.132`. | Experimental MPPT converter bounds, at-load Peltier ΔT coupling principle, and qualitative evidence on thermal-electrical array mismatch. | `Combinedheatandpowersystemforstoveswiththermoelectric.pdf` |

> **Scope Check:** No additional thermoelectric material papers were present in the workspace root directory.

### 1.2 Abstract-to-Paper Coverage Matrix

| Framework Modeling Layer (from Jafari 2027 Abstract) | Primary Source Coverage | What Is Missing / Delegated (`NEEDS_EXTERNAL_CITATION`) |
| :--- | :--- | :--- |
| **1. Module-to-HX thermal network & parasitic auxiliary loads** | **Araiz et al. (2020):** Complete thermal resistance network topology (Fig. 7), axial duct discretization (Eqs. 3–4), and fan parasitic power (Eq. 1). | Closed-form Peltier/Joule/Thomson/Fourier leg equations (delegated to Aranguren et al. 2017, Ref. [18]); boiling/condensation correlations for biphasic thermosyphon (delegated to Araiz et al. 2017, Ref. [27]); hot-side $R_{HE\_h}$ & $\Delta P_{fan}$ lookup maps (computed in ANSYS Fluent); numerical values for $R_{cont\_h}$, $R_{cont\_c}$, $R_{scr}$, $R_{loss}$, and $\eta_{fan}$. |
| **2. Power-electronic converter efficiency, MPPT & array mismatch** | **Montecucco et al. (2017):** Empirical `KM2-30V` bounds ($\eta_{\mathrm{MPPT}} > 99\%$, $\eta_{\mathrm{conv}} \le 97\%$), parallel 2-TEG-per-MPPT topology, at-load Peltier $\Delta T$ reduction principle, qualitative mismatch observation. | Analytical DC-DC switching, conduction, inductor, and quiescent loss equations vs. load fraction and voltage ratio (Refs. [15, 16]); quantitative series/parallel thermal-electrical array mismatch loss equations (Ref. [18]: Montecucco, Siviter & Knox, *Appl. Energy* 2014;123:47–54). |
| **3. Transient / part-load duty-cycle averaging** | **Luo et al. (2025):** Periodic cycle selection, integral cycle-energy extrapolation (Sec. 3 Eq. 6), demonstration of peak-vs-average distortion (`1.39×–2.24×` payback error) and ranking reversal. | Realistic industrial stationary duty-cycle profiles (furnace/kiln/oven batch schedules, seasonal ambient shifts, shutdowns); automotive HWFET/1-6 cylinder/300 K coolant assumptions must **not** be transferred. |
| **4. Unified DCF techno-economics (LCOE & TCO)** | **Araiz et al. (2020):** Component CAPEX (Eqs. 5–8) & discounted LCOE (Eq. 10). **Luo et al. (2025):** Simple undiscounted payback contrast (Sec. 3 Eq. 7). | Unified TCO formulation, realistic industrial O&M (`> 0`), TE module thermal-cycling degradation & replacement schedules, MPPT/power-electronics/BoP CAPEX, industrial electricity tariffs, and currency/inflation harmonization (EUR 2018 / USD 2025 / GBP 2015 → target EUR year). |
| **5. Sustainable TE material presets** | **Absent from all three PDFs.** (Araiz cites Marlow `TG12-8-01` datasheet [28]; Luo cites Ref. [24]; Montecucco cites `GM250-241-10-12` datasheet.) | Temperature-dependent $\alpha(T)$, $\sigma(T)$ / $\rho(T)$, $\kappa(T)$ / $\lambda(T)$, density/heat capacity, max operating temp, and $/kg or $/module cost for $\mathrm{Bi_2Te_3}$, $\mathrm{Mg_2Si}$ (n-type), HMS (p-type), Half-Heusler, and skutterudites. |
| **6. Global sensitivity analysis & surrogate modeling** | Framework-level computational layer defined in Jafari (2027) abstract. | No governing equations in the three reference PDFs (standard Sobol/Morris GSA & ML surrogate libraries implemented at framework level). |

---

## 2. Araiz et al. (2020) — Industrial Waste-Heat Thermal Network, HX/BoP Costing, Parasitics & LCOE

**Source:** *Energy Conversion and Management* 205 (2020) 112376, pp. 1–11.  
**Key component/economic reference dates:** Marlow datasheet [28] (2016); TECTEG [30], TEGmart [31], SEREVA [32], SODECA [33], REN21 [34] (2018); IEA/NEA [35], Deutsche Bank [36] (2015). No explicit base currency year or FX/inflation adjustment is stated in the paper.

### 2.1 Thermal Resistance Network Topology (Fig. 7, pp. 4–5, 7)

The complete node-to-node steady-state 1D/quasi-2D thermal resistance network per duct axial block is:

```text
Hot Gas (T_H, heat flux Q̇_H)
  │
  └──[ R_HE_h ]──► Duct External Wall (T_duct^ext)
                     │
                     ├──[ R_scr ]──────────────────────────┐  (thermal bypass: screws/assembly)
                     ├──[ R_loss ]─────────────────────────┤  (thermal bypass: insulation)
                     │                                     │
                     └──[ R_cont_h ]──► TEM Hot Face (T_n1 = T_p1 = T_h)
                                          │
                                          ├── n-leg (10 FD nodes): T_n1 ─[R_n1,2]─ ... ─[R_n9,10]─ T_n10 (= T_c)
                                          │     (nodal TE heat sources/sinks Q̇_n1 ... Q̇_n10)
                                          └── p-leg (10 FD nodes): T_p1 ─[R_p1,2]─ ... ─[R_p9,10]─ T_p10 (= T_c)
                                                (nodal TE heat sources/sinks Q̇_p1 ... Q̇_p10)
                                          │
                                        [ R_cont_c ]
                                          │
                                          ▼
                                  Evaporator Ext. Wall (T_ext^wall) ◄── (R_scr and R_loss rejoin)
                                          │
                                  [ R_cond_e + R_const ]
                                          │
                                          ▼
                                  Evaporator Int. Wall (T_in^wall)
                                          │
                                      [ R_b ]  (pool/film boiling inside thermosyphon)
                                          │
                                          ▼
                                  Saturation Node (T_sat)
                                          │
                        ┌─────────────────┼─────────────────┐
                        ▼ (tube 1)        ▼ (tube 2)  ...   ▼ (tube n_tubes)
                    [ R_cv ]          [ R_cv ]          [ R_cv ]        (in-tube condensation)
                   T_in^{t_1}        T_in^{t_2}        T_in^{t_n}
                   [ R_cond_t ]      [ R_cond_t ]      [ R_cond_t ]     (tube wall conduction)
                   T_ext^{t_1}       T_ext^{t_2}       T_ext^{t_n}
                    [ R_h ]           [ R_h ]           [ R_h ]         (external air convection)
                        └─────────────────┼─────────────────┘
                                          ▼
                                  Ambient Air (T_amb = 13 °C, v_wind = 3.8 m/s)
```

> **Explicit Scope Note — Delegated Submodels NOT Printed in Araiz et al. (2020):**
> 1. **TEM leg finite-difference equations** (Peltier, Joule, Thomson, Fourier terms inside $\dot{Q}_{n,j}, \dot{Q}_{p,j}$) are NOT printed; delegated to Aranguren et al. (2017), Ref. [18] (`10.1016/j.enconman.2017.06.040`).
> 2. **Cold-side biphasic thermosyphon correlations** ($R_{b}$, $R_{cv}$, $R_{cond\_e}$, $R_{const}$, $R_{cond\_t}$, $R_{h}$) are NOT printed; delegated to Araiz et al. (2017), Ref. [27] (`10.1016/j.enconman.2017.01.046`).
> 3. **Hot-side finned HX thermal resistance $R_{HE\_h}$ and pressure drop $\Delta P_{fan}$** are NOT given as closed-form Nusselt/friction correlations; computed externally via **ANSYS Fluent** CFD and plotted graphically in Fig. 3 ($R_{HE\_h}$ per TEM in $\mathrm{K/W}$) and Fig. 4 ($\Delta P$ per 1 m of duct in $\mathrm{Pa}$).
> 4. **Numerical values omitted from paper:** $R_{cont\_h}$, $R_{cont\_c}$, $R_{scr}$, $R_{loss}$, $\eta_{fan}$, gas $\rho_g$, gas $c_p$, gas $\mu_g$, gas $k_g$, module footprint $A_{TEM}$ (inferred as $40 \times 40\ \mathrm{mm^2} = 0.0016\ \mathrm{m^2}$ from Fig. 10 + Eq. 2), and Marlow `TG12-8-01` thermoelectric properties.

### 2.2 Verbatim Governing Equations (Eqs. 1–10) & SI-Unit Definitions

#### Eq. (1) — Parasitic Auxiliary Fan Power (p. 3)
$$\dot{W}_{aux} = \frac{\Delta P_{fan}\,\dot{V}_g}{\eta_{fan}} \tag{1}$$

| Symbol | Definition | Printed Unit | Required SI Unit | Notes |
| :--- | :--- | :--- | :--- | :--- |
| $\dot{W}_{aux}$ | Auxiliary electric power consumption of fan | $\mathrm{W}$ | $\mathrm{W}$ | Subtracted from $\dot{W}_{gen}$ to obtain $\dot{W}_{net}$ |
| $\Delta P_{fan}$ | Gas-side pressure drop across internal fins | $\mathrm{Pa}$ | $\mathrm{Pa}$ | From ANSYS Fluent (Fig. 4, per 1 m duct; approx. for `S=10 mm`: 155 / 260 / 405 / 575 Pa at 15 / 20 / 25 / 30 m/s) |
| $\dot{V}_g$ | Volumetric flow rate of exhaust gas | $\mathrm{m^3/h}$ **(mismatch!)** | $\mathrm{m^3/s}$ | Eq. (1) omits $1/3600$ conversion; `40 000 m³/h = 11.111 m³/s` |
| $\eta_{fan}$ | Overall fan efficiency | dimensionless | dimensionless | Numerical value **omitted** (`NEEDS_EXTERNAL_CITATION`) |

#### Eq. (2) — Module Occupancy Ratio (p. 4)
$$\delta = \frac{N\,A_{TEM}}{A_d} \tag{2}$$

| Symbol | Definition | Printed Unit | Required SI Unit | Notes |
| :--- | :--- | :--- | :--- | :--- |
| $\delta$ | Duct surface occupancy ratio | dimensionless | dimensionless | Tested levels: `0.08, 0.24, 0.40, 0.56, 0.72` |
| $N$ | Total number of TEMs installed | dimensionless | dimensionless | Inferred: `14 400` ($\delta=0.24, L_c=30\ \mathrm{m}$); `18 960` ($\delta=0.40, L_c=23.7\ \mathrm{m}$) |
| $A_{TEM}$ | Footprint area of one TEM | $\mathrm{m^2}$ | $\mathrm{m^2}$ | Omitted from text; Fig. 10 cross-check gives $0.040 \times 0.040 = 0.0016\ \mathrm{m^2}$ |
| $A_d$ | Outside surface area of covered duct | $\mathrm{m^2}$ | $\mathrm{m^2}$ | Square duct side $0.8\ \mathrm{m} \implies 3.2\ \mathrm{m^2/m}$ ($96\ \mathrm{m^2}$ for $30\ \mathrm{m}$) |

#### Axial Duct Discretization & Hot-Gas Energy Balance — Fig. 6 & Eqs. (3)–(4) (pp. 5–6)
For $n$ axial duct blocks ($n = 10$ selected via grid study in Fig. 8), boundary continuity imposes:
$$T_H^{in} = T_{in}^1, \qquad T_{out}^{i} = T_{in}^{i+1}\quad (i = 1, \dots, n-1), \qquad T_{out}^n = T_H^{out}$$

$$T_H^i = \frac{T_{in}^i + T_{out}^i}{2} \tag{3}$$

$$T_{out}^i = T_{in}^i - \frac{\dot{Q}^i}{\dot{m}_{gas}\,c_p} \tag{4}$$

| Symbol | Definition | Printed Unit | Required SI Unit | Notes |
| :--- | :--- | :--- | :--- | :--- |
| $T_H^i$ | Assumed uniform hot-gas temperature in block $i$ | $^\circ\mathrm{C}$ | $\mathrm{K}$ (or $^\circ\mathrm{C}$ for $\Delta T$) | Iterated until block outlet converges |
| $T_{in}^i, T_{out}^i$ | Gas inlet and outlet temperatures of block $i$ | $^\circ\mathrm{C}$ | $\mathrm{K}$ | Subject to plant release limit $T_H^{out} \ge 120\,^\circ\mathrm{C}$ (`393.15 K`) |
| $\dot{Q}^i$ | Heat flux absorbed from exhaust gas in block $i$ | $\mathrm{W}$ | $\mathrm{W}$ | Solved from thermal resistance network (Fig. 7) |
| $\dot{m}_{gas}$ | Exhaust gas mass flow rate | $\mathrm{kg/s}$ | $\mathrm{kg/s}$ | Nomenclature uses $\dot{m}_g$; Eq. (4) uses $\dot{m}_{gas}$; value omitted |
| $c_p$ | Specific heat capacity of exhaust gas | $\mathrm{J/(kg\,^\circ C)}$ | $\mathrm{J/(kg\cdot K)}$ | Value omitted (`NEEDS_EXTERNAL_CITATION`) |

#### Eqs. (5)–(8) — Component CAPEX Cost Model (p. 6)

$$C_{total} = N \cdot C_{TEM} + C_{H\_HE} + C_{C\_HE} + C_{fan} + C_{extra} \tag{5}$$

$$C_{H\_HE} = 0.9 \cdot n_{fin} \cdot L_c \tag{6}$$

$$C_{C\_HE} = 0.09 \cdot \sum_{i}^{N_{TSP}} \dot{Q}_{TSP_i} \tag{7}$$

$$C_{fan} = 0.4 \cdot \dot{W}_{aux} \tag{8}$$

| Term / Symbol | Unit Cost / Formula | Unit | Basis & Notes |
| :--- | :--- | :--- | :--- |
| $C_{TEM}$ | `20` | $\mathrm{EUR/module}$ | Manufacturer pricing [28, 30, 31]; text introduces $C_{TEM}$ ambiguously as total cost then unit price |
| $C_{H\_HE}$ | `0.9` $\times n_{fin} \times L_c$ | $\mathrm{EUR}$ | Steel plate fin sheets (`0.9 EUR/m`); $L_c$ is occupied duct length ($\mathrm{m}$) |
| $C_{C\_HE}$ | `0.09` $\times \sum \dot{Q}_{TSP_i}$ | $\mathrm{EUR}$ | `0.06 EUR/W_th` commercial SEREVA condenser [32] $\times 1.5$ multiplier for evaporator fabrication |
| $C_{fan}$ | `0.4` $\times \dot{W}_{aux}$ | $\mathrm{EUR}$ | SODECA industrial fan marginal cost [33] (`0.4 EUR/W_el`) |
| $C_{extra}$ (insulation) | `5` | $\mathrm{EUR/m^2}$ | Stated in prose (p. 6); no numbered equation |
| $C_{extra}$ (TIM) | `10` | $\mathrm{EUR/m^2}$ | Thermal interface material; stated in prose (p. 6) |
| $C_{extra}$ (assembly) | `0.1` | $\mathrm{EUR/element}$ | Screws, nuts, etc.; total element count per unit omitted |
| Specific install. cost | $C_{total} / \dot{W}_{net}$ | $\mathrm{EUR/W}$ | Verified against Table 4 (`434 477 / 40 877 = 10.63`; `531 523 / 45 838 = 11.60`) |

#### Eqs. (9)–(10) — Baseline Levelized Cost of Electricity (pp. 6–7)

$$\binom{\text{lifetime electrical}}{\text{energy produced}} \cdot LCOE = \binom{\text{lifetime}}{\text{costs}} \tag{9}$$

$$LCOE = \frac{\displaystyle\sum_{t=1}^{n} \frac{I_t + M_t + F_t + D_t}{(1 + k)^t}}{\displaystyle\sum_{t=1}^{n} \frac{E_{year\_t}}{(1 + k)^t}} \tag{10}$$

| Symbol | Definition | Printed Unit | Framework Value / Note |
| :--- | :--- | :--- | :--- |
| $I_t$ | Installation (CAPEX) cost in year $t$ | $\mathrm{EUR}$ | Text states initial investment only in year $t = 1$ ($I_1 = C_{total}$; $I_{t>1} = 0$) |
| $M_t$ | O&M cost in year $t$ | $\mathrm{EUR}$ | Assumed `0` in Araiz et al. (2020) — **must be non-zero in industrial TCO** |
| $F_t$ | Fuel cost in year $t$ | $\mathrm{EUR}$ | Assumed `0` (waste heat considered free) |
| $D_t$ | Dismantling/decommissioning cost in year $t$ | $\mathrm{EUR}$ | Assumed `0` (offset by residual scrap value [35]) |
| $E_{year\_t}$ | Annual net electrical energy yield | $\mathrm{kWh}$ | $\dot{W}_{net} \times 7920\ \mathrm{h/yr} \times 10^{-3}$ (p. 8) |
| $k$ | Real discount rate | `%` **(mismatch!)** | Eq. (10) requires decimal `0.08` (`8%`, IEA/NEA [35]) |
| $n$ | Project lifetime | $\mathrm{yr}$ | `30 years` (note subscript clash with tube index $t$ in Nomenclature) |
| $LCOE$ | Levelized cost of electricity | `c€/kWh` **(mismatch!)** | Eq. (10) yields `EUR/kWh`; multiply by `100` for `cEUR/kWh` |

### 2.3 Benchmark Validation Tables (Verbatim with Errata Annotations)

#### Table 1 (p. 4) — Candidate Industrial Exhaust Streams
| ID | Location | Length (m) | Diameter (m) | Flow (`m³/s` printed†) | Temperature (°C) |
| :--- | :--- | :---: | :---: | :---: | :---: |
| A | Furnace | 30 | 0.8 | 25 000 | 300 |
| **B** *(selected)* | **Curing oven** | **30** | **0.9** | **40 000** | **230** |
| C | Cooling area | 12 | 0.9 | 45 000 | 100 |

> **†Unit Typo Flag:** Table 1 prints `m³/s`, which is physically impossible ($40\,000\ \mathrm{m^3/s}$ in a $0.64\ \mathrm{m^2}$ duct $= 62\,500\ \mathrm{m/s}$). Page 3 prose and Nomenclature confirm the true unit is **`m³/h`** ($40\,000\ \mathrm{m^3/h} = 11.111\ \mathrm{m^3/s}$, velocity $17.36\ \mathrm{m/s}$).

#### Table 2 (p. 7) — Factorial Simulation Matrix ($5 \times 3 \times 3 = 45$ runs)
- Occupancy ratio $\delta$: `0.08; 0.24; 0.40; 0.56; 0.72`
- Fin spacing $S$ (mm): `6; 10; 14`
- Condenser tubes per TSP: `20; 30; 40` (fixed to `20` after Fig. 11 showed $\le +0.5\%$ gross gain going to `40`)

#### Table 3 (p. 9) — Simulation Results (20 Condenser Tubes)
| $S$ (mm) | $\delta$ (–) | $L_c$ (m) | $T_H^{out}$ (°C) | $\dot{W}_{gen}$ (W) | $\dot{W}_{aux}$ (W) | $\dot{W}_{net}$ (W) | $E_{year}$ (MWh) | $\dot{W}_{aux}/\dot{W}_{gen}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 6 | 0.08 | 30.0 | 175.0 | 21 432 | 18 640 | 2 792 | 22 | 0.870 |
| 6 | 0.24 | 30.0 | 124.4 | 51 893 | 17 453 | 34 440 | 273 | 0.336 |
| 6 | 0.40 | 21.6 | 121.9 | 55 128 | 12 495 | 42 633 | 338 | 0.227 |
| 6 | 0.56 | 17.1 | 122.6 | 53 974 | 9 893 | 44 081 | 349 | 0.183 |
| 6 | 0.72 | 14.7 | 120.4 | 51 986 | 8 504 | 43 482 | 344 | 0.164 |
| 10 | 0.08 | 30.0 | 176.0 | 20 848 | 7 904 | 12 944 | 103 | 0.379 |
| **10** | **0.24** | **30.0** | **129.0** | **48 316** | **7 440** | **40 877†** | **324** | **0.154** |
| **10** | **0.40** | **23.7** | **120.8** | **51 648** | **5 810** | **45 838** | **363** | **0.112** |
| 10 | 0.56 | 19.5 | 122.5 | 49 657 | 4 775 | 44 882 | 355 | 0.096 |
| 10 | 0.72 | 17.1 | 122.2 | 46 731 | 4 188 | 42 543 | 337 | 0.090 |
| 14 | 0.08 | 30.0 | 177.2 | 20 132 | 6 369 | 13 763 | 109 | 0.316 |
| 14 | 0.24 | 30.0 | 133.3 | 44 894 | 6 022 | 38 872 | 308 | 0.134 |
| 14 | 0.40 | 26.1 | 121.6 | 48 667 | 5 143 | 43 524 | 345 | 0.106 |
| 14 | 0.56 | 21.6 | 122.1 | 45 741 | 4 259 | 41 482 | 329 | 0.093 |
| 14 | 0.72 | 19.2 | 123.3 | 42 345 | 3 787 | 38 558 | 305 | 0.089 |

*(†1-W rounding artifact: `48 316 - 7 440 = 40 876 W` vs. printed `40 877 W`. All other 14 rows match exactly. Also note p. 8 prose typo prints `δ = 0.28` instead of `δ = 0.24`.)*

#### Table 4 (p. 10) — Optimized Benchmark Cases ($S = 10\ \mathrm{mm}$, 20 Condenser Tubes)
| $\delta$ (–) | $\dot{W}_{net}$ (W) **†** | $\eta$ (%) | $E_{year}$ (MWh) | Investment (€) **‡** | Inst. cost (€/W) | $LCOE$ (c€/kWh) **§** |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.24 | `48 316` *(is $\dot{W}_{gen}$; true $\dot{W}_{net}=40\,877$)* | 3.3 | 324 | `43 4477` *(434 477)* | 10.63 | 14.6 |
| 0.40 | `51 648` *(is $\dot{W}_{gen}$; true $\dot{W}_{net}=45\,838$)* | 3.3 | 363 | `53 1523` *(531 523)* | 11.60 | 15.9 |

> **CRITICAL BENCHMARK VERIFICATION WARNING — Araiz et al. (2020) Table 4 & LCOE Discrepancy:**
> - **† Mislabeled Column:** Column 2 header reads $\dot{W}_{net}$, yet prints the **gross** values $\dot{W}_{gen}$ (`48 316 W`, `51 648 W`). Adjacent columns *do* correctly use $\dot{W}_{net}$: $40.877 \times 7.92 = 323.75 \approx 324\ \mathrm{MWh}$ and $434\,477 / 40\,877 = 10.63\ \mathrm{EUR/W}$; $45.838 \times 7.92 = 363.04 \approx 363\ \mathrm{MWh}$ and $531\,523 / 45\,838 = 11.60\ \mathrm{EUR/W}$.
> - **‡ Digit-Spacing Typo:** Printed `43 4477` and `53 1523` instead of `434 477 €` and `531 523 €`.
> - **§ Unreproducible LCOE (must verify manually):** Using $k = 0.08$, $n = 30\ \mathrm{yr}$ ($\mathrm{PVF} = 11.257783$, $\mathrm{CRF} = 0.0888274\ \mathrm{yr}^{-1}$), $M_t = F_t = D_t = 0$, and $E_{year} = 323.75 / 363.04\ \mathrm{MWh}$:
>   - **Literal Eq. (10)** ($I_1$ discounted at $t = 1$): **`11.04`** / **`12.04 c€/kWh`** (**32% lower** than Table 4's `14.6` / `15.9 c€/kWh`).
>   - **Standard DCF** ($I_0$ undiscounted at $t = 0$): **`11.92`** / **`13.01 c€/kWh`** (**22% lower** than Table 4's `14.6` / `15.9 c€/kWh`).
>   - **Implied effective annualization factor** of Table 4: $\mathrm{CRF}_{\mathrm{eff}} = (LCOE \cdot E_{year})/I \approx \mathbf{0.1086\text{–}0.1088\ \mathrm{yr}^{-1}}$ for *both* rows. This matches: (a) standard $t=0$ CAPEX + unmentioned **`2.0%/yr` O&M** (`14.60` / `15.93 c€/kWh`), OR (b) literal Eq. (10) with **`n = 15 yr`** (`14.52` / `15.84 c€/kWh`), OR (c) literal Eq. (10) with **`~6000 h/yr`** (`14.57` / `15.90 c€/kWh`).
>   - **Code Validation Rule:** Unit tests must validate Eq. (10) mathematically against `11.04 / 12.04 c€/kWh` (and `t=0` CRF against `11.92 / 13.01 c€/kWh`) *separately* from asserting the implied `CRF_eff ≈ 0.1088` against the paper's printed `14.6 / 15.9 c€/kWh`.

---

## 3. Luo et al. (2025) — Transient / Part-Load Duty-Cycle Averaging & Dynamic Yield vs. Steady-State

**Source:** *Applied Thermal Engineering* 280 (2025) 128407, pp. 1–18.  
**CRITICAL NUMBERING WARNING:** Equation numbering **restarts at `(1)`** in Section 3. Fig. 2 (p. 4) contains **Eqs. (1)–(14)**, and Section 3 (p. 7) contains **Eqs. (1)–(7)**.

### 3.1 Fig. 2 Governing Equations — Hybrid Transient CFD–Thermoelectric Model (p. 4, Verbatim)

*(Reference documentation only — the open-source Python framework uses reduced-order lumped/1D coupled models rather than 3D RANS CFD.)*

#### Fluid Field (RANS $k\text{–}\varepsilon$, Exhaust & Coolant)
$$\frac{\partial \rho}{\partial t} + \nabla \cdot (\rho \vec{v}) = 0 \tag{Fig.2-1}$$

$$\frac{\partial}{\partial t}(\rho \vec{v}) + \nabla \cdot (\rho \vec{v}\vec{v}) = -\nabla p + \nabla \cdot \left[\mu \left(\nabla \vec{v} + \nabla \vec{v}^{T}\right)\right] \tag{Fig.2-2}$$
*(Flag: printed without turbulent eddy viscosity $\mu_t$ or dilatation term $-\frac{2}{3}\mu(\nabla\cdot\vec{v})\mathbf{I}$, despite Eqs. Fig.2-4 to 6.)*

$$\rho c \vec{v} \cdot \nabla T - \nabla \cdot (\lambda \nabla T) + \rho c \frac{\partial T}{\partial t} = 0 \tag{Fig.2-3}$$

$$\frac{\partial}{\partial t}(\rho k) + \rho(\vec{v} \cdot \nabla)k = \nabla \cdot \left[\left(\mu + \frac{\mu_t}{\sigma_k}\right)\nabla k\right] + P_k - \rho \varepsilon \tag{Fig.2-4}$$

$$\frac{\partial}{\partial t}(\rho \varepsilon) + \rho(\vec{v} \cdot \nabla)\varepsilon = \nabla \cdot \left[\left(\mu + \frac{\mu_t}{\sigma_\varepsilon}\right)\nabla \varepsilon\right] + C_{1\varepsilon}\frac{\varepsilon}{k} P_k - C_{2\varepsilon}\rho \frac{\varepsilon^2}{k} \tag{Fig.2-5}$$

$$\mu_t = \rho C_\mu \frac{k^2}{\varepsilon} \tag{Fig.2-6}$$

#### Solid Field (HX Walls, Solidified Vapor Chambers, Heat Sinks)
$$(\rho c)_{\mathrm{m}} \frac{\partial T}{\partial t} = \nabla \cdot (\lambda_{\mathrm{m}} \nabla T) \tag{Fig.2-7}$$

#### Thermoelectric Thermal Field (P/N Semiconductor Legs, Copper Electrodes, Ceramic Plates)
$$\nabla \cdot (\lambda_{\mathrm{p}} \nabla T) + \sigma_{\mathrm{p}}^{-1}(T) J^{2} - \nabla \alpha_{\mathrm{p}}(T) \vec{J} T_{\mathrm{p}} - \frac{\partial \alpha_{\mathrm{p}}(T)}{\partial T_{\mathrm{p}}} \vec{J} T_{\mathrm{p}} \cdot \nabla T = (\rho c)_{\mathrm{p}} \frac{\partial T}{\partial t} \tag{Fig.2-8}$$

$$\nabla \cdot (\lambda_{\mathrm{n}} \nabla T) + \sigma_{\mathrm{n}}^{-1}(T) J^{2} - \nabla \alpha_{\mathrm{n}}(T) \vec{J} T_{\mathrm{n}} - \frac{\partial \alpha_{\mathrm{n}}(T)}{\partial T_{\mathrm{n}}} \vec{J} T_{\mathrm{n}} \cdot \nabla T = (\rho c)_{\mathrm{n}} \frac{\partial T}{\partial t} \tag{Fig.2-9}$$
*(Flags on Fig.2-8 & 9: scalar $J^2$ instead of $\vec{J}^2$; missing dot product in $-\nabla\alpha\vec{J}T$; misplaced dot product in $-\frac{\partial\alpha}{\partial T}\vec{J}T\cdot\nabla T$; and redundant double-counting of Thomson/Seebeck-gradient term inside homogeneous legs where $\nabla\alpha(T) = \frac{\partial\alpha}{\partial T}\nabla T$.)*

$$\nabla \cdot (\lambda_{\mathrm{co}} \nabla T) + \sigma_{\mathrm{co}}^{-1} \vec{J}^{2} = (\rho c)_{\mathrm{co}} \frac{\partial T}{\partial t} \tag{Fig.2-10}$$

$$\nabla \cdot (\lambda_{\mathrm{ce}} \nabla T) = (\rho c)_{\mathrm{ce}} \frac{\partial T}{\partial t} \tag{Fig.2-11}$$

#### Thermoelectric Electric Field
$$\vec{E} = -\nabla \phi + \alpha_{\mathrm{p,n}}(T)\,\nabla T \tag{Fig.2-12}$$
*(**Sign Error Flag:** Combined with Eq. Fig.2-13, open-circuit $\vec{J}=0$ yields $\nabla\phi = +\alpha\nabla T$ instead of the physically correct $\nabla\phi = -\alpha\nabla T$, i.e. standard $\vec{J} = \sigma(-\nabla\phi - \alpha\nabla T)$.)*

$$\vec{J} = \sigma_{\mathrm{m}}\,\vec{E} \tag{Fig.2-13}$$

$$\nabla \cdot \vec{J} = 0 \tag{Fig.2-14}$$

### 3.2 Section 3 Performance, Exergy & Economic Equations (p. 7, Verbatim)

#### Eq. (Sec.3-1) — Total Full-System Output Power (24 TEMs = 12 × 2-TEM Sectors)
$$P_{\mathrm{total}}(t) = 12 \times P_{\mathrm{out}}(t) = 12 \times \sum_{i=1}^{2} \frac{U_{i}^{2}(t)}{R_{\mathrm{load}}} \tag{Sec.3-1}$$
- $U_i(t)$: output voltage of $i$-th TEM ($\mathrm{V}$); $R_{\mathrm{load}} = 3.75\ \Omega$ (fixed across all vehicles and time steps).

#### Eq. (Sec.3-2) — Instantaneous Thermal Conversion Efficiency (**SIGN ERROR!**)
$$\eta(t) = \frac{P_{\mathrm{total}}(t)}{Q_{\mathrm{h}}(t)} = \frac{P_{\mathrm{total}}(t)}{c_{\mathrm{ex}}\,m_{\mathrm{ex}}(t)\,\bigl(T_{\mathrm{exo}}(t) - T_{\mathrm{ex}}(t)\bigr)} \tag{Sec.3-2}$$
- **Sign Inversion Flag:** Since exhaust cools ($T_{\mathrm{exo}} < T_{\mathrm{ex}}$), printed $(T_{\mathrm{exo}} - T_{\mathrm{ex}}) < 0$; corrected form is $(T_{\mathrm{ex}}(t) - T_{\mathrm{exo}}(t))$.
- **Unit & Scaling Flag:** Nomenclature lists $m$ in $\mathrm{g/s}$ (must be $\mathrm{kg/s}$ for $\mathrm{W}$ with $c_{\mathrm{ex}}$ in $\mathrm{J/(kg\cdot K)}$), and Table 2 gives 1/12-sector flow (full-TEG flow must be used to match $P_{\mathrm{total}}$).

#### Eq. (Sec.3-3) — TEM Conductive Heat Absorption Approximation
$$Q_{\mathrm{TEM}}(t) = 12 \times \sum_{i=1}^{2} \frac{\lambda_{\mathrm{TEM}}\,A}{\delta}\bigl(T_{\mathrm{hTEM}i} - T_{\mathrm{cTEM}i}\bigr) \tag{Sec.3-3}$$
- $A = 193 \times 9.6\ \mathrm{mm^2} = 1.8528 \times 10^{-3}\ \mathrm{m^2}$; $\delta = 3.8\ \mathrm{mm}$; $\lambda_{\mathrm{TEM}}$ value **omitted** (delegated to Ref. [24]).
- **Physics Flag:** Pure steady 1D Fourier conduction — omits Peltier ($\alpha I T_h$), half-Joule ($-\frac{1}{2}I^2 R$), Thomson, and thermal storage terms.

#### Eqs. (Sec.3-4) & (Sec.3-5) — TEM-Surface Exergy Input & Exergy Efficiency
$$E(t) = Q_{\mathrm{TEM}}(t)\left(1 - \frac{T_{\mathrm{a}}}{T_{\mathrm{hTEM}}(t)}\right) \tag{Sec.3-4}$$

$$\gamma(t) = \frac{P_{\mathrm{total}}(t)}{E(t)} \tag{Sec.3-5}$$
- $T_{\mathrm{a}} = 300\ \mathrm{K}$ (Table 2; clashes with Nomenclature subscript `a` = `average`).
- **Boundary Flag:** Excludes exhaust-stream to TEM-surface HX irreversibility; true flue-gas stream exergy is $\dot{m}c_p\left[(T_{\mathrm{ex}}-T_{\mathrm{exo}}) - T_a \ln(T_{\mathrm{ex}}/T_{\mathrm{exo}})\right]$.

#### Eq. (Sec.3-6) — Annual Duty-Cycle Electricity Generation
$$G_{\mathrm{year}} = 365 \times 38 \times G_{\mathrm{cycle}} = 365 \times 38 \times \int_{0}^{765}\left[P_{\mathrm{total}}(t) \times 0.001 \times \left(\frac{1}{3600}\right)\right] dt \tag{Sec.3-6}$$
- Units: $\mathrm{kWh/yr}$. **Arithmetic Rounding Flag:** Text states `8 h/day`, yet $38 \times 765\ \mathrm{s} = 29\,070\ \mathrm{s} = \mathbf{8.075\ h/day}$ (`2947.375 h/yr` vs. `2920 h/yr`, $+0.94\%$).

#### Eq. (Sec.3-7) — Simple Undiscounted Cost Recovery Time (Payback)
$$\mathrm{Cost\ recovery\ time} = \frac{\mathrm{Total\ cost\ of\ ATEG}}{0.14 \times G_{\mathrm{year}}} \tag{Sec.3-7}$$
- Units: $\mathrm{yr}$. Total ATEG hardware cost (Table 4, p. 16) = `$183.27` (`$136.80` TEMs + `$28.59` HX with VCs + `$17.88` heat sink); electricity price = `$0.14/kWh` (Ref. [22]). No O&M, no BoP/MPPT/installation, no discount rate.

### 3.3 Transient Duty-Cycle Averaging Methodology & Impact vs. Steady-State

1. **Cycle Definition:** 8 consecutive HWFET driving cycles ($765\ \mathrm{s}$ each, total $6120\ \mathrm{s}$) generated in ADVISOR. Cycles 1–5 represent engine/exhaust warm-up from ~300 K; the **6th cycle** ($3825\text{–}4590\ \mathrm{s}$) is extracted as the periodic quasi-steady exhaust boundary condition. *(Note: CFD still initializes the TEG solid body at 300 K at $t = 0\ \mathrm{s}$ of the 6th cycle, adding a ~30–50 s thermal warm-up transient.)*
2. **Verified 4-Vehicle Quantitative Comparison (Dynamic Average vs. Peak Steady-Like Assumption):**

| Metric | `VEH_KENT800` (7.2 L Diesel, 1/6 flow) | `VEH_KENT400` (7.3 L Diesel, 1/6 flow) | `VEH_SUV` (3.0 L Gas, full flow) | `VEH_SMCAR` (1.9 L Gas, full flow) |
| :--- | :---: | :---: | :---: | :---: |
| Peak power $P_{\max}$ (W) | **200.35** *(Rank #1)* | 183.29 *(Rank #2)* | 140.72 *(Rank #3)* | 69.23 *(Rank #4)* |
| Cycle-avg power $P_{\mathrm{avg}}$ (W) | 89.30 *(Rank #3)* | **124.71** *(Rank #1)* | 101.09 *(Rank #2)* | 49.58 *(Rank #4)* |
| **Yield ratio $P_{\mathrm{avg}} / P_{\max}$** | **0.4457 (44.6%)** | **0.6804 (68.0%)** | **0.7184 (71.8%)** | **0.7162 (71.6%)** |
| Avg exhaust heat $Q_{\mathrm{h,avg}}$ (W) | 1 481.24 | 1 807.05 | 1 591.23 | 1 087.85 |
| Paper arithmetic $\eta_{\mathrm{avg}}$ (%) **†** | `13.19%` *(max `188.30%`!)* | `7.54%` | `7.00%` | `5.18%` |
| **True energy-weighted $\int P/\int Q_h$ (%)** | **6.03%** | **6.90%** | **6.35%** | **4.56%** |
| Paper avg exergy eff. $\gamma_{\mathrm{avg}}$ (%) | 27.55% | 28.56% **‡** | 28.27% | 26.56% |
| Annual yield $G_{\mathrm{year}}$ (kWh/yr) | 263.20 | 367.57 | 297.95 | 146.13 |
| **Simple payback @ $P_{\mathrm{avg}}$ (yr)** | **4.97** | **3.56** | **4.39** | **8.96** |
| Hypothetical payback @ $P_{\max}$ (yr) | 2.22 | 2.42 | 3.16 | 6.42 |
| **Steady/peak payback underestimation** | **2.24×** | **1.47×** | **1.39×** | **1.40×** |

*(†Biased by dividing by near-zero $m_{\mathrm{ex}}$ during fuel-cut events; ‡p. 16 text erroneously copies `28.27%`.)*

3. **Adopted Industrial Stationary Formulation (Corrected):**  
   For any periodic industrial duty cycle of duration $T_{\mathrm{cycle}}$ ($\mathrm{s}$) repeating $N_{\mathrm{cycles/yr}}$ times per year:
   $$E_{\mathrm{year,net}} = \frac{N_{\mathrm{cycles/yr}}}{3.6 \times 10^6} \int_{0}^{T_{\mathrm{cycle}}} P_{\mathrm{net}}(t)\,dt \quad [\mathrm{kWh/yr}], \qquad \bar{\eta}_{\mathrm{cycle}} = \frac{\int_{0}^{T_{\mathrm{cycle}}} P_{\mathrm{net}}(t)\,dt}{\int_{0}^{T_{\mathrm{cycle}}} \dot{Q}_{h}(t)\,dt}$$
   Always integrate numerator and denominator energies **before** dividing; never arithmetically average instantaneous $\eta(t)$.

### 3.4 Vehicle-Specific Assumptions Flagged as Non-Transferable to Industrial Stationary TE-WHR

> **WARNING — Do NOT blindly mix the following Luo et al. (2025) automotive assumptions into the stationary industrial baseline:**
> 1. **1/6 single-cylinder exhaust split** on diesel trucks (`VEH_KENT800`, `VEH_KENT400`) due to fixed $D = 40\ \mathrm{mm}$ tailpipe capacity (`1/72` into the 1/12 CFD sector). Industrial ducts are sized for full flue-gas flows ($\mathrm{kg/s}$ scale).
> 2. **1/12 axisymmetric tubular geometry** ($D = 40\ \mathrm{mm}$, $L = 195\ \mathrm{mm}$, $r = 5\ \mathrm{mm}$ shunt column). Not representative of planar/modular industrial duct banks or fouling/ash conditions.
> 3. **Vapor chambers modeled as homogeneous solids** with no phase-change, dry-out, sonic/capillary, orientation, or water-pressure temperature limits (unvalidated in Ref. [16]).
> 4. **Fixed coolant at `300 K` (NOT `330 K`!) and `1 m/s` velocity with zero parasitic pumping power** (colder than typical real ICE coolant ~350–365 K, and omits cooling-tower/chiller/pump loads).
> 5. **765 s HWFET highway cycle & 8 h/day (`2947.375 h/yr`) duty factor** including zero-flow fuel-cut spikes, vs. industrial stationary schedules (typically 4000–8760 h/yr).
> 6. **Fixed matched load resistance ($R_{\mathrm{load}} = 3.75\ \Omega$)** with no MPPT tracking, DC-DC converter loss curve, or inverter losses.
> 7. **Automotive hardware-only CAPEX (`$183.27`)** omitting installation, BoP, power electronics, O&M, degradation/replacement, discounting/WACC, and using `$0.14/kWh` US-style retail electricity price.
> 8. **Neglected exhaust backpressure & mass penalties** (critical ID-fan parasitic power penalty in industrial ducts).
> 9. **TEM-surface exergy boundary** (Eq. Sec.3-4), excluding gas-to-TEM heat-transfer exergy destruction.
> 10. **Arithmetic averaging of instantaneous $\eta(t)$**, producing unphysical peaks (`188.30%`).

### 3.5 Luo et al. (2025) Errata Flagged for Manual Verification
1. **Sec. 3 Eq. (2) sign inversion** (`T_exo - T_ex` instead of `T_ex - T_exo`) & flow unit/scaling mismatch (`g/s` vs `kg/s`, 1/12 vs full).
2. **Equation numbering restart** (Fig. 2 Eqs. 1–14, then Sec. 3 Eqs. 1–7).
3. **Fig. 2 Eq. (12) Seebeck sign error** (`E = -∇φ + α∇T` vs physical `-α∇T`).
4. **Fig. 2 Eqs. (8)–(9)** syntax errors and redundant Peltier/Thomson terms; **Fig. 2 Eq. (2)** omits $\mu_t$.
5. **Sec. 5.2 major misreporting:** `855.25, 1051.86, 945.41, 651.08 kJ` reported as "cycle exergy input" actually equal **TEM heat absorption** $\int Q_{\mathrm{TEM}}\,dt$ (dividing by $765\ \mathrm{s}$ yields `1118, 1375, 1236, 851 W`); true cycle exergy $\int E\,dt \approx 241.4, 331.1, 272.6, 141.8\ \mathrm{kJ}$ (matching quoted Carnot ratios `28.22%, 31.48%, 28.83%, 21.78%`).
6. **p. 16 copy-paste error:** reports `VEH_KENT400` exergy efficiency as `28.27%` (copying `VEH_SUV`) instead of **`28.56%`**.
7. **Conclusions (2), p. 17:** reports `VEH_KENT400` avg power as `39.65%` higher than `VEH_SMCAR`; actually `39.65%` compares `VEH_KENT400` vs `VEH_KENT800`, while `VEH_KENT400` vs `VEH_SMCAR` is **`151.53%`** (correctly stated on p. 13).
8. **Fig. 11 legend typo** (`m_ex (K)` instead of `g/s` on all 4 subplots); **Fig. 6(c) colorbar ticks** (`0, 10, 15, 20, 25, 30, 60`); **Fig. 10 y-axis** labels full-TEG power `P_out` instead of `P_total`.
9. **Hardware & text typos:** `399` copper sheets for `195` PN pairs (standard series layout needs $2(195)+1 = 391$); p. 3 says "Two rectangular TEMs on each side" (contradicts 1/side = 24 total); `VEH_KENTSUV` printed 3 times on p. 11; Nomenclature errors (`A` in `m^-2`, $\vec{E}$ in `V·m^-2`, subscript `a` clash, unused `f, N, n, w, V̇`).

---

## 4. Montecucco et al. (2017) — MPPT Converter Modeling & Thermal-Electrical Array Mismatch

**Source:** *Applied Energy* 185 (2017) 1336–1342 (submitted 2015, available online Oct 2015), pp. 1–7.

### 4.1 Verbatim Governing Equations (Eqs. 1–3 + Inline)

#### Eq. (1) — Thermal Power Transferred to Cooling Water (p. 4 / j.p. 1339)
$$P_{Water} = \dot{m}\,C_{P,v}\,(T_{Water\,Out} - T_{Water\,In}) \tag{1}$$
- **Unit/Symbol Flag:** Uses mass-flow symbol $\dot{m}$ for **volumetric** flow rate in $[\mathrm{L/s}]$ (`4.5 L/min = 0.075 L/s`), and $C_{P,v}$ for volumetric heat capacity in $[\mathrm{J/(L\cdot K)}]$ (numerical value omitted in Sec. 3; Sec. 5 uses $1.16\ \mathrm{Wh/(L\cdot K)} = 4176\ \mathrm{J/(L\cdot K)}$).

#### Inline Equation — Post-MPPT Electrical Power Delivered to Battery (p. 4 / j.p. 1339)
$$P_{OUT} = V_B\,I_B$$
- $V_B$: battery bus voltage ($\sim 12.3\text{–}14.3\ \mathrm{V}$ in Fig. 7); $I_B$: battery current ($\sim 0.8\text{–}3.2\ \mathrm{A}$). **Explicitly includes MPPT converter losses** (Sec. 4, p. 4).

#### Eq. (2) — System Thermal-to-Electrical Efficiency (p. 4 / j.p. 1339)
$$\eta = \frac{P_{OUT}}{P_{Water} + P_{OUT}} \tag{2}$$
- **Boundary Flag:** Uses post-MPPT battery power $P_{OUT}$ in both numerator and denominator, conflating TEG conversion efficiency with TEG+MPPT efficiency and neglecting heat losses from uninsulated cold blocks/manifolds/piping.

#### Eq. (3) — Daily Domestic Hot-Water Thermal Energy (p. 7 / j.p. 1342)
$$P_{water} = 40\ \mathrm{L} \cdot 1.16\ \mathrm{Wh/(^\circ C\cdot L)} \cdot 50\,^\circ\mathrm{C} = 2.3\ \mathrm{kWh} \tag{3}$$
- **Symbol & Physics Flag:** Reuses $P_{water}$ (lowercase `w`) for daily **energy** ($\mathrm{kWh}$, exact product `2.32 kWh`), whereas Eq. (1) used $P_{Water}$ for **power** ($\mathrm{W}$); prose mislabels `Wh` as "thermal power". Not used in industrial TE-WHR.

### 4.2 MPPT Converter Hardware, Topology & Coupled Electro-Thermal Principle

- **Hardware:** Two synchronous Buck-Boost MPPT converters, model **`KM2-30V`** (*Thermoelectric Conversion Systems Ltd.*), linked to Refs. [15, 16].
- **Array Topology (Fig. 5, p. 4):** 4× `GM250-241-10-12` ($\mathrm{Bi_2Te_3}$, $40\times 40\ \mathrm{mm^2}$, max continuous $250\,^\circ\mathrm{C}$, $<300\,^\circ\mathrm{C}$ short-term, datasheet URL implies $11.3\ \mathrm{W}$ rated/module). Wired as **2 parallel pairs** (`TEGa || TEGb` → Converter 1; `TEGc || TEGd` → Converter 2); both converter outputs paralleled to a `12 V, 12 Ah` lead-acid battery.
- **Empirical Efficiency Bounds (Sec. 2, p. 3, citing [16]):**
  - MPPT tracking efficiency: **$\eta_{\mathrm{MPPT}} > 99\%$**
  - Electrical conversion efficiency: **$\eta_{\mathrm{conv}} \le 97\%$** *(peak rating; NOT a load-dependent curve!)*
- **Critical Coupled Electro-Thermal Modeling Rule (Sec. 1, p. 2 verbatim principle):**  
  Proper electrical loading of TEGs is essential to establish the actual operating $\Delta T$; **at-load $\Delta T$ is significantly reduced by the parasitic Peltier effect compared to open-circuit $\Delta T$**. Therefore, the Python framework **must** iterate electrical load current jointly with the thermal resistance network (matching Jafari 2027 abstract), never evaluate power from an open-circuit $\Delta T$.
- **Measured Benchmark (2-h charcoal burn, omitting initial 16 min):** Peak $P_{OUT} > 42\ \mathrm{W_{el}}$ at $\Delta T = 250\,^\circ\mathrm{C}$ ($T_{HOT} \approx 297\,^\circ\mathrm{C}$); average $P_{OUT} = 27\ \mathrm{W_{el}}$ (`0.42 W_el/cm²`); average $P_{Water} = 582\ \mathrm{W_{th}}$ (`600 W_th` rounded in Abstract/Conclusions); $\eta \approx 4\text{–}5\%$ (Fig. 8 climbs to $\sim 6.2\%$ at tail); water pump `8 W_el` (`24 V` dc — **voltage mismatch flag** vs. `12 V` battery unexplained!).

### 4.3 Thermal-Electrical Array Mismatch — Exact Scope & Missing Analytical Equations

- **What IS in the PDF (Sec. 4, p. 6):** Only a qualitative statement noting that Converters 1 and 2 operated at nearly identical MPPT voltages (curves in **Fig. 7**, ~0.1–0.4 V spread), commenting: *"The negligible difference could be due to small effects of thermal mismatch due to uneven mechanical conditions or to temperature variability [18] on the four TEGs due to their position on the stove..."*
- **What is NOT in the PDF (`NEEDS_EXTERNAL_CITATION`):**
  1. **Zero analytical thermal-electrical array mismatch equations** (no series-vs-parallel mismatch loss factor $f_{\mathrm{mismatch}}(\sigma_{\Delta T})$, no coupled string I–V solver equations) → cite **Montecucco et al. (2017) Ref. [18]**: Montecucco, Siviter & Knox, *Applied Energy* 2014;123:47–54.
  2. **Zero DC-DC converter loss equations** (no MOSFET switching loss, $R_{\mathrm{DS(on)}}$ conduction loss, inductor core/DCR loss, quiescent power, or OCV-sampling MPPT perturbation loss vs. load fraction $P/P_{\mathrm{rated}}$) → cite **Ref. [15]**: Montecucco & Knox, *IEEE Trans. Power Electron.* 2015;30:828–39, and **Ref. [16]**: TCS `KM2-series` technical report (2015).
  3. **Cross-reference & errata flags:** p. 6 text & Footnote 5 wrongly cite `"Fig. 3"` (fixture photographs) instead of **`Fig. 7`** (electrical traces); Fig. 7 y-axis erroneously lists `Power (W)` (no power curve plotted); tank energy balance `60 L × 1.16 × 20 = 1392 Wh` vs `582 W × 2.083 h = 1212.5 Wh` unaddressed; uncited *"Alanne et al."* on p. 2.

---

## 5. Cross-Paper Symbol Conflicts, PDF Parsing Ambiguities & Canonical Framework Notation

### 5.1 Symbol Collision Resolution Table

| Ambiguous Symbol | Araiz (2020) Meaning | Luo (2025) Meaning | Montecucco (2017) Meaning | **Canonical Framework Symbol (SI)** |
| :--- | :--- | :--- | :--- | :--- |
| $\delta$ | Occupancy ratio (`-`) | TEM thickness (`mm`) | — | $\phi_{\mathrm{occ}}$ (`-`) vs. $t_{\mathrm{TEM}}$ (`m`) |
| $E$ / $\vec{E}$ | Electric energy (`kWh`) | Exergy (`W`) & E-field (`V/m`) | — | $E_{\mathrm{el}}$ (`kWh` or `J`), $\dot{E}_x$ (`W`), $\vec{E}_e$ (`V/m`) |
| $n$ | Lifetime (`yr`) & cond. tubes | Fin count (unused) | — | $N_{\mathrm{life}}$ (`yr`), $N_{\mathrm{tubes}}$ (`-`), $N_{\mathrm{fins}}$ (`-`) |
| $k$ | Discount rate (`%`/`-`) | Turb. kinetic energy (`m²/s²`) | — | $r_d$ (`-`, decimal discount rate); $k_{\mathrm{th}}$ (`W/(m·K)`) |
| $t$ | Year index (`yr`) & tube subscr. | Time (`s`) | — | $t$ (`s`, transient time), $y$ (`yr`, cashflow year) |
| $\dot{m}$ / $m$ | Mass flow (`kg/s`) | Mass flow (`g/s`, symbol $m$) | Vol. flow (`L/s`, symbol $\dot{m}$!) | $\dot{m}$ (`kg/s`), $\dot{V}$ (`m³/s`) |
| $P_{Water}$ / $P_{water}$ | Pressure loss (`Pa`, $\Delta P$) | Power (`W`) | Power (`W`) & energy (`kWh`!) | $\dot{Q}_{\mathrm{cool}}$ (`W`), $E_{\mathrm{th}}$ (`J` or `kWh`), $\Delta p$ (`Pa`) |
| $C$ / $c$ | Cost (`€`), subscript `c` = cold/covered | Specific heat (`J/(kg·K)`) | Vol. heat cap. (`J/(L·K)`, $C_{P,v}$) | $C$ (`EUR`), $c_p$ (`J/(kg·K)`), $L_{\mathrm{occ}}$ (`m`), subscr. `c` = cold only |
| $T_a$ / `a` | Ambient `T_amb` (`°C`) | `a` = average OR ambient `T_a` | — | $T_{\mathrm{amb}}$ (`K`), bar/avg = $\overline{X}$ |
| $R_{HE\_h}$ / $R_{cv}$ / $R_h$ | Hot HX / condensation / ext. air conv. | — | — | $R_{\mathrm{hx,h}}$, $R_{\mathrm{cond}}$, $R_{\mathrm{conv,amb}}$ (`K/W`) |

### 5.2 PDF Text Extraction (`pymupdf`/`pdfplumber`) vs. High-Resolution Visual Verification Log

During extraction, raw `pymupdf` (`fitz`) text and `pdfplumber` tables exhibited the following parsing failures that **were resolved visually** (flagged here for transparency and manual verification):
1. **`pdfplumber` table detection failed on Elsevier borderless horizontal-rule tables:** Detected `0` tables in Luo et al. (2025) (missed Tables 1–4), `0` tables in Montecucco et al. (2017), and `3` empty/blank-cell grids in Araiz et al. (2020). All table cells in `docs/literature_equations.md` and `configs/literature_params.yaml` were read visually from high-res page renders and cross-checked against `fitz` text.
2. **Araiz et al. (2020) Eqs. (6)–(9) scrambled in `fitz` text:** e.g., Eq. (6) extracted as `= C n L _ 0.9· · H HE fin c (6)`, Eq. (7) collapsed summation limits, Eq. (9) broke parenthetical fractions across lines. Verified visually from pp. 6–7 renders.
3. **Luo et al. (2025) fractions & equation images:** Sec. 3 Eqs. (1)–(6) flattened fractions (e.g. `U2 i (t) Rload`) and Fig. 2 Eqs. (1)–(14) are embedded inside a vector graphic with sub/superscript styling. Verified visually from pp. 4 & 7 renders.
4. **Montecucco et al. (2017) glyph encoding in `fitz` text:** `=` extracted as `¼` (`POUT ¼ VBIB`), Greek `η` extracted as `g`, and `2.3 kWh` inside Eq. (3) was omitted from the raw text match due to math-font spacing. Verified visually from pp. 4 & 7 renders.

---

## 6. Consolidated External Citation Gap Register (`NEEDS_EXTERNAL_CITATION`)

| Missing Item / Submodel | Required Role in Python Framework | Suggested Primary Literature Target (from citations) |
| :--- | :--- | :--- |
| Sustainable TE material presets ($\mathrm{Bi_2Te_3}$, $\mathrm{Mg_2Si}$, HMS, Half-Heusler, skutterudite) | $\alpha(T), \sigma(T), \kappa(T), T_{\max}$, cost/kg | Peer-reviewed material property databases + module datasheets (Marlow [28], GM250) |
| Closed-form 1D/FD TEM leg equations | Coupled Peltier/Joule/Thomson/Fourier solver | Aranguren et al. (2017), *ECM* 148:680–91 (Araiz Ref. [18]) |
| Hot-side finned HX $Nu$/$f$ correlations & flue-gas $\rho_g, c_p, \mu_g, k_g$ | Replace Fluent lookup figs & enable arbitrary ducts | Standard duct/fin correlations (Gnielinski/Petukhov) + flue-gas thermophysical tables |
| Cold-side thermosyphon boiling/condensation correlations | Replace delegated TSP solver | Araiz et al. (2017), *ECM* 137:155–64 (Araiz Ref. [27]) |
| Thermal contact ($R_{cont\_h}, R_{cont\_c}$), bypass ($R_{scr}, R_{loss}$), and $\eta_{fan}$ | Complete Araiz thermal network & Eq. (1) | TIM/pressure contact models + industrial ID-fan datasheets |
| Load-dependent DC-DC switching/conduction/quiescent loss curve | Couple $\eta_{\mathrm{conv}}(P/P_{\mathrm{rated}}, V_{\mathrm{in}}/V_{\mathrm{out}})$ to load | Montecucco & Knox (2015), *IEEE Trans. PE* 30:828–39 (Montecucco Ref. [15]) & KM2 report [16] |
| Quantitative series/parallel thermal-electrical array mismatch | Derate array power under non-uniform $\Delta T_i$ | Montecucco, Siviter & Knox (2014), *Appl. Energy* 123:47–54 (Montecucco Ref. [18]) |
| Industrial stationary duty-cycle profiles | Replace automotive HWFET 765 s cycle | Sectoral kiln/furnace/oven load-duration curves |
| Industrial TCO inputs (O&M, degradation, BoP/MPPT CAPEX, EUR tariffs, FX/inflation) | Unified EUR-denominated LCOE & TCO | Industrial WHR cost reports, Eurostat electricity prices, ECB FX/HICP indices |
