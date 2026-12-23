# MATLAB Independent Verification Suite (Optional)

This directory contains an **optional**, standalone MATLAB verification and switching-level power-electronic benchmark suite for `tewhr-framework`. The open-source Python core (`src/tewhr/`) has **zero dependency on MATLAB/Simulink**, and Python cross-verification tests auto-skip cleanly if the MATLAB-generated CSVs are absent.

## Contents

1. **`verify_electrothermal_matlab.m`**  
   Independent MATLAB solver (`fsolve` when Optimization Toolbox is available, with automatic pure-MATLAB 2×2 central-FD damped Newton-Raphson fallback) of the coupled nonlinear module-to-HX energy balance matching `src/tewhr/materials.py` and `src/tewhr/electrothermal.py`. Evaluates a 12-case matrix across `Bi2Te3`, `Mg2Si/HMS`, and `Half-Heusler` with strict `|Q_h - Q_c - P_elec| < 1e-8 W` verification.  
   - **Exports:** `outputs/results/matlab_electrothermal_benchmark.csv`

2. **`simulate_dcdc_mppt_converter.m`**  
   Component-level loss model for one **`3,455 W` 2-phase interleaved synchronous SiC Boost converter** (`V_in ∈ [15, 120] V`, `V_bus = 400 V`, `f_sw = 60 kHz`, matching Python's `17 × 3,455 W` modular bank), using representative datasheet parameters:
   - **SiC MOSFETs** (Infineon `IMZA65R039M1H` / Wolfspeed `C3M0030090K` class): `R_DS(on)(T_j)` with self-consistent junction-temperature iteration, switching overlap (`t_r = 40 ns`, `t_f = 32 ns`), `C_oss = 250 pF`, gate charge (`Q_g = 115 nC`), and dead-time body-diode conduction (`t_dead = 80 ns`).
   - **Inductors** (TDK/EPCOS `E65/32/27 N87` ferrite class): `L = 180 µH`, `DCR = 22 mΩ`, DC + AC copper loss, and Steinmetz core loss.
   - **Passives & Quiescent**: EMI filter/breaker/busbar/shunt (`25 mΩ`), DC-link film capacitor ESR (`25 mΩ`), and fixed industrial DSP/gate-drive/fan quiescent loss (`P_q = 30 W`).
   - Also simulates discrete-time **Perturb & Observe (P&O) MPPT** across the 4-state industrial duty cycle (`230 → 190 → 155 → 90 °C`) plus a `45 °C` deep-idle cut-out tail.
   - **Exports:** `outputs/results/converter_eff_map.csv`, `outputs/results/matlab_mppt_summary.csv`, `outputs/figures/matlab_fig_converter_eff_map.{pdf,png}`, `outputs/figures/matlab_fig_mppt_transient.{pdf,png}`.

3. **`run_all_verification.m`**  
   Single-entry script running both benchmarks sequentially and printing summary tables.

## How to Run

**MATLAB GUI:**
```matlab
run('matlab_verification/run_all_verification.m')
```

**Windows Terminal (batch mode):**
```powershell
matlab -batch "run('matlab_verification/run_all_verification.m')"
```

**Python cross-verification & comparison:**
```powershell
pytest -v tests/test_matlab_cross_verification.py
python scripts/compare_parametric_vs_matlab_pe.py
```
