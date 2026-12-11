# Automated Chemical Reactor Network (CRN) Discovery & Mixing Diagnostics

Inverse hydrodynamic modeling in **MATLAB** using a **13-Gene Mixed-Integer Hybrid Genetic Algorithm** (`ga` + `fminsearch`) to discover interpretable Chemical Reactor Networks directly from experimental Residence Time Distribution (RTD) tracer curves—without requiring expensive 3D CFD simulations.

![12-Run CRN Fits](results/crn_fits_12runs.png)

## Project Highlights & Key Findings

* **Automated Topology & Parameter Discovery:** Replaces manual compartment guessing with a 13-gene mixed-integer evolutionary solver that evolves discrete reactor layouts (series, parallel bypass, recirculation) and continuous flow/volume splits simultaneously.
* **Superior Accuracy Across Hydrodynamic Regimes:** Evaluated across 12 experimental operating regimes (`f1`–`f3`, `t1`–`t4` varying impeller geometry, speed, liquid height, and flow rate), achieving a mean **R² = 0.9757**.
* **40.7% Lower Modeling Error:** Cuts prediction RMSE by **40.7%** and lowers peak-height error from **13.3% down to 5.7%** compared to classical fixed-topology `[PFR -> CSTR+DZ]` superstructures.
* **Actionable Process & Yield Diagnostics:** Links non-ideal mixing (dead zones and channeling) directly to downstream first-order reaction conversion (`Da = kτ = 2.0`) via exact Laplace-domain transfer functions, revealing conversion swings from **42.83% to 76.59%** (vs. **66.67%** for an ideal CSTR).

---

## Quantitative Benchmark Comparison (12 Runs)

| Model Architecture | Free Parameters | Mean R² | Mean Peak Error | Key Physical Capability |
| :--- | :---: | :---: | :---: | :--- |
| **Ideal Single CSTR** | 0 | `0.5979` | — | Assumes uniform macromixing; misses delays and tails |
| **Tanks-in-Series (TIS)** | 1 | `0.7642` | — | Captures axial dispersion only; fails on dead zones/bypass |
| **Fixed `[PFR -> CSTR+DZ]`** | 3 | `0.8992` | `13.3%` | Rigid structure cannot adapt when flow regime shifts |
| **Adaptive Hybrid-GA CRN (Ours)** | **13 (Mixed-Int)** | **`0.9757`** | **`5.7%`** | **40.7% RMSE reduction**; adapts to staging, bypass & recycle |

![Baseline vs Hybrid-GA Benchmark](results/benchmark_comparison.png)

---

## Downstream Reaction Conversion Impact (Da = 2.0)

Using exact Laplace-domain evaluation (\(1 - X_A = G(s = k)\)), discovered hydrodynamic non-idealities translate directly into reactor yield differences:

* **Ideal PFR Theoretical Ceiling:** `86.47%` conversion
* **Ideal CSTR Baseline:** `66.67%` conversion
* **Discovered Hybrid-GA CRNs:** **`42.83%` to `76.59%`** conversion across the 12 operating regimes

![Downstream Conversion Prediction](results/conversion_impact.png)

---

## Repository Structure

```text
├── data/
│   └── mostr_runs.mat                  # Preprocessed 12-run RTD dataset (Mendeley MOSTR)
├── src/
│   ├── Diagnosis.m                     # Signal normalization, RTD moments & baseline fits
│   ├── geneticAlgo.m                   # 13-Gene Mixed-Integer Hybrid GA + fminsearch solver
│   └── baseline_comparison.m           # 4-model benchmark & Laplace conversion predictor
├── results/
│   ├── mostr_builtin_ga_results.csv    # Discovered CRN topologies, dead zones & exchange ratios
│   ├── benchmark_metrics_12runs.csv    # Full peak, moment & goodness-of-fit benchmark metrics
│   ├── conversion_predictions_12runs.csv # Analytical first-order conversion predictions
│   ├── crn_fits_12runs.png             # 12-panel experimental vs. Hybrid-GA RTD fits
│   ├── benchmark_comparison.png        # R2 and peak-height error comparison charts
│   └── conversion_impact.png           # Conversion impact across operating regimes
└── README.md
```
