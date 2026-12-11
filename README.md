# Automated Chemical Reactor Network (CRN) Discovery & Mixing Diagnostics

Inverse hydrodynamic modeling framework in MATLAB using a 13-Gene Mixed-Integer Hybrid Genetic Algorithm (`GA` + `fminsearch`) and state-space reactor primitives.

![12-Run CRN Fits](results/crn_fits_12runs.png)

## Key Results (12 Operating Regimes)
- **Mean R2:** `0.9757` (vs. `0.5979` Ideal CSTR, `0.7642` Tanks-in-Series, `0.8992` Fixed CRN)
- **RMSE Reduction:** `40.7%%` lower than fixed-topology CRN
- **Mean Peak Height Error:** `5.7%%` (down from `13.3%%`)
- **Predicted First-Order Conversion (Da = 2.0):** `42.83%%` to `76.59%%` (Ideal CSTR = `66.67%%`)

## Data Attribution
Sourced from the open-access **MOSTR** dataset on Mendeley Data (CC BY 4.0, DOI: `10.17632/z24ggxmg5f.3`).
