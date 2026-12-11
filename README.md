Automated Chemical Reactor Network (CRN) Discovery & Mixing Diagnostics




An inverse hydrodynamic modeling framework in MATLAB that automatically discovers interpretable Chemical Reactor Networks (CRNs)—including series cascades, parallel bypass streams, recirculation loops, and stagnant dead-zone exchange compartments—directly from experimental Residence Time Distribution (RTD) tracer curves without requiring expensive 3D CFD simulations.

Project Highlights & Key Findings

• Automated Topology & Parameter Discovery: Replaces manual trial-and-error compartment guessing with a 13-gene Mixed-Integer Hybrid Genetic Algorithm (ga + fminsearch) that simultaneously evolves discrete reactor layouts and continuous volume/flow splits.
• Superior Accuracy Across Hydrodynamic Regimes: Evaluated across 12 experimental operating regimes (f1–f3, t1–t4 varying impeller geometry, agitation speed, liquid height, and flow rate), achieving a mean R² = 0.9757.
• 40.7% Lower Modeling Error: Cuts prediction RMSE by 40.7% and reduces peak-height error from 13.3% down to 5.7% compared to classical fixed-topology [PFR -> CSTR+DZ] superstructures.
• Actionable Process & Yield Diagnostics: Links non-ideal mixing (dead zones and channeling) directly to downstream first-order reaction conversion (Da = kτ = 2.0) via exact Laplace-domain evaluation, revealing conversion swings from 42.83% to 76.59% (vs. 66.67% for an ideal CSTR).

Quantitative Benchmark Comparison (12 Runs)


Model Architecture	Free Parameters	Mean R²	Mean Peak Error	Key Physical Capability
Ideal Single CSTR
	0	0.5979	—	Assumes uniform macromixing; misses delays and tails
Tanks-in-Series (TIS)
	1	0.7642	—	Captures axial dispersion only; fails on dead zones/bypass
Fixed [PFR -> CSTR+DZ]
	3	0.8992	13.3%	Rigid structure cannot adapt when flow regime transitions
Adaptive Hybrid-GA CRN (Ours)
	13 (Mixed-Int)	0.9757	5.7%	40.7% RMSE reduction; adapts to staging, bypass & recycle


Downstream Reaction Conversion Impact (Da = 2.0)

• Analytical Laplace Transfer Function Evaluation: Computes exact first-order conversion \(1 - X_A = \int_0^\infty E(t)e^{-kt}\,dt = G(s = k)\) directly from the discovered state-space matrices without tail-truncation error.
• Severe Yield Loss Diagnosis: Regimes dominated by stagnant dead zones and short-circuiting drop conversion as low as 42.83% (a 23.84% yield penalty below an ideal CSTR).
• Plug-Flow Staging Gain: Regimes exhibiting multi-stage plug-flow behavior achieve up to 76.59% conversion, outperforming a single ideal CSTR (66.67%).

Methodology Pipeline

• 1. Signal Preprocessing & Moment Analysis (src/Diagnosis.m):
	• Cleans raw conductivity/tracer time-series data, normalizes \(E(t)\) to unit area, and computes dimensionless time \(\theta = t/\tau\) and \(E(\theta) = \tau E(t)\).
	• Extracts experimental RTD moments: mean residence time (\(\mu _{\theta }\)), dimensionless variance (\(\sigma _{\theta }^{2}\)), and effective tank count (\(N_{\text{eff}} = 1/\sigma_\theta^2\)).
• 2. State-Space Reactor Primitives & 13-Gene Chromosome (src/geneticAlgo.m):
	• Constructs mass-conserving LTI state-space models (ss, series, parallel, feedback) for CSTR, PFR (InputDelay), two-zone CSTR+DeadZone exchange (\(f_{\text{ex}}, \alpha_{\text{dz}}\)), delayed dispersed bypass (\(\beta \)), and recirculation loops (\(R\)).
	• Optimizes discrete slot genes (\(g_1\dots g_4\), macro-mode) and continuous parameters via Global Optimization Toolbox (ga) with 2.5× early-peak error weighting to capture bimodal double peaks.
	• Locks the winning integer topology and refines continuous parameters locally using Nelder-Mead simplex search (fminsearch).
• 3. Baseline Benchmarking & Conversion Digital Twin (src/baseline_comparison.m):
	• Benchmarks the discovered networks against Ideal CSTR, Tanks-in-Series, and Fixed [PFR -> CSTR+DZ] baselines across R², RMSE, and peak capture accuracy.
	• Evaluates downstream reactor performance across all 12 operating regimes.

Repository Structure

Hide Code
Download diagram SVG
ASCII
Automated-CRN-RTD-Modelling/
├── data/
│   ├── mostr_runs.mat                        # Preprocessed 12-run RTD struct & fitted results
│   └── raw/                                  # Original MOSTR experimental Excel datasets
├── src/
│   ├── Diagnosis.m                           # RTD normalization, moments & initial diagnostics
│   ├── geneticAlgo.m                         # 13-Gene Mixed-Integer Hybrid GA + fminsearch solver
│   └── baseline_comparison.m                 # 4-model baseline benchmark & Laplace conversion predictor
├── results/
│   ├── mostr_builtin_ga_results.csv          # Discovered CRN topologies, dead volumes & exchange ratios
│   ├── benchmark_metrics_12runs.csv          # Peak diagnostics, moments & multi-model R2/RMSE metrics
│   ├── conversion_predictions_12runs.csv     # First-order conversion predictions (Da = 2.0)
│   ├── crn_fits_12runs.png                   # 12-panel experimental vs. Hybrid-GA RTD fits
│   ├── benchmark_comparison.png              # R2 and peak-height error comparison charts
│   └── conversion_impact.png                 # Downstream conversion across operating regimes
├── .gitignore
└── README.md
Use code with caution.