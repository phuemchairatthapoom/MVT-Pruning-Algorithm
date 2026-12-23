# MVT-Pruning-Algorithm
R implementation and simulation benchmark for MVT-Pruning: A framework accelerating two-sample permutation tests via deterministic Mean Value Theorem bounds for ZTP and Gamma distributions without altering p-values.


# Project Description

This repository contains the official R implementation, simulation pipelines, and raw datasets for the paper **"Reducing Computational Cost in Two-Sample Permutation Tests via the Mean Value Theorem"**.

Permutation tests are non-parametric methods widely used for two-sample hypothesis testing. However, when the test statistic relies on parameters estimated via numerical maximum likelihood estimation (MLE), evaluating iterative solvers for every permuted sample creates a severe computational bottleneck. 

To overcome this limitation, we introduce **MVT-Pruning**, a framework that establishes deterministic lower and upper bounds derived from the Mean Value Theorem (MVT). By evaluating sample mean differences against derivative bounds, MVT-Pruning identifies permutations that are guaranteed to be significant or non-significant, allowing unnecessary numerical optimization steps to be safely bypassed. The framework is demonstrated on:
- **Zero-Truncated Poisson (ZTP) Distribution:** Utilizing global derivative bounds derived from the score function.
- **Gamma Distribution (fixed scale):** Utilizing localized derivative bounds derived via an efficient order-statistic greedy search.

**Key Highlight:** MVT-Pruning preserves **100% statistical exactness** ($p_{\text{MVT}} \equiv p_{\text{Std}}$) while achieving substantial reductions in execution time (up to 80% for ZTP and 40% for Gamma).

## Code Availability and Responsibility

- **Maintainer:** Ratthapoom Phuemchai & Monchai Kooakachai (Department of Mathematics and Computer Science, Faculty of Science, Chulalongkorn University).
- **License:** Open-source under the [MIT License].

## 📁 Repository Structure

```text
├── scripts/
│   ├── simulation/                      # Simulation computation pipelines
│   │   ├── ZTPDecomposeSimulation.R       # MVT-Pruning simulation for ZTP distribution
│   │   ├── GammaDecomposeSimulation.R     # MVT-Pruning simulation for Gamma distribution
│   │   ├── KernelSmoothZTPSimulation.R   # Kernel-Smoothed benchmark simulation for ZTP
│   │   └── KernelSmoothGammaSimulation.R # Kernel-Smoothed benchmark simulation for Gamma
│   │
│   └── plotting/                        # Data visualization and figure generation
│       ├── ZTPTimeReductionPruningplot.R   # Plot Time Reduction & Pruning Rate for ZTP
│       ├── GammaTimeReductionPruningplot.R # Plot Time Reduction & Pruning Rate for Gamma
│       ├── ZTPcompareKernelplotECDF.R          # Plot MVT vs Kernel comparison for ZTP
│       └── GammacompareKernelplotECDF.R        # Plot MVT vs Kernel comparison for Gamma
│
├── data/                                # Output CSV files (Raw Data & Summary)
└── README.md
```

# Execution Workflow
Step 1: Run Simulation Benchmarks
Execute the simulation scripts to generate raw iteration datasets and summary statistics under data/:

### Run MVT-Pruning simulations
- Rscript scripts/simulation/ZTPDecomposeSimulation.R
- Rscript scripts/simulation/GammaDecomposeSimulation.R

### Run Kernel-Smoothed benchmark simulations
- Rscript scripts/simulation/KernelSmoothZTPSimulation.R 
- Rscript scripts/simulation/KernelSmoothGammaSimulation.R

Step 2: Generate Figures
Run the plotting scripts to produce publication-ready EPS figures:
### Generate MVT-Pruning profile plots
- Rscript scripts/plotting/ZTPTimeReductionPruningplot.R
- Rscript scripts/plotting/GammaTimeReductionPruningplot.R

### Generate Method Comparison plots (MVT vs. Kernel-Smoothed)
- Rscript scripts/plotting/ZTPcompareKernelplot.R
- Rscript scripts/plotting/GammacompareKernelplot.R


