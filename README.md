# MVT-Pruning-Algorithm
R implementation and simulation benchmark for MVT-Pruning: A framework accelerating two-sample permutation tests via deterministic Mean Value Theorem bounds for ZTP and Gamma distributions without altering p-values.


# Project Description

This repository contains the official R implementation, simulation pipelines, and raw datasets for the paper **"Reducing Computational Cost in Two-Sample Permutation Tests via the Mean Value Theorem"**.

Permutation tests are non-parametric methods widely used for two-sample hypothesis testing. However, when the test statistic relies on parameters estimated via numerical maximum likelihood estimation (MLE), evaluating iterative solvers for every permuted sample creates a severe computational bottleneck. 

To overcome this limitation, we introduce **MVT-Pruning**, a framework that establishes deterministic lower and upper bounds derived from the Mean Value Theorem (MVT). By evaluating sample mean differences against derivative bounds, MVT-Pruning identifies permutations that are guaranteed to be significant or non-significant, allowing unnecessary numerical optimization steps to be safely bypassed. The framework is demonstrated on:
- **Zero-Truncated Poisson (ZTP) Distribution** 
- **Gamma Distribution (fixed scale)**

**Key Highlight:** MVT-Pruning preserves **identical p-values when both tests use the same permutations and the same solver tolerance** ($p_{\text{MVT}} \equiv p_{\text{Std}}$) while achieving substantial reductions in execution time (up to 40%–75% for ZTP and 40% for Gamma).

## Code Availability and Responsibility

- **Maintainer:** Ratthapoom Phuemchai & Monchai Kooakachai (Department of Mathematics and Computer Science, Faculty of Science, Chulalongkorn University).
- **License:** Open-source under the [MIT License].

## 📁 Repository Structure

```text
├── scripts/
│   ├── simulation/                         # Simulation computation pipelines
│   │   ├── ZTPDecomposeSimulation.R          # MVT-Pruning simulation for ZTP distribution
│   │   ├── GammaDecomposeSimulation.R        # MVT-Pruning simulation for Gamma distribution
│   │   ├── KernelSmoothZTPSimulation.R      # Kernel-Smoothed benchmark simulation for ZTP
│   │   └── KernelSmoothGammaSimulation.R    # Kernel-Smoothed benchmark simulation for Gamma
│   │
│   └── plotting/                           # Visualization & Statistical Validation Scripts
│       ├──    ZTPTimeReductionPruningplot.R   # Plot Time Reduction (%) & Pruning Rate (%) for ZTP
│       ├──    ZTPcompareKernelplot.R          # Scatter plot comparison of raw empirical p-values
│       ├──    ZTPcompareKernelplotBoxplot.R   # Log-scale Boxplot comparison of absolute p-value errors
│       ├──    ZTPPower.R                      # Compute and plot Empirical Power across Lambda1
│       ├──    ZTPType1error.R                 # Evaluate Type I Error rates (alpha = 0.01, 0.05, 0.10)
│       ├──    GammaTimeReductionPruningplot.R # Plot Time Reduction (%) & Pruning Rate (%) for Gamma
│       ├──    GammacompareKernelplot.R        # Scatter plot comparison of raw empirical p-values
│       ├──    GammacompareKernelplotBoxplot.R # Log-scale Boxplot comparison of absolute p-value errors    
│       ├──    GammaPower.R                    # Compute and plot Empirical Power across Alpha1    
│       └──    GammaType1error.R               # Evaluate Type I Error rates (alpha = 0.01, 0.05, 0.10)    
│           
│           
│
├── data/                                   # Raw simulation output CSV files & dataset summaries
└── README.md
```

# Execution Workflow
## Step 1: Run Simulation Benchmarks
Execute the simulation scripts to generate raw iteration datasets and summary statistics under data/:

#### Run MVT-Pruning simulations
- Rscript scripts/simulation/ZTPDecomposeSimulation.R
- Rscript scripts/simulation/GammaDecomposeSimulation.R

#### Run Kernel-Smoothed benchmark simulations
- Rscript scripts/simulation/KernelSmoothZTPSimulation.R 
- Rscript scripts/simulation/KernelSmoothGammaSimulation.R

## Step 2: Generate Figures
Run the evaluation scripts to produce publication-ready figures, error boxplots, and power/Type I error statistical tables:
### 1. ZTP Distribution Analysis
#### Time Reduction and Pruning Rate Profiles
- Rscript scripts/plotting/ZTPTimeReductionPruningplot.R

#### Empirical P-Value Scatter Plot & Error Boxplot Comparison
- Rscript scripts/plotting/ZTPcompareKernelplot.R
- Rscript scripts/plotting/ZTPcompareKernelplotBoxplot.R

#### Empirical Power and Type I Error Rate Calculations
- Rscript scripts/plotting/ZTPPower.R
- Rscript scripts/plotting/ZTPType1error.R

### 2. Gamma Distribution Analysis
#### Time Reduction and Pruning Rate Profiles
- Rscript scripts/plotting/GammaTimeReductionPruningplot.R

#### Empirical P-Value Scatter Plot & Error Boxplot Comparison
- Rscript scripts/plotting/GammacompareKernelplot.R
- Rscript scripts/plotting/GammacompareKernelplotBoxplot.R

#### Empirical Power and Type I Error Rate Calculations
- Rscript scripts/plotting/GammaPower.R
- Rscript scripts/plotting/GammaType1error.R

