# MVT-Pruning-Algorithm
R implementation and simulation benchmark for MVT-Pruning: A framework accelerating two-sample permutation tests via deterministic Mean Value Theorem bounds for the ZTP, Gamma, and von Mises distributions without altering p-values.


# Project Description

This repository contains the official R implementation, simulation pipelines, and raw datasets for the paper **"Reducing Computational Cost in Two-Sample Permutation Tests via the Mean Value Theorem"**.

Permutation tests are non-parametric methods widely used for two-sample hypothesis testing. However, when the test statistic relies on parameters estimated via numerical maximum likelihood estimation (MLE), evaluating iterative solvers for every permuted sample creates a severe computational bottleneck. 

To overcome this limitation, we introduce **MVT-Pruning**, a framework that establishes deterministic lower and upper bounds derived from the Mean Value Theorem (MVT). The method has two steps, a sign check and MVT-Pruning. By comparing the difference between two sample statistics with derivative bounds, it identifies permutations that are guaranteed to be significant or non-significant, allowing unnecessary numerical optimization steps to be safely bypassed. The framework is demonstrated on:
- **Zero-Truncated Poisson (ZTP) distribution:** both steps, with derivative bounds that are the same for every permutation.
- **Gamma distribution (shape parameter, unknown rate parameter):** the sign check only.
- **Von Mises distribution (concentration parameter, unknown mean direction):** both steps, with derivative bounds computed for each permutation.

**Key Highlight:** MVT-Pruning gives **identical p-values to the standard permutation test when both tests use the same permutations and the same solver tolerance** ($p_{\text{MVT}} = p_{\text{Std}}$). It reduces the computation time by about 40%–75% for ZTP, 34%–44% for Gamma, and 46%–55% for von Mises in our simulations.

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
│   │   ├── KernelSmoothGammaSimulation.R    # Kernel-Smoothed benchmark simulation for Gamma
│   │   └── VonMisesSimulation.R             # All methods for the von Mises distribution
│   │
│   └── plotting/                           # Figures and tables
│       ├── MakePaperFigures.R                # Draws all panels of Figures 1-4 of the paper
│       ├── ZTPTimeReductionPruningplot.R     # Time reduction and pruning rate for ZTP
│       ├── ZTPcompareKernelplot.R            # Time reduction: MVT-Pruning vs. kernel method, ZTP
│       ├── ZTPcompareKernelBoxplot.R         # Boxplots of absolute p-value differences, ZTP
│       ├── ZTPPower.R                        # Empirical power for ZTP
│       ├── ZTPType1error.R                   # Type I error rates for ZTP
│       ├── GammaTimeReductionPruningplot.R   # Time reduction and pruning rate for Gamma
│       ├── GammacompareKernelplot.R          # Time reduction: MVT-Pruning vs. kernel method, Gamma
│       ├── GammacompareKernelBoxplot.R       # Boxplots of absolute p-value differences, Gamma
│       ├── GammaPower.R                      # Empirical power for Gamma
│       └── GammaType1error.R                 # Type I error rates for Gamma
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

#### Run the von Mises simulation
- Rscript scripts/simulation/VonMisesSimulation.R (set `QUICK_TEST <- FALSE` for the full run)

**Note:** the ZTP simulation also includes $\lambda_1 = 0.2$. This value is not used in the paper, and the plotting script `MakePaperFigures.R` leaves it out.

## Step 2: Generate Figures
#### All panels of Figures 1-4 of the paper
- Rscript scripts/plotting/MakePaperFigures.R (run from the main folder)

| Paper | Script |
|---|---|
| Tables 2 and 3 | `ZTPDecomposeSimulation.R`, `GammaDecomposeSimulation.R` |
| Table 4 | `VonMisesSimulation.R` |
| Table 5 | `ZTPType1error.R`, `ZTPPower.R`, `GammaType1error.R`, `GammaPower.R`, `VonMisesSimulation.R` |
| Figures 1 to 4 | `MakePaperFigures.R` |

The scripts below draw one setting at a time.

Run the evaluation scripts to produce publication-ready figures, error boxplots, and power/Type I error statistical tables:
### 1. ZTP Distribution Analysis
#### Time Reduction and Pruning Rate Profiles
- Rscript scripts/plotting/ZTPTimeReductionPruningplot.R

#### Comparison with the Kernel-Smoothed Permutation Test
- Rscript scripts/plotting/ZTPcompareKernelplot.R
- Rscript scripts/plotting/ZTPcompareKernelBoxplot.R

#### Empirical Power and Type I Error Rate Calculations
- Rscript scripts/plotting/ZTPPower.R
- Rscript scripts/plotting/ZTPType1error.R

### 2. Gamma Distribution Analysis
#### Time Reduction and Pruning Rate Profiles
- Rscript scripts/plotting/GammaTimeReductionPruningplot.R

#### Comparison with the Kernel-Smoothed Permutation Test
- Rscript scripts/plotting/GammacompareKernelplot.R
- Rscript scripts/plotting/GammacompareKernelBoxplot.R

#### Empirical Power and Type I Error Rate Calculations
- Rscript scripts/plotting/GammaPower.R
- Rscript scripts/plotting/GammaType1error.R

# Software Versions
The results in the paper were obtained with R 4.3.2 and the package actuar 3.3-2. The figures need the packages ggplot2, dplyr, and tidyr.
