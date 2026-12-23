# hPCDP: Hierarchical Product Centered Dirichlet Process

This repository contains the R and C++ code for _The Hierarchical Product Centered Dirichlet Process for Multi-Group Multi-View Clustering_. The hierarchical product centered Dirichlet process (hPCDP) is a Bayesian nonparametric prior for multi-group, multi-view clustering that enables information sharing across groups and captures dependence between view-specific partitions. The code is organized into two simulation studies and a real application, each with its associated MCMC diagnostics, timing records, and sensitivity analyses.

## C++ source files

- `hpcdp_function.cpp` contains the hPCDP Gibbs samplers and supporting functions, some of which are adapted from the original PCDP implementation.
- `sampling_pcdp.cpp` contains the PCDP and HDP samplers used for comparison. The PCDP code is taken from the [original implementation](https://github.com/adombowsky/clic).

These files are written in C++ and use `Rcpp` and `RcppArmadillo` to interface with R. The sampling scripts compile and load the corresponding local C++ files through `Rcpp::sourceCpp()`.

## Requirements

Install the main R dependencies with:

```r
install.packages(c(
  "Rcpp", "RcppArmadillo", "mclust", "mcclust", "mvtnorm",
  "clue", "dirichletprocess", "ggplot2", "cowplot", "latex2exp",
  "posterior", "remotes"
))
remotes::install_github("sarawade/mcclust.ext", upgrade = "never")
```

Update the local working-directory and data paths before running. 

## 1. One-dimensional simulation

This study compares hPCDP with alternative methods for recovering view-specific clusters in one-dimensional data from multiple groups.

### Main analysis

| Purpose | Script |
| --- | --- |
| Replicated method comparison | [`hpcdp_1d_rep.R`](Simulation/first%20simulation/hpcdp_1d_rep.R) |
| Single-dataset example | [`hpcdp_1d.R`](Simulation/first%20simulation/hpcdp_1d.R) |
| Comparison plot | [`hpcdp_1d_plot.R`](Simulation/first%20simulation/hpcdp_1d_plot.R) |

The replication study compares hPCDP, pPCDP, sPCDP, HDP, and GMM using ARI. For a single-dataset comparison plot, set `n_rep = 1` in the replication script, run it, and then run the plotting script in the same R session.

#### Basic usage

Run from the repository root with group sizes `nj` and a two-column data matrix `X`, whose rows are stacked by group.

```r
Rcpp::sourceCpp("Simulation/first simulation/hpcdp_function.cpp")
set.seed(42)
nj <- c(20, 15)
z <- rep(c(-1, 1), length.out = sum(nj))
X <- cbind(rnorm(sum(nj), z, 0.5), rnorm(sum(nj), -z, 0.6))
fit <- grid_gibbs(
  n = nj, X = X,
  mu01 = 0, sigma01 = 1, mu02 = 0, sigma02 = 1,
  alpha1 = 1, beta1 = 1, alpha2 = 1, beta2 = 1,
  a1 = 1, b1 = 1, a2 = 1, b2 = 1,
  K1 = 5, K2 = 5,
  rho_grid = seq(0.01, 100, by = 0.2),
  R = 1000
)
```

The output contains MCMC samples of the view-specific labels (`c1`, `c2`) and parameters (`rho`, `gam1`, `gam2`). See `hpcdp_1d.R` for data generation and posterior summaries.

### Supporting analyses

- [`hpcdp_1d_traceplot.R`](Simulation/first%20simulation/hpcdp_1d_traceplot.R): MCMC convergence diagnostics and chain runtime records.
- [`hpcdp_1d_trunc.R`](Simulation/first%20simulation/hpcdp_1d_trunc.R): sensitivity analysis to the truncation levels.

## 2. Multi-dimensional simulation

This study assesses clustering performance across sample sizes and view dimensions, together with MCMC convergence, truncation sensitivity, and computational cost.

### Main analysis

| Purpose | Script |
| --- | --- |
| Replicated method comparison | [`hpcdp_xd_rep.R`](Simulation/second%20simulation/hpcdp_xd_rep.R) |
| Single-dataset example | [`hpcdp_xd.R`](Simulation/second%20simulation/hpcdp_xd.R) |
| Parallel replication runner | [`hpcdp_xd_experiment_A_parallel_fixed.R`](Simulation/second%20simulation/hpcdp_xd_experiment_A_parallel_fixed.R) |

The replication study compares the same five methods as the one-dimensional study.

### Supporting analyses

| Analysis | Script |
| --- | --- |
| MCMC diagnostics and chain runtimes | [`hpcdp_xd_traceplot.R`](Simulation/second%20simulation/hpcdp_xd_traceplot.R) |
| Truncation sensitivity | [`hpcdp_xd_trunc.R`](Simulation/second%20simulation/hpcdp_xd_trunc.R) |
| Runtime versus `K1`, with `K2` fixed | [`hpcdp_time_K1_vary_K2_fixed.R`](Simulation/second%20simulation/hpcdp_time_K1_vary_K2_fixed.R) |
| Runtime versus `K2`, with `K1` fixed | [`hpcdp_time_K1_fixed_K2_vary.R`](Simulation/second%20simulation/hpcdp_time_K1_fixed_K2_vary.R) |
| Runtime versus the number of groups | [`hpcdp_time_J_200_per_group.R`](Simulation/second%20simulation/hpcdp_time_J_200_per_group.R) |
| Runtime versus the second-view dimension | [`hpcdp_time_d.R`](Simulation/second%20simulation/hpcdp_time_d.R) |

## 3. MERFISH application

This application infers spatial and gene-expression partitions in two MERFISH tissue sections while sharing information across sections.

### Data preprocessing

[`dataprocess.R`](Real%20Application/code/dataprocess.R) prepares the MERFISH data for subsequent multi-view, multi-group clustering analysis. Processed data for MERFISH_0.14 and MERFISH_0.24 are provided in [`Real Application/data/input_data/`](Real%20Application/data/input_data/), and preprocessing can be skipped when using the processed files.

### Analysis

| Method | Script |
| --- | --- |
| hPCDP | [`merfish_hpcdp.R`](Real%20Application/code/merfish_hpcdp.R) |
| Separate PCDP | [`merfish_pcdp.R`](Real%20Application/code/merfish_pcdp.R) |
| View-specific HDP | [`merfish_hdp.R`](Real%20Application/code/merfish_hdp.R) |
| Separate GMM | [`merfish_gmm.R`](Real%20Application/code/merfish_gmm.R) |

### Supporting analyses

- [`merfish_hpcdp_traceplot.R`](Real%20Application/code/merfish_hpcdp_traceplot.R): MCMC convergence diagnostics and chain runtime records.
- [`merfish_rho_gamma_plot.R`](Real%20Application/code/merfish_rho_gamma_plot.R): posterior parameter summaries and plots; run after `merfish_hpcdp.R` in the same session.
- [`merfish_truncation_check.R`](Real%20Application/code/merfish_truncation_check.R) assesses sensitivity to the truncation levels.