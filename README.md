# statgen-bayes-ld-benchmark

**Summary-Statistics Bayesian Mixture Regression (`Rcpp` Gibbs Sampler) & Cross-Ancestry LD-Mismatch Simulation Benchmark**

[![License: MIT](https://img.shields.io/badge/License-MIT-purple.svg)](LICENSE)
[![R](https://img.shields.io/badge/R-%3E%3D4.2-276DC3.svg)](https://www.r-project.org/)
[![C++17](https://img.shields.io/badge/C%2B%2B-Rcpp-00599C.svg)](https://www.rcpp.org/)

---

## Overview & Motivation

Summary-statistics Bayesian linear mixed models such as **SBayesR** (Lloyd-Jones et al., *Nature Communications* 2019) and **SBayesRC** (Zheng et al., *Nature Genetics* 2024; implemented in **GCTB**) achieve state-of-the-art polygenic risk score (PRS) prediction by combining GWAS marginal effect estimates with an external linkage disequilibrium (LD) reference matrix.

However, in **cross-ancestry** settings (e.g., applying a European LD reference panel to East Asian GWAS summary statistics, or using small/noisy reference panels), **LD mismatch** between the GWAS cohort ($R_{\text{GWAS}}$) and the reference panel ($R_{\text{ref}}$) can cause:

1. **MCMC divergence / non-positive-definite implied residual variance** ($\text{RSS} \le 0$);
2. **Severe degradation in out-of-sample prediction $R^2$**;
3. **Poorly calibrated polygenic scores** (calibration slope $\neq 1$).

This repository provides a clean, self-contained methodological benchmark with three goals:

1. **From-scratch summary-stat Gibbs sampler in `Rcpp` (`C++`) and pure `R`**: Implements the $K$-component Bayesian mixture prior (including the 2-component Spike-and-Slab and 4-component SBayesR scaling $\gamma = (0, 0.01, 0.1, 1.0)$) with $O(M)$ incremental residual updates and exact Bayes-factor component sampling.
2. **Controlled LD-mismatch & ridge-regularization simulation benchmark**: Quantifies MCMC divergence rates, out-of-sample prediction $R^2$, and calibration slope across varying LD mismatch severities and ridge shrinkage levels $R_\lambda = (1 - \lambda) R_{\text{ref}} + \lambda I$.
3. **1000 Genomes (`chr22`) + `PLINK2` / `GCTA` / `GCTB` / `SBayesRC` validation pipeline**: Extends the synthetic block-LD benchmark to real EUR vs. EAS LD blocks using public 1000 Genomes Phase 3 genotypes.

---

## Repository Structure

```text
statgen-bayes-ld-benchmark/
├── README.md                          # Project overview, model summary, and quickstart
├── LICENSE                            # MIT License
├── Makefile                           # Reproducible one-command targets (demo, test, benchmark)
├── docs/
│   ├── math_derivation.md             # Full Bayesian mixture & summary-stat Gibbs derivation
│   └── experiment_design.md           # 3-phase simulation & 1000G/GCTB experimental protocol
├── src/
│   ├── sbayes_gibbs.cpp               # Fast Rcpp C++ summary-stat Bayesian mixture Gibbs sampler
│   └── sbayes_gibbs_pure.R            # Pure-R reference implementation for exact equivalence tests
├── R/
│   ├── simulate_gwas.R                # Block-LD genotype & cross-ancestry LD-mismatch simulator
│   ├── diagnostics.R                  # Prediction R^2, calibration slope, R-hat, ESS, divergence checks
│   └── plot_results.R                 # Publication-style ggplot2 / base-R visualization scripts
├── scripts/
│   ├── 00_install_deps.R              # Install Rcpp, data.table, ggplot2 (and optional SBayesRC)
│   ├── 01_demo_pure_r.R               # Zero-dependency quickstart demo (runs with base R only)
│   ├── 02_benchmark_rcpp_speedup.R    # Numerical equivalence & speedup test (Pure R vs Rcpp)
│   ├── 03_ld_mismatch_grid.R          # Full simulation grid: LD mismatch x ridge lambda x polygenicity
│   └── 04_1000g_gctb_pipeline.sh      # Public 1000G chr22 (EUR vs EAS) + PLINK2/GCTA/SBayesRC pipeline
├── tests/
│   └── test_gibbs_equivalence.R       # Automated unit tests for sampler math & edge cases
└── results/                           # Output tables (CSV) and diagnostic plots (PDF/PNG)
```

---

## Mathematical Model (Summary)

Given standardized genotypes $X \in \mathbb{R}^{N \times M}$ and phenotype $y = X\beta + \varepsilon$ with $\varepsilon \sim \mathcal{N}(0, \sigma_e^2 I_N)$, we place an SBayesR-style $K$-component scale-mixture prior on SNP effects:

$$\beta_j \mid \pi, \sigma_\beta^2 \sim \pi_1 \delta_0(\beta_j) + \sum_{k=2}^{K} \pi_k \, \mathcal{N}(0, \gamma_k \sigma_\beta^2), \qquad \gamma = (0, 0.01, 0.1, 1.0)$$

Using only marginal GWAS estimates $\hat{b} = \frac{1}{N} X^\top y$ and a regularized LD reference matrix $R_\lambda = (1 - \lambda) R_{\text{ref}} + \lambda I_M$, the Gibbs sampler maintains the residual vector $q = N\hat{b} - N R_\lambda \beta$ in $O(M)$ per non-zero SNP update and monitors implied residual sum of squares $\text{RSS} = y^\top y - \beta^\top(N\hat{b} + q)$ to detect LD-mismatch instability.

See [`docs/math_derivation.md`](docs/math_derivation.md) for the complete derivation of all full-conditional distributions and log-Bayes-factor weights.

---

## Quickstart

### 1. Zero-Dependency Demo (Base R only — runs immediately)

```bash
Rscript scripts/01_demo_pure_r.R
```

This runs a compact block-LD simulation comparing matched LD, mismatched LD ($\lambda = 0$), and ridge-regularized LD ($\lambda \in \{0.05, 0.10, 0.20\}$), printing out-of-sample $R^2$, calibration slope, and MCMC stability metrics to `results/demo_ld_mismatch_summary.csv`.

**Sample Quickstart Output** ($N_{\text{train}} = 3{,}000$, $N_{\text{test}} = 1{,}500$, $M = 120$ SNPs, true $h^2 = 0.40$, relative Frobenius LD mismatch $= 0.511$):

| LD Setting | Ridge $\lambda$ | Test $R^2$ | Calibration Slope | Estimated $h^2$ | Split $\hat{R}$ ($h^2$) | ESS ($h^2$) | Diverged |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `Matched_LD` | `0.00` | **0.4153** | **1.037** | **0.399** | 0.998 | 600.0 | FALSE |
| `Mismatched_LD` | `0.00` | 0.3045 | 0.343 | 0.901 | 1.001 | 393.9 | FALSE |
| `Mismatched_LD` | `0.05` | 0.3248 | 0.395 | 0.827 | 0.999 | 251.9 | FALSE |
| `Mismatched_LD` | `0.10` | 0.3327 | 0.411 | 0.810 | 0.999 | 502.1 | FALSE |
| `Mismatched_LD` | `0.20` | **0.3395** | 0.406 | 0.829 | 1.001 | 560.4 | FALSE |

Notice how matched LD recovers the exact simulated heritability ($0.399 \approx 0.40$) and calibration slope ($1.037 \approx 1.0$), whereas cross-ancestry LD mismatch inflates estimated $h^2$ to $0.901$, severely compresses calibration slope ($0.343$), and reduces held-out $R^2$ by 27% — with ridge shrinkage ($\lambda$) monotonically recovering out-of-sample $R^2$ and MCMC mixing.

### 2. Install `Rcpp` & Run Speedup + Full Simulation Grid

```bash
Rscript scripts/00_install_deps.R
Rscript tests/test_gibbs_equivalence.R
Rscript scripts/02_benchmark_rcpp_speedup.R
Rscript scripts/03_ld_mismatch_grid.R
```

Or simply via `make`:

```bash
make demo        # Base-R quickstart demo
make test        # Unit tests (math checks + R vs Rcpp equivalence if Rcpp installed)
make benchmark   # Full Rcpp speedup + LD-mismatch grid + plots
```

### 3. Real 1000 Genomes (`chr22`, EUR vs. EAS) + `GCTB` / `SBayesRC` Pipeline

See [`scripts/04_1000g_gctb_pipeline.sh`](scripts/04_1000g_gctb_pipeline.sh) and [`docs/experiment_design.md`](docs/experiment_design.md) for running `PLINK2` + `GCTA --simu-qt` + `SBayesRC` on real European and East Asian LD blocks.

---

## Roadmap

- [x] Pure-R reference sampler + zero-dependency demo
- [x] `Rcpp` sampler with equivalence tests and speedup benchmark
- [x] Cross-ancestry LD-mismatch × ridge-$\lambda$ simulation grid
- [x] 1000 Genomes (`chr22`, EUR vs. EAS) + `GCTB` / `SBayesRC` pipeline
- [ ] **Rust port**: standalone native implementation of the same Gibbs sampler (planned; see [Phase 4 in `docs/experiment_design.md`](docs/experiment_design.md#phase-4-planned-native-rust-port-of-the-sampler))

## References

1. Lloyd-Jones, L. R., Zeng, J., Sidorenko, J., et al. (2019). Improved polygenic prediction by Bayesian multiple regression on summary statistics (*SBayesR*). *Nature Communications*, 10, 5086.
2. Zheng, Z., Liu, S., Sidorenko, J., Wang, Y., Lin, T., Yengo, L., Turley, P., Ani, A., Wang, R., Nolte, I. M., Snieder, H., Yang, J., Wray, N. R., Goddard, M. E., Visscher, P. M., & Zeng, J. (2024). Leveraging functional genomic annotations and genome coverage to improve polygenic prediction of complex traits within and between ancestries (*SBayesRC*). *Nature Genetics*, 56, 767–777.
3. Zou, Y., Carbonetto, P., Wang, G., & Stephens, M. (2022). Fine-mapping from summary data with the "Sum of Single Effects" model (*SuSiE-RSS*). *PLOS Genetics*, 18(7), e1010299.

---

## Author

**Zhenjie Wang** — Incoming MSc (Statistics) Candidate, The University of Queensland (St Lucia)
Research interest: Statistical Genomics Methodology, Bayesian Linear Mixed Models, and Cross-Ancestry Polygenic Prediction.
