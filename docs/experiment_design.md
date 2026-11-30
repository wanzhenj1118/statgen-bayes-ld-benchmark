# Experimental Design Protocol (3-Phase Benchmark)

## Research Question

> How severely does reference-panel LD mismatch degrade posterior convergence, prediction accuracy ($R^2$), and calibration slope in summary-statistics Bayesian mixture models (SBayesR / SBayesRC), and how effectively does ridge LD shrinkage $R_\lambda = (1 - \lambda) R_{\text{ref}} + \lambda I$ stabilize inference across genetic architectures?

---

## Phase 1: Exact Verification & Computational Speedup (`Pure R` vs `Rcpp`)

- **Goal**: Guarantee zero bugs in the C++ Gibbs sampler and quantify the engineering speedup of `Rcpp`.
- **Checks** (`tests/test_gibbs_equivalence.R` & `scripts/02_benchmark_rcpp_speedup.R`):
  1. **Zero-LD analytical check** ($R = I_M$): Confirm Gibbs posterior means match exact conjugate univariate Bayesian mixture posterior means within Monte Carlo error.
  2. **Pure R vs. Rcpp numerical agreement**: Run both implementations on identical simulated block-LD GWAS data with the same random draws / seed and verify posterior mean $\hat{\beta}$ correlation $> 0.999$ and matched $h^2$ estimates.
  3. **Wall-clock speedup**: Measure elapsed time across $M \in \{200, 500, 1000, 2000\}$ SNPs and 2,000 MCMC iterations.

---

## Phase 2: Controlled Block-LD Cross-Ancestry Mismatch Grid

- **Simulation setup** (`R/simulate_gwas.R`, `scripts/03_ld_mismatch_grid.R`):
  - **Blocks**: $B = 10$ independent LD blocks of $50$ SNPs each ($M = 500$ SNPs), GWAS discovery sample $N_{\text{train}} = 5{,}000$, held-out test set $N_{\text{test}} = 2{,}000$.
  - **Genetic architecture**: True SNP heritability $h^2 = 0.40$; polygenicity $\pi_{\text{causal}} \in \{0.02, 0.10\}$ (sparse vs. polygenic).
  - **LD Mismatch mechanism**:
    - Discovery genotypes generated from AR(1) / block-structured covariance $\Sigma_{\text{GWAS}}$ with within-block decay $\rho_{\text{GWAS}} = 0.85$.
    - Reference panel $R_{\text{ref}}$ generated from a perturbed population covariance $\Sigma_{\text{ref}}$ (simulating EUR vs. EAS recombination hotspot shifts, different LD decay $\rho_{\text{ref}}$, and finite reference panel noise $N_{\text{ref}} \in \{500, 5000\}$) with mismatch intensity $\delta \in \{0.0, 0.25, 0.50, 0.75\}$.
  - **Regularization grid**: $\lambda \in \{0.00, 0.01, 0.05, 0.10, 0.20\}$.
- **Evaluation metrics** (`R/diagnostics.R`):
  - Out-of-sample prediction $R^2 = \mathrm{Cor}(y_{\text{test}}, \hat{y}_{\text{test}})^2$
  - Calibration slope from regressing $y_{\text{test}} \sim \hat{y}_{\text{test}}$ (ideal $= 1.0$)
  - MCMC divergence rate (proportion of chains hitting $\text{RSS} \le 0$ or effect explosion)
  - Split-chain Gelman–Rubin $\hat{R}$ and Effective Sample Size (ESS) on estimated $h^2_{\text{SNP}}$.

---

## Phase 3: Public 1000 Genomes (`chr22`, EUR vs. EAS) + `GCTB` / `SBayesRC` Validation

- **Data** (`scripts/04_1000g_gctb_pipeline.sh`):
  - Public 1000 Genomes Phase 3 `chr22` genotypes split into **EUR** ($N \approx 503$) and **EAS** ($N \approx 504$), QC-filtered via `PLINK2` (MAF $> 0.01$, HWE $> 10^{-6}$, biallelic SNPs).
  - Phenotypes simulated via `GCTA --simu-qt` ($h^2 = 0.4$, $50$ causal SNPs) on EUR or EAS, with GWAS summary stats computed by `PLINK2 --glm`.
- **Cross-ancestry stress test**:
  - Run our `Rcpp` SBayesR sampler AND official `SBayesRC` / `GCTB` under:
    1. Matched LD (`EAS GWAS + EAS LD` / `EUR GWAS + EUR LD`);
    2. Mismatched LD (`EAS GWAS + EUR LD`) with and without LD ridge shrinkage ($\lambda$).
  - Compare divergence frequency, runtime, and out-of-sample $R^2$.
