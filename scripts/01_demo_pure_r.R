#!/usr/bin/env Rscript
#' Phase 1 / Quickstart Demo (Zero External Dependencies — Runs in Base R!)
#'
#' Demonstrates:
#'   1. Matched-LD SBayesR Gibbs inference recovers true heritability & high test R^2.
#'   2. Cross-ancestry LD mismatch with lambda = 0 causes MCMC instability / R^2 drop.
#'   3. Ridge LD regularization R_lambda = (1 - lambda) * R_ref + lambda * I
#'      stabilizes the sampler and recovers out-of-sample accuracy & calibration.

source("src/sbayes_gibbs_pure.R")
source("R/simulate_gwas.R")
source("R/diagnostics.R")
source("R/plot_results.R")

cat("=== statgen-bayes-ld-benchmark: Quickstart Pure-R Demo ===\n")

sim <- simulate_ld_mismatch_gwas(
  n_train = 3000L,
  n_test = 1500L,
  n_ref = 300L,
  n_blocks = 4L,
  block_size = 30L,
  rho_gwas = 0.92,
  mismatch_delta = 0.70,
  h2 = 0.40,
  pi_causal = 0.08,
  seed = 2027L
)

cat(sprintf(
  "Simulated GWAS: N_train=%d, N_test=%d, M=%d SNPs, n_causal=%d, true h2=%.2f\n",
  sim$params$n_train, sim$params$n_test, sim$params$M,
  length(sim$causal_idx), sim$params$h2
))
cat(sprintf("Relative Frobenius LD mismatch ||R_ref - R_gwas||_F / ||R_gwas||_F = %.3f\n\n", sim$frob_mismatch))

gamma_sbayesr <- c(0.0, 0.01, 0.1, 1.0)
n_iter <- 800L
n_burnin <- 200L

run_case <- function(R_mat, label, lambda, seed = 101L) {
  set.seed(seed)
  t0 <- proc.time()[["elapsed"]]
  res <- sbayes_gibbs_pure_r(
    b_hat = sim$b_hat,
    R_ref = R_mat,
    n_gwas = sim$params$n_train,
    yty = sim$params$n_train,
    gamma = gamma_sbayesr,
    lambda = lambda,
    n_iter = n_iter,
    n_burnin = n_burnin
  )
  elapsed <- proc.time()[["elapsed"]] - t0
  summarize_run(res, sim, label = label, lambda = lambda, runtime_sec = elapsed)
}

rows <- list(
  run_case(sim$R_gwas, "Matched_LD",     lambda = 0.00, seed = 101L),
  run_case(sim$R_ref,  "Mismatched_LD",  lambda = 0.00, seed = 102L),
  run_case(sim$R_ref,  "Mismatched_LD",  lambda = 0.05, seed = 103L),
  run_case(sim$R_ref,  "Mismatched_LD",  lambda = 0.10, seed = 104L),
  run_case(sim$R_ref,  "Mismatched_LD",  lambda = 0.20, seed = 105L)
)

summary_df <- do.call(rbind, rows)
print(summary_df, row.names = FALSE)

dir.create("results", showWarnings = FALSE)
write.csv(summary_df, "results/demo_ld_mismatch_summary.csv", row.names = FALSE)
plot_ld_mismatch_results(summary_df, out_pdf = "results/demo_ld_mismatch.pdf")
cat("\nSaved summary table to results/demo_ld_mismatch_summary.csv\n")
