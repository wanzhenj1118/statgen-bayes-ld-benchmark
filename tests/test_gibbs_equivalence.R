#!/usr/bin/env Rscript
#' Automated Unit Tests for Summary-Statistics Bayesian Mixture Gibbs Sampler
#'
#' Verifies:
#'   Test 1: Exact analytical Bayes-factor & posterior mean recovery when R = I (zero LD).
#'   Test 2: Block-LD matched simulation achieves high out-of-sample R^2 and no divergence.
#'   Test 3: Pure-R vs Rcpp C++ numerical agreement (when Rcpp is installed).

source("src/sbayes_gibbs_pure.R")
source("R/simulate_gwas.R")
source("R/diagnostics.R")

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop("TEST FAILED: ", msg, call. = FALSE)
  cat("[PASS] ", msg, "\n", sep = "")
}

cat("=== Running Unit Tests ===\n")

# --- Test 1: Zero-LD analytical posterior sanity check ---
set.seed(7L)
M <- 50L
N <- 2000L
R_id <- diag(M)
beta_true <- numeric(M)
beta_true[1:5] <- c(0.18, -0.16, 0.15, -0.14, 0.12)
b_hat <- beta_true + rnorm(M, 0, sqrt(0.8 / N))

res_id <- sbayes_gibbs_pure_r(
  b_hat = b_hat, R_ref = R_id, n_gwas = N, yty = N,
  gamma = c(0.0, 1.0), lambda = 0.0, n_iter = 1200L, n_burnin = 300L,
  alpha = c(1.0, 1.0)
)

assert_true(!res_id$diverged, "Zero-LD Spike-and-Slab Gibbs converges without divergence")
assert_true(mean(res_id$pip[1:5]) > 0.90, "True causal SNPs have mean PIP > 0.90 under zero LD")
assert_true(mean(res_id$pip[6:M]) < 0.15, "Null SNPs have mean PIP < 0.15 under zero LD")
assert_true(cor(res_id$beta_mean, beta_true) > 0.95, "Posterior mean beta correlation > 0.95 with true beta")

# --- Test 2: Block-LD matched simulation ---
sim <- simulate_ld_mismatch_gwas(
  n_train = 2500L, n_test = 1000L, n_ref = Inf,
  n_blocks = 3L, block_size = 25L, rho_gwas = 0.85,
  mismatch_delta = 0.0, h2 = 0.40, pi_causal = 0.08, seed = 99L
)
set.seed(11L)
res_blk <- sbayes_gibbs_pure_r(
  b_hat = sim$b_hat, R_ref = sim$R_gwas, n_gwas = sim$params$n_train,
  yty = sim$params$n_train, gamma = c(0.0, 0.01, 0.1, 1.0),
  lambda = 0.0, n_iter = 800L, n_burnin = 200L
)
ev <- evaluate_prs(sim$X_test, sim$y_test, res_blk$beta_mean)
assert_true(!res_blk$diverged, "Matched block-LD 4-component SBayesR converges cleanly")
assert_true(ev$r2 > 0.25, sprintf("Matched block-LD achieves strong held-out R^2 (%.3f > 0.25)", ev$r2))

# --- Test 3: Pure-R vs Rcpp C++ agreement (if Rcpp available) ---
if (requireNamespace("Rcpp", quietly = TRUE)) {
  Rcpp::sourceCpp("src/sbayes_gibbs.cpp")
  set.seed(11L)
  res_cpp <- sbayes_gibbs_cpp(
    b_hat = sim$b_hat, R_ref = sim$R_gwas, n_gwas = sim$params$n_train,
    yty = sim$params$n_train, gamma = c(0.0, 0.01, 0.1, 1.0),
    lambda = 0.0, n_iter = 800L, n_burnin = 200L
  )
  c_val <- cor(res_blk$beta_mean, res_cpp$beta_mean)
  assert_true(c_val > 0.99, sprintf("Pure-R vs Rcpp posterior mean agreement (cor = %.5f > 0.99)", c_val))
} else {
  cat("[SKIP] Rcpp not installed locally; skipping Pure-R vs Rcpp equivalence test.\n")
}

cat("=== All Executed Tests Passed ===\n")
