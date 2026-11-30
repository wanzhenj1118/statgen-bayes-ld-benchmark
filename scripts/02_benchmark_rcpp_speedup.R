#!/usr/bin/env Rscript
#' Phase 1: Pure R vs Rcpp C++ Exact Agreement & Speedup Benchmark
#'
#' Requires `Rcpp` (`Rscript scripts/00_install_deps.R`).

if (!requireNamespace("Rcpp", quietly = TRUE)) {
  stop("Package 'Rcpp' is required. Run: Rscript scripts/00_install_deps.R")
}

source("src/sbayes_gibbs_pure.R")
source("R/simulate_gwas.R")
source("R/diagnostics.R")
Rcpp::sourceCpp("src/sbayes_gibbs.cpp")

cat("=== Pure R vs Rcpp C++ Speedup & Equivalence Benchmark ===\n")

snp_grid <- c(100L, 250L, 500L)
n_iter <- 1000L
n_burnin <- 300L
gamma_vec <- c(0.0, 0.01, 0.1, 1.0)

results <- list()
for (M in snp_grid) {
  sim <- simulate_ld_mismatch_gwas(
    n_train = 3000L, n_test = 1000L, n_ref = 1000L,
    n_blocks = max(2L, M %/% 50L), block_size = 50L,
    mismatch_delta = 0.0, h2 = 0.40, pi_causal = 0.05, seed = 42L + M
  )

  set.seed(123L)
  t0 <- proc.time()[["elapsed"]]
  res_r <- sbayes_gibbs_pure_r(
    sim$b_hat, sim$R_gwas, sim$params$n_train, sim$params$n_train,
    gamma = gamma_vec, lambda = 0.01, n_iter = n_iter, n_burnin = n_burnin
  )
  t_r <- proc.time()[["elapsed"]] - t0

  set.seed(123L)
  t0 <- proc.time()[["elapsed"]]
  res_cpp <- sbayes_gibbs_cpp(
    sim$b_hat, sim$R_gwas, sim$params$n_train, sim$params$n_train,
    gamma = gamma_vec, lambda = 0.01, n_iter = n_iter, n_burnin = n_burnin
  )
  t_cpp <- proc.time()[["elapsed"]] - t0

  beta_cor <- cor(res_r$beta_mean, res_cpp$beta_mean)
  ev_r <- evaluate_prs(sim$X_test, sim$y_test, res_r$beta_mean)
  ev_cpp <- evaluate_prs(sim$X_test, sim$y_test, res_cpp$beta_mean)

  results[[length(results) + 1L]] <- data.frame(
    M_snps = ncol(sim$X_train),
    n_iter = n_iter,
    time_pure_r_sec = round(t_r, 3),
    time_rcpp_sec = round(t_cpp, 3),
    speedup_x = round(t_r / max(t_cpp, 1e-6), 1),
    beta_mean_cor = round(beta_cor, 5),
    r2_pure_r = round(ev_r$r2, 4),
    r2_rcpp = round(ev_cpp$r2, 4)
  )
}

bench_df <- do.call(rbind, results)
print(bench_df, row.names = FALSE)
dir.create("results", showWarnings = FALSE)
write.csv(bench_df, "results/rcpp_speedup_benchmark.csv", row.names = FALSE)
cat("\nSaved results/rcpp_speedup_benchmark.csv\n")
