#!/usr/bin/env Rscript
#' Phase 2: Full Cross-Ancestry LD-Mismatch x Ridge Shrinkage Simulation Grid
#'
#' Automatically uses `Rcpp` C++ sampler if installed (recommended, ~30-60x faster),
#' otherwise falls back to pure-R sampler with a compact grid.

use_rcpp <- requireNamespace("Rcpp", quietly = TRUE)
source("R/simulate_gwas.R")
source("R/diagnostics.R")
source("R/plot_results.R")

if (use_rcpp) {
  message("Using compiled Rcpp C++ Gibbs sampler (src/sbayes_gibbs.cpp).")
  Rcpp::sourceCpp("src/sbayes_gibbs.cpp")
  run_sampler <- sbayes_gibbs_cpp
  delta_grid <- c(0.0, 0.25, 0.50, 0.75)
  lambda_grid <- c(0.0, 0.01, 0.05, 0.10, 0.20)
  n_reps <- 3L
  n_iter <- 1500L
  n_burnin <- 400L
  n_blocks <- 6L
  block_size <- 50L
} else {
  message("Rcpp not installed; falling back to pure-R sampler with compact grid.")
  source("src/sbayes_gibbs_pure.R")
  run_sampler <- sbayes_gibbs_pure_r
  delta_grid <- c(0.0, 0.50, 0.75)
  lambda_grid <- c(0.0, 0.05, 0.15)
  n_reps <- 1L
  n_iter <- 600L
  n_burnin <- 150L
  n_blocks <- 3L
  block_size <- 30L
}

gamma_vec <- c(0.0, 0.01, 0.1, 1.0)
rows <- list()

for (rep_id in seq_len(n_reps)) {
  for (delta in delta_grid) {
    sim <- simulate_ld_mismatch_gwas(
      n_train = 4000L, n_test = 1500L, n_ref = 400L,
      n_blocks = n_blocks, block_size = block_size,
      rho_gwas = 0.90, mismatch_delta = delta,
      h2 = 0.40, pi_causal = 0.05, seed = 1000L * rep_id + round(delta * 100)
    )
    R_input <- if (delta == 0.0) sim$R_gwas else sim$R_ref

    for (lam in lambda_grid) {
      set.seed(5000L + rep_id * 100L + round(lam * 1000))
      t0 <- proc.time()[["elapsed"]]
      res <- run_sampler(
        b_hat = sim$b_hat, R_ref = R_input,
        n_gwas = sim$params$n_train, yty = sim$params$n_train,
        gamma = gamma_vec, lambda = lam,
        n_iter = n_iter, n_burnin = n_burnin
      )
      elapsed <- proc.time()[["elapsed"]] - t0
      row <- summarize_run(res, sim, label = sprintf("delta=%.2f", delta), lambda = lam, runtime_sec = elapsed)
      row$rep <- rep_id
      row$mismatch_delta <- delta
      rows[[length(rows) + 1L]] <- row
    }
  }
}

grid_df <- do.call(rbind, rows)
dir.create("results", showWarnings = FALSE)
write.csv(grid_df, "results/ld_mismatch_grid_raw.csv", row.names = FALSE)

agg_df <- aggregate(
  cbind(r2_test, cal_slope, h2_est, diverged) ~ setting + mismatch_delta + lambda,
  data = grid_df,
  FUN = function(x) mean(x, na.rm = TRUE)
)
print(agg_df, row.names = FALSE)
write.csv(agg_df, "results/ld_mismatch_grid_summary.csv", row.names = FALSE)
plot_ld_mismatch_results(agg_df, out_pdf = "results/ld_mismatch_grid.pdf")
