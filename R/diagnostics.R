#' Evaluation Metrics & MCMC Convergence Diagnostics

#' Evaluate out-of-sample PRS accuracy and calibration
evaluate_prs <- function(X_test, y_test, beta_hat) {
  y_hat <- as.vector(X_test %*% beta_hat)
  if (any(!is.finite(y_hat)) || sd(y_hat) < 1e-12) {
    return(list(r2 = 0.0, cal_slope = NA_real_, mse = mean((y_test - mean(y_test))^2)))
  }
  r2 <- cor(y_test, y_hat)^2
  fit <- lm(y_test ~ y_hat)
  cal_slope <- unname(coef(fit)[2])
  mse <- mean((y_test - y_hat)^2)
  list(r2 = r2, cal_slope = cal_slope, mse = mse)
}

#' Compute simple split-chain Gelman-Rubin R-hat from a single post-burnin trace
split_rhat <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 20L) return(NA_real_)
  half <- floor(n / 2L)
  c1 <- x[seq_len(half)]
  c2 <- x[(half + 1L):(2L * half)]
  m1 <- mean(c1); m2 <- mean(c2)
  v1 <- var(c1);  v2 <- var(c2)
  W <- 0.5 * (v1 + v2)
  if (!is.finite(W) || W < 1e-15) return(1.0)
  B <- half * ((m1 - m2)^2) / 2.0
  var_hat <- ((half - 1.0) / half) * W + (1.0 / half) * B
  sqrt(var_hat / W)
}

#' Estimate Effective Sample Size (ESS) via initial positive autocorrelation sequence
compute_ess <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 20L || sd(x) < 1e-12) return(NA_real_)
  max_lag <- min(floor(n / 4L), 100L)
  ac <- acf(x, lag.max = max_lag, plot = FALSE)$acf[-1]
  # Sum positive autocorrelations until first negative lag (Geyer's initial positive sequence proxy)
  neg_pos <- which(ac <= 0)
  k_end <- if (length(neg_pos) > 0L) neg_pos[1] - 1L else length(ac)
  tau_int <- if (k_end >= 1L) 1.0 + 2.0 * sum(ac[seq_len(k_end)]) else 1.0
  n / max(1.0, tau_int)
}

#' Summarize a sampler run into a single tidy one-row data.frame
summarize_run <- function(res, sim, label, lambda, runtime_sec) {
  ev <- evaluate_prs(sim$X_test, sim$y_test, res$beta_mean)
  n_tr <- length(res$h2_trace)
  burn_idx <- floor(n_tr * 0.25)
  h2_post <- res$h2_trace[(burn_idx + 1L):n_tr]
  data.frame(
    setting = label,
    lambda = lambda,
    frob_mismatch = round(sim$frob_mismatch, 3),
    r2_test = round(ev$r2, 4),
    cal_slope = round(ev$cal_slope, 3),
    h2_est = round(mean(h2_post, na.rm = TRUE), 3),
    rhat_h2 = round(split_rhat(h2_post), 3),
    ess_h2 = round(compute_ess(h2_post), 1),
    diverged = res$diverged,
    diverged_iter = res$diverged_iter,
    runtime_sec = round(runtime_sec, 3),
    stringsAsFactors = FALSE
  )
}
