#' Pure-R Reference Implementation of Summary-Statistics Bayesian Mixture Gibbs Sampler
#'
#' Mirrors `src/sbayes_gibbs.cpp` step-for-step for:
#'   1. Zero-dependency execution using base R only;
#'   2. Exact numerical verification against the Rcpp C++ implementation;
#'   3. Wall-clock speedup benchmarking (Pure R vs Rcpp).

sbayes_gibbs_pure_r <- function(
    b_hat,
    R_ref,
    n_gwas,
    yty = n_gwas,
    gamma = c(0.0, 0.01, 0.1, 1.0),
    lambda = 0.0,
    n_iter = 2000L,
    n_burnin = 500L,
    thin = 1L,
    h2_init = 0.3,
    alpha = rep(1.0, length(gamma)),
    nu_b = 4.0,
    nu_e = 4.0,
    beta_cap = 5.0
) {
  M <- length(b_hat)
  K <- length(gamma)
  stopifnot(nrow(R_ref) == M, ncol(R_ref) == M)
  stopifnot(K >= 2L, gamma[1] == 0.0, length(alpha) == K)
  stopifnot(lambda >= 0.0, lambda <= 1.0)

  # Regularized LD matrix: R_lam = (1 - lambda) * R_ref + lambda * I
  R_lam <- (1.0 - lambda) * R_ref
  diag(R_lam) <- diag(R_lam) + lambda

  N <- as.numeric(n_gwas)
  N_bhat <- N * b_hat
  c_diag <- N * diag(R_lam)
  q <- N_bhat

  beta <- numeric(M)
  z <- integer(M) # 1 = null, 2..K = non-null
  pi_mix <- c(0.90, rep(0.10 / (K - 1L), K - 1L))

  sigma_e2 <- max(0.05, (1.0 - h2_init) * (yty / N))
  expected_gamma <- sum(pi_mix[-1] * gamma[-1])
  sigma_b2 <- max(1e-6, (h2_init * (yty / N)) / max(1.0, M * expected_gamma))

  S_b2 <- sigma_b2 * (nu_b - 2.0) / nu_b
  S_e2 <- sigma_e2 * (nu_e - 2.0) / nu_e

  beta_sum <- numeric(M)
  pip_sum <- numeric(M)
  n_post <- 0L

  n_trace <- ceiling(n_iter / thin)
  h2_trace <- rep(NA_real_, n_trace)
  sigma_e2_trace <- rep(NA_real_, n_trace)
  sigma_b2_trace <- rep(NA_real_, n_trace)
  nnz_trace <- rep(NA_real_, n_trace)
  rss_trace <- rep(NA_real_, n_trace)
  trace_idx <- 1L

  diverged <- FALSE
  diverged_iter <- NA_integer_

  log_w <- numeric(K)
  post_mean <- numeric(K)
  post_var <- numeric(K)

  for (iter in seq_len(n_iter)) {
    counts <- integer(K)
    max_abs_beta <- 0.0
    inv_se2 <- 1.0 / sigma_e2
    log_pi <- log(pmax(pi_mix, 1e-300))

    for (j in seq_len(M)) {
      b_old <- beta[j]
      cj <- c_diag[j]
      rj <- q[j] + cj * b_old

      # Null component (k = 1)
      log_w[1] <- log_pi[1]
      post_mean[1] <- 0.0
      post_var[1] <- 0.0

      # Non-null components (k = 2..K)
      vk <- gamma[-1] * sigma_b2
      tau <- cj * inv_se2 + 1.0 / vk
      v_post <- 1.0 / tau
      m_post <- v_post * (rj * inv_se2)
      post_mean[-1] <- m_post
      post_var[-1] <- v_post
      log_w[-1] <- log_pi[-1] - 0.5 * log(1.0 + cj * vk * inv_se2) +
        0.5 * (rj * m_post * inv_se2)

      # Log-sum-exp softmax
      max_lw <- max(log_w)
      w <- exp(log_w - max_lw)
      probs <- w / sum(w)

      # Sample component z_j
      u <- runif(1.0)
      chosen <- which(cumsum(probs) >= u)[1]
      if (is.na(chosen)) chosen <- K

      z[j] <- chosen
      counts[chosen] <- counts[chosen] + 1L

      b_new <- if (chosen == 1L) 0.0 else rnorm(1L, post_mean[chosen], sqrt(post_var[chosen]))
      delta <- b_new - b_old
      if (delta != 0.0) {
        beta[j] <- b_new
        q <- q - (N * delta) * R_lam[, j]
      }
      ab <- abs(b_new)
      if (ab > max_abs_beta) max_abs_beta <- ab
    }

    # Update pi ~ Dirichlet(alpha + counts)
    g_draws <- rgamma(K, shape = alpha + counts, rate = 1.0)
    pi_mix <- g_draws / sum(g_draws)

    # Update sigma_b2 ~ Scale-Inv-Chi2
    nz_idx <- which(z > 1L)
    m_nz <- length(nz_idx)
    ssq_b <- if (m_nz > 0L) sum((beta[nz_idx]^2) / gamma[z[nz_idx]]) else 0.0
    shape_b <- 0.5 * (nu_b + m_nz)
    rate_b <- 0.5 * (nu_b * S_b2 + ssq_b)
    sigma_b2 <- 1.0 / rgamma(1L, shape = shape_b, rate = rate_b)

    # Implied RSS & genetic variance
    rss <- yty - sum(beta * (N_bhat + q))
    vg <- sum(beta * (N_bhat - q)) / N

    if (!is.finite(rss) || rss <= 0.0 || max_abs_beta > beta_cap) {
      if (!diverged) {
        diverged <- TRUE
        diverged_iter <- iter
      }
      safe_rss <- max(1e-3 * yty, if (is.finite(rss)) rss else 1e-3 * yty)
      sigma_e2 <- 1.0 / rgamma(1L, shape = 0.5 * (nu_e + N), rate = 0.5 * (nu_e * S_e2 + safe_rss))
    } else {
      sigma_e2 <- 1.0 / rgamma(1L, shape = 0.5 * (nu_e + N), rate = 0.5 * (nu_e * S_e2 + rss))
    }

    if (iter > n_burnin) {
      beta_sum <- beta_sum + beta
      pip_sum <- pip_sum + as.numeric(z > 1L)
      n_post <- n_post + 1L
    }

    if ((iter - 1L) %% thin == 0L && trace_idx <= n_trace) {
      h2_trace[trace_idx] <- vg / (vg + sigma_e2)
      sigma_e2_trace[trace_idx] <- sigma_e2
      sigma_b2_trace[trace_idx] <- sigma_b2
      nnz_trace[trace_idx] <- m_nz
      rss_trace[trace_idx] <- rss
      trace_idx <- trace_idx + 1L
    }
  }

  denom <- max(1L, n_post)
  list(
    beta_mean = beta_sum / denom,
    pip = pip_sum / denom,
    pi_final = pi_mix,
    h2_trace = h2_trace,
    sigma_e2_trace = sigma_e2_trace,
    sigma_b2_trace = sigma_b2_trace,
    nnz_trace = nnz_trace,
    rss_trace = rss_trace,
    diverged = diverged,
    diverged_iter = diverged_iter,
    n_post = n_post
  )
}
