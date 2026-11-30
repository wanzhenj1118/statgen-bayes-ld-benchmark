#' Block-LD Genotype & Cross-Ancestry LD-Mismatch GWAS Simulator
#'
#' Generates:
#'   1. Block-diagonal LD correlation matrices for a GWAS cohort (e.g., EAS) and
#'      a mismatched external reference panel (e.g., EUR with shifted LD decay,
#'      recombination breakpoints, and finite reference panel sampling noise).
#'   2. True sparse/polygenic SNP effects under a normal scale-mixture prior.
#'   3. Standardized training & test genotypes, quantitative phenotypes, and
#'      exact marginal GWAS summary statistics b_hat = (1 / N) * X' y.

#' Build an AR(1) correlation block of size `p` with autocorrelation `rho`
make_ar1_block <- function(p, rho) {
  idx <- seq_len(p)
  rho^abs(outer(idx, idx, "-"))
}

#' Build a perturbed "other-ancestry" LD block capturing:
#'   - Different LD decay rate (rho_ref != rho_gwas)
#'   - Local recombination hotspot shift (split sub-block correlation attenuation)
#'   - Smooth interpolation by mismatch severity `delta` in [0, 1]
make_mismatched_block <- function(p, rho_gwas = 0.88, delta = 0.5) {
  Sigma_gwas <- make_ar1_block(p, rho_gwas)
  if (delta <= 0) return(Sigma_gwas)

  # Construct an alternate ancestry LD block with shifted decay + recombination hotspot
  rho_alt <- max(0.25, rho_gwas - 0.35 * delta)
  Sigma_alt <- make_ar1_block(p, rho_alt)

  # Introduce a recombination hotspot near the midpoint of the block
  cut_pt <- floor(p / 2)
  idx1 <- seq_len(cut_pt)
  idx2 <- seq.int(cut_pt + 1L, p)
  Sigma_alt[idx1, idx2] <- Sigma_alt[idx1, idx2] * (1.0 - 0.85 * delta)
  Sigma_alt[idx2, idx1] <- t(Sigma_alt[idx1, idx2])

  # Add mild random positive-definite correlation perturbation across SNPs
  # (mimicking ancestry-specific allele frequency & haplotype drift)
  Sigma_mix <- (1.0 - delta) * Sigma_gwas + delta * Sigma_alt
  # Ensure exact symmetry & unit diagonal
  Sigma_mix <- 0.5 * (Sigma_mix + t(Sigma_mix))
  diag(Sigma_mix) <- 1.0
  Sigma_mix
}

#' Draw standardized genotypes X (N x M) from block-diagonal correlation list
sample_block_genotypes <- function(n, block_list) {
  M <- sum(vapply(block_list, nrow, integer(1)))
  X <- matrix(0.0, nrow = n, ncol = M)
  offset <- 0L
  for (S in block_list) {
    p <- nrow(S)
    L <- chol(S) # upper triangular: t(L) %*% L == S
    Z <- matrix(rnorm(n * p), nrow = n, ncol = p) %*% L
    # Standardize each column to mean 0, variance 1 (sample divisor N)
    Z <- scale(Z, center = TRUE, scale = FALSE)
    sd_col <- sqrt(colMeans(Z^2))
    Z <- sweep(Z, 2L, sd_col, "/")
    X[, (offset + 1L):(offset + p)] <- Z
    offset <- offset + p
  }
  X
}

#' Assemble a dense M x M block-diagonal matrix from a list of square blocks
assemble_block_diag <- function(block_list) {
  M <- sum(vapply(block_list, nrow, integer(1)))
  R <- matrix(0.0, nrow = M, ncol = M)
  offset <- 0L
  for (S in block_list) {
    p <- nrow(S)
    idx <- (offset + 1L):(offset + p)
    R[idx, idx] <- S
    offset <- offset + p
  }
  R
}

#' Full GWAS + LD-Mismatch Simulation Wrapper
#'
#' @param n_train Integer: GWAS discovery sample size.
#' @param n_test Integer: held-out test sample size for PRS evaluation.
#' @param n_ref Integer: reference panel sample size (set Inf to use population Sigma_ref).
#' @param n_blocks Integer: number of independent LD blocks.
#' @param block_size Integer: SNPs per block (M = n_blocks * block_size).
#' @param rho_gwas Double: within-block AR(1) LD correlation in GWAS cohort.
#' @param mismatch_delta Double in [0, 1]: cross-ancestry LD mismatch severity.
#' @param h2 Double: true SNP heritability.
#' @param pi_causal Double: proportion of causal SNPs.
#' @param seed Integer: random seed for reproducibility.
simulate_ld_mismatch_gwas <- function(
    n_train = 2500L,
    n_test = 1000L,
    n_ref = 500L,
    n_blocks = 4L,
    block_size = 40L,
    rho_gwas = 0.90,
    mismatch_delta = 0.60,
    h2 = 0.40,
    pi_causal = 0.05,
    seed = 42L
) {
  set.seed(seed)
  M <- n_blocks * block_size

  blocks_gwas <- lapply(seq_len(n_blocks), function(b) make_ar1_block(block_size, rho_gwas))
  blocks_ref <- lapply(seq_len(n_blocks), function(b) make_mismatched_block(block_size, rho_gwas, mismatch_delta))

  # Generate discovery & test cohorts from the true GWAS population LD
  X_train <- sample_block_genotypes(n_train, blocks_gwas)
  X_test <- sample_block_genotypes(n_test, blocks_gwas)

  # Simulate true causal SNP effects
  n_causal <- max(1L, round(M * pi_causal))
  causal_idx <- sort(sample.int(M, n_causal))
  beta_true <- numeric(M)
  beta_true[causal_idx] <- rnorm(n_causal, mean = 0, sd = 1)

  # Scale genetic values to match exact target heritability h2
  g_train <- as.vector(X_train %*% beta_true)
  scale_g <- sqrt(h2 / var(g_train))
  beta_true <- beta_true * scale_g
  g_train <- g_train * scale_g
  g_test <- as.vector(X_test %*% beta_true)

  y_train <- g_train + rnorm(n_train, 0, sqrt(1.0 - h2))
  y_test <- g_test + rnorm(n_test, 0, sqrt(1.0 - h2))

  # Standardize training phenotype so (1/N) y'y == 1
  y_train <- y_train - mean(y_train)
  y_train <- y_train / sqrt(mean(y_train^2))

  # Marginal GWAS summary statistics
  b_hat <- as.vector(crossprod(X_train, y_train)) / n_train

  # In-sample GWAS LD matrix (oracle / matched reference)
  R_gwas <- crossprod(X_train) / n_train
  diag(R_gwas) <- 1.0

  # External reference LD matrix (mismatched ancestry + finite reference panel noise)
  if (is.finite(n_ref)) {
    X_ref <- sample_block_genotypes(n_ref, blocks_ref)
    R_ref <- crossprod(X_ref) / n_ref
    diag(R_ref) <- 1.0
  } else {
    R_ref <- assemble_block_diag(blocks_ref)
  }

  # Quantify LD mismatch via relative Frobenius norm ||R_ref - R_gwas||_F / ||R_gwas||_F
  frob_mismatch <- sqrt(sum((R_ref - R_gwas)^2)) / sqrt(sum(R_gwas^2))

  list(
    X_train = X_train,
    y_train = y_train,
    X_test = X_test,
    y_test = y_test,
    b_hat = b_hat,
    beta_true = beta_true,
    causal_idx = causal_idx,
    R_gwas = R_gwas,
    R_ref = R_ref,
    frob_mismatch = frob_mismatch,
    params = list(
      n_train = n_train, n_test = n_test, n_ref = n_ref,
      M = M, h2 = h2, pi_causal = pi_causal,
      rho_gwas = rho_gwas, mismatch_delta = mismatch_delta, seed = seed
    )
  )
}
