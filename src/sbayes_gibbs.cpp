// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>
#include <limits>

using namespace Rcpp;

//' Summary-Statistics Bayesian Mixture Gibbs Sampler (SBayesR-style)
//'
//' Coordinate-wise Gibbs sampler for summary-statistics Bayesian linear mixed
//' regression with a K-component scale-mixture prior:
//'   beta_j ~ pi_1 * delta_0 + sum_{k=2}^K pi_k * N(0, gamma_k * sigma_b2)
//'
//' Uses O(M) incremental residual updates on q = N * b_hat - N * R_lambda * beta
//' and monitors implied residual sum of squares RSS = yty - beta' (N*b_hat + q)
//' to detect LD-mismatch MCMC divergence.
//'
//' @param b_hat NumericVector of length M: marginal standardized GWAS effects.
//' @param R_ref NumericMatrix (M x M): external LD correlation reference matrix.
//' @param n_gwas Integer: GWAS discovery sample size N.
//' @param yty Double: total phenotype sum of squares (default N for standardized y).
//' @param gamma NumericVector of length K: mixture variance multipliers (gamma[0] == 0).
//' @param lambda Double in [0, 1]: LD ridge shrinkage R_lambda = (1 - lambda) * R_ref + lambda * I.
//' @param n_iter Integer: total MCMC iterations.
//' @param n_burnin Integer: burn-in iterations discarded before averaging.
//' @param thin Integer: thinning interval for trace storage.
//' @param h2_init Double: initial SNP heritability guess in (0, 1).
//' @param alpha NumericVector of length K: Dirichlet prior pseudo-counts for pi.
//' @param nu_b Double: prior degrees of freedom for sigma_b2.
//' @param nu_e Double: prior degrees of freedom for sigma_e2.
//' @param beta_cap Double: divergence guard threshold on max |beta_j|.
//' @return List containing posterior mean beta, PIP, traces, runtime, and divergence flag.
// [[Rcpp::export]]
List sbayes_gibbs_cpp(
    NumericVector b_hat,
    NumericMatrix R_ref,
    int n_gwas,
    double yty,
    NumericVector gamma,
    double lambda = 0.0,
    int n_iter = 2000,
    int n_burnin = 500,
    int thin = 1,
    double h2_init = 0.3,
    NumericVector alpha = NumericVector::create(1.0, 1.0, 1.0, 1.0),
    double nu_b = 4.0,
    double nu_e = 4.0,
    double beta_cap = 5.0
) {
    const int M = b_hat.size();
    const int K = gamma.size();

    if (R_ref.nrow() != M || R_ref.ncol() != M) {
        stop("R_ref must be an M x M matrix matching length(b_hat).");
    }
    if (K < 2 || gamma[0] != 0.0) {
        stop("gamma must have length >= 2 with gamma[0] == 0 (null component).");
    }
    if (alpha.size() != K) {
        stop("length(alpha) must match length(gamma).");
    }
    if (lambda < 0.0 || lambda > 1.0) {
        stop("lambda must be in [0, 1].");
    }

    // Build regularized LD matrix R_lam = (1 - lambda) * R_ref + lambda * I
    // Stored column-major in a flat std::vector for cache-friendly O(M) column saxpy.
    std::vector<double> R_lam(static_cast<size_t>(M) * M);
    for (int j = 0; j < M; ++j) {
        for (int i = 0; i < M; ++i) {
            double val = (1.0 - lambda) * R_ref(i, j);
            if (i == j) val += lambda;
            R_lam[static_cast<size_t>(j) * M + i] = val;
        }
    }

    // Precompute N * b_hat and diagonal precision terms c_j = N * R_lam(j, j)
    const double N = static_cast<double>(n_gwas);
    std::vector<double> N_bhat(M);
    std::vector<double> c_diag(M);
    std::vector<double> q(M);
    for (int j = 0; j < M; ++j) {
        N_bhat[j] = N * b_hat[j];
        c_diag[j] = N * R_lam[static_cast<size_t>(j) * M + j];
        q[j] = N_bhat[j]; // Initially beta = 0 => q = N * b_hat
    }

    // Initialize parameters
    std::vector<double> beta(M, 0.0);
    std::vector<int> z(M, 0);
    std::vector<double> pi_mix(K, 0.0);
    pi_mix[0] = 0.90;
    for (int k = 1; k < K; ++k) {
        pi_mix[k] = 0.10 / static_cast<double>(K - 1);
    }

    double sigma_e2 = std::max(0.05, (1.0 - h2_init) * (yty / N));
    double expected_gamma = 0.0;
    for (int k = 1; k < K; ++k) expected_gamma += pi_mix[k] * gamma[k];
    double sigma_b2 = std::max(1e-6, (h2_init * (yty / N)) / std::max(1.0, M * expected_gamma));

    const double S_b2 = sigma_b2 * (nu_b - 2.0) / nu_b;
    const double S_e2 = sigma_e2 * (nu_e - 2.0) / nu_e;

    // Posterior accumulators
    std::vector<double> beta_sum(M, 0.0);
    std::vector<double> pip_sum(M, 0.0);
    int n_post = 0;

    // Traces (stored every `thin` iterations)
    const int n_trace = (n_iter + thin - 1) / thin;
    NumericVector h2_trace(n_trace, NA_REAL);
    NumericVector sigma_e2_trace(n_trace, NA_REAL);
    NumericVector sigma_b2_trace(n_trace, NA_REAL);
    NumericVector nnz_trace(n_trace, NA_REAL);
    NumericVector rss_trace(n_trace, NA_REAL);
    int trace_idx = 0;

    bool diverged = false;
    int diverged_iter = NA_INTEGER;

    // Scratch buffers
    std::vector<double> log_w(K);
    std::vector<double> post_mean(K);
    std::vector<double> post_var(K);
    std::vector<int> counts(K);

    // Main Gibbs loop
    for (int iter = 1; iter <= n_iter; ++iter) {
        std::fill(counts.begin(), counts.end(), 0);
        double max_abs_beta = 0.0;

        for (int j = 0; j < M; ++j) {
            const double b_old = beta[j];
            const double cj = c_diag[j];
            const double rj = q[j] + cj * b_old;
            const double inv_se2 = 1.0 / sigma_e2;

            // Component 0 (null)
            log_w[0] = std::log(std::max(pi_mix[0], 1e-300));
            post_mean[0] = 0.0;
            post_var[0] = 0.0;
            double max_lw = log_w[0];

            // Non-null components k = 1 .. K-1
            for (int k = 1; k < K; ++k) {
                const double vk = gamma[k] * sigma_b2;
                const double tau = cj * inv_se2 + 1.0 / vk;
                const double v_post = 1.0 / tau;
                const double m_post = v_post * (rj * inv_se2);
                const double lw = std::log(std::max(pi_mix[k], 1e-300))
                    - 0.5 * std::log(1.0 + cj * vk * inv_se2)
                    + 0.5 * (rj * m_post * inv_se2);
                post_mean[k] = m_post;
                post_var[k] = v_post;
                log_w[k] = lw;
                if (lw > max_lw) max_lw = lw;
            }

            // Softmax via log-sum-exp
            double sum_w = 0.0;
            for (int k = 0; k < K; ++k) {
                log_w[k] = std::exp(log_w[k] - max_lw);
                sum_w += log_w[k];
            }

            // Sample component z_j
            const double u = R::runif(0.0, 1.0) * sum_w;
            double cum = 0.0;
            int chosen = K - 1;
            for (int k = 0; k < K; ++k) {
                cum += log_w[k];
                if (u <= cum) {
                    chosen = k;
                    break;
                }
            }

            z[j] = chosen;
            counts[chosen] += 1;

            double b_new = 0.0;
            if (chosen > 0) {
                b_new = R::rnorm(post_mean[chosen], std::sqrt(post_var[chosen]));
            }

            const double delta = b_new - b_old;
            if (delta != 0.0) {
                beta[j] = b_new;
                const double scale = N * delta;
                const double* col_ptr = &R_lam[static_cast<size_t>(j) * M];
                for (int i = 0; i < M; ++i) {
                    q[i] -= scale * col_ptr[i];
                }
            }

            const double ab = std::fabs(b_new);
            if (ab > max_abs_beta) max_abs_beta = ab;
        }

        // Update mixing proportions pi ~ Dirichlet(alpha + counts)
        double g_sum = 0.0;
        for (int k = 0; k < K; ++k) {
            pi_mix[k] = R::rgamma(alpha[k] + static_cast<double>(counts[k]), 1.0);
            g_sum += pi_mix[k];
        }
        for (int k = 0; k < K; ++k) {
            pi_mix[k] /= g_sum;
        }

        // Update sigma_b2 ~ Scale-Inv-Chi2
        int m_nz = 0;
        double ssq_b = 0.0;
        for (int j = 0; j < M; ++j) {
            if (z[j] > 0) {
                m_nz += 1;
                ssq_b += (beta[j] * beta[j]) / gamma[z[j]];
            }
        }
        const double shape_b = 0.5 * (nu_b + static_cast<double>(m_nz));
        const double rate_b = 0.5 * (nu_b * S_b2 + ssq_b);
        sigma_b2 = 1.0 / R::rgamma(shape_b, 1.0 / rate_b);

        // Compute implied summary-stat RSS = y'y - beta'(N*b_hat + q)
        // Also compute genetic variance vg = beta'(N*R_lam*beta) / N = beta'(N*b_hat - q) / N
        double dot_b_nb_plus_q = 0.0;
        double dot_b_nb_minus_q = 0.0;
        for (int j = 0; j < M; ++j) {
            if (beta[j] != 0.0) {
                dot_b_nb_plus_q += beta[j] * (N_bhat[j] + q[j]);
                dot_b_nb_minus_q += beta[j] * (N_bhat[j] - q[j]);
            }
        }
        const double rss = yty - dot_b_nb_plus_q;
        const double vg = dot_b_nb_minus_q / N;

        // Check LD-mismatch divergence
        if (!std::isfinite(rss) || rss <= 0.0 || max_abs_beta > beta_cap) {
            if (!diverged) {
                diverged = true;
                diverged_iter = iter;
            }
            // Clamp RSS to prevent NaN propagation while recording divergence
            const double safe_rss = std::max(1e-3 * yty, std::isfinite(rss) ? rss : 1e-3 * yty);
            const double shape_e = 0.5 * (nu_e + N);
            const double rate_e = 0.5 * (nu_e * S_e2 + safe_rss);
            sigma_e2 = 1.0 / R::rgamma(shape_e, 1.0 / rate_e);
        } else {
            const double shape_e = 0.5 * (nu_e + N);
            const double rate_e = 0.5 * (nu_e * S_e2 + rss);
            sigma_e2 = 1.0 / R::rgamma(shape_e, 1.0 / rate_e);
        }

        // Accumulate posterior means after burn-in
        if (iter > n_burnin) {
            for (int j = 0; j < M; ++j) {
                beta_sum[j] += beta[j];
                if (z[j] > 0) pip_sum[j] += 1.0;
            }
            n_post += 1;
        }

        // Record thinned trace
        if ((iter - 1) % thin == 0 && trace_idx < n_trace) {
            const double h2_est = vg / (vg + sigma_e2);
            h2_trace[trace_idx] = h2_est;
            sigma_e2_trace[trace_idx] = sigma_e2;
            sigma_b2_trace[trace_idx] = sigma_b2;
            nnz_trace[trace_idx] = static_cast<double>(m_nz);
            rss_trace[trace_idx] = rss;
            trace_idx += 1;
        }
    }

    NumericVector beta_mean(M);
    NumericVector pip(M);
    const double denom = static_cast<double>(std::max(1, n_post));
    for (int j = 0; j < M; ++j) {
        beta_mean[j] = beta_sum[j] / denom;
        pip[j] = pip_sum[j] / denom;
    }

    return List::create(
        Named("beta_mean") = beta_mean,
        Named("pip") = pip,
        Named("pi_final") = wrap(pi_mix),
        Named("h2_trace") = h2_trace,
        Named("sigma_e2_trace") = sigma_e2_trace,
        Named("sigma_b2_trace") = sigma_b2_trace,
        Named("nnz_trace") = nnz_trace,
        Named("rss_trace") = rss_trace,
        Named("diverged") = diverged,
        Named("diverged_iter") = diverged_iter,
        Named("n_post") = n_post
    );
}
