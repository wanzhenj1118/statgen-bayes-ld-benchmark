# Mathematical Derivation: Summary-Statistics Bayesian Mixture Gibbs Sampler

This note derives the exact full-conditional distributions implemented in `src/sbayes_gibbs.cpp` and `src/sbayes_gibbs_pure.R`, following the summary-statistics Bayesian linear mixed model framework of **SBayesR** (Lloyd-Jones et al., 2019) and **SBayesRC** (Zheng et al., 2024).

---

## 1. Generative Model & Sufficient Statistics

Consider a standardized genotype matrix $X \in \mathbb{R}^{N \times M}$ (each column centered to mean $0$ and scaled to variance $1$) and a standardized quantitative phenotype $y \in \mathbb{R}^{N}$ ($\frac{1}{N} y^\top y = 1$):

$$y = X\beta + \varepsilon, \qquad \varepsilon \sim \mathcal{N}(0, \sigma_e^2 I_N).$$

The Gaussian log-likelihood depends on individual-level data $(X, y)$ **only through the sufficient statistics**:

$$X^\top X, \qquad X^\top y, \qquad y^\top y.$$

In summary-statistics settings, we are given:
- Marginal OLS effect estimates $\hat{b}_j = \frac{1}{N} x_j^\top y$, so $X^\top y = N \hat{b}$;
- An external LD correlation matrix $R_{\text{ref}} \in \mathbb{R}^{M \times M}$ estimated from a reference panel, so we approximate $X^\top X \approx N R_\lambda$, where the ridge-regularized LD matrix is:

$$R_\lambda = (1 - \lambda) R_{\text{ref}} + \lambda I_M, \qquad \lambda \in [0, 1].$$

Notice that $\mathrm{diag}(R_\lambda) = \mathbf{1}_M$ for every $\lambda \in [0, 1]$, and whenever $\lambda > 0$ and $R_{\text{ref}} \succeq 0$, $R_\lambda$ is strictly positive definite with minimum eigenvalue $\ge \lambda$.

---

## 2. Prior Specification (SBayesR Scale-Mixture Prior)

Each SNP effect $\beta_j$ ($j = 1, \dots, M$) is assigned a $K$-component scale-mixture prior with a point mass at zero ($k = 1$, $\gamma_1 = 0$):

$$\beta_j \mid \pi, \sigma_\beta^2 \sim \pi_1 \delta_0(\beta_j) + \sum_{k=2}^{K} \pi_k \, \mathcal{N}\!\left(0, \, \gamma_k \sigma_\beta^2\right).$$

Standard choices:
- **2-component Spike-and-Slab**: $\gamma = (0, 1.0)$;
- **4-component SBayesR**: $\gamma = (0, 0.01, 0.1, 1.0)$.

Introduce latent component indicators $z_j \in \{1, \dots, K\}$ with $\mathbb{P}(z_j = k \mid \pi) = \pi_k$, and conjugate hyperpriors:

$$\pi \sim \mathrm{Dirichlet}(\alpha_1, \dots, \alpha_K), \qquad \sigma_\beta^2 \sim \text{Scale-Inv-}\chi^2(\nu_\beta, S_\beta^2), \qquad \sigma_e^2 \sim \text{Scale-Inv-}\chi^2(\nu_e, S_e^2).$$

---

## 3. Coordinate-Wise Full Conditionals for $(\beta_j, z_j)$

Hold $\beta_{-j}$ fixed and define the partial right-hand side for SNP $j$:

$$r_j = N \hat{b}_j - N \sum_{l \neq j} R_{\lambda, jl} \beta_l = N\hat{b}_j - N (R_\lambda \beta)_j + c_j \beta_j, \qquad c_j = N R_{\lambda, jj}.$$

Up to constants independent of $\beta_j$, the likelihood contribution of $\beta_j$ is:

$$p(y \mid \beta_j, \beta_{-j}, \sigma_e^2) \propto \exp\!\left(-\frac{1}{2\sigma_e^2}\left(c_j \beta_j^2 - 2 r_j \beta_j\right)\right).$$

### 3.1 Conditional Posterior of $\beta_j \mid z_j = k$

- **Null component ($k = 1$, $\gamma_1 = 0$)**: $\beta_j = 0$ deterministically.
- **Non-null component ($k \ge 2$, prior variance $v_k = \gamma_k \sigma_\beta^2$)**:
  Completing the square gives $\beta_j \mid z_j = k, \beta_{-j}, \sigma_\beta^2, \sigma_e^2 \sim \mathcal{N}(\tilde{\mu}_{jk}, \tilde{v}_{jk})$, where:

  $$\tau_{jk} = \frac{c_j}{\sigma_e^2} + \frac{1}{v_k}, \qquad \tilde{v}_{jk} = \tau_{jk}^{-1}, \qquad \tilde{\mu}_{jk} = \tilde{v}_{jk} \frac{r_j}{\sigma_e^2} = \frac{r_j}{c_j + \sigma_e^2 / v_k}.$$

### 3.2 Exact Marginal Component Probabilities (Collapsed $z_j$ Update)

Integrating out $\beta_j$ analytically avoids slow mixing between $\beta_j = 0$ and $\beta_j \neq 0$:

$$\log w_{j1} = \log \pi_1,$$

$$\log w_{jk} = \log \pi_k - \frac{1}{2} \log\!\left(1 + \frac{c_j v_k}{\sigma_e^2}\right) + \frac{1}{2} \frac{r_j \, \tilde{\mu}_{jk}}{\sigma_e^2}, \qquad k = 2, \dots, K.$$

We sample $z_j \sim \mathrm{Categorical}(\mathrm{softmax}(\log w_{j,\cdot}))$ using the log-sum-exp trick for numerical stability, then draw $\beta_j^{\text{new}}$ from the selected component.

### 3.3 $O(M)$ Incremental Residual Maintenance

Maintain the residual vector $q = N\hat{b} - N R_\lambda \beta \in \mathbb{R}^M$:
1. Before updating SNP $j$: $r_j = q_j + c_j \beta_j^{\text{old}}$.
2. After sampling $\beta_j^{\text{new}}$, let $\Delta_j = \beta_j^{\text{new}} - \beta_j^{\text{old}}$.
3. **Only if $\Delta_j \neq 0$**, update $q \leftarrow q - N \Delta_j \, R_{\lambda, \cdot j}$ in $O(M)$.

Because most SNPs stay at $\beta_j = 0$ in sparse/oligogenic iterations, skipping unchanged zero SNPs yields a dramatic speedup in `C++`.

---

## 4. Hyperparameter Updates & LD-Mismatch Divergence Criterion

1. **Mixing proportions $\pi$**: Let $m_k = \sum_{j=1}^M \mathbb{I}(z_j = k)$. Draw $g_k \sim \mathrm{Gamma}(\alpha_k + m_k, 1)$ and set $\pi_k = g_k / \sum_l g_l$.
2. **Genetic variance component $\sigma_\beta^2$**: Let $m_{\text{nz}} = \sum_{k=2}^K m_k$. Draw:
   $$\sigma_\beta^2 \sim \text{Inv-Gamma}\!\left(\frac{\nu_\beta + m_{\text{nz}}}{2}, \, \frac{\nu_\beta S_\beta^2 + \sum_{j: z_j > 1} \beta_j^2 / \gamma_{z_j}}{2}\right).$$
3. **Residual variance $\sigma_e^2$ and LD-Mismatch Instability**:
   Using $q = N\hat{b} - N R_\lambda \beta$, the summary-statistics implied residual sum of squares is:

   $$\text{RSS} = y^\top y - 2 \beta^\top (N\hat{b}) + \beta^\top (N R_\lambda \beta) = y^\top y - \beta^\top (N\hat{b} + q).$$

   When $R_{\text{ref}}$ matches $R_{\text{GWAS}}$, $\text{RSS} \ge 0$ holds identically. Under **cross-ancestry LD mismatch** ($R_{\text{ref}} \neq R_{\text{GWAS}}$), $\hat{b}$ can align with small eigenvalues of $R_{\text{ref}}$, causing $\beta^\top (N\hat{b} + q) > y^\top y$ ($\text{RSS} \le 0$) and runaway effect-size explosion ($\|\beta\|_2 \to \infty$). Our sampler explicitly records `diverged = TRUE` when $\text{RSS} \le 0$ or $\max_j |\beta_j| > B_{\max}$, quantifying how ridge shrinkage $\lambda$ restores stability and prediction accuracy.
