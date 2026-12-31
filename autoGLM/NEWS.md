# autoGLM 0.2.0

* **Package renamed to `autoGLM` with unified `autoreg()` dispatcher, base S3 class `"autoreg"`, and subsumed `autoglm()` / `autoreg_holdout()`:**
  Added unified S3 generic `autoreg()` plus discoverable task-specific wrappers
  `autoglm()`, `autoglmm()`, `autopglmm()`, `autogls()`, `autopgls()`,
  `autogee()`, and `autopgee()` (*Generalised linear [mixed] / GLS / GEE model
  with automatic feature selection*). Subsumed the former `gselect()` and
  `gselect_formula()` entry points directly into `autoglm()` and `autoreg()`
  (internal engine `.autoreg_core()` with identical zero-overhead speed across
  dense GLMs, sparse deconvolution, 10x single-cell inputs, and 2-bit PLINK
  `.bed` GWAS) and renamed `gselect_holdout()` to `autoreg_holdout()`. All
  model fits inherit from unified S3 base class `"autoreg"`, default to
  `ic = "prediction"` (or pass `ic = "none"` / `select = FALSE` for ultra-fast
  unpenalised fits), and accept both standard R formulas (`y ~ x1 * x2 + (1|g)`)
  and zero-formula-overhead dense/sparse/PLINK matrix inputs.
* **Zero-copy OpenMP active-set splicing (`src/active_solver.cpp`) & fast non-Gaussian auto-exact dispatch:**
  Eliminated intermediate $n \times d$ copies inside EDF IRLS refits, added
  warm-started deterministic OpenMP batch evaluation across splicing candidates,
  and limited automatic non-Gaussian exhaustive enumeration to $n \le 2{,}000$
  (preserving exact Gaussian Gram enumeration at any $n$), delivering 6–43×
  speedups for large-$n$ non-Gaussian $L_0$ selection.
* **Zero-formula-overhead C++17 OpenMP GLM & GLMM kernels (`autoglm_fit()`, `autoglmm_fit()`):**
  * **GLM engine (`src/fast_glm.cpp`):** L1/L2 cache-tiled OpenMP upper-triangle
    cross-product (`dsyrk`), single-shot Gaussian OLS fast path, equilibrated
    LAPACK Cholesky with pivoted $LDL^\top$ fallback, Marschner step-halving,
    and Firth/Jeffreys separation guard (`separation_guard = TRUE`). Strict
    apples-to-apples at 8 threads, `autoglm_fit(..., ic = "none")` beats
    8-thread `fastglmPure(LLT)` by **2–3×** and `fastglmPure(QR)` by **9–42×**
    while matching coefficients to $\le 3.9 \times 10^{-8}$.
  * **GLMM & PGLMM engine (`src/fast_glmm.cpp`):** Supports random intercepts
    `(1|g)`, correlated random slopes `(1+x|g)`, nested `(1|a/b)`, crossed
    `(1|a) + (1|b)` (exact OpenMP Block-Schur + matrix-free OpenMP Block-Jacobi
    PCG with Hutchinson REML trace), phylogenetic/pedigree kernels `K`
    (`autopglmm()`), 1-D exact Laplace polish, and 9-point adaptive
    Gauss–Hermite quadrature (`nAGQ = 9`). With `ic = "none"`, beats 8-thread
    `turboglmm` by **1.4–3.8×** (and `turboglmm` default `solver = "auto"` by
    **55×** on 100k $3{,}000 \times 3{,}000$ crossed designs), `glmmTMB` by
    **135–2,315×**, and `lme4` by **44–1,438×**. With `ic = "support"`, recovers
    **$F_1 = 1.000$ and 100% True-Zero Specificity** across all 11 sparse-truth
    GLM/GLMM regimes while still outpacing dense `glmmTMB`/`lme4` by **9–231×**.
  * **Mass-univariate multi-outcome screening & sparse formula support:**
    `autoglm_many()` and `autoglmm_many()` parse formulas once outside the
    outcome loop, accept direct matrix inputs, and slice sparse
    `Matrix::dgCMatrix` outcomes column-by-column without ever densifying
    large omics count matrices. Formula wrappers also support
    `sparse = TRUE` / `"auto"` via `Matrix::sparse.model.matrix()` and sparse
    `dgCMatrix` outcomes on the LHS (`Y_sp ~ x1 + x2`).
* **Clean family names (19 outcome families) & distributional models:**
  Removed all `select_*` prefixes; all families use clean canonical names
  (`nbinom2()` / `nb()`, `nbinom1()`, `beta_family()`, `betabinomial()`,
  `tweedie()`, `zip()`, `zinb()`, `dirichlet_multinomial()` / `dm()`,
  `multinomial()`, `cox()`, `student_t()`, `tobit()`). Added covariate-dependent
  `dispformula` and `ziformula` support plus strong marginality hierarchy
  enforcement (`hierarchy = "strong"`) for interactions and polynomials.
* **Native `emmeans`, `marginaleffects`, `effects`, `DHARMa`, `insight` & `broom` interoperability:**
  Added full `stats` S3 extractors (`vcov()`, `confint()`, `logLik()`,
  `residuals()`, `simulate()`, `ranef()`, `VarCorr()`), `effSources.autoreg()`
  and `Effect.autoreg()` adapters for `effects::allEffects()` /
  `predictorEffects()` / `plot(allEffects(fit))`, `average_effects()`
  (exact Gauss–Hermite population-averaged GLMM contrasts), automatic
  post-selection inference guardrails, and `refit_holdout()` for valid
  post-selection `emmeans` / `marginaleffects` / `effects` confidence intervals.

# autoGLM 0.1.4

* `gselect_holdout()` repeats screening and group selection on discovery
  rows and tests the selected groups on independent validation rows.
  Supply validation indices, a fold count or fold labels. The interface
  accepts dense and sparse matrices. Single-response GLMs and Cox models
  can stream PLINK genotypes, including survival data in two columns.
* `validate_groups(..., method = "auto")` refits nested models on an
  external validation sample. The existing default remains `"universal"`.
* Gaussian linear models use exact partial F tests, including weighted
  models and GLS with known covariance up to scale. All 15 outcome
  families support a parallel parametric null bootstrap. The output
  includes failed draws and Monte Carlo intervals. Quasi-likelihood and
  survival fits make explicit sampling assumptions.
* Holm and Benjamini–Yekutieli adjustments account for the selected groups
  in each fold. The combined result accounts for all validation folds.
* Dirichlet-multinomial discovery retains category offsets. Tobit fits
  record the censoring limit used for each outcome.

# autoGLM 0.1.3

* Add `ordered = TRUE` to `gselect()` for sparse deconvolution with a
  series of shifted kernels. Joint peak moves refit direct neighbours
  and score the full affected range.
* Skip converged coordinates in a local refit until a relevant row
  changes and reuse intermediate sums in Poisson updates.

# autoGLM 0.1.2

* In sparse grouped Poisson deconvolution, `gselect(staged_background = TRUE)`
  can estimate a provisional background from quiet observations. It repeats
  feature selection only when the fitted background underestimates the
  counts there, then refits all active coefficients together. The default
  remains `FALSE`.

# autoGLM 0.1.1

* Faster nonnegative Poisson deconvolution with an identity link. The
  solver caches products for a single response and uses a lower bound
  on the improvement over zero when only its sign is needed. It still
  evaluates the full gain for model comparisons and near a tie.
* Avoid launching a parallel region for small coefficient updates.

# autoGLM 0.1.0

* Initial release of **autoGLM**, a lean, OpenMP-parallelised R/C++17 framework unifying best subset selection (BSS) and best subset of groups selection (BSGS) across univariate and multichannel GLMs, GLS / Phylogenetic GLS, clustered & phylogenetic GEEs, and sparse nonnegative multichannel deconvolution.
* Harmonised extended noise families & native missing-response (`NA`) support:
  * Added Zero-Inflated Poisson (`zip()`), Zero-Inflated Negative Binomial (`zinb()`), overdispersed Dirichlet–Multinomial (`dirichlet_multinomial()` / `dm()`), outlier-robust Student-$t$ (`student_t()`), and left-censored Tobit (`tobit()`).
  * Native `NA` handling in both univariate responses (masking missing rows while returning full-$n$ predictions) and multichannel matrices (entrywise zero-weight masking preserving every partially observed row).
* Unified Fisher-information and Kraft-coded penalty engine (`select_penalty()`) targeting minimax predictive risk (`ic = "prediction"`), FWER-calibrated support recovery (`ic = "support"` with exact Studentized $F$, nonnegative $\bar\chi^2$ cone, and GEE sandwich calibration), and hierarchical ABDJ/SLOPE FDR control (`ic = "fdr"`), plus `"gic"`, `"bic"`, `"ebic"`, `"aic"`, and `"custom"`.
* Support for Gaussian, Poisson, binomial, NB2 (`nbinom2()` / `nb()`, fixed or automatic $\theta$), Gamma, inverse Gaussian, quasi-Poisson/binomial, class-symmetric CLR multinomial (`multinomial()`, with optional Jeffreys/Gelman separation-guard ridge), and $O(n)$ Breslow Cox proportional hazards (`cox()`).
* Two tightly scoped C++17/OpenMP kernels:
  * **Path A (`screen.cpp` + `active_solver.cpp`):** Zero-copy OpenMP $O(G)$ top-$k$ ISIS screening (scaling to $p = 1{,}000{,}000$ dense predictors in under 5 s), active-set Cholesky / Lawson–Hanson NNLS / safeguarded IRLS / GEE Sherman–Morrison & AR(1) preconditioning, combinatorial 1-for-1 and 2-group splicing, and exact exhaustive enumeration for small $G$.
  * **Path B (`sparse_deconv.cpp`):** Lock-free channel-parallel OpenMP sparse nonnegative multichannel deconvolution with matched-filter local-max batch birth, 15-pass neighbor-coupled peak-shift alignment, exact deviance pruning, and adjacent peak merging (solving $10{,}000 \times 10{,}000 \times 550$ GC/MS chromatograms with 1,000 overlapping peaks in ~18 s).
* Native Phylogenetic GLS (`phylo_cov()`, automatic REML Pagel's $\lambda$, Brownian, and OU models) via exact Cholesky whitening, plus clustered & phylogenetic GEEs with Satterthwaite sandwich penalty inflation.
* Harmonised post-selection and selective inference suite with FWER and FDR control:
  * `validate_groups()`: split-sample universal likelihood-ratio e-values (weighted e-Bonferroni / weighted e-BH) with $O(\mathrm{nnz})$ sparse multichannel deletion.
  * `selective_inference()`: exact conditional quadratic-ray ($\chi$ and Beta) selective $p$-values for enumerated Gaussian/GLS/Phylogenetic GLS fits.
  * `select_fission()`: arbitrary-dimension Gaussian/GLS data fission.
  * `confirm_thinning()`: exact single- and multi-split pooled Poisson count thinning.
  * `sandwich_inference()`: finite-sample corrected Liang–Zeger cluster sandwich Wald tests and CIs.
