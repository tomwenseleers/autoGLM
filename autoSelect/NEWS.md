# autoSelect 0.1.4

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

# autoSelect 0.1.3

* Add `ordered = TRUE` to `gselect()` for sparse deconvolution with a
  series of shifted kernels. Joint peak moves refit direct neighbours
  and score the full affected range.
* Skip converged coordinates in a local refit until a relevant row
  changes and reuse intermediate sums in Poisson updates.

# autoSelect 0.1.2

* In sparse grouped Poisson deconvolution, `gselect(staged_background = TRUE)`
  can estimate a provisional background from quiet observations. It repeats
  feature selection only when the fitted background underestimates the
  counts there, then refits all active coefficients together. The default
  remains `FALSE`.

# autoSelect 0.1.1

* Faster nonnegative Poisson deconvolution with an identity link. The
  solver caches products for a single response and uses a lower bound
  on the improvement over zero when only its sign is needed. It still
  evaluates the full gain for model comparisons and near a tie.
* Avoid launching a parallel region for small coefficient updates.

# autoSelect 0.1.0

* Initial release of **autoSelect**, a lean, OpenMP-parallelised R/C++17 framework unifying best subset selection (BSS) and best subset of groups selection (BSGS) across univariate and multichannel GLMs, GLS / Phylogenetic GLS, clustered & phylogenetic GEEs, and sparse nonnegative multichannel deconvolution.
* Harmonised extended noise families & native missing-response (`NA`) support:
  * Added Zero-Inflated Poisson (`select_zip()`), Zero-Inflated Negative Binomial (`select_zinb()`), overdispersed Dirichlet–Multinomial (`select_dm()`, zero pseudocounts via CRT-Poisson MM), outlier-robust Student-$t$ (`select_student_t()`), and left-censored Tobit (`select_tobit()`).
  * Native `NA` handling in both univariate responses (masking missing rows while returning full-$n$ predictions) and multichannel matrices (entrywise zero-weight masking preserving every partially observed row).
* Unified Fisher-information and Kraft-coded penalty engine (`select_penalty()`) targeting minimax predictive risk (`ic = "prediction"`), FWER-calibrated support recovery (`ic = "support"` with exact Studentized $F$, nonnegative $\bar\chi^2$ cone, and GEE sandwich calibration), and hierarchical ABDJ/SLOPE FDR control (`ic = "fdr"`), plus `"gic"`, `"bic"`, `"ebic"`, `"aic"`, and `"custom"`.
* Support for Gaussian, Poisson, binomial, NB2 (`select_nb()`, fixed or automatic $\theta$), Gamma, inverse Gaussian, quasi-Poisson/binomial, class-symmetric CLR multinomial (`select_multinom()`, with optional Jeffreys/Gelman separation-guard ridge), and $O(n)$ Breslow Cox proportional hazards (`select_cox()`).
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
