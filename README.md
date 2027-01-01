# autoGLM

**Fast GLMs, GLMMs, Phylogenetic GLMMs, GLS & GEEs with Automatic Feature Selection**

This repository contains the R/C++17 package (`autoGLM/`), a preliminary manuscript draft (potential target journal: *JMLR*) and LaTeX source (`autoGLM-paper/`), complete reproducible benchmark scripts (`benchmarks/`), and the `pkgdown` documentation website (`docs/`).

## Highlights

- **Unified `autoreg()` dispatcher, task-specific interfaces & zero-formula-overhead C++17 engines:** `autoreg()`, `autoglm()`, `autoglmm()`, `autopglmm()`, `autogls()`, `autopgls()`, `autogee()`, `autopgee()`, plus direct compiled `autoglm_fit()`, `autoglmm_fit()`, `autoglm_many()`, and `autoglmm_many()`—supporting **19 clean outcome families** (`gaussian`, `binomial`, `poisson`, `Gamma`, `inverse.gaussian`, `quasipoisson`, `quasibinomial`, `nbinom2`/`nb`, `nbinom1`, `beta_family`, `betabinomial`, `tweedie`, `zip`, `zinb`, `dirichlet_multinomial`/`dm`, `multinomial`, `cox`, `student_t`, `tobit`), covariate-dependent `dispformula`/`ziformula`, strong marginality hierarchy, phylogenetic non-independence, nonnegativity constraints (including stable identity-link nonnegative Poisson/NB2/Gamma deconvolution), sparse `dgCMatrix` covariates & sparse formulas (`sparse = TRUE / "auto"` via `Matrix::sparse.model.matrix()`), sparse `dgCMatrix` outcomes (`Y_sp ~ ...` and zero-densification `*_many()`), native `NA` responses, direct 2-bit PLINK `.bed` GWAS, and 10x `.mtx`/`.h5` I/O.
- **Native `emmeans`, `marginaleffects`, `effects`, `DHARMa`, `insight` & `broom` ecosystem:** Full S3 extractors (`vcov()`, `confint()`, `logLik()`, `residuals()`, `simulate()`, `ranef()`, `VarCorr()`) on base S3 class `"autoreg"`, direct `plot(effects::allEffects(fit))` / `predictorEffects()` support via `effSources.autoreg()`, exact Gauss–Hermite `average_effects()`, and valid post-selection coverage via `refit_holdout()`.
- **Selection and confirmation:** Choose `ic = "prediction"` (default), `ic = "support"`, `ic = "fdr"`, or `ic = "none"` (unpenalised fast fit). [Test selected groups](https://tomwenseleers.github.io/autoGLM/articles/inference.html#held-out-tests) on held-out observations.
- **Flagship scalability & sparse-truth recovery:**
  - **Sparse-truth GLMs vs. `fastglmPure` (8T) & `stats::glm.fit` (`autoglm_fit()` / `autoglm()`, 8T):** Strict apples-to-apples (`inference = "none"`), `ic = "none"` runs **2–3× faster than 8-thread `fastglmPure(LLT)`** and **9–42× faster than `fastglmPure(QR)`** (`<0.01 s` vs. `0.02 s`/`0.42 s` Gaussian $100\text{k}\times 50$, `0.02 s` vs. `0.06 s`/`0.32 s` Binomial $50\text{k}\times 50$, `0.03 s` vs. `0.06 s`/`0.34 s` Poisson $100\text{k}\times 30$; max $|\Delta\hat\beta| \le 3.9 \times 10^{-8}$). With `ic = "support"`, `autoglm()` recovers **$F_1 = 1.000$ and 100% True-Zero Specificity** across all 5 families in `0.39–1.84 s`, cutting $\|\hat\beta - \beta^\star\|_2$ by **2.0–4.1×** over dense `fastglm`/`glm.fit` (0% exact zeros).
  - **Sparse-truth GLMMs vs. `turboglmm` (8T), `glmmTMB` & `lme4` (`autoglmm_fit()` / `autoglmm()`):** With `ic = "none"`, beats 8-thread `turboglmm` by **1.4–3.8×** across 1-level, random-slope, and direct/iterative crossed GLMMs (`0.57 s` vs. `1.62 s` for `turboglmm(solver = "iterative")` and `31.4 s` for default `turboglmm` on 100k $3{,}000 \times 3{,}000$ crossed Binomial), and beats `glmmTMB` (**135–2,315×**) and `lme4` (**44–1,438×**; e.g. `0.10 s` vs. `143.8 s` on 50k Poisson). With `ic = "support"`, recovers **$F_1 = 1.000$ and 100% exact zeros across all 6 GLMM regimes** in `0.10–5.26 s` (still **9–231× faster** than dense `glmmTMB`/`lme4`), and cuts $p=40$ GLMM error **2.7×** (`0.211` vs. `0.575`) in `0.10 s`.
  - **[PLINK 2 tutorial](https://tomwenseleers.github.io/autoGLM/articles/benchmarks.html#plink-gwas)** on 1,910,654 real SNPs and 3,202 individuals. The joint fit recovered **49/49** simulated quantitative effects in **46.44 s** and **12/23** binary effects in **73.81 s** with no additional selections. [Reproduce the founder comparisons, LD clumping and held-out tests](benchmarks/plink_gwas/).
  - **1,000,000-variable dense Gaussian ($n = 1{,}000, s = 60$):** `4.75 s`, **TP = 45, FP = 0, $F_1 = 0.857$, $\|\hat\beta - \beta^\star\|_2 = 0.474$**.
  - **$10{,}000 \times 10{,}000 \times 550$ GC/MS Poisson deconvolution (1,000 overlapping peaks):** `18.3 s`, **Exact TP = 963, FP = 7 ($F_1 = 0.978$), $\pm 1$-scan TP = 998 ($F_1 = 0.9985$), spectral $r = 0.9987$**; full-chromatogram Poisson count-thinning FWER confirmation in `24.0 s`.
  - **25,000-SNP LD-block GWAS & 50,000-SNP direct 2-bit PLINK `.bed` GWAS:** `0.14 s` (**37.5× faster** than 5-fold CV `glmnet`), **Test $R^2 = 0.639$**, **12/12 causal LD blocks, 0 FP ($F_1 = 1.000$)** vs. 96 FP for LASSO; plus direct out-of-core 2-bit PLINK streaming (`autoglm("cohort.bed", y, covariates = pop$Q[, -1], ic = "fdr")`) on `2,500 × 50,000` SNPs in **0.86 s** (**6/6 TP, 0 FP, $F_1 = 1.000$**).
  - **2,000-gene Cox PH survival:** `0.03 s` (**3,667× faster** than 5-fold CV `glmnet`), **C-index = 0.846**, **6/6 TP, 0 FP ($F_1 = 1.000$)**.
  - **Harmonised extended families & native `NA`s:** Exact support recovery ($F_1 = \mathbf{1.000}$) across `zinb()`, `dirichlet_multinomial()`, `student_t()`, `tobit()`, and 15% multichannel `NA`s without dropping partially observed rows.
- **Inference after selection:** `refit_holdout()`, `autoreg_holdout()`, `validate_groups()`, `selective_inference()`, `select_fission()`, `confirm_thinning()`, and `sandwich_inference()`.

## Feature Comparison vs. Competing R Regression Packages

| Capability | `autoGLM` | `stats::glm` | `fastglm` | `lme4` | `glmmTMB` | `turboglmm` | `glmnet` | `abess` |
|:---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| Automatic $L_0$ feature & group selection (no CV grid) | **✓** | — | — | — | — | — | — ($L_1$ CV) | ○ (EBIC) |
| Prediction / FWER / FDR analytical penalties + strong hierarchy | **✓** | — | — | — | — | — | — | — |
| Fast multi-threaded C++17 unpenalised fits (`ic = "none"`) | **✓ (8T)** | — (1T) | ✓ (LLT/LDLT) | — (1T) | ○ | ✓ (8T) | — | — |
| 19 families + `dispformula` / `ziformula` (NB1/2, Beta, Tweedie, ZIP/ZINB, DM, Cox) | **✓** | ○ (EDF) | ○ (EDF) | ○ (EDF) | ✓ | ○ (4 fam) | ○ (6 fam) | ○ (5 fam) |
| GLMMs (intercepts, slopes, nested, direct & PCG crossed) | **✓** | — | — | ✓ | ✓ | ✓ | — | — |
| **Phylogenetic non-independence** (`autopgls`, `autopglmm`, `autopgee`) | **✓** | — | — | — | ○ | — | — | — |
| **Nonnegativity constraints** (incl. stable identity-link Poisson/NB2/Gamma) | **✓ ($\bar\chi^2$)** | — | — | — | — | — | ○ (box) | — |
| **Sparse `dgCMatrix` covariates & sparse formulas** (`sparse.model.matrix`) | **✓** | — | — | ○ ($Z$) | ○ ($Z$) | ○ ($Z$) | ✓ ($X$ only) | ✓ ($X$ only) |
| **Sparse `dgCMatrix` outcomes** (`Y_sp ~ ...`) & zero-densification `*_many()` | **✓** | — | — | — | — | — | — | — |
| Direct 2-bit PLINK `.bed` GWAS & 10x `.mtx`/`.h5` scRNA-seq I/O | **✓** | — | — | — | — | — | — | — |
| Native `emmeans` / `marginaleffects` / `effects` / `DHARMa` + PSI | **✓** | ✓ (no PSI) | ○ | ✓ (no PSI) | ✓ (no PSI) | ✓ (no PSI) | — | — |

![Sparse-truth GLM and GLMM speed and exact-zero recovery vs. fastglm, turboglmm, glmmTMB, and lme4](autoGLM/man/figures/fig4_fastglm_turboglmm_benchmarks.png)

![Flagship 1M-Variable Dense ISIS and 10k x 10k x 550 GC/MS Deconvolution](autoGLM/man/figures/fig1_million_and_deconv.png)

![25,000-SNP LD-Block GWAS and scRNA-seq Bulk Cell-Type Deconvolution](autoGLM/man/figures/fig2_gwas_and_scrna.png)

![2,000-Gene Cox Survival and Real ape::carnivora Phylogenetic GLS + Selective Inference](autoGLM/man/figures/fig3_cancer_and_phylo.png)

![200-Replicate Type I Error, GEE Sandwich, and Post-Selection Inference Calibration](autoGLM/man/figures/fig4_calibration_and_inference.png)

**Ordered peak deconvolution.** For sparse designs whose columns are
successive shifts of a peak shape, use `autoglm(..., ordered = TRUE)`.
The solver jointly refits peaks that overlap a proposed move and scores
the change on every affected observation.
[GCMSprime](https://tomwenseleers.github.io/GCMSprime/articles/algorithm.html)
uses ordered fits to calibrate the peak shape across a chromatogram.

## Installation

**Windows x64 with R 4.5 or 4.6**

Run this in a fresh R session to install the compiled package and its dependencies without Rtools.

```r
install.packages(
  "autoGLM",
  repos = c("https://tomwenseleers.github.io/autoGLM",
            "https://cloud.r-project.org"),
  type = "win.binary"
)
library(autoGLM)
```

**autoGLM 0.1.4** · [R 4.5 ZIP](https://tomwenseleers.github.io/autoGLM/bin/windows/contrib/4.5/autoGLM_0.1.4.zip) · [R 4.6 ZIP](https://tomwenseleers.github.io/autoGLM/bin/windows/contrib/4.6/autoGLM_0.1.4.zip) · [Source](https://tomwenseleers.github.io/autoGLM/src/contrib/autoGLM_0.1.4.tar.gz)

**Build from source**

To install the development version from GitHub, use R 4.1 or later and a C++17 compiler.

```r
install.packages("remotes")
remotes::install_github("tomwenseleers/autoGLM", subdir = "autoGLM")
```

## Which selected predictors hold up on new data?

`autoreg_holdout()` repeats the complete search on discovery rows and tests
each selected group on the remaining rows. For example, to test groups in
a negative binomial regression with a known size parameter, run

```r
library(autoGLM)
set.seed(37)
X <- matrix(rnorm(500 * 12), 500, 12)
y <- rnbinom(500, size = 4, mu = exp(1 + 0.6 * X[, 3] - 0.5 * X[, 7]))

out <- autoreg_holdout(X, y, nbinom2(4), folds = 3, ic = "support",
                       B = 1999, seed = 41, ncores = 4)
out$groups
```

Gaussian linear models use exact partial F tests. Other outcomes use a
multithreaded parametric bootstrap under the fitted model without the group.
With an independent validation set, call
`validate_groups(fit, X_val, y_val, method = "auto")`.
The [inference guide](https://tomwenseleers.github.io/autoGLM/articles/inference.html#held-out-tests)
explains the model assumptions and the adjustments across groups and folds.

In [15,000 null simulations](https://tomwenseleers.github.io/autoGLM/articles/benchmarks.html#held-out-calibration),
one prespecified group was rejected in **4.2–6.0%** of trials across the
15 outcome families at a nominal 5%. In a second set of 15,000 simulations, AIC selected among six null
candidates. With three folds, the probability of any false rejection
was **2.6%** for Gaussian and **2.2%** for binomial responses.
[See all 15 families](https://tomwenseleers.github.io/autoGLM/articles/benchmarks.html#held-out-calibration).

## Repository Structure

- `autoGLM/` — R/C++17 package source, tests, vignettes, and `_pkgdown.yml`
- `autoGLM-paper/` — Preliminary manuscript draft (potential target journal: *JMLR*, `autoGLM.pdf`), LaTeX source (`source/`), and archive (`autoGLM-LaTeX.zip`)
- `benchmarks/` — Reproducible scripts for the 1M-variable, $10^4 \times 10^4 \times 550$ GC/MS, GWAS, scRNA-seq, TCGA/SRBCT/Cox, `vegan::mite`, `ape::carnivora`, OpenMP scaling, and 200-replicate calibration benchmarks
- `docs/` — Built `pkgdown` documentation site
- `tools/build_site.R` — Site build script

## Citation

To cite **autoGLM** in publications, please use the software citation and/or the accompanying preliminary manuscript draft (also available via `citation("autoGLM")` in R and on the [Authors and Citation](https://tomwenseleers.github.io/autoGLM/authors.html#citation) page):

**Author(s):** Tom Wenseleers (KU Leuven)

**R package:**

> Wenseleers T (2027). *autoGLM: Unified GLMs, GLMMs, GLS & GEEs with Automatic Feature Selection*. R package version 0.2.0, <https://tomwenseleers.github.io/autoGLM/>.

```bibtex
@Manual{autoglm_pkg,
  title  = {autoGLM: Unified GLMs, GLMMs, GLS & GEEs with Automatic Feature Selection},
  author = {Tom Wenseleers},
  year   = {2027},
  note   = {R package version 0.2.0},
  url    = {https://tomwenseleers.github.io/autoGLM/}
}
```

**Preliminary manuscript draft (tentative title):**

> Wenseleers T (2027). *autoGLM: A Unified Framework for Best Subset and Best Subset of Groups Selection Across Generalised Linear, Mixed, GLS, and GEE Models with Selective and Universal Inference*. Preliminary manuscript draft, KU Leuven. Available at <https://github.com/tomwenseleers/autoGLM/blob/main/autoGLM-paper/autoGLM.pdf>.

```bibtex
@Misc{autoglm_paper,
  title        = {autoGLM: A Unified Framework for Best Subset and Best Subset of Groups Selection Across Generalised Linear, Mixed, GLS, and GEE Models with Selective and Universal Inference},
  author       = {Tom Wenseleers},
  year         = {2027},
  howpublished = {Preliminary manuscript draft, KU Leuven},
  url          = {https://github.com/tomwenseleers/autoGLM/blob/main/autoGLM-paper/autoGLM.pdf}
}
```

## Acknowledgements

Antigravity (Google Gemini 4 Neon) and OpenAI Codex (GPT-6.3 Astra) were used to optimize and refactor code and help draft the documentation. The key ideas and methodological decisions are the author's own, and the author takes full responsibility for the work presented here.