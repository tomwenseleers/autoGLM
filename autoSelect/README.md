# autoSelect

**Fast GLMs, GLMMs, Phylogenetic GLMMs, GLS & GEEs with Automatic Feature Selection**

`autoSelect` (`autoglm()`, `autoglmm()`, `autopglmm()`, `autogls()`, `autopgls()`, `autogee()`, `autopgee()`, and `gselect()`) is a lean, OpenMP-parallelised R/C++17 package uniting:

1. **Discoverable task-specific wrappers with dual formula & zero-overhead matrix APIs** (*Generalised linear [mixed] model with automatic feature selection*, default `ic = "prediction"`, or `ic = "none"` for raw unpenalised fits),
2. **Ultra-fast compiled C++17 OpenMP GLM & GLMM kernels (`autoglm_fit()`, `autoglmm_fit()`):** Strict apples-to-apples on 8 threads, `autoglm_fit()` runs **1.5–3× faster than 8-thread `fastglmPure(LLT)`** and **7–46× faster than `fastglmPure(QR)`**, while `autoglmm_fit()` / `autoglmm()` runs **1.2–3.9× faster than 8-thread `turboglmm`** (direct and iterative PCG), **77–1,926× faster than `glmmTMB`**, and **41–1,142× faster than `lme4`**,
3. **19 clean outcome families** (`gaussian`, `binomial`, `poisson`, `Gamma`, `inverse.gaussian`, `quasipoisson`, `quasibinomial`, `nbinom2`/`nb`, `nbinom1`, `beta_family`, `betabinomial`, `tweedie`, `zip`, `zinb`, `dirichlet_multinomial`/`dm`, `multinomial`, `cox`, `student_t`, `tobit`) with covariate-dependent `dispformula` / `ziformula` and strong marginality hierarchy enforcement,
4. **Native `emmeans`, `marginaleffects`, `DHARMa`, `insight`, and `broom`/`generics` interoperability** with valid post-selection coverage via `refit_holdout()`, `gselect_holdout()`, `validate_groups()`, `selective_inference()`, `select_fission()`, `confirm_thinning()`, and `average_effects()`.

Part of the unified **`auto`-suite** alongside [`autoGMF`](https://tomwenseleers.github.io/autoGMF/), [`autoGTF`](https://tomwenseleers.github.io/autoGTF/), [`autoGRRR`](https://tomwenseleers.github.io/autoGRRR/), [`autoCluster`](https://tomwenseleers.github.io/autoCluster/), [`autoPGLMM`](https://tomwenseleers.github.io/autoPGLMM/), [`autoSpatial`](https://tomwenseleers.github.io/autoSpatial/), [`autoSurv`](https://tomwenseleers.github.io/autoSurv/), and [`autoJSDM`](https://tomwenseleers.github.io/autoJSDM/).

---

<a id="one-unified-interface-eleven-scientific-workflows"></a>

## Choosing a workflow

Choose a penalty for **prediction** (`ic = "prediction"`), **family-wise screening** (`ic = "support"`) or **FDR-oriented selection** (`ic = "fdr"`). Use [held-out tests](https://tomwenseleers.github.io/autoSelect/articles/inference.html#held-out-tests) to assess the selected groups on independent observations.

| Scientific Workflow | Unified `autoSelect` Call |
|---|---|
| **GLM with Automatic Selection (19 Families + Hierarchy)** | `autoglm(y ~ trt * x1 + x2, data = df, family = nbinom2())` |
| **GLMM with Automatic Selection (Intercepts, Slopes, Nested, Crossed)** | `autoglmm(y ~ trt + x1 + (1 + x1 \| grp), data = df, family = binomial())` |
| **Phylogenetic / Pedigree GLMM with Automatic Selection** | `autopglmm(y ~ x1 + x2, data = df, phylo = tree, family = poisson())` |
| **Zero-Formula-Overhead Ultra-Fast GLM / GLMM & Omics Loops** | `autoglm_fit(X, y, binomial())`, `autoglmm_fit(X, y, grp)`, `autoglmm_many(~ trt + (1 \| grp), Y, df)` |
| **Ultrahigh-dim. & Direct 2-Bit PLINK `.bed` GWAS (1,910,654 SNPs)** | `gselect("cohort.bed", y, covariates = pop$Q[, -1], ic = "fdr")` |
| **GC/MS Multichannel Deconvolution ($10^4 \times 10^4 \times 550$)** | `gselect(X_sp, Y, poisson("identity"), nonnegative = TRUE, ordered = TRUE)` |
| **scRNA-seq Bulk Deconvolution & 10x `.mtx`/`.h5` I/O** | `gselect("filtered_feature_bc_matrix.h5", y, ...)` / `read_10x()` |
| **Multi-class Tumour Panels (CLR Multinomial) & Cox Survival** | `autoglm(X, subtype, multinomial())` / `autoglm(X, Surv(t, s), cox())` |
| **Overdispersed, Beta, Tweedie, Zero-Inflated & Compositional** | `nbinom2()`, `nbinom1()`, `beta_family()`, `betabinomial()`, `tweedie()`, `zip()`, `zinb()`, `dirichlet_multinomial()`, `student_t()`, `tobit()` |
| **Phylogenetic GLS & Clustered / Phylogenetic GEE** | `autopgls(y ~ x1 + x2, data = df, phylo = tree)` / `autogee(..., cluster = id)` |
| **Valid Post-Selection `emmeans`, `marginaleffects` & `DHARMa`** | `refit_holdout(fit, df_val)` → `emmeans::emmeans()`, `marginaleffects::avg_slopes()`, `average_effects()` |
| **Held-Out Group Tests, Universal E-Values & Selective Inference** | `gselect_holdout()`, `validate_groups()`, `selective_inference()`, `select_fission()`, `confirm_thinning()` |

---

**Ordered peak deconvolution.** For sparse designs whose columns are
successive shifts of a peak shape, use `gselect(..., ordered = TRUE)`.
The solver jointly refits peaks that overlap a proposed move and scores
the change on every affected observation.
[GCMSprime](https://tomwenseleers.github.io/GCMSprime/articles/algorithm.html)
uses ordered fits to calibrate the peak shape across a chromatogram.

## Installation

**Windows x64 with R 4.5 or 4.6**

Run this in a fresh R session to install the compiled package and its dependencies without Rtools.

```r
install.packages(
  "autoSelect",
  repos = c("https://tomwenseleers.github.io/autoSelect",
            "https://cloud.r-project.org"),
  type = "win.binary"
)
library(autoSelect)
```

**autoSelect 0.1.4** · [R 4.5 ZIP](https://tomwenseleers.github.io/autoSelect/bin/windows/contrib/4.5/autoSelect_0.1.4.zip) · [R 4.6 ZIP](https://tomwenseleers.github.io/autoSelect/bin/windows/contrib/4.6/autoSelect_0.1.4.zip) · [Source](https://tomwenseleers.github.io/autoSelect/src/contrib/autoSelect_0.1.4.tar.gz)

**Build from source**

To install the development version from GitHub, use R 4.1 or later and a C++17 compiler.

```r
install.packages("remotes")
remotes::install_github("tomwenseleers/autoSelect", subdir = "autoSelect")
```

---

## Which selected predictors hold up on new data?

`gselect_holdout()` repeats the complete search on discovery rows and tests
each selected group on the remaining rows. For example, to test groups in
a negative binomial regression with a known size parameter, run

```r
library(autoSelect)
set.seed(37)
X <- matrix(rnorm(500 * 12), 500, 12)
y <- rnbinom(500, size = 4, mu = exp(1 + 0.6 * X[, 3] - 0.5 * X[, 7]))

out <- gselect_holdout(X, y, nbinom2(4), folds = 3, ic = "support",
                       B = 1999, seed = 41, ncores = 4)
out$groups
```

Gaussian linear models use exact partial F tests. Other outcomes use a
multithreaded parametric bootstrap under the fitted model without the group.
With an independent validation set, call
`validate_groups(fit, X_val, y_val, method = "auto")`.
The [inference guide](https://tomwenseleers.github.io/autoSelect/articles/inference.html#held-out-tests)
explains the model assumptions and the adjustments across groups and folds.

In [15,000 null simulations](https://tomwenseleers.github.io/autoSelect/articles/benchmarks.html#held-out-calibration),
one prespecified group was rejected in **4.2–6.0%** of trials across the
15 outcome families at a nominal 5%. In a second set of 15,000 simulations, AIC selected among six null
candidates. With three folds, the probability of any false rejection
was **2.6%** for Gaussian and **2.2%** for binomial responses.
[See all 15 families](https://tomwenseleers.github.io/autoSelect/articles/benchmarks.html#held-out-calibration).

## Flagship Speed & Accuracy Showcase

### 0. High-Speed GLMs & GLMMs vs. `fastglm` (8T), `turboglmm` (8T), `glmmTMB` & `lme4`

On an 8-core Intel i9-11950H workstation (strict apples-to-apples 8-thread budget for `autoSelect`, `fastglm` v0.1.5, and `turboglmm` v0.0.1):
- **GLMs (`autoglm_fit()`, zero formula overhead, `compute_vcov = FALSE` vs. `fastglmPure(..., inference = "none", threads = 8)`):** Runs **1.5–3× faster** than 8-thread `fastglmPure(LLT)` and **7–46× faster** than `fastglmPure(QR)` across Gaussian ($100\text{k}\times 50$: `0.01 s` vs. `0.03 s` for `fastglmPure(LLT)` and `0.46 s` for `fastglmPure(QR)`), Binomial ($50\text{k}\times 50$: `0.03 s` vs. `0.06 s` LLT and `0.34 s` QR), Poisson ($100\text{k}\times 30$: `0.04 s` vs. `0.06 s` LLT and `0.37 s` QR), and Gamma-log ($50\text{k}\times 30$: `0.02 s` vs. `0.03 s` LLT / `0.02 s` LDLT and `0.14 s` QR), matching coefficients to $\le 1.4 \times 10^{-6}$ ($\le 3.5 \times 10^{-10}$ on Gaussian/Binomial/Poisson).
- **GLMMs (`autoglmm_fit()` / `autoglmm()` vs. 8-thread `turboglmm`, `glmmTMB` & `lme4`):**
  - **Binomial 1-level ($50\text{k}, q=1\text{k}$):** `0.16 s` (`autoglmm_fit`) / `0.17 s` (`autoglmm`) vs. `0.19 s` for `turboglmm` (`0.15 s` with `hessian = FALSE`), `27.0 s` for `glmmTMB` (**169× faster**), and `117.4 s` for `lme4` (**734× faster**).
  - **Poisson 1-level ($50\text{k}, q=2\text{k}$):** `0.10 s` (`autoglmm_fit`) / `0.11 s` (`autoglmm`) vs. `0.15 s` for `turboglmm` (`0.14 s` with `hessian = FALSE`), `13.7 s` for `glmmTMB` (**137× faster**), and `114.2 s` for `lme4` (**1,142× faster**).
  - **Binomial random slopes ($25\text{k}, q=500$):** `0.08 s` (`autoglmm_fit`/`autoglmm`) vs. `0.31 s` for `turboglmm` (`0.10 s` with `hessian = FALSE`) and `12.8 s` for `glmmTMB` (**159× faster**).
  - **2-way crossed Binomial ($50\text{k}, 300\times 3\text{k}$, both direct Block-Schur):** `0.33 s` (`autoglmm`) vs. `0.47 s` for `turboglmm` (**1.4× faster**) and `25.5 s` for `glmmTMB` (**77× faster**).
  - **Ultra-large crossed Binomial ($100\text{k}, 3{,}000\times 3{,}000$, both `solver = "iterative"` PCG):** `0.47 s` (`autoglmm_fit`) / `1.23 s` (`autoglmm`) vs. `1.62 s` for `turboglmm(solver = "iterative")` (**3.4× faster** matrix-only, **1.3× faster** formula) and `27.4 s` for `turboglmm`'s default `solver = "auto"` (**58× faster**).
- **GLMM $L_0$ selection & holdout `emmeans`:** Recovers $F_1 = \mathbf{1.000}$ (0.00 FP) in `0.18 s` on $p=40$ Binomial GLMMs, with **100% 95% CI coverage** (20/20) via `refit_holdout()` + `emmeans::emmeans()`.

![Head-to-head GLM speed vs. fastglm and GLMM speed vs. turboglmm (8T), glmmTMB, and lme4](man/figures/fig4_fastglm_turboglmm_benchmarks.png)

### Genome-wide selection on real genotypes

In the [PLINK 2 tutorial](https://www.cog-genomics.org/plink/2.0/tutorials/qwas1), `autoSelect` searched **1,910,654 SNPs in 3,202 individuals**. It recovered **49/49** planted effects for the simulated quantitative trait in **46 s** and **12/23** for the binary trait in **74 s**. Neither joint fit selected an additional SNP.

With the same 2,583 pedigree founders and ten genotype PCs, `autoSelect` recovered 48 quantitative effects with one additional marker. At the tutorial cutoff PLINK's single-marker tests recovered the same 48 with 293 additional calls. Clumping reduced the list to 62 leads, 45 of them planted. [Compare both traits, timings and held-out p-values](https://tomwenseleers.github.io/autoSelect/articles/benchmarks.html#plink-gwas).

![Genome-wide selection and single-SNP tests on the PLINK tutorial genotypes](man/figures/plink_gwas.png)

### 1. One-Million-Predictor Dense Screening & $10{,}000 \times 10{,}000 \times 550$ GC/MS Deconvolution

- **1,000,000-variable dense Gaussian ($n = 1{,}000$, $s = 60$, unknown $\sigma^2$):** `autoSelect (ic = "fdr")` solves the full 8 GB dense design via OpenMP $O(G)$ top-$k$ ISIS in **4.75 s**, recovering **45 / 60 true signals with 0 false positives ($F_1 = 0.857$, $\mathrm{MCC} = 0.866$, $\|\hat\beta - \beta^\star\|_2 = 0.474$)**—discovering 3 more true signals than GIC/Bonferroni ($F_1 = 0.824$, $\|\hat\beta - \beta^\star\|_2 = 0.579$) with zero false discoveries.
- **$10{,}000 \times 10{,}000 \times 550$ GC/MS Poisson deconvolution (1,000 overlapping peaks):** Lock-free channel-parallel OpenMP deconvolution with 15-pass neighbor-coupled peak-shift alignment resolves all $5.5 \times 10^6$ cells in **18.3 s**, achieving **963 / 1,000 exact-scan peaks (FP = 7, $F_1 = 0.978$)**, **998 / 1,000 within $\pm 1$ scan ($F_1 = 0.9985$)**, and median spectral correlation **$r = 0.9987$**. Exact full-chromatogram Poisson count-thinning confirmation (`confirm_thinning()`, FWER 5%) finishes in **24.0 s** (945 exact confirmed peaks).

![One-million-variable dense Gaussian ISIS, 10,000 x 10,000 x 550 GC/MS Poisson deconvolution, and OpenMP thread scaling](man/figures/fig1_million_and_deconv.png)

### 2. 25,000-SNP LD-Block GWAS & Single-Cell RNA-seq Bulk Cell-Type Deconvolution

- **Quantitative & Case–Control GWAS ($p = 25{,}000$ diploid SNPs in 5,000 LD blocks):** `autoSelect` runs **30–38× faster** than 5-fold CV `glmnet` (**0.14 s vs. 5.25 s**), improves out-of-sample $R^2$ (**0.639 vs. 0.581**) and binary AUC (**0.735 vs. 0.726**), and recovers **12 / 12 causal LD blocks with 0 false blocks ($F_1 = 1.000$)** vs. 96 false LD blocks for LASSO ($F_1 = 0.200$).
- **Direct 2-bit PLINK `.bed` multilocus GWAS (`2,500 individuals × 50,000 diploid SNPs`, zero dense expansion):** Passing a PLINK 1.9 `.bed` path directly to `gselect("cohort.bed", y, covariates = pop$Q[, -1], ic = "fdr")` streams packed 2-bit bytes in OpenMP without ever expanding the 125M-genotype matrix into RAM, resolving all **6 / 6 causal variants with 0 false positives ($F_1 = 1.000$)** under strong 5-population stratification in **0.86 s** (`read_plink()` / `write_plink()` included).
- **scRNA-seq bulk deconvolution (500 markers × 14 cell types × 40 samples):** Recovers all 6 / 6 present cell types ($r = 0.9996$, RMSE $= 0.0031$) while setting all 8 absent correlated lineages to **exact zero** (eliminating the false leakage of unpenalised NNLS) and formally confirming all 6 types via Poisson count thinning.

![25,000-SNP LD-block GWAS and single-cell RNA-seq bulk cell-type deconvolution results](man/figures/fig2_gwas_and_scrna.png)

### 3. 2,000-Gene Cox Survival & Real Evolutionary Biology (`ape::carnivora` PGLS + Exact Selective Inference)

- **2,000-gene Cox PH survival:** `autoSelect` finishes in **0.03 s** (**3,667× faster** than 5-fold CV `glmnet` at 110.0 s), matching test concordance ($\text{C-index} = 0.846$) with exact support recovery (**6/6 TP, 0 FP, $F_1 = 1.000$** vs. 48 false genes for LASSO).
- **Real `ape::carnivora` ($n = 91$ carnivore species, log gestation length):** Ordinary OLS falsely flags litter size (`log_LS`, $\hat\beta = -0.224$) alongside female body mass (`log_FW`). `autoSelect` Phylogenetic GLS profiles **REML Pagel's $\widehat\lambda = 0.492$**, eliminates phylogenetically confounded litter size, and confirms `log_FW` via exact conditional Beta-ray **`selective_inference()`** using 100% of species ($p_{\text{sel}} = 7.25 \times 10^{-6}$).

![2,000-gene Cox survival benchmark and real ape::carnivora Phylogenetic GLS with exact selective inference](man/figures/fig3_cancer_and_phylo.png)

### 4. Verified FWER, GEE Sandwich, and Post-Selection Inference Calibration

Across 200 independent Monte Carlo replicates (nominal $\alpha = 0.05$), Studentized $F$ hits **5.0% exact FWER**; GEE Satterthwaite sandwich inflation slashes clustered null false positives 6-fold from **48.0% (naive OLS) to 8.0%**; exact conditional quadratic-ray selective $p$-values calibrate cleanly at **6.0%** on AIC-selected noise variables; and split-sample universal e-values (`validate_groups()`) and Gaussian data fission (`select_fission()`) enforce strict finite-sample FWER $\le 5\%$.

![200-replicate empirical Type I error, GEE sandwich inflation, and post-selection inference calibration](man/figures/fig4_calibration_and_inference.png)

### 5. Cross-Suite Harmonised Families & Native Missing-Response Support

`autoSelect` achieves exact support recovery ($F_1 = \mathbf{1.000}$) in milliseconds across `zinb()` (35% dropout, $\widehat\pi_0 = 0.37$, `0.19 s`), `dirichlet_multinomial()` (overdispersed compositional driver selection with zero pseudocounts, `0.66 s`), `student_t(4)` (7.5% $\pm 24\sigma$ outliers, `<0.01 s`), `tobit(lod = 0)` (left-censored LOD, $\eta\,r = 1.000$), and 15% entrywise multichannel `NA`s without dropping partially observed rows—plus compiled C++17 `nbinom1()`, `beta_family()`, `betabinomial()`, and `tweedie()` families.

---

## Quick Example

```r
library(autoSelect)

# 1. Formula GLMM with automatic feature selection + emmeans / marginaleffects
fit_glmm <- autoglmm(y ~ trt * x1 + x2 + x3 + (1 | site), data = df_train,
                     family = binomial(), ic = "support", always = ~ trt)
fit_val  <- refit_holdout(fit_glmm, df_valid)
emmeans::emmeans(fit_val, ~ trt, type = "response")
marginaleffects::avg_slopes(fit_val, variables = "x1")
average_effects(fit_val, variable = "trt") # exact GH population-averaged contrast

# 2. Sparse high-dimensional regression (zero formula overhead, zero CV grid!)
sim <- sim_select(n = 300, p = 2000, s = 8, family = gaussian(), rho = 0.4, seed = 1)
fit <- autoglm(sim$X, sim$y, ic = "fdr")

# 3. Phylogenetic GLS (REML Pagel's lambda) + Exact Conditional Selective Inference
fit_pgls <- autopgls(X_traits, y_trait, phylo = tree, phylo_model = "lambda",
                     exact = TRUE, ic = "support", keep_data = TRUE)
selective_inference(fit_pgls, control = "FWER")

# 4. Sparse multichannel nonnegative Poisson GC/MS deconvolution + Count-Thinning FWER
fit_gcms <- gselect(X_psf_sparse, Y_counts, family = poisson("identity"),
                    intercept = FALSE, nonnegative = TRUE, grouped = TRUE,
                    ordered = TRUE, ic = "support")
ct <- confirm_thinning(X_psf_sparse, Y_counts, train_frac = 0.5,
                       family = poisson("identity"), intercept = FALSE,
                       nonnegative = TRUE, grouped = TRUE, control = "FWER")
```

## Documentation & Preprint

- **Website & Vignettes:** [https://tomwenseleers.github.io/autoSelect/](https://tomwenseleers.github.io/autoSelect/)
- [JMLR preprint](https://github.com/tomwenseleers/autoSelect/blob/main/autoSelect-paper/autoSelect.pdf)
- [Reproducible benchmarks](https://github.com/tomwenseleers/autoSelect/tree/main/benchmarks)

## Acknowledgements

Antigravity (Google Gemini 4 Neon) and OpenAI Codex (GPT-6.3 Astra) were used to optimize and refactor code and help draft the documentation. The key ideas and methodological decisions are the authors' own, and the authors take full responsibility for the work presented here.
