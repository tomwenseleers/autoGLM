# autoGLM

**Fast GLMs, GLMMs, Phylogenetic GLMMs, GLS & GEEs with Automatic Feature Selection**

`autoGLM` (`autoreg()`, `autoglm()`, `autoglmm()`, `autopglmm()`, `autogls()`, `autopgls()`, `autogee()`, and `autopgee()`) is a lean, OpenMP-parallelised R/C++17 package uniting:

1. **Unified `autoreg()` dispatcher & discoverable task-specific wrappers with dual formula & zero-overhead matrix APIs** (*Generalised linear [mixed] / GLS / GEE model with automatic feature selection*, all returning objects inheriting from base S3 class `"autoreg"`, default `ic = "prediction"`, or `ic = "none"` for raw unpenalised fits),
2. **Ultra-fast compiled C++17 OpenMP GLM & GLMM kernels (`autoglm_fit()`, `autoglmm_fit()`):** Strict apples-to-apples on 8 threads on sparse-truth benchmarks, `autoglm_fit(..., ic = "none")` runs **2–3× faster than 8-thread `fastglmPure(LLT)`** and **9–42× faster than `fastglmPure(QR)`**, while `autoglmm_fit(..., ic = "none")` runs **1.4–3.8× faster than 8-thread `turboglmm`** (direct and iterative PCG), **135–2,315× faster than `glmmTMB`**, and **44–1,438× faster than `lme4`**. Enabling `ic = "support"` identifies **100% of true zero coefficients ($F_1 = 1.000$ across all 11 GLM/GLMM regimes vs. 0% exact zeros for dense competitors)** and cuts GLM estimation error $\|\hat\beta - \beta^\star\|_2$ by **2.0–4.1×** while still beating dense `glmmTMB` and `lme4` by **9–231×**,
3. **19 clean outcome families, phylogenetic correlation, nonnegativity & full sparsity:** `gaussian`, `binomial`, `poisson`, `Gamma`, `inverse.gaussian`, `quasipoisson`, `quasibinomial`, `nbinom2`/`nb`, `nbinom1`, `beta_family`, `betabinomial`, `tweedie`, `zip`, `zinb`, `dirichlet_multinomial`/`dm`, `multinomial`, `cox`, `student_t`, `tobit`—with covariate-dependent `dispformula`/`ziformula`, strong marginality hierarchy, phylogenetic non-independence (`autopgls()`, `autopglmm()`, `autopgee()`), nonnegativity constraints (`nonnegative = TRUE`, enabling stable identity-link nonnegative Poisson/NB2/Gamma deconvolution), sparse `dgCMatrix` covariates, sparse formulas (`sparse = TRUE / "auto"` via `Matrix::sparse.model.matrix()`), and sparse `dgCMatrix` outcomes (`Y_sp ~ ...` and zero-densification `*_many()`),
4. **Native `emmeans`, `marginaleffects`, `effects`, `DHARMa`, `insight`, and `broom`/`generics` interoperability** with valid post-selection coverage via `refit_holdout()` (enabling `plot(allEffects(fit))`, `emmeans::emmeans()`, and `marginaleffects::avg_slopes()`), `autoreg_holdout()`, `validate_groups()`, `selective_inference()`, `select_fission()`, `confirm_thinning()`, and `average_effects()`.

Part of the unified **`auto`-suite** alongside [`autoGMF`](https://tomwenseleers.github.io/autoGMF/), [`autoGTF`](https://tomwenseleers.github.io/autoGTF/), [`autoGRRR`](https://tomwenseleers.github.io/autoGRRR/), [`autoCluster`](https://tomwenseleers.github.io/autoCluster/), [`autoPGLMM`](https://tomwenseleers.github.io/autoPGLMM/), [`autoSpatial`](https://tomwenseleers.github.io/autoSpatial/), [`autoSurv`](https://tomwenseleers.github.io/autoSurv/), [`autoJSDM`](https://tomwenseleers.github.io/autoJSDM/), [`autoMultiOmics`](https://tomwenseleers.github.io/autoMultiOmics/), [`autoNet`](https://tomwenseleers.github.io/autoNet/), and [`autoPhylo`](https://tomwenseleers.github.io/autoPhylo/).

---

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

*✓ native support · ○ partial / requires manual wrapper or CV · — not supported · PSI = valid post-selection inference.*

---

<a id="one-unified-interface-eleven-scientific-workflows"></a>

## Choosing a workflow

Choose a penalty for **prediction** (`ic = "prediction"`), **family-wise screening** (`ic = "support"`) or **FDR-oriented selection** (`ic = "fdr"`). Use [held-out tests](https://tomwenseleers.github.io/autoGLM/articles/inference.html#held-out-tests) to assess the selected groups on independent observations.

| Scientific Workflow | Unified `autoGLM` Call |
|---|---|
| **Unified Dispatcher (Auto-Routes GLM/GLMM/PGLMM/GLS/GEE)** | `autoreg(y ~ trt * x1 + x2 + (1 \| grp), data = df, family = binomial())` |
| **GLM with Automatic Selection (19 Families + Hierarchy)** | `autoglm(y ~ trt * x1 + x2, data = df, family = nbinom2())` |
| **GLMM with Automatic Selection (Intercepts, Slopes, Nested, Crossed)** | `autoglmm(y ~ trt + x1 + (1 + x1 \| grp), data = df, family = binomial())` |
| **Phylogenetic / Pedigree GLMM with Automatic Selection** | `autopglmm(y ~ x1 + x2, data = df, phylo = tree, family = poisson())` |
| **Zero-Formula-Overhead Ultra-Fast GLM / GLMM & Omics Loops** | `autoglm_fit(X, y, binomial())`, `autoglmm_fit(X, y, grp)`, `autoglmm_many(~ trt + (1 \| grp), Y, df)` |
| **Ultrahigh-dim. & Direct 2-Bit PLINK `.bed` GWAS (1,910,654 SNPs)** | `autoglm("cohort.bed", y, covariates = pop$Q[, -1], ic = "fdr")` |
| **GC/MS Multichannel Deconvolution ($10^4 \times 10^4 \times 550$)** | `autoglm(X_sp, Y, poisson("identity"), nonnegative = TRUE, ordered = TRUE)` |
| **scRNA-seq Bulk Deconvolution & 10x `.mtx`/`.h5` I/O** | `autoglm("filtered_feature_bc_matrix.h5", y, ...)` / `read_10x()` |
| **Multi-class Tumour Panels (CLR Multinomial) & Cox Survival** | `autoglm(X, subtype, multinomial())` / `autoglm(X, Surv(t, s), cox())` |
| **Overdispersed, Beta, Tweedie, Zero-Inflated & Compositional** | `nbinom2()`, `nbinom1()`, `beta_family()`, `betabinomial()`, `tweedie()`, `zip()`, `zinb()`, `dirichlet_multinomial()`, `student_t()`, `tobit()` |
| **Phylogenetic GLS & Clustered / Phylogenetic GEE** | `autopgls(y ~ x1 + x2, data = df, phylo = tree)` / `autogee(..., cluster = id)` |
| **Valid Post-Selection `emmeans`, `marginaleffects`, `effects` & `DHARMa`** | `refit_holdout(fit, df_val)` → `emmeans::emmeans()`, `plot(effects::allEffects(fit_val))`, `marginaleffects::avg_slopes()`, `average_effects()` |
| **Held-Out Group Tests, Universal E-Values & Selective Inference** | `autoreg_holdout()`, `validate_groups()`, `selective_inference()`, `select_fission()`, `confirm_thinning()` |

---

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

---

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

## Flagship Speed & Accuracy Showcase

### 0. Sparse-Truth GLM & GLMM Speed + Exact-Zero Recovery vs. `fastglm` (8T), `turboglmm` (8T), `glmmTMB` & `lme4`

On an 8-core Intel i9-11950H workstation (strict apples-to-apples 8-thread budget for `autoGLM`, `fastglm` v0.1.5, and `turboglmm` v0.0.1; sparse ground truth with 3–5 true active slopes and 6–45 exact zero slopes in every scenario):
- **Sparse-Truth GLMs (`ic = "none"` vs. `ic = "support"` vs. 8-thread `fastglmPure` & `stats::glm.fit`):**
  - **Raw speed (`autoglm_fit(..., ic = "none")`, `compute_vcov = FALSE` vs. 8-thread `fastglmPure(..., inference = "none")`):** Runs **2–3× faster than 8-thread `fastglmPure(LLT)`** and **9–42× faster than `fastglmPure(QR)`** across Gaussian ($100\text{k}\times 50$: `<0.01 s` vs. `0.02 s` for `fastglmPure(LLT)`, `0.42 s` for `fastglmPure(QR)`, and `0.47 s` for `stats::glm.fit`), Binomial ($50\text{k}\times 50$: `0.02 s` vs. `0.06 s` LLT, `0.32 s` QR, `0.29 s` `glm.fit`), Poisson ($100\text{k}\times 30$: `0.03 s` vs. `0.06 s` LLT, `0.34 s` QR, `0.50 s` `glm.fit`), and Gamma-log ($50\text{k}\times 30$: `0.01 s` vs. `0.02 s` LLT, `0.12 s` QR, `0.17 s` `glm.fit`), agreeing on coefficients to $\le 3.9 \times 10^{-8}$.
  - **Sparse-truth recovery (`autoglm(..., ic = "support")`):** Recovers **$F_1 = 1.000$ and 100% True-Zero Specificity** (setting all 15–45 noise slopes to exact zero) across all five families in **0.39–1.84 s** (using zero-copy OpenMP active-set splicing), cutting parameter error $\|\hat\beta - \beta^\star\|_2$ by **2.0–4.1×** (e.g., Gaussian `0.0049` vs. `0.0200`, Binomial $p=50$ `0.0222` vs. `0.0651`, Poisson `0.0052` vs. `0.0118`) compared to the dense solutions (0% exact zeros) returned by `fastglm` and `stats::glm.fit`.
- **Sparse-Truth GLMMs (`ic = "none"` vs. `ic = "support"` vs. 8-thread `turboglmm`, `glmmTMB` & `lme4`):**
  - **Gaussian 1-level ($50\text{k}, q=1\text{k}, s=4/12$):** `0.01 s` (`autoglmm_fit`, `ic = "none"`) / `0.03 s` (`autoglmm`, `ic = "none"`) / `0.10 s` (`autoglmm`, `ic = "support"`, $F_1 = 1.000$, 100% exact zeros, $L_2 = 0.0069$ vs. `0.0085` dense) vs. `0.02 s` for 8T `turboglmm`, `0.44 s` for `lme4` (**44× faster**), and `23.15 s` for `glmmTMB` (**2,315× faster**).
  - **Binomial 1-level ($50\text{k}, q=1\text{k}, s=4/12$):** `0.15 s` (`autoglmm_fit`) / `0.17 s` (`autoglmm`, `ic = "none"`) / `1.81 s` (`autoglmm`, `ic = "support"`, $F_1 = 1.000$, 100% exact zeros, $L_2 = 0.0206$ vs. `0.0293` dense) vs. `0.25 s` for 8T `turboglmm` (`0.18 s` `hessian = FALSE`), `22.18 s` for `glmmTMB` (**148× faster**), and `102.1 s` for `lme4` (**681× faster**).
  - **Poisson 1-level ($50\text{k}, q=2\text{k}, s=4/12$):** `0.10 s` (`autoglmm_fit`) / `0.11 s` (`autoglmm`, `ic = "none"`) / `1.48 s` (`autoglmm`, `ic = "support"`, $F_1 = 1.000$, 100% exact zeros) vs. `0.14 s` for 8T `turboglmm` (`0.12 s` `hessian = FALSE`), `13.86 s` for `glmmTMB` (**139× faster**), and `143.8 s` for `lme4` (**1,438× faster**).
  - **Binomial random slopes ($25\text{k}, q=500, s=3/10$):** `0.11 s` (`autoglmm_fit`) / `0.13 s` (`autoglmm`, `ic = "none"`) / `0.69 s` (`autoglmm`, `ic = "support"`, $F_1 = 1.000$, 100% exact zeros, $L_2 = 0.0290$ vs. `0.0620` dense — **2.1× lower error**) vs. `0.42 s` for 8T `turboglmm` (`0.11 s` `hessian = FALSE`) and `14.89 s` for `glmmTMB` (**135× faster**).
  - **2-way crossed Binomial ($50\text{k}, 300\times 3\text{k}, s=4/10$, direct Block-Schur):** `0.22 s` (`autoglmm_fit`) / `0.23 s` (`autoglmm`, `ic = "none"`) / `1.58 s` (`autoglmm`, `ic = "support"`, $F_1 = 1.000$, 100% exact zeros) vs. `0.53 s` for 8T `turboglmm` (**2.4× faster**) and `29.61 s` for `glmmTMB` (**135× faster**).
  - **Ultra-large crossed Binomial ($100\text{k}, 3{,}000\times 3{,}000, s=4/10$, both `solver = "iterative"` PCG):** `0.57 s` (`autoglmm_fit`) / `1.64 s` (`autoglmm`, `ic = "none"`) / `5.26 s` (`autoglmm`, `ic = "support"`, $F_1 = 1.000$, 100% exact zeros) vs. `1.62 s` for 8T `turboglmm(solver = "iterative")` (**2.9× faster** matrix-only) and `31.42 s` for `turboglmm`'s default `solver = "auto"` (**55× faster**).
- **High-dim. GLMM $L_0$ selection & holdout `emmeans` ($n = 800, p = 40, s = 4$, 20 reps):** `autoglmm(..., ic = "support")` recovers **$F_1 = 1.000$** (0.00 FP) in **0.10 s**, cutting estimation error **2.7×** (`0.211` vs. `0.575` dense `ic = "none"`), with **100% 95% CI coverage** (20/20) via `refit_holdout()` + `emmeans::emmeans()`.

![Sparse-truth GLM and GLMM speed and exact-zero recovery vs. fastglm, turboglmm, glmmTMB, and lme4](man/figures/fig4_fastglm_turboglmm_benchmarks.png)

### Genome-wide selection on real genotypes

In the [PLINK 2 tutorial](https://www.cog-genomics.org/plink/2.0/tutorials/qwas1), `autoGLM` searched **1,910,654 SNPs in 3,202 individuals**. It recovered **49/49** planted effects for the simulated quantitative trait in **46 s** and **12/23** for the binary trait in **74 s**. Neither joint fit selected an additional SNP.

With the same 2,583 pedigree founders and ten genotype PCs, `autoGLM` recovered 48 quantitative effects with one additional marker. At the tutorial cutoff PLINK's single-marker tests recovered the same 48 with 293 additional calls. Clumping reduced the list to 62 leads, 45 of them planted. [Compare both traits, timings and held-out p-values](https://tomwenseleers.github.io/autoGLM/articles/benchmarks.html#plink-gwas).

![Genome-wide selection and single-SNP tests on the PLINK tutorial genotypes](man/figures/plink_gwas.png)

### 1. One-Million-Predictor Dense Screening & $10{,}000 \times 10{,}000 \times 550$ GC/MS Deconvolution

- **1,000,000-variable dense Gaussian ($n = 1{,}000$, $s = 60$, unknown $\sigma^2$):** `autoGLM (ic = "fdr")` solves the full 8 GB dense design via OpenMP $O(G)$ top-$k$ ISIS in **4.75 s**, recovering **45 / 60 true signals with 0 false positives ($F_1 = 0.857$, $\mathrm{MCC} = 0.866$, $\|\hat\beta - \beta^\star\|_2 = 0.474$)**—discovering 3 more true signals than GIC/Bonferroni ($F_1 = 0.824$, $\|\hat\beta - \beta^\star\|_2 = 0.579$) with zero false discoveries.
- **$10{,}000 \times 10{,}000 \times 550$ GC/MS Poisson deconvolution (1,000 overlapping peaks):** Lock-free channel-parallel OpenMP deconvolution with 15-pass neighbor-coupled peak-shift alignment resolves all $5.5 \times 10^6$ cells in **18.3 s**, achieving **963 / 1,000 exact-scan peaks (FP = 7, $F_1 = 0.978$)**, **998 / 1,000 within $\pm 1$ scan ($F_1 = 0.9985$)**, and median spectral correlation **$r = 0.9987$**. Exact full-chromatogram Poisson count-thinning confirmation (`confirm_thinning()`, FWER 5%) finishes in **24.0 s** (945 exact confirmed peaks).

![One-million-variable dense Gaussian ISIS, 10,000 x 10,000 x 550 GC/MS Poisson deconvolution, and OpenMP thread scaling](man/figures/fig1_million_and_deconv.png)

### 2. 25,000-SNP LD-Block GWAS & Single-Cell RNA-seq Bulk Cell-Type Deconvolution

- **Quantitative & Case–Control GWAS ($p = 25{,}000$ diploid SNPs in 5,000 LD blocks):** `autoGLM` runs **30–38× faster** than 5-fold CV `glmnet` (**0.14 s vs. 5.25 s**), improves out-of-sample $R^2$ (**0.639 vs. 0.581**) and binary AUC (**0.735 vs. 0.726**), and recovers **12 / 12 causal LD blocks with 0 false blocks ($F_1 = 1.000$)** vs. 96 false LD blocks for LASSO ($F_1 = 0.200$).
- **Direct 2-bit PLINK `.bed` multilocus GWAS (`2,500 individuals × 50,000 diploid SNPs`, zero dense expansion):** Passing a PLINK 1.9 `.bed` path directly to `autoglm("cohort.bed", y, covariates = pop$Q[, -1], ic = "fdr")` streams packed 2-bit bytes in OpenMP without ever expanding the 125M-genotype matrix into RAM, resolving all **6 / 6 causal variants with 0 false positives ($F_1 = 1.000$)** under strong 5-population stratification in **0.86 s** (`read_plink()` / `write_plink()` included).
- **scRNA-seq bulk deconvolution (500 markers × 14 cell types × 40 samples):** Recovers all 6 / 6 present cell types ($r = 0.9996$, RMSE $= 0.0031$) while setting all 8 absent correlated lineages to **exact zero** (eliminating the false leakage of unpenalised NNLS) and formally confirming all 6 types via Poisson count thinning.

![25,000-SNP LD-block GWAS and single-cell RNA-seq bulk cell-type deconvolution results](man/figures/fig2_gwas_and_scrna.png)

### 3. 2,000-Gene Cox Survival & Real Evolutionary Biology (`ape::carnivora` PGLS + Exact Selective Inference)

- **2,000-gene Cox PH survival:** `autoGLM` finishes in **0.03 s** (**3,667× faster** than 5-fold CV `glmnet` at 110.0 s), matching test concordance ($\text{C-index} = 0.846$) with exact support recovery (**6/6 TP, 0 FP, $F_1 = 1.000$** vs. 48 false genes for LASSO).
- **Real `ape::carnivora` ($n = 91$ carnivore species, log gestation length):** Ordinary OLS falsely flags litter size (`log_LS`, $\hat\beta = -0.224$) alongside female body mass (`log_FW`). `autoGLM` Phylogenetic GLS profiles **REML Pagel's $\widehat\lambda = 0.492$**, eliminates phylogenetically confounded litter size, and confirms `log_FW` via exact conditional Beta-ray **`selective_inference()`** using 100% of species ($p_{\text{sel}} = 7.25 \times 10^{-6}$).

![2,000-gene Cox survival benchmark and real ape::carnivora Phylogenetic GLS with exact selective inference](man/figures/fig3_cancer_and_phylo.png)

### 4. Verified FWER, GEE Sandwich, and Post-Selection Inference Calibration

Across 200 independent Monte Carlo replicates (nominal $\alpha = 0.05$), Studentized $F$ hits **5.0% exact FWER**; GEE Satterthwaite sandwich inflation slashes clustered null false positives 6-fold from **48.0% (naive OLS) to 8.0%**; exact conditional quadratic-ray selective $p$-values calibrate cleanly at **6.0%** on AIC-selected noise variables; and split-sample universal e-values (`validate_groups()`) and Gaussian data fission (`select_fission()`) enforce strict finite-sample FWER $\le 5\%$.

![200-replicate empirical Type I error, GEE sandwich inflation, and post-selection inference calibration](man/figures/fig4_calibration_and_inference.png)

### 5. Cross-Suite Harmonised Families & Native Missing-Response Support

`autoGLM` achieves exact support recovery ($F_1 = \mathbf{1.000}$) in milliseconds across `zinb()` (35% dropout, $\widehat\pi_0 = 0.37$, `0.19 s`), `dirichlet_multinomial()` (overdispersed compositional driver selection with zero pseudocounts, `0.66 s`), `student_t(4)` (7.5% $\pm 24\sigma$ outliers, `<0.01 s`), `tobit(lod = 0)` (left-censored LOD, $\eta\,r = 1.000$), and 15% entrywise multichannel `NA`s without dropping partially observed rows—plus compiled C++17 `nbinom1()`, `beta_family()`, `betabinomial()`, and `tweedie()` families.

---

## Quick Example

```r
library(autoGLM)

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
fit_gcms <- autoglm(X_psf_sparse, Y_counts, family = poisson("identity"),
                    intercept = FALSE, nonnegative = TRUE, grouped = TRUE,
                    ordered = TRUE, ic = "support")
ct <- confirm_thinning(X_psf_sparse, Y_counts, train_frac = 0.5,
                       family = poisson("identity"), intercept = FALSE,
                       nonnegative = TRUE, grouped = TRUE, control = "FWER")
```

## Documentation & Preliminary Manuscript Draft

- **Website & Vignettes:** [https://tomwenseleers.github.io/autoGLM/](https://tomwenseleers.github.io/autoGLM/)
- **Preliminary manuscript draft (potential target journal: *JMLR*):** [autoGLM.pdf](https://github.com/tomwenseleers/autoGLM/blob/main/autoGLM-paper/autoGLM.pdf)
- [Reproducible benchmarks](https://github.com/tomwenseleers/autoGLM/tree/main/benchmarks)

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