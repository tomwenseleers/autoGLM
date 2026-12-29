# A genome-wide test of SNP selection

Can a joint regression identify the exact SNPs used to simulate a trait on real genotypes? The [PLINK 2 GWAS tutorial](https://www.cog-genomics.org/plink/2.0/tutorials/qwas1) supplies two phenotypes and the corresponding effect files. This benchmark uses the [expanded 1000 Genomes panel](https://doi.org/10.1016/j.cell.2022.08.004) with 3,202 individuals, including relatives. The earlier Phase 3 release contains 2,504 individuals.

## Results on 1,910,654 SNPs

The genome-wide search in all 3,202 individuals recovered **49/49** planted quantitative effects and **12/23** binary effects without selecting another SNP. The runs took 46.44 and 73.81 seconds. These fits include relatives and omit PC adjustment. We use a common set of 2,583 pedigree founders and ten genotype PCs for the main comparison below. A pedigree founder has no recorded parents in the data. Distant relatedness can remain.

![Exact support recovery and fraction of calls with a planted effect](../../autoSelect/man/figures/plink_gwas.png)

The [benchmark article](https://tomwenseleers.github.io/autoSelect/articles/benchmarks.html#plink-gwas) gives the timings and results. The [inference article](https://tomwenseleers.github.io/autoSelect/articles/inference.html#plink-inference) derives the adjustment across discovery splits. The complete aggregate results are in [results](results).

| File | Contents |
|:---|:---|
| [observed.csv](results/observed.csv) | Eight joint selections and eight single-marker scans, each scan scored at two cutoffs |
| [clumping.csv](results/clumping.csv) | Exact matches among the PC-adjusted PLINK leads |
| [locus_check.csv](results/locus_check.csv) | Distance and squared genotype correlation for the one mismatched pair |
| [marginal_overlap.csv](results/marginal_overlap.csv) | How many of the joint selections pass each marginal cutoff |
| [fold_counts.csv](results/fold_counts.csv) | Discovery sample sizes, selected counts and held-out tests by fold |
| [confirmation.csv](results/confirmation.csv) | Universal and classical tests across folds, with and without restricting the summary to the original selections |
| [native_validation.csv](results/native_validation.csv) | Held-out refits in autoSelect 0.1.4, with run times and numerical checks against R |
| [bootstrap_counts.csv](results/bootstrap_counts.csv) | Null simulation results for the same hypotheses |
| [calibration.csv](results/calibration.csv) | Single-test rejection frequencies under two specified logistic null models |
| [proxy_check.csv](results/proxy_check.csv) | Partial associations of the linked proxy before and after restoring the missed simulated marker |
| [probit_check.csv](results/probit_check.csv) | A different link for the PC-adjusted binary test |
| [family_null.csv](results/family_null.csv) | Frequency of at least one rejection per nonempty fold under the joint logistic null |
| [repeat_scans.csv](results/repeat_scans.csv) | Repeat timings for the adjusted PLINK scans |

## Reproduce the figure and check the tables

Run these commands in this directory. They require only R and the aggregate files.

```sh
Rscript --vanilla check.R results
Rscript --vanilla figure.R results figures
```

## Reproduce the analyses

1. Copy the scripts in this directory, including `inputs.json`, to a **fresh private folder outside any Git repository**. All intermediate files and variant-level results will stay there. Allow at least 36 GiB of free space in addition to the download. The study inputs and individual-level outputs are excluded from this repository.
2. Download `plink2tut.tar.gz` from the [tutorial setup page](https://www.cog-genomics.org/plink/2.0/tutorials/tutorial_setup). The extractor streams the archive, reads seven named files and checks them against SHA-256 digests in [inputs.json](inputs.json). It stops if the release differs.
3. Install [autoSelect](https://tomwenseleers.github.io/autoSelect/), [PLINK 2](https://www.cog-genomics.org/plink/2.0/), R and Python 3.11 or later. Put `plink2` and `Rscript` on the executable search path, or set `PLINK2` and `RSCRIPT` to the executable paths. In the private copy run

```sh
python -m pip install zstandard==0.24.0
python extract.py /path/to/plink2tut.tar.gz
python run.py
```

This creates `comparison.csv` with the same columns as `results/observed.csv`. The optional commands below run the separate inference and calibration experiments. Set the last argument to the number of local R workers. The calibration experiment is computationally intensive.

```sh
Rscript --vanilla smoke.R
Rscript --vanilla infer.R
Rscript --vanilla score_inference.R
Rscript --vanilla bootstrap.R 4
Rscript --vanilla pack_report.R
python validate_private.py
Rscript --vanilla proxy_diagnostic.R
Rscript --vanilla probit_check.R
Rscript --vanilla native_validation.R 8
Rscript --vanilla check_holdout.R
Rscript --vanilla calibration.R 4
Rscript --vanilla family_null.R 4
```

Use a fresh private directory when changing an input or a setting. Completed PLINK and discovery steps are reused. The original genome-wide runs used a Windows laptop with an Intel Core i9-11950H and 64 GB RAM, up to 12 threads per scan or fit, PLINK 2 v2.0.0-b.1.6 AVX2 (8 December 2026), R 4.5.0 with autoSelect 0.1.3, Python 3.13.9 and zstandard 0.24.0. Timings exclude QC, format conversion, PC estimation, clumping, scoring and the subsequent validation experiments.

## What was fitted

* `reference.py` retains autosomal SNPs with `--snps-only --hwe 0.05 keep-fewhet --maf 0.05`. Of 75,193,455 input variants, 6,881,079 passed. PLINK's `--indep-pairphase 100 0.8` retained 1,910,654. Chromosome, position and both alleles define the matching key. All 10,000 candidates in each effect file remained available.
* `simgwas_quant1` has 49 nonzero entries and `simgwas_qual1` has 23. All nonzero entries in the supplied lists are +1. This is a sparse simulation with effects of the same sign. [The tutorial](https://www.cog-genomics.org/plink/2.0/tutorials/qwas1) specifies heritability near 0.9 and thresholds a Gaussian liability to generate the binary outcome. The binary outcome has 359 cases and 2,843 controls, coded 1 and 0 in R. The founder subset has 279 cases.
* `subset.R` calls `autoSelect::gselect` on a packed SNP-major PLINK file. Iterative screening considers up to 1,024 SNPs per round, retaining active SNPs, with up to five rounds. The support criterion uses `alpha = 0.05` and the number of selectable SNPs in the panel. None of the fits reached the 128-SNP limit. The nonzero-effect list is read for scoring after selection.
* We ran each trait in all individuals (`qwas`), in founders without PCs, in founders with ten mandatory genotype PCs and in all individuals restricted to the 10,000 candidates (`quant1` or `qual1`). Only the restricted designs use the simulation's candidate lists as input. They include the zero coefficients as well as the nonzero ones.
* [PLINK 2](https://doi.org/10.1186/s13742-015-0047-8) fits each SNP separately by linear or logistic regression, with `no-firth` for the latter. The tutorial uses $10^{-6}$ as an output filter. Bonferroni uses $0.05/p$ for the panel size $p$. Both cutoffs use the same timed scan. Following the [postprocessing tutorial](https://www.cog-genomics.org/plink/2.0/tutorials/qwas2), `followup.py` clumps the founder results using unphased $r^2$, a threshold of 0.2, a 250 kb radius and overlapping clumps. We count an exact match only when the lead SNP itself has a nonzero simulated coefficient.
* `exact` counts selected SNPs with a nonzero coefficient. `other` counts the remaining calls. `missed` counts unselected nonzero effects. A marker with coefficient zero can have a real marginal association through LD or population structure. The raw counts compare support recovery. They cannot establish type I error rates for the marginal association tests.

## Post-selection p-values

Inference on the original selection would have to account for the genome-wide screen. Restricting attention to the final markers would miss that step. We use a separate discovery and validation analysis. `holdout.R` assigns the connected components of the recorded pedigree to three folds with seed 20261228. It includes parents whose identifiers are present only in the pedigree. The fold assignment is shared across outcomes and panels. Genotype-only PCs are treated as fixed covariates.

In each rotation, `infer.R` hides the validation outcomes before rerunning the whole genome-wide selection. `validate_groups()` tests the selected model by comparing the frozen discovery likelihood with the largest validation likelihood in the model omitting the tested SNP. The small design passed to validation contains the intercept, all mandatory PCs where applicable and the selected SNPs. We reconstruct its predictions and check the likelihoods independently by QR projection or logistic regression. For binomial data we also use the entropy dual bound on the reduced-model likelihood and take the more conservative e-value. The Gaussian calculation profiles the unknown variance.

The three-fold universal adjustment allocates equal weight to selected SNPs within each split and averages their weighted e-values across *all three* folds, with zero contribution from a fold that did not select the SNP. Classical held-out tests use a Gaussian partial F test or a logistic likelihood-ratio test. `bootstrap.R` simulates the exact Gaussian null pivot (99,999 draws) or simulates binary outcomes under the fitted reduced logistic model and refits both models (19,999 draws). The bootstrap tail probability is $(1+b)/(1+B)$ for $b$ exceedances in $B$ draws. We use Holm within each fold and a factor of three for the minimum across folds, separately for each trait and panel.

The [native implementation](native_validation.R) in autoSelect 0.1.4 reuses those held-out designs. On eight OpenMP threads the Gaussian comparison took 0.75 s for 297 group tests with 99,999 simulated pivots each. The 19 logistic comparisons took 95.30 s with 19,999 refitted draws each. Across all 316 tests the largest discrepancy between the observed statistics and the independent R fits was below $1.3 \times 10^{-11}$. All adjusted decisions agreed. In the founder analysis the native random stream gave 20 exceedances for the sole binary test, hence $21/20{,}000=0.00105$ and an adjusted p-value of 0.00315. The R reference used a separate stream and gave 17 exceedances.

For a new analysis `gselect_holdout("cohort.bed", y, folds = pedigree, ic = "support", ncores = 8)` runs discovery and validation in one call. Supply fold labels in `.fam` order, a 0/1 phenotype and `family = binomial()` for case-control data. The optional [packed-input check](check_holdout.R) exercises this interface on each 10,000-variant candidate panel and verifies the held-out statistics against direct R fits. The [inference guide](https://tomwenseleers.github.io/autoSelect/articles/inference.html#held-out-tests) describes the error adjustment and the working distributions for other outcomes.

`private_*_full_selections.csv` contains the original selections. A blank p-value means the SNP never entered a discovery model in the three rotations. `private_*_boot_results.csv` includes the full union of discovery sets. A low adjusted p-value can support an LD proxy if the corresponding planted SNP was absent from the model. The reported tests condition on discovery in the split fits, with the usual independence and model assumptions. They do not condition on the complete initial selection event or test biological causality.

`calibration.R` checks the first selected SNP by marker index in the first binary fold in each panel. It generates 1,000 fresh outcomes from that SNP's fitted reduced model, holds the design fixed, re-estimates nuisance parameters and compares the ordinary and bootstrap likelihood-ratio tests at 5%. Each bootstrap uses up to 999 draws. It stops early only when even zero further exceedances cannot change the rejection decision. Exact binomial confidence intervals describe Monte Carlo uncertainty. This checks per-test calibration under those two specified nulls. It does not evaluate genome-wide FWER or misspecification.

`family_null.R` holds the four nonempty binary validation designs fixed. Within each fold it generates a common outcome for all the SNP tests from a model with zero coefficients for every selected SNP. It retains an intercept and, where applicable, the ten PCs. Under a complete null, Holm rejects at least one of $m$ hypotheses in that fold if and only if the smallest p-value is at most $0.05/(3m)$. We simulate 1,000 outcomes for each design and use $360m-1$ draws per test, so this cutoff lies on the Monte Carlo grid. The founder design has an independent follow-up with 10,000 fresh responses. The code records both experiments. These checks hold selection fixed and use a smaller Monte Carlo budget than the actual tests. They measure false rejections within a fold under the specified model. They do not repeat the discovery screen or test the entire genome-wide procedure under every configuration of effects.

`proxy_diagnostic.R` adds the omitted planted SNP to the validation model containing the quantitative proxy, then checks the result after including all 49 effects. Only this diagnostic uses the planted support for adjustment. `probit_check.R` refits the single founder binary test with a probit link, consistent with thresholding a Gaussian liability. Omitted loci can still affect the conditional distribution.
