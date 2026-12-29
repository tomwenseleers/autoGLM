# Testing selected groups on held-out observations

Install autoSelect 0.1.4 or later and the R package `survival`. From the
repository root, the following commands reproduce the tables and the
[calibration figure](../../autoSelect/vignettes/figures/holdout_calibration.png).
All five experiments use simulated responses and require no downloads.

```sh
Rscript --vanilla benchmarks/holdout/reference.R benchmarks/holdout/results/statistics.csv
Rscript --vanilla benchmarks/holdout/calibrate.R benchmarks/holdout/results/null_calibration.csv 1000 199 8
Rscript --vanilla benchmarks/holdout/pipeline_null.R benchmarks/holdout/results/pipeline_null.csv 1000
Rscript --vanilla benchmarks/holdout/positive_control.R benchmarks/holdout/results/positive_control.csv
Rscript --vanilla benchmarks/holdout/estimated_nuisance.R benchmarks/holdout/results/estimated_nuisance.csv
Rscript --vanilla benchmarks/holdout/figure.R
```

The scripts set the seeds. Random streams are independent of thread scheduling
on the same build. C++ standard libraries may generate different draws on
different platforms. We used R 4.5.0 on Windows x64 with OpenMP.

## Are the observed statistics correct?

[reference.R](reference.R) fits a two-column group and a singleton alongside
a mandatory adjustment covariate on 400 discovery rows and validates them
on 240 independent observations. A zero selection cost keeps the design
fixed. Each statistic is recomputed on the original columns using R's
`glm.fit`, `survival::coxph` with Breslow ties or a separate likelihood
optimisation with `optim`. Across [64 comparisons](results/statistics.csv)
under 32 family, link and response specifications, the maximum absolute
difference was below $7.4\times10^{-11}$. The script also compares the
bootstrap tails across one and eight threads for the non-Gaussian-linear
cases. The 99 draws here check the implementation.

## Does one null group reject at the specified rate?

[calibrate.R](calibrate.R) tests a prespecified predictor with no effect in
the presence of a mandatory covariate. An independent discovery fit fixes
the groups. Each of the 15 families has 1,000 new responses on a fixed
160-row validation design. At the 5% level the rejection rates were
[4.2–6.0%](results/null_calibration.csv). The 95% Clopper–Pearson intervals
are pointwise. Gaussian linear models use the exact partial F law. All
other families use 199 null draws, so 5% lies on the simulation grid.

These are checks under specified outcome models. For instance, the
quasi-Poisson example uses a scaled Poisson with dispersion two and the
quasi-binomial example uses ten beta-binomial trials per row. The survival
example has independent exponential censoring. The adjustment covariate
changes the mean, hazard or category distribution in every family.

## What if discovery also estimates a distribution parameter?

[estimated_nuisance.R](estimated_nuisance.R) generates 1,000 fresh data
sets per family. For each data set we allow 320 discovery observations
to determine the negative-binomial size or the Tobit threshold. Validation
uses the remaining 160 observations, with 199 bootstrap draws. The true
sizes are four and the true censoring limit is zero. We charge zero for
the candidate in discovery. The [numbers of rejections](results/estimated_nuisance.csv)
out of 1,000 were 48 for NB2, 53 for zero-inflated NB2 and 45 for Tobit.
In one zero-inflated run the candidate did not enter. This run contributes
no rejection. Use a known detection limit when available, particularly
when few rows are censored.

## What happens when discovery itself selects a subset?

[pipeline_null.R](pipeline_null.R) uses one mandatory term and six
correlated null candidates. Each simulated data set has 300 rows. We run
AIC selection on two thirds, test on the remaining third with Holm's
correction and repeat for all three folds. We report the first split at
5% and the union of the three folds at 5% divided by three per fold. Empty
selections count as no rejection. We used 599 null draws for each
non-Gaussian test. The [results](results/pipeline_null.csv) give numbers
of selections, tests, failures and data sets with any false rejection.
The one-split result uses the first of the three folds on each data set.
The three-fold totals already include these tests. This experiment
measures the family-wise error rate under the complete candidate null.
Across the three folds, 40,596 tests and 22,584,696 bootstrap draws
completed successfully. For the Dirichlet–multinomial, AIC selected a
candidate in only two of the 1,000 data sets. The zero rejections here
mainly reflect sparse selection. The prespecified test in panel A gives a more informative check
of the test itself for this family.

## Can the tests confirm a genuine group?

[positive_control.R](positive_control.R) adds a group of two active
predictors and four inactive candidates. Each design contains seven
independent standard normal columns, including a compulsory covariate.
The response generator in `calibrate.R` takes
$u=0.3x_1+0.6x_2-0.45x_3$ as its signal. The links, count totals and
noise laws determine the signal strength for each outcome. Of 300 rows,
200 are available for AIC selection and 100 for Holm-adjusted validation.
We requested `method = "partial_F"` and used 199 bootstrap draws for each
test outside the Gaussian linear model. The two-column group adds two
parameters for an ordinary regression, four for the three-class
multinomial and six for the Dirichlet-multinomial.

The [active group](results/positive_control.csv) was selected in all
1,500 simulations. It was confirmed in 81 of 100 binomial simulations,
99 of 100 Cox simulations and 100 of 100 in each other family.
`other_rejected` counts simulations with any additional confirmation.
These are checks at one choice of effect size per family.

See the [PLINK analysis](../plink_gwas/#post-selection-p-values) for a
separate test of 316 held-out comparisons on real genotypes and simulated
phenotypes. The [tutorial](https://tomwenseleers.github.io/autoSelect/articles/inference.html#held-out-tests)
covers testing a separate validation cohort and accounting for multiple
channels, groups and folds.
