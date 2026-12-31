# Formula discovery + independent holdout refit for valid post-selection CIs
set.seed(161)

# Simulate discovery (n = 220) and independent validation (n = 160) clinical cohorts
make_cohort <- function(n) {
  d <- data.frame(
    arm = factor(sample(c("control", "drugA", "drugB"), n, replace = TRUE)),
    biomarker = rnorm(n),
    age_z = rnorm(n),
    noise1 = rnorm(n),
    noise2 = rnorm(n),
    noise3 = rnorm(n)
  )
  eta <- 0.3 + 0.85 * (d$arm == "drugB") + 0.7 * d$biomarker - 0.5 * d$age_z
  d$outcome <- rpois(n, exp(eta))
  d
}
disc_df <- make_cohort(220L)
val_df  <- make_cohort(160L)

# Step 1: L0 variable & factor selection on discovery data
fit_disc <- autoglm(
  outcome ~ arm + biomarker + age_z + noise1 + noise2 + noise3,
  data = disc_df, family = poisson(), ic = "support", ncores = 1L
)
fit_disc$selected

# Step 2: Refit active support on independent holdout data (valid vcov_holdout)
fit_val <- refit_holdout(fit_disc, val_df, ncores = 1L)
round(confint(fit_val, type = "holdout"), 3)

# Step 3: Valid post-selection marginal means via optional emmeans
if (requireNamespace("emmeans", quietly = TRUE) && "arm" %in% fit_disc$selected) {
  emmeans::emmeans(fit_val, ~ arm, type = "response")
}
