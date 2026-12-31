# Parametric response simulation and DHARMa residual diagnostics for NB2 counts
set.seed(141)

n <- 180L
eco <- data.frame(
  temp = rnorm(n),
  moisture = rnorm(n),
  noise1 = rnorm(n),
  noise2 = rnorm(n)
)
eco$counts <- rnbinom(n, mu = exp(1.4 + 0.7 * eco$temp - 0.6 * eco$moisture),
                      size = 3.0)

fit_nb <- autoglm(counts ~ temp + moisture + noise1 + noise2,
                  data = eco, family = nbinom2(), ic = "support",
                  keep_data = TRUE, ncores = 1L)

# Generate 100 parametric posterior-predictive replicates
sims <- simulate(fit_nb, nsim = 100L, seed = 42L)
dim(sims)

# Compare observed vs simulated mean, variance, and zero fraction
c(
  obs_mean = round(mean(eco$counts), 2),
  sim_mean = round(mean(as.matrix(sims)), 2),
  obs_zero = round(mean(eco$counts == 0), 3),
  sim_zero = round(mean(as.matrix(sims) == 0), 3)
)

# Direct DHARMa residual uniformity check (optional Suggests package)
if (requireNamespace("DHARMa", quietly = TRUE)) {
  dh <- DHARMa::createDHARMa(
    simulatedResponse = as.matrix(sims),
    observedResponse = eco$counts,
    fittedPredictedResponse = fitted(fit_nb),
    integerResponse = TRUE
  )
  c(median_scaled_resid = round(stats::median(dh$scaledResiduals), 3))
}
