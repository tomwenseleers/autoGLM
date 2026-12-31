# Spatial Generalised Least Squares (GLS) feature selection across field plots
set.seed(31)

n <- 120L
coords <- cbind(x = runif(n, 0, 10), y = runif(n, 0, 10))
D <- as.matrix(dist(coords))
# Exponential spatial covariance with range = 2.0 and nugget = 0.15
V_spatial <- 0.85 * exp(-D / 2.0) + 0.15 * diag(n)
L <- t(chol(V_spatial))

# Spatially structured environmental predictors + pure noise covariates
env <- data.frame(
  elevation = as.numeric(L %*% rnorm(n)),
  nitrogen = as.numeric(L %*% rnorm(n)),
  canopy = as.numeric(L %*% rnorm(n)),
  noise1 = as.numeric(L %*% rnorm(n)),
  noise2 = as.numeric(L %*% rnorm(n)),
  noise3 = as.numeric(L %*% rnorm(n))
)
env$biomass <- 5.0 + 1.2 * env$elevation - 0.9 * env$nitrogen +
  as.numeric(L %*% rnorm(n, sd = 0.7))

# GLS whitening removes spatial autocorrelation before L0 subset selection
fit_gls <- autogls(
  biomass ~ elevation + nitrogen + canopy + noise1 + noise2 + noise3,
  data = env, cov = V_spatial, ic = "support", ncores = 1L
)
print(fit_gls)
round(coef(fit_gls), 3)
