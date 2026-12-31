# S3 extractors: print, summary, coef (raw & shrunk), fitted, and residuals
set.seed(77)

n <- 180L
eco <- data.frame(
  temp = rnorm(n),
  nutrient = rnorm(n),
  salinity = rnorm(n),
  noise1 = rnorm(n),
  noise2 = rnorm(n),
  noise3 = rnorm(n)
)
eco$count <- rpois(n, exp(1.3 + 0.65 * eco$temp - 0.55 * eco$nutrient))

fit <- autoglm(count ~ temp + nutrient + salinity + noise1 + noise2 + noise3,
               data = eco, family = poisson(), ic = "support",
               keep_data = TRUE, ncores = 1L)

print(fit)
summary(fit)

# Named coefficient vector and fitted conditional means
round(coef(fit), 3)
head(round(fitted(fit), 2))

# All four GLM residual definitions
res_summary <- sapply(
  c("response", "pearson", "deviance", "working"),
  function(tp) sd(residuals(fit, type = tp))
)
round(res_summary, 3)

# Optional James-Stein post-selection shrinkage on Gaussian slopes
eco$biomass <- 3.0 + 0.8 * eco$temp - 0.7 * eco$nutrient + rnorm(n, sd = 1.2)
fit_g <- autoglm(biomass ~ temp + nutrient + salinity + noise1 + noise2,
                 data = eco, ic = "prediction", ncores = 1L)
round(cbind(unshrunk = coef(fit_g), shrunk = coef(fit_g, shrink = TRUE)), 3)
