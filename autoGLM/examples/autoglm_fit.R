# Ultra-fast compiled C++17 GLM engine (zero formula overhead)
set.seed(17)

# 1. Negative Binomial NB2 count regression with internal predictor scaling
n <- 1200L
X <- cbind(
  dose = rnorm(n, mean = 50, sd = 15),
  temp = rnorm(n, mean = 20, sd = 4),
  humidity = rnorm(n, mean = 0.6, sd = 0.15),
  batch = rbinom(n, 1L, 0.5)
)
eta <- 1.2 + 0.025 * (X[, "dose"] - 50) - 0.08 * (X[, "temp"] - 20) +
  0.4 * X[, "batch"]
y_nb <- rnbinom(n, mu = exp(eta), size = 3.5)

fit_nb <- autoglm_fit(X, y_nb, family = nbinom2(), add_intercept = TRUE,
                      scale_X = TRUE, ncores = 1L)
round(c(fit_nb$coefficients, theta = fit_nb$theta), 3)

# 2. Heteroscedastic Gamma assay with covariate-dependent log-dispersion
Z_disp <- cbind(`(Intercept)` = 1, high_var = X[, "batch"])
phi_true <- exp(-1.6 + 0.9 * X[, "batch"])
mu_g <- exp(0.8 + 0.02 * (X[, "dose"] - 50))
y_gam <- rgamma(n, shape = 1 / phi_true, scale = mu_g * phi_true)

fit_gam <- autoglm_fit(X, y_gam, family = Gamma("log"), add_intercept = TRUE,
                       disp_X = Z_disp, ncores = 1L)
round(fit_gam$disp_coefficients, 3)

# 3. Complete-separation logistic safeguard (Firth / Jeffreys-scale guard)
x_sep <- seq(-2, 2, length.out = 60L)
y_sep <- as.integer(x_sep > 0)
fit_sep <- autoglm_fit(matrix(x_sep, ncol = 1L, dimnames = list(NULL, "score")),
                       y_sep, family = binomial(), add_intercept = TRUE,
                       separation_guard = "auto", ncores = 1L)
list(separation = fit_sep$separation,
     coef = round(fit_sep$coefficients, 3))
