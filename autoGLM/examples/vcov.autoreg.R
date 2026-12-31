# Model-based, cluster-robust sandwich, and valid holdout covariance matrices
set.seed(131)

# 1. Clustered longitudinal survey: model vs cluster-robust sandwich SEs
n_cl <- 30L
n <- n_cl * 6L
df <- data.frame(
  clinic = factor(rep(paste0("C", seq_len(n_cl)), each = 6L)),
  trt = rep(rbinom(n_cl, 1L, 0.5), each = 6L),
  age_z = rnorm(n),
  noise1 = rnorm(n),
  noise2 = rnorm(n)
)
u_cl <- rnorm(n_cl, sd = 0.6)[df$clinic]
df$events <- rpois(n, exp(0.9 + 0.75 * df$trt - 0.5 * df$age_z + u_cl))

fit_gee <- autogee(events ~ trt + age_z + noise1 + noise2,
                   data = df, cluster = "clinic", family = poisson(),
                   corstr = "exchangeable", ic = "support",
                   keep_data = TRUE, ncores = 1L)

V_mod <- vcov(fit_gee, type = "model", active_only = TRUE)
V_sw  <- vcov(fit_gee, type = "sandwich", active_only = TRUE)
round(cbind(
  se_model = sqrt(diag(V_mod)),
  se_sandwich = sqrt(diag(V_sw))
), 3)

# 2. Strictly valid post-selection holdout covariance via refit_holdout()
df_val <- data.frame(
  trt = rbinom(120L, 1L, 0.5),
  age_z = rnorm(120L),
  noise1 = rnorm(120L),
  noise2 = rnorm(120L)
)
df_val$events <- rpois(120L, exp(0.9 + 0.75 * df_val$trt - 0.5 * df_val$age_z))
fit_disc <- autoglm(events ~ trt + age_z + noise1 + noise2,
                    data = df, family = poisson(), ic = "support", ncores = 1L)
fit_hold <- refit_holdout(fit_disc, df_val, ncores = 1L)
round(sqrt(diag(vcov(fit_hold, type = "holdout"))), 3)
round(confint(fit_hold, type = "holdout"), 3)
