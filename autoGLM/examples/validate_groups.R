# Independent holdout validation: universal e-values vs refitted bootstrap
set.seed(37)

# Case-control disease biomarker cohort split into discovery (n=200) & holdout (n=120)
n <- 320L
X <- matrix(rnorm(n * 8L), n, 8L,
            dimnames = list(NULL, paste0("bio", seq_len(8L))))
y <- rbinom(n, 1L, plogis(1.25 * X[, 3] - 1.05 * X[, 6]))

fit <- autoglm(X[1:200, ], y[1:200], family = binomial(),
               ic = "support", ncores = 1L)
fit$selected

# 1. Exact finite-sample universal LRT e-values (subspace null, FWER Holm/e-Bonf)
val_univ <- validate_groups(fit, X[201:320, ], y[201:320],
                            method = "universal", null = "subspace",
                            control = "FWER")
val_univ[, c("group", "gain", "log_e", "adjusted", "confirmed")]

# 2. Held-out refitted parametric bootstrap (FDR control)
val_boot <- validate_groups(fit, X[201:320, ], y[201:320],
                            method = "auto", control = "FDR",
                            B = 199L, seed = 11L, ncores = 2L)
val_boot[, c("group", "stat", "p_value", "adjusted", "confirmed")]
