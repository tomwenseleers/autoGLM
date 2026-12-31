# Disjoint discovery & validation group testing across linear, count, and GLS models
set.seed(8)

# 1. Three-fold discovery + exact partial-F confirmation on a biomarker panel
n <- 300L
X <- matrix(rnorm(n * 8L), n, 8L,
            dimnames = list(NULL, paste0("gene", seq_len(8L))))
y <- 2.0 * X[, 2] - 1.3 * X[, 5] + rnorm(n)
h_gauss <- autoreg_holdout(X, y, folds = 3L, ic = "support",
                           seed = 41L, ncores = 2L)
print(h_gauss)

# 2. Poisson clinical count outcome with fitted-null parametric bootstrap
counts <- rpois(n, exp(0.5 + 0.65 * X[, 2] - 0.5 * X[, 5]))
h_pois <- autoreg_holdout(X, counts, family = poisson(),
                          validation = 201:300, ic = "support",
                          B = 199L, seed = 29L, ncores = 2L)
h_pois$tests[, c("group", "stat", "p_value", "adjusted", "confirmed")]

# 3. Spatially correlated GLS holdout with exact Schur-complement whitening
pos <- seq(0, 10, length.out = 120L)
V_ar <- 0.7^abs(outer(pos, pos, "-"))
L_ar <- t(chol(V_ar))
X_sp <- matrix(rnorm(120L * 6L), 120L, 6L,
               dimnames = list(NULL, paste0("env", 1:6)))
y_sp <- 1.6 * X_sp[, 1] - 1.2 * X_sp[, 4] + as.numeric(L_ar %*% rnorm(120L, sd = 0.7))
h_gls <- autoreg_holdout(X_sp, y_sp, cov = V_ar, validation = 81:120,
                         ic = "support", seed = 13L, ncores = 1L)
h_gls$groups
