# Quickstart: unified GLM/GLMM selection and valid holdout inference
set.seed(42)

# 1. Clinical biomarker panel (n = 180 patients, 10 candidate markers)
n <- 180L
X <- matrix(rnorm(n * 10L), n, 10L,
            dimnames = list(NULL, paste0("marker", 1:10)))
df <- data.frame(
  hospital = factor(rep(paste0("H", 1:12), each = n / 12L)),
  treatment = factor(rep(c("control", "active"), length.out = n)),
  X
)
re_hosp <- rnorm(12L, sd = 0.45)[df$hospital]
eta <- -0.4 + 0.9 * (df$treatment == "active") +
  0.85 * df$marker2 - 0.75 * df$marker7 + re_hosp
df$events <- rpois(n, exp(eta))

# Automatic L0 fixed-effect selection in a Poisson GLMM
fit_glmm <- autoglmm(
  events ~ treatment + marker1 + marker2 + marker3 + marker4 +
    marker5 + marker6 + marker7 + marker8 + (1 | hospital),
  data = df, family = poisson(), always = ~ treatment,
  ic = "support", ncores = 1L
)
print(fit_glmm)
fit_glmm$selected

# 2. High-dimensional GLM screening + valid 3-fold holdout confirmation
y_cont <- 1.2 + 1.4 * X[, 2] - 1.1 * X[, 7] + rnorm(n, sd = 0.8)
fit_glm <- autoglm(X, y_cont, ic = "support", ncores = 1L)
fit_glm$selected

hold <- autoreg_holdout(X, y_cont, folds = 3L, ic = "support",
                        seed = 7L, ncores = 1L)
hold$groups
