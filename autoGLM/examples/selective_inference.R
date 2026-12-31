# Exact conditional quadratic-ray selective inference on enumerated best subset
set.seed(171)

n <- 120L; p <- 7L
X <- matrix(rnorm(n * p), n, p,
            dimnames = list(NULL, paste0("marker", seq_len(p))))
y <- 1.5 + 1.25 * X[, 2] - 1.05 * X[, 5] + rnorm(n, sd = 1.0)

# 1. Known-variance exact chi-ray selective inference
fit_known <- autoglm(X, y, dispersion = 1.0, ic = "support",
                     exact = TRUE, keep_data = TRUE, ncores = 1L)
selective_inference(fit_known, target = "selected", control = "FWER")

# 2. Unknown-variance exact Beta-ray selective inference (full vs selected target)
fit_unk <- autoglm(X, y, ic = "support", exact = TRUE,
                   keep_data = TRUE, ncores = 1L)
selective_inference(fit_unk, target = "selected", control = "FWER")
selective_inference(fit_unk, target = "full", control = "FDR")
