# High-dimensional Gaussian data fission (p > n) without sample splitting
set.seed(181)

# Proteomics panel: p = 80 candidate proteins on n = 60 patients, known assay variance
n <- 60L; p <- 80L
X <- matrix(rnorm(n * p), n, p,
            dimnames = list(NULL, paste0("Prot", seq_len(p))))
y <- 2.2 * X[, 7] - 2.0 * X[, 29] + 1.8 * X[, 54] + rnorm(n, sd = 1.0)

# Exact 50/50 Fisher-information fission (gamma = 1) with FWER confirmation
fis <- select_fission(
  X, y, dispersion = 1.0, gamma = 1.0, seed = 42L,
  control = "FWER", alpha = 0.05, ic = "support", ncores = 1L
)
fis$tests[, c("group", "gain", "log_e", "adjusted", "confirmed")]
fis$confirmed
