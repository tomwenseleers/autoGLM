# Zero-inflated, compositional, outlier-robust, and left-censored families
set.seed(14)
n <- 160L; p <- 12L
X <- matrix(rnorm(n * p), n, p, dimnames = list(NULL, paste0("x", seq_len(p))))
eta <- 1.2 + 0.85 * X[, 2] - 0.75 * X[, 6]

# 1. Zero-Inflated Poisson (parasite egg counts with structural zeros)
y_zip <- ifelse(rbinom(n, 1L, 0.35) == 1L, 0, rpois(n, exp(eta)))
fit_zip <- autoglm(X, y_zip, family = zip(), ic = "support", ncores = 1L)

# 2. Zero-Inflated NB2 (single-cell RNA-seq dropout + overdispersion)
y_zinb <- ifelse(rbinom(n, 1L, 0.35) == 1L, 0, rnbinom(n, mu = exp(eta), size = 3))
fit_zinb <- autoglm(X, y_zinb, family = zinb(), ic = "support", ncores = 1L)

# 3. Overdispersed Dirichlet-Multinomial microbiome composition (4 taxa)
B_dm <- matrix(0, p, 4L)
B_dm[2, ] <- c(0.8, -0.5, 0.4, -0.7)
B_dm[6, ] <- c(-0.6, 0.7, -0.5, 0.4)
alpha_dm <- exp(matrix(c(1.5, 1.2, 1.0, 0.8), n, 4L, byrow = TRUE) + X %*% B_dm)
Y_dm <- matrix(0, n, 4L, dimnames = list(NULL, paste0("Taxon", 1:4)))
for (i in seq_len(n)) {
  g <- rgamma(4L, shape = alpha_dm[i, ], rate = 1)
  Y_dm[i, ] <- as.numeric(rmultinom(1L, 120L, g / sum(g)))
}
fit_dm <- autoglm(X, Y_dm, family = dirichlet_multinomial(),
                  ic = "support", ncores = 1L)

# 4. Outlier-robust Student-t regression (assay with gross spike artifacts)
y_out <- 1.0 + 1.5 * X[, 3] - 1.3 * X[, 8] + rnorm(n, sd = 0.5)
oi <- sample.int(n, 12L)
y_out[oi] <- y_out[oi] + sample(c(-1, 1), 12L, TRUE) * 24
fit_t <- autoglm(X, y_out, family = student_t(df = 4), ic = "support", ncores = 1L)

# 5. Left-censored Tobit regression (mass-spec biomarker truncated at LOD = 0)
y_tob <- pmax(1.0 + 1.5 * X[, 3] - 1.3 * X[, 8] + rnorm(n, sd = 0.5), 0)
fit_tob <- autoglm(X, y_tob, family = tobit(lod = 0), ic = "support", ncores = 1L)

list(
  zip = fit_zip$selected,
  zinb = list(selected = fit_zinb$selected, pi0 = round(fit_zinb$pi0, 2)),
  dm = fit_dm$selected,
  student_t = fit_t$selected,
  tobit = fit_tob$selected
)
