# Multi-donor single-cell differential expression screen (sparse dgCMatrix Y)
set.seed(91)

n_donors <- 15L
cells_per_donor <- 12L
n <- n_donors * cells_per_donor
M <- 30L  # genes in sparse single-cell count matrix

donor <- factor(rep(paste0("D", seq_len(n_donors)), each = cells_per_donor))
# Donor-level disease status + cell-level batch covariate
status_donor <- rep(c(0, 1), length.out = n_donors)
meta <- data.frame(
  donor = donor,
  condition = status_donor[as.integer(donor)],
  batch = factor(rep(c("B1", "B2"), length.out = n))
)
log_lib <- rnorm(n, 0, 0.2)

# Genes 1..6 truly up/down-regulated by condition; donor random intercepts
beta_cond <- c(rep(0.95, 3L), rep(-0.90, 3L), rep(0, M - 6L))
Y_dense <- matrix(0, n, M, dimnames = list(NULL, paste0("Gene", seq_len(M))))
for (g in seq_len(M)) {
  u_d <- rnorm(n_donors, sd = 0.35)[donor]
  mu_g <- exp(0.8 + log_lib + beta_cond[g] * meta$condition + u_d)
  Y_dense[, g] <- rpois(n, mu_g)
}
Y_sp <- Matrix::Matrix(Y_dense, sparse = TRUE)

# Formula parsed once; sparse Y sliced column-by-column with zero densification
scr <- autoglmm_many(
  ~ condition + batch + (1 | donor), Y = Y_sp, data = meta,
  family = poisson(), offset = log_lib,
  focal = "condition", p_adjust = "BH", ncores = 1L
)

hits <- scr$results[scr$results$p_adjusted < 0.05, ]
head(hits[order(hits$p_adjusted), ], 8L)
c(true_hits = sum(hits$outcome %in% paste0("Gene", 1:6)),
  false_hits = sum(!(hits$outcome %in% paste0("Gene", 1:6))))
