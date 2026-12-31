# High-throughput multi-outcome differential expression screen (NB2 + offset)
set.seed(23)

n <- 120L   # samples (60 control, 60 treated)
M <- 60L    # genes screened in one compiled OpenMP pass
meta <- data.frame(
  treatment = rep(c(0, 1), each = n / 2L),
  batch = factor(rep(c("B1", "B2", "B3"), length.out = n)),
  age_z = rnorm(n)
)
log_lib <- rnorm(n, mean = 0, sd = 0.25)

# 8 true differentially expressed genes (genes 1..8)
beta_trt <- c(rep(0.85, 4L), rep(-0.80, 4L), rep(0, M - 8L))
Y <- matrix(0, n, M, dimnames = list(NULL, paste0("Gene", seq_len(M))))
for (g in seq_len(M)) {
  mu_g <- exp(2.0 + log_lib + beta_trt[g] * meta$treatment +
                0.25 * (meta$batch == "B2"))
  Y[, g] <- rnbinom(n, mu = mu_g, size = 4)
}

scr <- autoglm_many(
  ~ treatment + batch + age_z, Y = Y, data = meta,
  family = nbinom2(), offset = log_lib,
  focal = "treatment", p_adjust = "BH", ncores = 1L
)

hits <- scr$results[scr$results$p_adjusted < 0.05, ]
head(hits[order(hits$p_adjusted), ], 10L)
c(true_positives = sum(hits$outcome %in% paste0("Gene", 1:8)),
  false_positives = sum(!(hits$outcome %in% paste0("Gene", 1:8))))
