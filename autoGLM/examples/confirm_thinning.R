# Exact Poisson count-thinning confirmation on a single GC/MS chromatogram
set.seed(191)

# Single-run multichannel GC/MS chromatogram (splitting rows would break peaks!)
gcms <- sim_deconv(n = 200L, p = 200L, k = 6L, m = 8L, psf_sd = 2.0,
                   mean_height = 4500, baseline = 2, seed = 4L)

# 1. Single binomial count thinning (60% discovery / 40% independent validation)
th1 <- confirm_thinning(
  gcms$X, gcms$Y, train_frac = 0.6,
  family = poisson("identity"), nonnegative = TRUE,
  ic = "support", ordered = TRUE, seed = 7L,
  control = "FWER", alpha = 0.05, ncores = 1L
)
th1$tests[, c("group", "gain", "log_e", "adjusted", "confirmed")]

# 2. Multi-thinning e-value pooling across 3 splits (exact finite-sample FWER)
th_pool <- confirm_thinning(
  gcms$X, gcms$Y, train_frac = c(0.5, 0.6, 0.7),
  family = poisson("identity"), nonnegative = TRUE,
  ic = "support", ordered = TRUE, seed = 19L,
  control = "FWER", alpha = 0.05, ncores = 1L
)
list(true_peaks = paste0("peak", gcms$active),
     confirmed = th_pool$confirmed)
