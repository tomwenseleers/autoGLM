# Sparse multichannel nonnegative GC/MS spike-train deconvolution benchmark
set.seed(241)

# Simulate 300 retention scans x 12 m/z channels with 8 overlapping peaks
gcms <- sim_deconv(n = 300L, p = 300L, k = 8L, m = 12L, psf_sd = 2.5,
                   mean_height = 4000, channel_sparsity = 0.65,
                   baseline = 3.0, seed = 7L)

# Lock-free sparse nonnegative Poisson identity-link deconvolution
fit <- autoglm(
  gcms$X, gcms$Y, family = poisson("identity"),
  nonnegative = TRUE, intercept = TRUE,
  ic = "support", ordered = TRUE, ncores = 1L
)
print(fit)

# Compare recovered retention positions against ground-truth active peaks
list(
  true_scans = gcms$active,
  detected_scans = fit$support,
  tic_corr = round(cor(rowSums(gcms$mu_true), rowSums(fit$fitted.values)), 4)
)
