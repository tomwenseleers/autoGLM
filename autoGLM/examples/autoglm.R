# autoglm(): formula hierarchy, high-dimensional biomarker selection,
# and sparse nonnegative GC/MS peak deconvolution
set.seed(101)

# 1. Clinical trial formula interface with factor + interaction hierarchy
n <- 240L
clin <- data.frame(
  arm = factor(sample(c("placebo", "low", "high"), n, replace = TRUE)),
  biomarker = rnorm(n),
  age = rnorm(n),
  noise1 = rnorm(n),
  noise2 = rnorm(n)
)
eta_c <- -0.3 + 0.9 * (clin$arm == "high") + 0.7 * clin$biomarker +
  1.1 * (clin$arm == "high") * clin$biomarker
clin$response <- rbinom(n, 1L, plogis(eta_c))

fit_f <- autoglm(
  response ~ arm * biomarker + age + noise1 + noise2,
  data = clin, family = binomial(), always = ~ age,
  hierarchy = TRUE, ic = "support", ncores = 1L
)
print(fit_f)
fit_f$selected

# 2. High-dimensional proteomics panel (p = 250 > n = 140) with FDR control
sim <- sim_select(n = 140L, p = 250L, s = 4L, rho = 0.4,
                  signal = 1.2, sigma = 0.8, seed = 21L)
fit_hd <- autoglm(sim$X, sim$y, ic = "fdr", alpha = 0.05, ncores = 1L)
list(true = sim$active_groups, selected = fit_hd$selected)

# 3. Sparse nonnegative multichannel GC/MS chromatogram deconvolution
gcms <- sim_deconv(n = 240L, p = 240L, k = 8L, m = 10L, psf_sd = 2.2,
                   mean_height = 2500, baseline = 2, seed = 9L)
fit_gcms <- autoglm(
  gcms$X, gcms$Y, family = poisson("identity"),
  nonnegative = TRUE, intercept = TRUE,
  ic = "support", ordered = TRUE, ncores = 1L
)
c(true_peaks = length(gcms$active),
  detected = length(fit_gcms$support),
  engine = fit_gcms$engine)
