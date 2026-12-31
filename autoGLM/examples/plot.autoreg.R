# Publication-ready ggplot2 visualisations for univariate & multichannel fits
set.seed(93)

# 1. Univariate biomarker panel: sorted coefficient bar chart
sim_u <- sim_select(n = 180L, p = 20L, s = 5L, signal = 1.1, sigma = 0.8, seed = 3L)
fit_u <- autoglm(sim_u$X, sim_u$y, ic = "support", ncores = 1L)

# 2. Multichannel metabolomics panel (m = 6 metabolites): joint group selection
sim_m <- sim_select(n = 180L, p = 18L, s = 4L, m = 6L,
                    signal = 0.9, sigma = 0.8, seed = 6L)
fit_m <- autoglm(sim_m$X, sim_m$y, grouped = TRUE, ic = "support", ncores = 1L)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  p1 <- plot(fit_u, type = "coefficients")
  print(p1)

  p2 <- plot(fit_m, type = "heatmap")
  print(p2)
}
