# Generalised Linear Mixed Models with L0 fixed-effect selection & crossed REs
set.seed(72)

# 1. Multi-site ecological count survey: Poisson GLMM with L0 selection
n_sites <- 20L
n <- n_sites * 12L
eco <- data.frame(
  site = factor(rep(paste0("Site", seq_len(n_sites)), each = 12L)),
  temp = rnorm(n),
  rainfall = rnorm(n),
  disturbance = rnorm(n),
  noise1 = rnorm(n),
  noise2 = rnorm(n)
)
u_site <- rnorm(n_sites, sd = 0.55)[eco$site]
eco$abundance <- rpois(n, exp(1.2 + 0.7 * eco$temp - 0.6 * eco$disturbance + u_site))

fit_sel <- autoglmm(
  abundance ~ temp + rainfall + disturbance + noise1 + noise2 + (1 | site),
  data = eco, family = poisson(), ic = "support", ncores = 1L
)
print(fit_sel)
fit_sel$selected

# 2. Crossed random intercepts: (1 | donor) + (1 | batch) assay model
n_d <- 18L; n_b <- 6L
n2 <- 216L
assay <- data.frame(
  donor = factor(sample(paste0("D", seq_len(n_d)), n2, replace = TRUE)),
  batch = factor(sample(paste0("B", seq_len(n_b)), n2, replace = TRUE)),
  dose = rnorm(n2)
)
assay$signal <- 2.5 + 0.9 * assay$dose +
  rnorm(n_d, sd = 0.7)[assay$donor] +
  rnorm(n_b, sd = 0.4)[assay$batch] + rnorm(n2, sd = 0.5)

fit_cross <- autoglmm(signal ~ dose + (1 | donor) + (1 | batch),
                      data = assay, ic = "none", ncores = 1L)
summary(fit_cross)
VarCorr(fit_cross)
