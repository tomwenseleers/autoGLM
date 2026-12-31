# Cluster-robust Liang-Zeger sandwich Wald inference on a clustered GEE fit
set.seed(201)

n_cl <- 35L
m_obs <- 6L
n <- n_cl * m_obs
site <- factor(rep(paste0("Site", seq_len(n_cl)), each = m_obs))
df <- data.frame(
  site = site,
  treatment = rep(rbinom(n_cl, 1L, 0.5), each = m_obs),
  exposure = rnorm(n),
  noise1 = rnorm(n),
  noise2 = rnorm(n),
  noise3 = rnorm(n)
)
u_site <- rnorm(n_cl, sd = 0.6)[site]
df$counts <- rpois(n, exp(0.8 + 0.85 * df$treatment - 0.55 * df$exposure + u_site))

fit_gee <- autogee(
  counts ~ treatment + exposure + noise1 + noise2 + noise3,
  data = df, cluster = "site", family = poisson(),
  corstr = "exchangeable", ic = "support",
  keep_data = TRUE, ncores = 1L
)

# Group-level sandwich Wald chi-square tests and per-coefficient 95% CIs
sw <- sandwich_inference(fit_gee, control = "FWER", alpha = 0.05)
sw$tests
sw$coefficients
