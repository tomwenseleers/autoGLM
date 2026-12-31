# Longitudinal multi-centre trial: clustered GEE with sandwich L0 selection
set.seed(44)

n_clinics <- 40L
m_visits <- 5L
n <- n_clinics * m_visits
clinic <- factor(rep(paste0("C", seq_len(n_clinics)), each = m_visits))
visit <- rep(seq_len(m_visits) - 1, times = n_clinics)

# Cluster-level treatment + subject/visit covariates + correlated errors
trt <- rep(rbinom(n_clinics, 1L, 0.5), each = m_visits)
X_noise <- matrix(rnorm(n * 4L), n, 4L,
                  dimnames = list(NULL, paste0("noise", 1:4)))
df <- data.frame(clinic = clinic, visit = visit, trt = trt, X_noise)
u_cl <- rnorm(n_clinics, sd = 0.65)[clinic]
df$flare_count <- rpois(n, exp(0.8 - 0.75 * df$trt + 0.25 * df$visit + u_cl))

fit_gee <- autogee(
  flare_count ~ trt + visit + noise1 + noise2 + noise3 + noise4,
  data = df, cluster = "clinic", family = poisson(),
  corstr = "exchangeable", ic = "support", ncores = 1L
)
print(fit_gee)

# Cluster-robust Liang-Zeger sandwich SEs via vcov()
se_sw <- sqrt(diag(vcov(fit_gee, type = "sandwich", active_only = TRUE)))
round(cbind(est = coef(fit_gee)[names(se_sw)], se_sandwich = se_sw), 3)
