# Extracting BLUP random effects (ranef) and variance components (VarCorr)
set.seed(67)

n_pat <- 25L
m_vis <- 6L
n <- n_pat * m_vis
long_df <- data.frame(
  patient = factor(rep(paste0("PT", seq_len(n_pat)), each = m_vis)),
  week = rep(seq(0, 1, length.out = m_vis), times = n_pat),
  drug = factor(rep(c("placebo", "active"), length.out = n_pat))[
    rep(seq_len(n_pat), each = m_vis)
  ]
)
u_int <- rnorm(n_pat, sd = 1.1)[long_df$patient]
u_slp <- rnorm(n_pat, sd = 0.6)[long_df$patient]
long_df$score <- 10 + 2.4 * long_df$week + 1.8 * (long_df$drug == "active") +
  u_int + u_slp * long_df$week + rnorm(n, sd = 0.5)

fit <- autoglmm(score ~ week + drug + (1 + week | patient),
                data = long_df, ic = "none", ncores = 1L)

# Conditional modes (BLUPs) for patient intercepts and slopes
re <- ranef(fit)
head(re$patient)

# Random-effect covariance matrix and residual SD attribute ("sc")
vc <- VarCorr(fit)
vc
c(residual_sd = round(attr(vc, "sc"), 3))
