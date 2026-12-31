# Population-averaged marginal effects in a multi-centre logistic GLMM
set.seed(52)

n_hosp <- 24L
n <- n_hosp * 15L
trial <- data.frame(
  hospital = factor(rep(paste0("H", seq_len(n_hosp)), each = 15L)),
  treatment = factor(rep(c("standard", "novel"), length.out = n)),
  age_z = rnorm(n)
)
u_hosp <- rnorm(n_hosp, sd = 0.9)[trial$hospital]
eta <- -0.7 + 1.15 * (trial$treatment == "novel") - 0.55 * trial$age_z + u_hosp
trial$recovery <- rbinom(n, 1L, plogis(eta))

fit <- autoglmm(recovery ~ treatment + age_z + (1 | hospital),
                data = trial, family = binomial(), ic = "none", ncores = 1L)

# Exact 9-point Gauss-Hermite population-averaged risk difference & risk ratio
average_effects(fit, variable = "treatment", contrast = "difference")
average_effects(fit, variable = "treatment", contrast = "ratio")

# Population-averaged marginal slope for a continuous covariate
average_effects(fit, variable = "age_z")
