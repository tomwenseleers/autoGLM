# Extended exponential-dispersion, multi-class, and survival families
set.seed(123)
n <- 180L
X <- matrix(rnorm(n * 8L), n, 8L, dimnames = list(NULL, paste0("x", 1:8)))
eta <- 0.4 + 0.85 * X[, 1] - 0.75 * X[, 4]

# 1. Negative Binomial NB2 (quadratic overdispersion: scRNA-seq / ecology)
y_nb2 <- rnbinom(n, mu = exp(0.8 + eta), size = 2.5)
f_nb2 <- autoglm(X, y_nb2, family = nbinom2(), ic = "support", ncores = 1L)

# 2. Negative Binomial NB1 (linear overdispersion)
mu_nb1 <- exp(0.8 + eta)
y_nb1 <- rnbinom(n, mu = mu_nb1, size = mu_nb1 / 2.0)
f_nb1 <- autoglm(X, y_nb1, family = nbinom1(), ic = "none", ncores = 1L)

# 3. Beta regression for continuous proportions in (0, 1) (vegetation cover)
mu_b <- plogis(eta)
y_beta <- pmin(1 - 1e-4, pmax(1e-4, rbeta(n, mu_b * 15, (1 - mu_b) * 15)))
f_beta <- autoglm(X[, 1:4], y_beta, family = beta_family(), ic = "none", ncores = 1L)

# 4. Beta-Binomial clustered trial counts (germination trials per plot)
trials <- rep(20L, n)
p_bb <- rbeta(n, mu_b * 8, (1 - mu_b) * 8)
y_bb <- rbinom(n, trials, p_bb) / trials
f_bb <- autoglm(X[, 1:4], y_bb, family = betabinomial(),
                weights = trials, ic = "none", ncores = 1L)

# 5. Tweedie compound Poisson-Gamma (zero-inflated continuous biomass/claims)
mu_tw <- exp(0.5 + 0.6 * X[, 1] - 0.5 * X[, 4])
p_tw <- 1.5; phi_tw <- 1.2
N_p <- rpois(n, mu_tw^(2 - p_tw) / (phi_tw * (2 - p_tw)))
y_tw <- ifelse(N_p > 0L, rgamma(n, shape = pmax(1e-6, N_p * (2 - p_tw) / (p_tw - 1)),
                                scale = phi_tw * (p_tw - 1) * mu_tw^(p_tw - 1)), 0)
f_tw <- autoglm(X[, 1:4], y_tw, family = tweedie(p = 1.5), ic = "none", ncores = 1L)

# 6. Centred log-ratio (CLR) multinomial tumour subtype classifier (3 classes)
sim_m <- sim_select(n = 210L, p = 10L, s = 2L, m = 3L,
                    family = multinomial(), signal = 1.3, seed = 5L)
f_mn <- autoglm(sim_m$X, sim_m$y, family = multinomial(), ic = "support", ncores = 1L)

# 7. Right-censored Cox proportional hazards oncology survival model
sim_c <- sim_select(n = 180L, p = 10L, s = 2L,
                    family = cox(), signal = 1.0, seed = 8L)
f_cx <- autoglm(sim_c$X, sim_c$y, family = cox(), ic = "support", ncores = 1L)

list(
  nb2_selected = f_nb2$selected,
  nb1_phi = round(f_nb1$dispersion, 2),
  beta_prec = round(f_beta$dispersion, 2),
  bb_prec = round(f_bb$dispersion, 2),
  tweedie_phi = round(f_tw$dispersion, 2),
  multinom_selected = f_mn$selected,
  cox_selected = f_cx$selected
)
