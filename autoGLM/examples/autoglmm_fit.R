# Direct compiled C++17 GLMM engine (zero formula overhead)
set.seed(81)

# 1. Random-intercept-and-slope Gaussian LMM via OpenMP block solver
n_subj <- 30L
m_obs <- 6L
n <- n_subj * m_obs
subj <- factor(rep(paste0("P", seq_len(n_subj)), each = m_obs))
time <- rep(seq(0, 1, length.out = m_obs), times = n_subj)
trt <- rep(rbinom(n_subj, 1L, 0.5), each = m_obs)

X <- cbind(time = time, trt = trt)
Z_re <- cbind(`(Intercept)` = 1, time = time)
u0 <- rnorm(n_subj, sd = 0.8)[subj]
u1 <- rnorm(n_subj, sd = 0.5)[subj]
y <- 1.5 + 1.2 * time + 0.9 * trt + u0 + u1 * time + rnorm(n, sd = 0.4)

fit_rs <- autoglmm_fit(X, y, groups = subj, Z_re = Z_re,
                       add_intercept = TRUE, reml = TRUE, ncores = 1L)
list(coef = round(fit_rs$coefficients, 3),
     VarCorr = round(fit_rs$VarCorr[[1L]], 3),
     solver = fit_rs$solver)

# 2. Logistic GLMM with 9-point adaptive Gauss-Hermite quadrature (nAGQ = 9L)
y_bin <- rbinom(n, 1L, plogis(-0.5 + 1.1 * trt + 0.8 * time + u0))
fit_agh <- autoglmm_fit(X, y_bin, groups = subj, family = binomial(),
                        add_intercept = TRUE, nAGQ = 9L, ncores = 1L)
round(c(fit_agh$coefficients,
        re_sd = sqrt(fit_agh$VarCorr[[1L]][1L, 1L])), 3)

# 3. Two-way crossed random intercepts via Schur-complement solver
g1 <- factor(sample(paste0("Donor", 1:25), n, replace = TRUE))
g2 <- factor(sample(paste0("Plate", 1:8), n, replace = TRUE))
y_cr <- 0.5 + 0.8 * time + rnorm(25L, sd = 0.6)[g1] +
  rnorm(8L, sd = 0.4)[g2] + rnorm(n, sd = 0.5)
fit_cr <- autoglmm_fit(matrix(time, ncol = 1L, dimnames = list(NULL, "time")),
                       y_cr, groups = list(donor = g1, plate = g2),
                       add_intercept = TRUE, solver = "schur", ncores = 1L)
c(solver = fit_cr$solver,
  donor_sd = round(sqrt(fit_cr$VarCorr$donor[1L, 1L]), 3),
  plate_sd = round(sqrt(fit_cr$VarCorr$plate[1L, 1L]), 3))
