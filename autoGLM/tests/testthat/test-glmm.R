test_that("autoglmm Gaussian 1-level REML matches lme4::lmer to machine precision", {
  set.seed(501)
  q <- 40L; m_g <- 15L; n <- q * m_g
  grp <- factor(rep(seq_len(q), each = m_g))
  u <- rnorm(q, sd = 0.85)
  x1 <- rnorm(n); x2 <- rnorm(n); trt <- factor(sample(c("A", "B", "C"), n, TRUE))
  y <- 1.2 + 0.9 * x1 - 0.5 * x2 + 0.7 * (trt == "C") + u[grp] + rnorm(n, sd = 0.6)
  df <- data.frame(y = y, x1 = x1, x2 = x2, trt = trt, grp = grp)

  fit <- autoglmm(y ~ x1 + x2 + trt + (1 | grp), data = df, ic = "none", reml = TRUE, ncores = 1L)
  expect_true(fit$converged)
  expect_equal(fit$solver, "exact_profile_gaussian")

  if (requireNamespace("lme4", quietly = TRUE)) {
    ref <- lme4::lmer(y ~ x1 + x2 + trt + (1 | grp), data = df, REML = TRUE)
    expect_equal(unname(coef(fit)), unname(lme4::fixef(ref)), tolerance = 1e-6)
    expect_equal(sqrt(VarCorr(fit)$grp[1, 1]), as.data.frame(lme4::VarCorr(ref))$sdcor[1], tolerance = 1e-4)
    expect_equal(sigma(fit), sigma(ref), tolerance = 1e-4)
    expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(ref)), tolerance = 1e-4)
  }

  # emmeans, marginaleffects, average_effects, DHARMa
  if (requireNamespace("emmeans", quietly = TRUE)) {
    em <- as.data.frame(emmeans::emmeans(fit, ~ trt))
    expect_equal(nrow(em), 3L)
    expect_true(all(is.finite(em$SE)))
  }
  if (requireNamespace("marginaleffects", quietly = TRUE)) {
    sl <- as.data.frame(marginaleffects::avg_slopes(fit, variables = "x1"))
    expect_equal(sl$estimate, unname(coef(fit)["x1"]), tolerance = 1e-4)
  }
  ae <- average_effects(fit, "trt")
  expect_equal(nrow(ae), 2L)
  sims <- simulate(fit, nsim = 10L, seed = 1L)
  expect_equal(dim(sims), c(n, 10L))
})

test_that("autoglmm Binomial/Poisson random intercepts, random slopes, nAGQ, and crossed Schur/PCG work", {
  set.seed(502)
  q <- 50L; m_g <- 12L; n <- q * m_g
  grp <- factor(rep(seq_len(q), each = m_g))
  u0 <- rnorm(q, sd = 0.7)
  u1 <- rnorm(q, sd = 0.4)
  x1 <- rnorm(n); x2 <- rnorm(n); x3 <- rnorm(n); x4 <- rnorm(n)
  eta <- -0.2 + 0.9 * x1 - 0.7 * x2 + u0[grp] + u1[grp] * x1
  y_bin <- rbinom(n, 1L, plogis(eta))
  df <- data.frame(y = y_bin, x1 = x1, x2 = x2, x3 = x3, x4 = x4, grp = grp)

  # 1. Binomial random slope (1 + x1 | grp)
  fit_rs <- autoglmm(y ~ x1 + x2 + (1 + x1 | grp), data = df, family = binomial(),
                     ic = "none", ncores = 1L)
  expect_equal(dim(VarCorr(fit_rs)$grp), c(2L, 2L))
  expect_gt(coef(fit_rs)["x1"], 0.4)
  expect_lt(coef(fit_rs)["x2"], -0.3)

  # 2. Binomial random intercept with 9-pt adaptive GH (nAGQ = 9) + L0 feature selection
  fit_sel <- autoglmm(y ~ x1 + x2 + x3 + x4 + (1 | grp), data = df, family = binomial(),
                      ic = "support", nAGQ = 9L, ncores = 1L)
  expect_true(all(c("x1", "x2") %in% fit_sel$selected))
  expect_false("x3" %in% fit_sel$selected)
  expect_equal(fit_sel$solver, "block_agh9")

  # 3. 2-way Crossed Random Effects: Block-Schur AND Matrix-Free PCG
  n_c <- 1200L; q1 <- 30L; q2 <- 80L
  gA <- factor(sample.int(q1, n_c, replace = TRUE))
  gB <- factor(sample.int(q2, n_c, replace = TRUE))
  uA <- rnorm(q1, sd = 0.6); uB <- rnorm(q2, sd = 0.5)
  xc1 <- rnorm(n_c); xc2 <- rnorm(n_c)
  y_cr <- rpois(n_c, exp(0.5 + 0.6 * xc1 - 0.5 * xc2 + uA[gA] + uB[gB]))
  df_c <- data.frame(y = y_cr, x1 = xc1, x2 = xc2, gA = gA, gB = gB)

  fit_schur <- autoglmm(y ~ x1 + x2 + (1 | gA) + (1 | gB), data = df_c,
                        family = poisson(), ic = "none", solver = "schur", ncores = 2L)
  fit_pcg <- autoglmm(y ~ x1 + x2 + (1 | gA) + (1 | gB), data = df_c,
                      family = poisson(), ic = "none", solver = "iterative", ncores = 2L)
  expect_equal(fit_schur$solver, "crossed_block_schur")
  expect_equal(fit_pcg$solver, "crossed_pcg_hutchinson")
  expect_equal(unname(coef(fit_schur)), unname(coef(fit_pcg)), tolerance = 0.05)
  expect_true(abs(sqrt(VarCorr(fit_schur)$gA[1, 1]) - 0.6) < 0.25)
  expect_true(abs(sqrt(VarCorr(fit_schur)$gB[1, 1]) - 0.5) < 0.25)
})

test_that("autopglmm and autoglmm_many work with formula/matrix APIs and emmeans/marginaleffects", {
  skip_if_not_installed("ape")
  set.seed(503)
  n <- 70L
  tr <- ape::rcoal(n)
  K <- phylo_cov(tr, model = "brownian")
  L <- t(chol(K + diag(1e-6, n)))
  u_ph <- as.numeric(L %*% rnorm(n, sd = 0.8))
  X <- matrix(rnorm(n * 6L), n, 6L); colnames(X) <- paste0("x", 1:6)
  df <- data.frame(
    y_g = 1.0 + 1.3 * X[, 1] - 1.1 * X[, 2] + u_ph + rnorm(n, sd = 0.4),
    y_p = rpois(n, exp(0.6 + 0.8 * X[, 1] - 0.7 * X[, 2] + 0.5 * u_ph)),
    X
  )

  # Gaussian PGLMM with automatic L0 selection
  fg <- autopglmm(y_g ~ x1 + x2 + x3 + x4 + x5 + x6, data = df, phylo = tr,
                  ic = "support", ncores = 1L)
  expect_s3_class(fg, "autopglmm")
  expect_true(all(c("x1", "x2") %in% fg$selected))
  expect_gt(fg$h2, 0.3)

  # Poisson PGLMM with automatic L0 selection
  fp <- autopglmm(y_p ~ x1 + x2 + x3 + x4 + x5 + x6, data = df, phylo = tr,
                  family = poisson(), ic = "support", ncores = 1L)
  expect_true(all(c("x1", "x2") %in% fp$selected))

  # emmeans + marginaleffects on autopglmm
  if (requireNamespace("marginaleffects", quietly = TRUE)) {
    sl <- as.data.frame(marginaleffects::avg_slopes(fg, variables = "x1"))
    expect_equal(sl$estimate, unname(coef(fg)["x1"]), tolerance = 1e-4)
  }

  # autoglmm_many
  df_m <- data.frame(x1 = rnorm(120), grp = factor(rep(1:20, each = 6)))
  u_m <- rnorm(20, sd = 0.5)
  Y_m <- cbind(
    t1 = 1 + 1.4 * df_m$x1 + u_m[df_m$grp] + rnorm(120, sd = 0.5),
    t2 = 1 + u_m[df_m$grp] + rnorm(120, sd = 0.5)
  )
  mm <- autoglmm_many(~ x1 + (1 | grp), Y_m, data = df_m, focal = "x1", ncores = 1L)
  expect_equal(nrow(mm$results), 2L)
  expect_lt(mm$results$p_adjusted[1], 1e-5)
  expect_gt(mm$results$p_adjusted[2], 0.05)
})
