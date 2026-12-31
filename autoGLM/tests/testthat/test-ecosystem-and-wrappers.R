test_that("autoglm_fit and autoglm(ic='none') match stats::glm to high precision across families", {
  set.seed(101)
  n <- 400L; p <- 6L
  X <- matrix(rnorm(n * p), n, p)
  colnames(X) <- paste0("x", seq_len(p))
  beta <- c(0.4, 0.8, -0.6, 0.3, 0, -0.4, 0.25)
  eta <- cbind(1, X) %*% beta

  # 1. Gaussian
  y_g <- as.numeric(eta + rnorm(n, sd = 0.7))
  df_g <- data.frame(y = y_g, X)
  ref_g <- stats::glm(y ~ ., data = df_g, family = gaussian())
  fit_g <- autoglm(y ~ ., data = df_g, family = gaussian(), ic = "none", ncores = 1L)
  raw_g <- autoglm_fit(cbind(`(Intercept)` = 1, X), y_g, family = gaussian(), ncores = 1L)
  expect_equal(unname(coef(fit_g)), unname(coef(ref_g)), tolerance = 1e-10)
  expect_equal(unname(raw_g$coefficients), unname(coef(ref_g)), tolerance = 1e-10)
  expect_equal(unname(vcov(fit_g)), unname(vcov(ref_g)), tolerance = 1e-8)

  # 2. Binomial logit (with scale_X = TRUE exact invariance!)
  y_b <- rbinom(n, 1L, plogis(as.numeric(eta)))
  df_b <- data.frame(y = y_b, X)
  ref_b <- stats::glm(y ~ ., data = df_b, family = binomial(), control = stats::glm.control(epsilon = 1e-11))
  fit_b <- autoglm(y ~ ., data = df_b, family = binomial(), ic = "none", scale_X = TRUE, ncores = 1L)
  expect_equal(unname(coef(fit_b)), unname(coef(ref_b)), tolerance = 1e-7)
  expect_equal(unname(vcov(fit_b)), unname(vcov(ref_b)), tolerance = 1e-6)

  # 3. Poisson log + sparse dgCMatrix parity
  y_p <- rpois(n, exp(0.5 + 0.4 * X[, 1] - 0.3 * X[, 2]))
  df_p <- data.frame(y = y_p, X)
  ref_p <- stats::glm(y ~ ., data = df_p, family = poisson())
  fit_p <- autoglm(y ~ ., data = df_p, family = poisson(), ic = "none", ncores = 1L)
  X_sp <- Matrix::Matrix(cbind(`(Intercept)` = 1, X), sparse = TRUE)
  raw_sp <- autoglm_fit(X_sp, y_p, family = poisson(), ncores = 1L)
  expect_equal(unname(coef(fit_p)), unname(coef(ref_p)), tolerance = 1e-7)
  expect_equal(unname(raw_sp$coefficients), unname(coef(ref_p)), tolerance = 1e-7)

  # 4. Gamma log
  mu_gam <- exp(1.0 + 0.4 * X[, 1] - 0.3 * X[, 2])
  y_gam <- rgamma(n, shape = 5, scale = mu_gam / 5)
  df_gam <- data.frame(y = y_gam, X)
  ref_gam <- stats::glm(y ~ ., data = df_gam, family = Gamma("log"), control = stats::glm.control(epsilon = 1e-11))
  fit_gam <- autoglm(y ~ ., data = df_gam, family = Gamma("log"), ic = "none", ncores = 1L)
  expect_equal(unname(coef(fit_gam)), unname(coef(ref_gam)), tolerance = 1e-6)
})

test_that("New extended families (nbinom1, beta_family, betabinomial, tweedie) and dispformula/ziformula work", {
  set.seed(202)
  n <- 350L; p <- 8L
  X <- matrix(rnorm(n * p), n, p); colnames(X) <- paste0("x", seq_len(p))

  # nbinom1
  mu_nb1 <- exp(1.2 + 0.6 * X[, 1] - 0.5 * X[, 2])
  phi_true <- 2.5
  y_nb1 <- rnbinom(n, mu = mu_nb1, size = mu_nb1 / phi_true)
  fit_nb1 <- autoglm(X, y_nb1, family = nbinom1(), ic = "support", ncores = 1L)
  expect_true(all(c("x1", "x2") %in% fit_nb1$selected))
  expect_gt(fit_nb1$dispersion, 0.8)

  # beta_family
  mu_beta <- plogis(-0.2 + 0.9 * X[, 1] - 0.8 * X[, 3])
  y_beta <- rbeta(n, shape1 = mu_beta * 15, shape2 = (1 - mu_beta) * 15)
  fit_beta <- autoglm(X, y_beta, family = beta_family(), ic = "support", ncores = 1L)
  expect_true(all(c("x1", "x3") %in% fit_beta$selected))
  expect_true(is.finite(as.numeric(logLik(fit_beta))))

  # betabinomial with cbind(succ, fail) in formula mode
  trials <- rep(20L, n)
  mu_bb <- plogis(0.1 + 0.8 * X[, 1] - 0.7 * X[, 2])
  p_draw <- rbeta(n, mu_bb * 12, (1 - mu_bb) * 12)
  succ <- rbinom(n, trials, p_draw)
  df_bb <- data.frame(succ = succ, fail = trials - succ, X)
  fit_bb <- autoglm(cbind(succ, fail) ~ ., data = df_bb, family = betabinomial(), ic = "support", ncores = 1L)
  expect_true(all(c("x1", "x2") %in% fit_bb$selected))

  # tweedie (compound Poisson-Gamma with exact zeros)
  mu_tw <- exp(0.8 + 0.7 * X[, 1] - 0.6 * X[, 2])
  p_tw <- 1.5; phi_tw <- 1.5
  lam_tw <- mu_tw^(2 - p_tw) / (phi_tw * (2 - p_tw))
  N_tw <- rpois(n, lam_tw)
  al_tw <- (2 - p_tw) / (p_tw - 1)
  sc_tw <- phi_tw * (p_tw - 1) * mu_tw^(p_tw - 1)
  y_tw <- ifelse(N_tw > 0, rgamma(n, shape = N_tw * al_tw, scale = sc_tw), 0)
  fit_tw <- autoglm(X, y_tw, family = tweedie(p = 1.5), ic = "support", ncores = 1L)
  expect_true(all(c("x1", "x2") %in% fit_tw$selected))

  # dispformula + ziformula
  df_d <- data.frame(y = 1 + 1.5 * X[, 1] + rnorm(n, sd = exp(0.5 * X[, 2])), X)
  fit_d <- autoglm(y ~ x1 + x2 + x3, data = df_d, dispformula = ~ x2, ic = "none", ncores = 1L)
  expect_true(!is.null(fit_d$disp_coefficients))
  expect_gt(fit_d$disp_coefficients["x2"], 0.3)

  pi_z <- plogis(-0.5 + 1.5 * X[, 4])
  y_zi <- ifelse(rbinom(n, 1, pi_z) == 1, 0, rpois(n, exp(1.2 + 0.7 * X[, 1])))
  df_zi <- data.frame(y = y_zi, X)
  fit_zi <- autoglm(y ~ x1 + x2 + x3, data = df_zi, family = poisson(),
                    ziformula = ~ x4, ic = "support", ncores = 1L)
  expect_true("x1" %in% fit_zi$selected)
  expect_true(!is.null(fit_zi$zi_coefficients))
  expect_gt(fit_zi$zi_coefficients["x4"], 0.4)
})

test_that("Discoverable wrappers (autogls, autopgls, autogee, autopgee, autoglm_many) and hierarchy work", {
  set.seed(303)
  n <- 180L
  df <- data.frame(
    trt = factor(rep(c("A", "B", "C"), each = n / 3L)),
    x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n),
    cl = factor(rep(seq_len(30L), each = 6L))
  )
  # Pure interaction signal to verify strong marginality hierarchy = TRUE
  df$y <- 1 + 1.2 * (df$trt == "C") * df$x1 + rnorm(n, sd = 0.6)
  fit_h <- autoglm(y ~ trt * x1 + x2 + x3, data = df, ic = "support", hierarchy = TRUE, ncores = 1L)
  if ("trt:x1" %in% fit_h$selected) {
    expect_true(all(c("trt", "x1") %in% fit_h$selected))
  }

  # autogls & autogee (formula + matrix)
  V <- diag(n) + 0.3 * (outer(df$cl, df$cl, "==") * 1.0 - diag(n))
  fit_gls <- autogls(y ~ trt + x1 + x2 + x3, data = df, cov = V, ic = "prediction", ncores = 1L)
  expect_s3_class(fit_gls, "autogls")

  fit_gee <- autogee(y ~ trt + x1 + x2 + x3, data = df, cluster = "cl",
                     corstr = "exchangeable", ic = "prediction", ncores = 1L)
  expect_s3_class(fit_gee, "autogee")
  expect_true(is.matrix(vcov(fit_gee)))

  # autoglm_many
  Y_many <- cbind(g1 = 1 + 1.5 * df$x1 + rnorm(n),
                  g2 = 1 + rnorm(n),
                  g3 = 1 - 1.4 * df$x1 + rnorm(n))
  res_m <- autoglm_many(~ x1 + x2, Y_many, data = df, ic = "none", focal = "x1", ncores = 1L)
  expect_equal(nrow(res_m$results), 3L)
  expect_lt(res_m$results$p_adjusted[1], 1e-6)
  expect_gt(res_m$results$p_adjusted[2], 0.05)

  if (requireNamespace("ape", quietly = TRUE)) {
    tr <- ape::rcoal(60)
    V_p <- phylo_cov(tr, model = "lambda", param = 0.7)
    L_p <- t(chol(V_p))
    df_p <- data.frame(x1 = rnorm(60), x2 = rnorm(60), x3 = rnorm(60))
    df_p$y <- 1 + 1.2 * df_p$x1 + as.numeric(L_p %*% rnorm(60, sd = 0.4))
    fp1 <- autopgls(y ~ x1 + x2 + x3, data = df_p, phylo = tr, ic = "support", ncores = 1L)
    expect_s3_class(fp1, "autopgls")
    expect_true("x1" %in% fp1$selected)

    df_p$cnt <- rpois(60, exp(0.8 + 0.7 * df_p$x1))
    fp2 <- autopgee(cnt ~ x1 + x2 + x3, data = df_p, phylo = tr, family = poisson(),
                    ic = "support", ncores = 1L)
    expect_s3_class(fp2, "autopgee")
  }
})

test_that("emmeans, marginaleffects, DHARMa, broom, and refit_holdout work seamlessly", {
  set.seed(404)
  n <- 300L
  df <- data.frame(
    trt = factor(sample(c("ctrl", "low", "high"), n, replace = TRUE)),
    x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n)
  )
  eta <- -0.4 + 0.9 * (df$trt == "low") + 1.6 * (df$trt == "high") + 0.8 * df$x1
  df$y <- rbinom(n, 1L, plogis(eta))

  fit <- autoglm(y ~ trt + x1 + x2 + x3, data = df, family = binomial(),
                 ic = "none", ncores = 1L)
  ref <- stats::glm(y ~ trt + x1 + x2 + x3, data = df, family = binomial())

  # Standard S3 extractors + simulate()
  expect_equal(nobs(fit), n)
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(ref)), tolerance = 1e-6)
  expect_equal(dim(confint(fit)), c(length(coef(fit)), 2L))
  sims <- simulate(fit, nsim = 10L, seed = 1L)
  expect_equal(dim(sims), c(n, 10L))

  # emmeans parity vs stats::glm
  if (requireNamespace("emmeans", quietly = TRUE)) {
    em_a <- as.data.frame(emmeans::emmeans(fit, ~ trt, type = "response"))
    em_r <- as.data.frame(emmeans::emmeans(ref, ~ trt, type = "response"))
    expect_equal(em_a$prob, em_r$prob, tolerance = 1e-5)
    expect_equal(em_a$SE, em_r$SE, tolerance = 1e-5)
    pw <- as.data.frame(graphics::pairs(emmeans::emmeans(fit, ~ trt)))
    expect_equal(nrow(pw), 3L)
  }

  # marginaleffects parity vs stats::glm
  if (requireNamespace("marginaleffects", quietly = TRUE)) {
    sl_a <- as.data.frame(marginaleffects::avg_slopes(fit, variables = "x1"))
    sl_r <- as.data.frame(marginaleffects::avg_slopes(ref, variables = "x1"))
    expect_equal(sl_a$estimate, sl_r$estimate, tolerance = 1e-5)
    expect_equal(sl_a$std.error, sl_r$std.error, tolerance = 1e-4)
    cmp <- as.data.frame(marginaleffects::avg_comparisons(fit, variables = "trt"))
    expect_equal(nrow(cmp), 2L)
  }

  # DHARMa compatibility via simulate()
  if (requireNamespace("DHARMa", quietly = TRUE)) {
    dh <- DHARMa::createDHARMa(
      simulatedResponse = as.matrix(simulate(fit, nsim = 50L, seed = 7L)),
      observedResponse = df$y,
      fittedPredictedResponse = as.numeric(fitted(fit))
    )
    expect_s3_class(dh, "DHARMa")
  }

  # Valid post-selection holdout refit + emmeans
  fit_sel <- autoglm(y ~ trt + x1 + x2 + x3, data = df[1:180, ], family = binomial(),
                     ic = "support", always = ~ trt, ncores = 1L)
  hfit <- refit_holdout(fit_sel, df[181:300, ])
  expect_true(!is.null(hfit$vcov_holdout))
  if (requireNamespace("emmeans", quietly = TRUE)) {
    em_h <- as.data.frame(emmeans::emmeans(hfit, ~ trt, type = "response"))
    expect_equal(nrow(em_h), 3L)
  }
})

test_that("sparse formula designs (sparse.model.matrix), sparse LHS outcomes, and sparse *_many work", {
  set.seed(505)
  n <- 240L
  df <- data.frame(
    grp_hi = factor(sample(paste0("G", seq_len(40L)), n, replace = TRUE)),
    x1 = rnorm(n),
    x2 = rnorm(n),
    cluster = factor(rep(seq_len(20L), each = 12L))
  )
  df$y <- rpois(n, exp(0.8 + 0.6 * df$x1))

  # 1. Explicit sparse = TRUE and automatic sparse = "auto" (40-level factor >= 32)
  fit_sp <- autoglm(y ~ grp_hi + x1 + x2, data = df, family = poisson(),
                    ic = "none", sparse = TRUE, ncores = 1L)
  fit_au <- autoglm(y ~ grp_hi + x1 + x2, data = df, family = poisson(),
                    ic = "none", sparse = "auto", ncores = 1L)
  fit_dn <- autoglm(y ~ grp_hi + x1 + x2, data = df, family = poisson(),
                    ic = "none", sparse = FALSE, ncores = 1L)
  expect_true(isTRUE(fit_sp$sparse_design))
  expect_true(isTRUE(fit_au$sparse_design))
  expect_false(isTRUE(fit_dn$sparse_design))
  expect_equal(unname(coef(fit_sp)), unname(coef(fit_dn)), tolerance = 1e-5)
  expect_equal(as.numeric(predict(fit_sp, newdata = df[1:10, ])),
               as.numeric(predict(fit_dn, newdata = df[1:10, ])), tolerance = 1e-5)

  # 2. Sparse LHS dgCMatrix outcome in formula interface
  Y_sp <- Matrix::Matrix(cbind(
    g1 = rpois(n, exp(0.4 + 0.9 * df$x1)),
    g2 = rpois(n, exp(0.3 - 0.8 * df$x1))
  ), sparse = TRUE)
  fit_lhs <- autoglm(Y_sp ~ x1 + x2, data = df, family = poisson(),
                     ic = "support", ncores = 1L)
  expect_true("x1" %in% fit_lhs$selected)

  # 3. Zero-densification column-by-column sparse Y in autoglm_many() and autoglmm_many()
  m_glm <- autoglm_many(~ x1 + x2, Y = Y_sp, data = df, family = poisson(),
                        sparse = TRUE, ncores = 1L)
  expect_equal(ncol(m_glm$coefficients), 2L)
  expect_true(all(is.finite(m_glm$results$p_adjusted)))

  m_glmm_f <- autoglmm_many(~ x1 + x2 + (1 | cluster), Y = Y_sp, data = df,
                            family = poisson(), ncores = 1L)
  expect_equal(ncol(m_glmm_f$coefficients), 2L)
  m_glmm_m <- autoglmm_many(cbind(x1 = df$x1, x2 = df$x2), Y = Y_sp,
                            groups = df$cluster, family = poisson(), ncores = 1L)
  expect_equal(m_glmm_f$coefficients, m_glmm_m$coefficients, tolerance = 1e-6)
})

test_that("unified autoreg() generic spans GLM, GLMM, GLS, PGLMM, and GEE with base class 'autoreg'", {
  set.seed(707)
  n <- 160L
  df <- data.frame(
    trt = factor(rep(c("A", "B"), length.out = n)),
    x1 = rnorm(n),
    x2 = rnorm(n),
    grp = factor(rep(seq_len(20L), each = 8L))
  )
  df$y <- rpois(n, exp(0.5 + 0.7 * (df$trt == "B") + 0.6 * df$x1 + rnorm(20L, sd = 0.4)[df$grp]))

  f_glm <- autoreg(y ~ trt + x1 + x2, data = df, family = poisson(), ic = "support", ncores = 1L)
  expect_s3_class(f_glm, "autoreg")
  expect_s3_class(f_glm, "autoglm")

  f_glmm <- autoreg(y ~ trt + x1 + x2 + (1 | grp), data = df, family = poisson(), ic = "support", ncores = 1L)
  expect_s3_class(f_glmm, "autoreg")
  expect_s3_class(f_glmm, "autoglmm")
  expect_true("x1" %in% f_glmm$selected)

  # refit_holdout works on autoglmm too
  h_glmm <- refit_holdout(f_glmm, df)
  expect_s3_class(h_glmm, "autoglmm")
  expect_true(!is.null(h_glmm$vcov_holdout))

  # Matrix autoreg() -> autoglmm when groups supplied
  f_m <- autoreg(cbind(x1 = df$x1, x2 = df$x2), df$y, groups = df$grp, family = poisson(), ic = "none", ncores = 1L)
  expect_s3_class(f_m, "autoglmm")
  expect_s3_class(f_m, "autoreg")

  # Clustered GEE via autoreg()
  f_gee <- autoreg(y ~ trt + x1 + x2, data = df, cluster = "grp", family = poisson(), ic = "none", ncores = 1L)
  expect_s3_class(f_gee, "autogee")
  expect_s3_class(f_gee, "autoreg")
})

test_that("effects::allEffects(), Effect(), and predictorEffects() work on autoglm, autoglmm, nbinom2, and refit_holdout", {
  skip_if_not_installed("effects")
  set.seed(808)
  n <- 160L
  df <- data.frame(
    trt = factor(sample(c("A", "B"), n, replace = TRUE)),
    x1 = rnorm(n),
    x2 = rnorm(n),
    grp = factor(rep(seq_len(16L), each = 10L))
  )
  df$y_nb <- rnbinom(n, mu = exp(0.8 + 0.5 * (df$trt == "B") + 0.5 * df$x1), size = 3)
  df$y_bin <- rbinom(n, 1L, plogis(-0.1 + 0.7 * df$x1 + 0.5 * (df$trt == "B")))

  fit_nb <- autoglm(y_nb ~ trt * x1 + x2, data = df, family = nbinom2(), ic = "none", ncores = 1L)
  ae_nb <- effects::allEffects(fit_nb)
  expect_s3_class(ae_nb, "efflist")
  expect_true(length(ae_nb) >= 2L)

  fit_glmm <- autoglmm(y_bin ~ trt + x1 + x2 + (1 | grp), data = df, family = binomial(), ic = "none", ncores = 1L)
  ae_glmm <- effects::allEffects(fit_glmm)
  expect_s3_class(ae_glmm, "efflist")
  expect_equal(sort(names(ae_glmm)), c("trt", "x1", "x2"))

  pe_glmm <- effects::predictorEffects(fit_glmm)
  expect_s3_class(pe_glmm, "predictorefflist")

  fit_sel <- autoglm(y_nb ~ trt + x1 + x2, data = df[1:100, ], family = nbinom2(),
                     ic = "support", always = ~ trt, ncores = 1L)
  fit_val <- refit_holdout(fit_sel, df[101:160, ])
  ae_val <- effects::allEffects(fit_val)
  expect_s3_class(ae_val, "efflist")
})
