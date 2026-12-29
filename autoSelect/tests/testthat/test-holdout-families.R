test_that("each family runs both held-out methods with the correct nested statistic", {
  set.seed(1542)
  n <- 440L
  X <- cbind(pc = runif(n, -1, 1), term = runif(n, -1, 1))
  v <- 241:440
  a <- 0.3 * X[, 1L] - 0.7 * X[, 2L]
  mu <- 3 * exp(a)
  p <- plogis(a)
  event <- rexp(n, exp(a))
  censor <- rexp(n, 0.4)
  Y <- cbind(time = pmin(event, censor), status = as.integer(event <= censor))
  A <- 3 * exp(cbind(a, -a, 0))
  counts <- function(x) t(vapply(seq_len(n), function(i) rmultinom(1, 15, x[i, ]), integer(3L)))
  g <- 0.05 * mu * rnorm(n)^2
  t <- 1 + g + sqrt(g * (2 + g))
  ig <- ifelse(runif(n) < t / (1 + t), mu / t, mu * t)
  # Only the support and any fitted shape parameters enter validation.
  cases <- list(
    list(gaussian(), a + rnorm(n)), list(gaussian("log"), mu + rnorm(n)),
    list(poisson(), rpois(n, mu)), list(poisson("identity"), rpois(n, 6 + a)),
    list(quasipoisson(), 1.5 * rpois(n, mu)),
    list(binomial(), rbinom(n, 1, p)),
    list(binomial("probit"), rbinom(n, 1, pnorm(a))),
    list(binomial("cloglog"), rbinom(n, 1, 1 - exp(-exp(a)))),
    list(quasibinomial(), rbinom(n, 8, rbeta(n, p * 9, (1 - p) * 9)) / 8, rep(8, n)),
    list(Gamma(), rgamma(n, 5, 5 * (3 + a))),
    list(inverse.gaussian(), ig), list(select_nb(4), rnbinom(n, mu = mu, size = 4)),
    list(select_zip(), rbinom(n, 1, 0.65) * rpois(n, mu)),
    list(select_zinb(4), rbinom(n, 1, 0.7) * rnbinom(n, mu = mu, size = 4)),
    list(select_student_t(4), a + rt(n, 4)),
    list(select_tobit(), pmax(a + rnorm(n), 0)),
    list(select_cox(), Y), list(select_multinom(), counts(A)),
    list(select_dm(), counts(matrix(rgamma(length(A), A), n, 3L))))
  for (case in cases) {
    family <- case[[1]]
    y <- as.matrix(case[[2]])
    w <- if (length(case) == 3L) case[[3]] else rep(1, n)
    split <- gselect_holdout(X, y, family, always = "pc", validation = v, weights = w,
                             ic = "custom", custom_penalty = 0, keep_fits = TRUE,
                             method = "bootstrap", ncores = 2L, B = 39L, seed = 12L)
    fit <- split$fits[[1]]
    z <- split$tests
    nm <- fit$fspec$name
    expect_identical(z$group, "term", info = nm)
    expect_identical(z$status, "ok", info = nm)
    expect_equal(z$p_value, (1 + z$failed + z$exceedances) / 40, info = nm)
    expect_true(z$failed < 3L, info = nm)
    held <- function(method) {
      validate_groups(fit, X[v, ], y[v, , drop = FALSE], weights_val = w[v],
                      method = method, ncores = 1L, B = 39L, seed = 12L)
    }
    expect_identical(z$exceedances, held("bootstrap")$exceedances, info = nm)
    f <- held("partial_F")
    if (nm == "gaussian" && family$link == "identity") {
      expect_equal(f$p_value, pf(z$stat, 1, length(v) - 3L, lower.tail = FALSE))
    } else {
      expect_identical(f$p_value, z$p_value, info = nm)
      expect_true(is.na(f$df2) && f$method == "bootstrap_F", info = nm)
    }
    if (fit$fspec$id <= 5 && is.null(attr(family, "as_ext")) && is.na(z$df2)) {
      nested <- function(columns) {
        M <- cbind(1, X[v, columns, drop = FALSE])
        b0 <- c(family$linkfun(mean(y[v, 1])), rep(0, length(columns)))
        suppressWarnings(glm.fit(M, y[v, 1], weights = w[v], start = b0,
                                 family = family, control = glm.control(epsilon = 1e-12)))$deviance
      }
      expect_equal(z$stat, nested(1) - nested(1:2), tolerance = 1e-6, info = nm)
    }
    if (nm == "cox" && requireNamespace("survival", quietly = TRUE)) {
      cox <- survival::coxph
      sv <- survival::Surv(Y[v, 1], Y[v, 2])
      a0 <- cox(sv ~ X[v, 1], ties = "breslow")
      a1 <- cox(sv ~ X[v, 1] + X[v, 2], ties = "breslow")
      expect_equal(z$stat, 2 * (a1$loglik[2] - a0$loglik[2]), tolerance = 1e-7)
    }
    if (nm == "multinomial") expect_equal(z$df1, 2)
    if (nm == "dirichlet_multinomial") expect_equal(z$df1, 3)
    if (nm == "tobit") expect_equal(fit$lod, 0, ignore_attr = TRUE)
  }
})

test_that("multivariate tests, missing cells and joint class labels are handled explicitly", {
  set.seed(77L)
  x <- matrix(rnorm(720), 240)
  y <- cbind(a = x[, 1L] + rnorm(240), b = x[, 2L] + rnorm(240))
  y[230:240, 2L] <- NA
  z <- gselect_holdout(x, y, validation = 141:240, ic = "support", ncores = 1L,
                       grouped = FALSE)
  expect_equal(nrow(z$by_response), 2 * nrow(z$tests))
  expect_true(all(z$by_response$n[z$by_response$outcome == "b"] == 89L))
  for (j in seq_len(nrow(z$tests))) {
    p <- z$by_response$p_value[z$by_response$group == z$tests$group[j]]
    expect_equal(z$tests$p_value[j], min(1, 2 * p))
  }
  cl <- cut(x[, 1] + rnorm(240), breaks = c(-Inf, -0.5, 1, Inf), labels = c("b", "c", "a"))
  m <- gselect_holdout(x, cl, select_multinom(), validation = 141:240, ic = "support",
                       ncores = 1L, keep_fits = TRUE, B = 39L)
  mm <- m$fits[[1]]
  ans <- validate_groups(mm, x[141:240, ], cl[141:240], method = "auto", ncores = 1L, B = 39L)
  expect_true(nrow(ans) > 0L)
  expect_identical(ans$p_value, m$tests$p_value)
  expect_error(validate_groups(mm, x, rep("new", 240), method = "auto"), "classes")
})

test_that("separation is reported and failed draws can only increase the tail", {
  set.seed(881)
  x <- matrix(rnorm(400), 200)
  f <- gselect(x, rbinom(200, 1, plogis(x[, 1])), family = binomial(),
               ic = "support", max_groups = 1, ncores = 1L)
  expect_equal(f$selected, "x1")
  z <- validate_groups(f, x, as.integer(x[, 1] > 0), method = "auto", ncores = 1L, B = 19L)
  expect_identical(z$status, "full_refit_failed")
  expect_true(is.na(z$p_value) && !z$confirmed)
  v <- cbind(c(-1, -1, 1, 1), 0)
  a <- validate_groups(f, v, c(0, 1, 0, 1), method = "bootstrap", B = 99L, ncores = 2L)
  expect_gt(a$failed, 0L)
  expect_equal(a$p_value, 1)
  expect_error(validate_groups(f, x, rep(2L, 200), method = "auto"), "binary")
})


test_that("sparse nonnegative selection passes the channel union to signed refits", {
  set.seed(172)
  n <- 400L
  X <- Matrix::rsparsematrix(n, 60, 0.12, rand.x = function(n) runif(n, 0.1, 1))
  mu <- 1 + as.matrix(X[, c(5, 25)] %*% matrix(c(20, 3, 7, 30), 2))
  y <- matrix(1.5 * rpois(n * 2, mu / 1.5), n, 2, dimnames = list(NULL, c("a", "b")))
  h <- gselect_holdout(X, y, quasipoisson("identity"), offset = 1, nonnegative = TRUE,
                       intercept = FALSE, ic = "support", max_groups = 6, validation = 201:400,
                       ncores = 2L, keep_fits = TRUE, method = "partial_F", B = 99L, seed = 10)
  expect_identical(h$fits[[1]]$engine, "sparse_deconv")
  expect_setequal(h$groups$group[h$groups$confirmed], c("x5", "x25"))
  expect_true(all(h$by_response$status == "ok" & h$by_response$failed == 0))
  expect_true(all(startsWith(h$tests$method, "bootstrap_F")))
  expect_error(validate_groups(h$fits[[1]], X, y[, 2:1], method = "auto"), "outcome names")
})

test_that("joint refits preserve category offsets and remove incomplete discovery rows", {
  set.seed(254)
  X <- matrix(runif(1000L, -1, 1), 500)
  off <- cbind(X[, 2], -0.5 * X[, 2], 0)
  alpha <- 3 * exp(cbind(X[, 1], -X[, 1], 0) + off)
  y <- t(vapply(seq_len(nrow(X)), function(i)
    rmultinom(1L, 15, rgamma(3, alpha[i, ])), integer(3L)))
  y[2, 1] <- NA
  y[300, 3] <- NA
  y[302, ] <- 0L
  w <- rep(1, nrow(X))
  w[c(4, 301)] <- 0
  z <- gselect_holdout(X, y, select_dm(), validation = 251:500, offset = off,
                       weights = w, keep_fits = TRUE, B = 39L, ic = "support", ncores = 1L)
  f <- z$fits[[1]]
  expect_equal(f$n, 248L)
  expect_true(length(f$selected) > 0L)
  i <- setdiff(1:250, c(2, 4))
  pred <- cbind(1, X[i, ]) %*% as.matrix(coef(f)) + off[i, ]
  expect_equal(unname(f$eta), unname(pred), tolerance = 1e-8)
  expect_true(all(z$tests$n == 247L & z$tests$status == "ok"))
})

test_that("Cox folds accept Surv objects, ties and independent censoring", {
  skip_if_not_installed("survival")
  set.seed(321)
  X <- matrix(rnorm(640), 320)
  t <- rexp(320, exp(0.9 * X[, 1]))
  censor <- rexp(320, 0.3)
  y <- survival::Surv(ceiling(5 * pmin(t, censor)), as.integer(t <= censor))
  z <- gselect_holdout(X, y, select_cox(), validation = 201:320, B = 39L,
                       ic = "support", max_groups = 1, ncores = 1L)
  expect_equal(z$groups$group, "x1")
  x <- X[201:320, 1]
  ref <- survival::coxph(y[201:320] ~ x, ties = "breslow")
  expect_equal(z$tests$stat, 2 * diff(ref$loglik), tolerance = 1e-7)
  expect_equal(z$tests$status, "ok")
})


test_that("masked responses cannot set a censoring limit or change discovery", {
  set.seed(103)
  x <- cbind(u = rnorm(180), v = rnorm(180))
  y <- pmax(0, 1 + x[, 2] + rnorm(180))
  w <- rep(1, 180)
  w[c(1, 180)] <- 0
  run <- function(y) gselect_holdout(x, y, select_tobit(), validation = 121:180, weights = w,
                                     keep_fits = TRUE, ncores = 1L, ic = "support", B = 19L)
  a <- run(y)
  y[w == 0] <- -1e3
  b <- run(y)
  expect_equal(b$fits[[1]]$lod, 0, ignore_attr = TRUE)
  expect_true("v" %in% b$groups$group)
  expect_identical(a$tests, b$tests)
  expect_true(all(b$tests$n == 59))
})

test_that("identity-link zero-inflated counts support means at the boundary", {
  set.seed(3906L)
  n <- 400L
  X <- cbind(a = runif(n, -1, 1), b = runif(n, -1, 1), x = runif(n, -1, 1))
  mu <- 4 * exp(0.1 * X[, 1] - 0.7 * X[, 2] + 0.05 * X[, 3])
  pc <- matrix(rnorm(n), n, 1)
  y <- rnbinom(n, mu = mu, size = 5) * rbinom(n, 1, 0.75)
  z <- gselect_holdout(X, y, select_zinb(link = "identity"), ic = "custom",
                       custom_penalty = 0, always = 1L, covariates = pc,
                       validation = 1:134, ncores = 2L, B = 99L)
  expect_setequal(z$groups$group, c("b", "x"))
  expect_true(all(z$tests$status == "ok"))
  expect_true(all(z$tests$failed == 0))
  expect_true(all(is.finite(z$tests$p_value)))
})
