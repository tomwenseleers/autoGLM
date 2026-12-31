test_that("a nonnegative background can be fitted without the signal scans", {
  t <- seq(0, 1, length.out = 90L)
  B <- cbind(1, t)
  beta <- rbind(c(50, 80), c(45, 70))
  offset <- matrix(rep(c(1, 7), each = length(t)), ncol = 2L)
  Y <- B %*% beta + offset
  Y[47:50, ] <- Y[47:50, ] + 2000
  raw <- list(nz_i = integer(), nz_j = integer(), nz_x = numeric())
  pilot <- .deconv_background(B, Y, offset, 1, raw, 1:2)
  expect_equal(unname(pilot), beta, tolerance = 1e-8)
  raw <- list(nz_i = c(1L, 2L, 1L, 2L), nz_j = c(1L, 1L, 2L, 2L),
              nz_x = as.vector(beta))
  expect_null(.deconv_background(B, Y, offset, 1, raw, 1:2))
  expect_null(.deconv_background(cbind(t, t), Y, offset, 1))
})

test_that("staging is opt-in and ineligible sparse fits are unchanged", {
  n <- 90L
  set.seed(173)
  X <- exp(-0.5 * (outer(seq_len(n), seq_len(n), "-") / 2)^2)
  X[X < 1e-6] <- 0
  B <- cbind(1, seq(0, 1, length.out = n))
  y <- matrix(rpois(n * 3, 10 + 5 * B[, 2] + 3500 * X[, 45] + 580 * X[, 68]), n)
  args <- list(x = methods::as(cbind(X, B), "dgCMatrix"), y = y, always = n + 1:2,
               family = poisson("identity"), intercept = FALSE, nonnegative = TRUE,
               exact = FALSE, ncores = 1L)
  expect_error(do.call(autoglm, c(args, list(staged_background = NA))), "staged_background")
  for (case in list(list(always = NULL), list(y = y[, 1, drop = FALSE]),
                    list(grouped = FALSE), list(family = gaussian()),
                    list(weights = seq(1, 1.3, length.out = n)))) {
    a <- args
    a[names(case)] <- case
    x <- do.call(autoglm, a)
    z <- do.call(autoglm, c(a, list(staged_background = TRUE)))
    expect_false(z$staged_background)
    expect_identical(x$support, z$support)
    expect_identical(x$coefficients, z$coefficients)
  }
})

test_that("a staged fit recomputes the original deviance and penalty after selection", {
  # A sloping background with a deliberately under-specified baseline.
  n <- 96L
  grid <- seq_len(n)
  X <- exp(-0.5 * (outer(grid, grid, "-") / 2.2)^2)
  X[X < 1e-6] <- 0
  b <- cbind(1 - grid / (n + 1), grid / (n + 1))
  s <- rbind(c(.9, .1, .2, .3), c(.1, .8, .2, .6), c(.1, .2, .7, .5), c(.5, .2, .2, .7))
  mu <- 100 * (b %*% s[1:2, ] + .2) + 1e5 * X[, c(19, 32, 58, 79)] %*% s
  set.seed(61208)
  y <- matrix(rpois(length(mu), mu), n)
  X <- methods::as(cbind(X, 1), "dgCMatrix")
  fit <- autoglm(X, y, always = n + 1L, family = poisson("identity"),
                 nonnegative = TRUE, intercept = FALSE, grouped = TRUE,
                 ic = "custom", custom_penalty = rep(40, n), exact = FALSE,
                 staged_background = TRUE, ncores = 1L)
  expect_true(fit$staged_background)
  expect_true(all(as.matrix(coef(fit)) >= 0))
  fitted <- as.matrix(X %*% as.matrix(coef(fit)))
  D <- sum(poisson()$dev.resids(as.vector(y), as.vector(fitted), 1))
  expect_equal(fit$deviance, D, tolerance = 1e-8)
  expect_equal(fit$objective, D + sum(fit$unit_price[fit$support]), tolerance = 1e-8)
})
