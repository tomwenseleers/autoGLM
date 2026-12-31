test_that("held-out grouped F tests match offset precision-weighted QR fits", {
  set.seed(372L)
  x <- matrix(rnorm(310L * 6L), 310L, dimnames = list(NULL, letters[1:6]))
  w <- runif(nrow(x), 0.1, 3)
  o <- sin(x[, 4L])
  y <- drop(1 + x %*% c(2, 1, -1, 0, 0, 0.8)) + o + rnorm(nrow(x)) / sqrt(w)
  train <- 1:180
  i <- 181:310
  gro <- c("a", "joint", "joint", "d", "e", "f")
  fit <- autoglm(x[train, ], y[train], group = gro, always = "a",
                 offset = o[train], weights = w[train], ic = "support", ncores = 1L)
  expect_setequal(fit$selected, c("joint", "f"))
  y[i[10L]] <- NA_real_
  w[i[11L]] <- 0
  z <- validate_groups(fit, x[i, 6:1], y[i], offset_val = o[i], weights_val = w[i],
                       method = "partial_F", ncores = 2L)
  j <- i[!is.na(y[i]) & w[i] > 0]
  full <- lm(y[j] - o[j] ~ a + b + c + f, data = as.data.frame(x[j, ]), weights = w[j])
  reduced <- update(full, . ~ . - b - c)
  ref <- anova(reduced, full)
  expect_equal(z$stat[z$group == "joint"], ref$F[2], tolerance = 1e-10)
  expect_equal(z$p_value[z$group == "joint"], ref[["Pr(>F)"]][2L], tolerance = 1e-10)
  expect_equal(z$df1, c(2L, 1L))
  expect_true(all(z$df2 == df.residual(full)))
  expect_equal(z$adjusted, p.adjust(z$p_value, "holm"))
  sp <- Matrix::Matrix(x[i, c("a", "b", "c", "f")], sparse = TRUE)
  expect_equal(validate_groups(fit, sp, y[i], o[i], w[i], method = "auto",
                               ncores = 1L), z)
  by <- validate_groups(fit, sp, y[i], o[i], w[i], method = "auto",
                        control = "FDR", ncores = 1L)
  expect_equal(by$adjusted, p.adjust(by$p_value, "BY"))
  # Fitting is independent of the magnitudes of discovery coefficients.
  fit$coefficients[] <- -9999
  expect_equal(validate_groups(fit, sp, y[i], o[i], w[i], method = "auto",
                               ncores = 1L), z)
})

test_that("rank loss, aliases, saturated fits and empty models are explicit", {
  set.seed(22)
  x <- matrix(rnorm(500), 100, dimnames = list(NULL, letters[1:5]))
  fit <- autoglm(x, rowSums(x) + rnorm(100), group = c("j", "j", "c", "d", "e"),
                 always = "e", ic = "custom", custom_penalty = 0, ncores = 1L)
  y <- rnorm(100)
  v <- x
  v[, 2L] <- v[, 1L]
  v[, 3L] <- v[, 5L]
  z <- validate_groups(fit, v, y, method = "auto", ncores = 1L)
  expect_equal(z$df1, c(1L, 0L, 1L))
  expect_equal(z$status[2L], "aliased")
  expect_true(is.na(z$p_value[2L]) && !z$confirmed[2L])
  expect_equal(z$adjusted[-2L], p.adjust(z$p_value[-2L], "holm", n = 3))
  ref <- lm(y ~ a + d + e, data = as.data.frame(v))
  expect_equal(z$stat[1], unname(coef(summary(ref))["a", "t value"])^2)
  sat <- validate_groups(fit, x[1:3, ], y[1:3], method = "auto")
  expect_true(all(sat$status == "no_residual_df" & is.na(sat$p_value)))
  zero <- validate_groups(fit, x, rep(0, 100), method = "partial_F")
  expect_true(all(zero$status == "zero_residual_variance" & !zero$confirmed))
  invisible(capture.output(empty <- autoreg_holdout(x, y, ic = "custom",
                                  custom_penalty = 1e6, ncores = 1L)))
  expect_equal(nrow(empty$groups), 0L)
  expect_equal(nrow(empty$tests), 0L)
})

test_that("frozen e-values stay the default and bootstrap tails are reproducible", {
  set.seed(921)
  x <- matrix(rnorm(720), 240)
  fit <- autoglm(x, x[, 1] + rnorm(240), ic = "support", ncores = 1L)
  v <- matrix(rnorm(600), 200)
  y <- rnorm(200)
  expect_identical(validate_groups(fit, v, y),
                   validate_groups(fit, v, y, method = "universal"))
  p <- validate_groups(fit, v, y, method = "auto", ncores = 1L)$p_value
  check <- function(ncores) validate_groups(fit, v, y, method = "bootstrap",
                                           seed = 41L, B = 19999L, ncores = ncores)
  before <- .Random.seed
  a <- check(1L)
  expect_identical(a, check(2L))
  expect_identical(.Random.seed, before)
  expect_equal(a$p_value, (1 + a$exceedances) / 20000)
  ci <- binom.test(a$exceedances[1L], a$B[1L])$conf.int
  expect_equal(c(a$mc_lower[1L], a$mc_upper[1L]), as.numeric(ci))
  expect_true(all(abs(p - a$p_value) < 0.02))
  expect_error(validate_groups(fit, v, y, method = "auto", null = "fixed"), "subspace")
  expect_error(validate_groups(fit, v, y, method = "bootstrap", B = 0), "B must")
  expect_error(validate_groups(fit, v, y, method = "auto", weights_val = 1:2), "weights")
  expect_error(validate_groups(fit, v[, 1], y, method = "auto"), "columns")
})

test_that("all splits use discovery alone, including mandatory terms and covariance", {
  set.seed(891)
  X <- matrix(rnorm(780), 260, dimnames = list(NULL, c("a", "b", "c")))
  pc <- cbind(pc1 = rnorm(260))
  y <- 2 * X[, 3] + pc[, 1] + rnorm(260)
  val <- seq(1, 260, by = 3)
  original <- autoreg_holdout(X, y, validation = val, covariates = pc, ncores = 1L,
                              keep_fits = TRUE, ic = "support")
  y2 <- y
  y2[val] <- X[val, 2] + rnorm(length(val))
  changed <- autoreg_holdout(X, y2, validation = val, covariates = pc, ncores = 1L,
                             keep_fits = TRUE, ic = "support")
  expect_identical(coef(original$fits[[1]]), coef(changed$fits[[1]]))
  expect_true(original$groups$confirmed[1L])
  expect_true(original$tests$stat[1L] > changed$tests$stat[1L])
  V <- 0.5^abs(outer(seq_len(260), seq_len(260), "-"))
  gls <- autoreg_holdout(X, y, validation = val, cov = V, ncores = 1L,
                         keep_fits = TRUE, ic = "support")
  M <- cbind(1, X[, gls$fits[[1L]]$selected, drop = FALSE])
  A <- V[val, -val] %*% solve(V[-val, -val])
  W <- solve(t(chol(V[val, val] - A %*% V[-val, val])))
  adj <- W %*% (M[val, , drop = FALSE] - A %*% M[-val, , drop = FALSE])
  yy <- drop(W %*% (y[val] - A %*% y[-val]))
  expect_equal(gls$tests$stat, unname(coef(summary(lm(yy ~ adj - 1)))[-1, 3])^2,
               tolerance = 1e-9)
  expect_equal(autoreg_holdout(X, y, validation = val, prec = solve(V),
                               ncores = 1L, ic = "support")$tests, gls$tests,
               tolerance = 1e-8)
})

test_that("fold aggregation counts empty folds and keeps the full multiplicity", {
  set.seed(739)
  x <- matrix(rnorm(900), 300)
  y <- x[, 1] + rnorm(300)
  before <- .Random.seed
  z <- autoreg_holdout(x, y, folds = 3L, ic = "support", ncores = 2L, seed = 111)
  expect_identical(.Random.seed, before)
  expect_equal(tabulate(z$fold_id), rep(100L, 3L))
  expect_equal(z$groups$times_selected[1], 3L)
  for (j in seq_len(nrow(z$groups))) {
    r <- z$tests$group == z$groups$group[j]
    expect_equal(z$groups$adjusted[j], min(1, 3 * z$tests$adjusted[r]))
  }
  expect_equal(z$groups, autoreg_holdout(x, y, folds = z$fold_id,
                                         ic = "support", ncores = 1L)$groups)
  pieces <- data.frame(group = c("a", "b", "a", "c"), p_value = c(0.1, 0.005, 0.3, NA),
                       adjusted = c(0.2, 0.015, 0.3, NA))
  combined <- .holdout_combine(pieces, 3, 0.05)
  expect_equal(combined$adjusted, c(0.6, 0.045, NA))
  expect_equal(combined$confirmed, c(FALSE, TRUE, FALSE))
  expect_equal(combined$times_tested, c(2L, 1L, 0L))
  expect_error(autoreg_holdout(x, y, validation = 1:4, folds = 2), "not both")
  expect_error(autoreg_holdout(x, y, validation = c(1, 1)), "distinct")
  expect_error(autoreg_holdout(x, y, folds = c(1, 2)), "one nonmissing")
})


test_that("a full validation design can contain unnamed prespecified covariates", {
  set.seed(861)
  x <- cbind(A = rnorm(200), B = rnorm(200))
  pc <- matrix(rnorm(400), 200)
  y <- 2 * x[, 2] + pc[, 1] + rnorm(200)
  v <- 121:200
  z <- autoreg_holdout(x, y, covariates = pc, validation = v, keep_fits = TRUE, ncores = 1L)
  design <- cbind(pc, x)[v, , drop = FALSE]
  external <- function(X) validate_groups(z$fits[[1]], X, y[v], method = "auto", ncores = 1L)
  expect_true("B" %in% z$groups$group)
  expect_equal(external(design)$stat, z$tests$stat)
  colnames(design)[4L] <- "other"
  expect_error(external(design), "column names")
})
