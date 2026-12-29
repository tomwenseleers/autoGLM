test_that("a held-out BED slice decodes mandatory and selected SNPs in the right order", {
  set.seed(3897)
  n <- 300L
  p <- 240L
  test <- seq_len(n) %% 3L == 1L
  G <- matrix(rbinom(n * p, 2, 0.3), n, p, dimnames = list(NULL, paste0("rs", seq_len(p))))
  pcs <- cbind(pc1 = rnorm(n), pc2 = rnorm(n))
  y <- 0.9 * pcs[, 1L] + 1.4 * G[, 7L] + 3 * G[, 5L] - 2 * G[, 65L] + rnorm(n)
  G[1L, 7L] <- G[4L, 65L] <- NA
  pref <- tempfile("plink_holdout_")
  on.exit(unlink(paste0(pref, c(".bed", ".fam", ".bim"))), add = TRUE)
  write_plink(G, pref)
  go <- function(y) gselect_holdout(paste0(pref, ".bed"), y, validation = test,
                                    covariates = pcs, always = "rs7", ncores = 1L,
                                    keep_fits = TRUE, ic = "support")
  z <- go(y)
  f <- z$fits[[1L]]
  expect_identical(f$engine, "plink_isis_splicing")
  expect_equal(f$n_obs, sum(!test))
  expect_true(all(c("rs5", "rs65") %in% z$groups$group))
  expect_false("rs7" %in% z$groups$group)
  active <- c("rs7", f$selected)
  V <- G[test, active, drop = FALSE]
  for (j in seq_len(ncol(V))) V[is.na(V[, j]), j] <- mean(V[, j], na.rm = TRUE)
  M <- cbind(1, pcs[test, ], V)
  rss <- function(A) sum(lm.fit(A, y[test])$residuals^2)
  ref <- vapply(f$selected, function(snp) {
    (rss(M[, colnames(M) != snp]) - rss(M)) * (nrow(M) - ncol(M)) / rss(M)
  }, numeric(1L))
  expect_equal(z$tests$stat, unname(ref), tolerance = 1e-8)
  y[test] <- rnorm(sum(test))
  alt <- go(y)
  expect_identical(f$selected, alt$fits[[1L]]$selected)
  expect_identical(f$coefficients, alt$fits[[1L]]$coefficients)
  expect_error(go(y[-1L]), "validation|fam")
})


test_that("time and status can be held out jointly in the streaming PLINK fit", {
  set.seed(924)
  n <- 270L
  G <- matrix(rbinom(n * 60L, 2, 0.35), n, dimnames = list(NULL, paste0("rs", 1:60)))
  event <- rexp(n, exp(1.6 * G[, 4L]))
  censor <- rexp(n, 0.5)
  y <- cbind(time = pmin(event, censor), status = as.integer(event <= censor))
  pref <- tempfile("plink_cox_")
  on.exit(unlink(paste0(pref, c(".bed", ".fam", ".bim"))), add = TRUE)
  write_plink(G, pref)
  v <- 181:270
  w <- rep(1, n)
  w[2] <- 0
  z <- gselect_holdout(pref, y, select_cox(), weights = w, validation = v,
                       keep_fits = TRUE, ic = "support", ncores = 2L, B = 39L)
  fit <- z$fits[[1L]]
  expect_identical(fit$engine, "plink_isis_splicing")
  expect_equal(fit$n_obs, 179)
  expect_true("rs4" %in% z$groups$group)
  ref <- validate_groups(fit, G[v, ], y[v, ], method = "auto", ncores = 1L, B = 39L)
  expect_equal(z$tests$stat, ref$stat)
  expect_equal(z$tests$p_value, ref$p_value)
  expect_true(all(z$tests$status == "ok"))
})
