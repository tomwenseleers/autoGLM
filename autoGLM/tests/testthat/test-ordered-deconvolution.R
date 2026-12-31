test_that("ordered shifts preserve the conditional objective on the original rows", {
  n <- 143L
  t <- seq_len(n)
  x <- exp(-.5 * (outer(t, t, "-")/2.1)^2)
  x[x < 1e-4] <- 0
  X <- as(cbind(x, 1), "dgCMatrix")
  S <- rbind(c(5200,900,0,500), c(0,7000,250,0), c(700,3000,500,1300))
  Y <- round(5 + x[,c(15L,19L,98L)] %*% S)
  fit <- function(ordered, cores = 1L)
    gselect(X, Y, family = poisson("identity"), intercept = FALSE, nonnegative = TRUE,
            always = n+1L, ic = "gic", grouped = TRUE, ncores = cores, ordered = ordered)
  a <- fit(TRUE)
  b <- fit(TRUE, 2L)
  B <- as.matrix(a$coefficients)
  expect_equal(B, as.matrix(b$coefficients), tolerance = 1e-12)
  expect_true(all(B >= 0))
  expect_true(all(B[n+1L, ] > 0))
  mu <- x %*% B[seq_len(n), ] + rep(B[n+1L, ], each = n)
  dev <- sum(poisson("identity")$dev.resids(Y, pmax(mu, 1e-10), 1))
  expect_lt(dev, 20)
  expect_error(fit(NA), "ordered")
  expect_error(fit(1L), "ordered")
})
