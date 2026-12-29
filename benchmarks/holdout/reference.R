# An independent R cross-check of the two nested statistics per setting.
# Every support contains a two-column group, a singleton and one compulsory
# covariate. Validation does not use outcomes from discovery.
library(autoSelect)

examples <- function(n, seed) {
  set.seed(seed)
  X <- matrix(rnorm(n * 4), n, 4, dimnames = list(NULL, c("pc", "g1", "g2", "m")))
  eta <- 0.15 + 0.2 * X[, 1] + 0.18 * X[, 2] - 0.18 * X[, 3] - 0.15 * X[, 4]
  z <- exp(eta)
  p <- plogis(eta)
  inv <- vapply(z, function(u) {
    q <- 0.5 * 0.35 * u * rnorm(1)^2
    t <- 1 + q + sqrt(q * (q + 2))
    if (runif(1) < t / (t + 1)) u / t else u * t
  }, numeric(1))
  S <- function(f, y, w = NULL) list(f = f, y = y, w = w)
  A <- exp(cbind(eta, -0.75 * eta, 0.2)) * 2
  G <- matrix(rgamma(n * 3, c(A)), n, 3)
  event <- rexp(n, exp(eta))
  censor <- rexp(n, 0.35)
  trials <- rep(8, n)
  responses <- list(
    gaussian = S(gaussian(), eta + rnorm(n, 0.1, 0.3)),
    gaussian_log = S(gaussian("log"), z + rnorm(n, 0, 0.2)),
    gaussian_inverse = S(gaussian("inverse"), 1 / (5 + eta) + rnorm(n, 0, 0.01)),
    poisson = S(poisson(), rpois(n, z)),
    poisson_identity = S(poisson("identity"), rpois(n, 5 + eta)),
    poisson_sqrt = S(poisson("sqrt"), rpois(n, (2 + eta)^2)),
    quasipoisson = S(quasipoisson(), rnbinom(n, mu = z, size = 4)),
    quasipoisson_identity = S(quasipoisson("identity"), 3 * rpois(n, (22 + eta) / 3)),
    binomial = S(binomial(), rbinom(n, 1, p)),
    probit = S(binomial("probit"), rbinom(n, 1, pnorm(eta))),
    cloglog = S(binomial("cloglog"), rbinom(n, 1, 1 - exp(-z))),
    binomial_log = S(binomial("log"), rbinom(n, 1, exp(-2 + eta))),
    grouped = S(binomial(), rbinom(n, trials, p) / trials, trials),
    quasibinomial = S(quasibinomial(), rbinom(n, trials, rbeta(n, p * 7, (1 - p) * 7)) /
                       trials, trials),
    quasi_binary = S(quasibinomial(), rbinom(n, 1, p)),
    quasi_proportion = S(quasibinomial(), rbeta(n, p * 5, (1 - p) * 5)),
    gamma = S(Gamma(), rgamma(n, 5) * 0.2 / (3 + eta)),
    gamma_log = S(Gamma("log"), rgamma(n, 4) * z / 4),
    gamma_identity = S(Gamma("identity"), rgamma(n, 10) * (5 + eta) / 10),
    ig = S(inverse.gaussian(), inv),
    ig_log = S(inverse.gaussian("log"), inv),
    ig_inverse = S(inverse.gaussian("inverse"), inv),
    ig_identity = S(inverse.gaussian("identity"), inv),
    nb = S(select_nb(2), rnbinom(n, mu = z, size = 2)),
    nb_identity = S(select_nb(3, "identity"), rnbinom(n, mu = 6 + eta, size = 3)),
    zip = S(select_zip(), rbinom(n, 1, 0.65) * rpois(n, z * 2)),
    zinb = S(select_zinb(theta = 3), rbinom(n, 1, 0.65) * rnbinom(n, mu = 3 * z, size = 3)),
    student = S(select_student_t(), eta + 0.7 * rt(n, 4)),
    tobit = S(select_tobit(0), pmax(0, eta + rnorm(n))),
    multinomial = S(select_multinom(), t(apply(A, 1, function(v) rmultinom(1, 12, v)))),
    dm = S(select_dm(), t(apply(G, 1, function(v) rmultinom(1, 30, v)))),
    cox = S(select_cox(), cbind(time = pmin(event, censor), status = as.integer(event <= censor)))
  )
  list(X = X, data = responses)
}

# Optimise the validation likelihood on the original (unrotated) columns.
# Only terms constant in the fitted parameters can be omitted from a difference.
loss <- function(M, response, name) {
  y <- response$y
  k <- ncol(M)
  zeros <- rep(0, k - 1L)
  if (name == "cox") {
    time <- y[, 1]
    status <- y[, 2]
    obj <- survival::coxph(survival::Surv(time, status) ~ M, ties = "breslow",
                           control = survival::coxph.control(eps = 1e-10))
    return(-2 * tail(obj$loglik, 1L))
  }
  if (name == "multinomial") {
    fn <- function(b) {
      a <- cbind(M %*% matrix(b, k, 2), 0)
      sum(log(rowSums(exp(a))) * rowSums(y) - rowSums(y * a))
    }
    start <- numeric(2 * k)
  } else if (name == "dm") {
    fn <- function(b) {
      if (any(abs(b) > 10)) return(1e20)
      a <- exp(M %*% matrix(b, k, 3))
      -sum(lgamma(rowSums(a)) - lgamma(rowSums(a) + rowSums(y)) +
           rowSums(lgamma(a + y) - lgamma(a)))
    }
    start <- rep(c(log(2), zeros), 3L)
  } else if (name %in% c("zip", "zinb")) {
    fn <- function(b) {
      a <- exp(drop(M %*% b[1:k]))
      p <- plogis(b[k + 1])
      v <- if (name == "zip") dpois(y, a) else dnbinom(y, mu = a, size = 3)
      -sum(log((y == 0) * p + (1 - p) * v))
    }
    start <- c(log(mean(y)), zeros, -1)
  } else if (name %in% c("student", "tobit")) {
    fn <- function(b) {
      u <- drop(M %*% b[1:k])
      s <- exp(b[k + 1])
      if (name == "student") return(-sum(dt((y - u) / s, df = 4, log = TRUE) - log(s)))
      -sum(ifelse(y == 0, pnorm(0, u, s, log.p = TRUE), dnorm(y, u, s, log = TRUE)))
    }
    start <- c(lm.fit(M, y)$coefficients, log(sd(y)))
  } else {
    w <- if (is.null(response$w)) rep(1, nrow(M)) else response$w
    start <- c(response$f$linkfun(mean(y)), zeros)
    # IWLS can reject an intermediate inverse-Gaussian step and halve it.
    obj <- withCallingHandlers(
      glm.fit(M, y, weights = w, family = response$f, start = start,
              control = glm.control(epsilon = 1e-12, maxit = 100L)),
      warning = function(warn) {
        if (name == "ig" && conditionMessage(warn) %in%
            c("NaNs produced", "step size truncated due to divergence"))
          invokeRestart("muffleWarning")
      })
    stopifnot(isTRUE(obj$converged), !obj$boundary, is.finite(obj$deviance))
    return(obj$deviance)
  }
  obj <- optim(start, fn, method = "BFGS",
               control = list(ndeps = rep(1e-5, length(start)), reltol = 1e-13, maxit = 800L))
  stopifnot(!obj$convergence)
  2 * obj$value
}

run_check <- function(B = 99L, cores = 8L) {
  discovery <- examples(400L, 917L)
  validation <- examples(240L, 997L)
  results <- list()
  for (name in names(validation$data)) {
    e <- discovery$data[[name]]
    v <- validation$data[[name]]
    f <- gselect(discovery$X, e$y, e$f, always = "pc", group = c("pc", "g", "g", "m"),
                 weights = e$w, ic = "custom", custom_penalty = 0, ncores = 1)
    stopifnot(identical(f$selected, c("g", "m")))
    check <- function(method, cores) {
      validate_groups(f, validation$X, v$y, weights_val = v$w, method = method, B = B,
                      seed = 5, ncores = cores)
    }
    z <- check("bootstrap", cores)
    Fcheck <- check("partial_F", 1L)
    stopifnot(all(z$status == "ok"), all(Fcheck$status == "ok"))
    if (name != "gaussian") stopifnot(identical(z$p_value, Fcheck$p_value))
    M <- if (name == "cox") validation$X else cbind(const = 1, validation$X)
    full <- loss(M, v, name)
    delta <- c(loss(M[, !colnames(M) %in% c("g1", "g2")], v, name),
               loss(M[, colnames(M) != "m"], v, name)) - full
    if (name == "gaussian") delta <- (delta / c(2, 1)) / (full / (nrow(M) - ncol(M)))
    results[[name]] <- data.frame(case = name, group = z$group, native = z$stat,
                                  reference = delta, abs_error = abs(z$stat - delta),
                                  B = z$B, failed = z$failed)
  }
  out <- do.call(rbind, unname(results))
  stopifnot(all(out$abs_error < 1e-6))
  out
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  x <- run_check()
  print(x, row.names = FALSE)
  write.csv(x, if (length(args)) args[1] else "statistics.csv", row.names = FALSE)
}
