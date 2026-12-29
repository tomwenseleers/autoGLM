# A fixed-design null calibration for every supported outcome family.
# Each fit uses an independent discovery sample. With one candidate at
# zero selection cost we test that particular null in every validation.
library(autoSelect)

families <- list(Gaussian = gaussian(), Poisson = poisson(), binomial = binomial(),
                 NB2 = select_nb(4), Gamma = Gamma("log"),
                 inverse_Gaussian = inverse.gaussian("log"),
                 quasi_Poisson = quasipoisson(), quasi_binomial = quasibinomial(),
                 Student = select_student_t(4), Tobit = select_tobit(0),
                 ZIP = select_zip(), ZINB = select_zinb(theta = 4),
                 Cox = select_cox(), multinomial = select_multinom(),
                 Dirichlet_multinomial = select_dm())

sample_null <- function(name, x) {
  n <- length(x)
  u <- 0.6 * x
  mu <- 3 * exp(u)
  p <- plogis(u)
  if (name %in% c("multinomial", "Dirichlet_multinomial")) {
    a <- 2 * exp(cbind(u, -u, 0))
    if (name == "Dirichlet_multinomial") a[] <- rgamma(length(a), a)
    return(t(vapply(seq_len(n), function(i) rmultinom(1L, 15, a[i, ]), integer(3L))))
  }
  switch(name,
    Gaussian = u + rnorm(n),
    Poisson = rpois(n, mu),
    binomial = rbinom(n, 1, p),
    NB2 = rnbinom(n, mu = mu, size = 4),
    Gamma = rgamma(n, 4, rate = 4 / mu),
    inverse_Gaussian = {
      z <- 0.5 * mu * rnorm(n)^2 / 10
      t <- 1 + z + sqrt(z * (2 + z))
      ifelse(runif(n) < t / (1 + t), mu / t, mu * t)
    },
    quasi_Poisson = 2 * rpois(n, mu / 2),
    quasi_binomial = rbinom(n, 10, rbeta(n, 9 * p, 9 * (1 - p))) / 10,
    Student = u + rt(n, 4),
    Tobit = pmax(u + rnorm(n), 0),
    ZIP = rbinom(n, 1, 0.7) * rpois(n, mu),
    ZINB = rbinom(n, 1, 0.7) * rnbinom(n, mu = mu, size = 4),
    Cox = {
      event <- rexp(n, exp(u))
      censor <- rexp(n, 0.4)
      cbind(time = pmin(event, censor), status = as.integer(event <= censor))
    })
}

calibrate <- function(name, reps, B, ncores, n = 160L) {
  set.seed(693000L + match(name, names(families)))
  design <- function() cbind(nuisance = runif(n, -1, 1), candidate = rnorm(n))
  train <- design()
  X <- design()
  w <- if (name == "quasi_binomial") rep(10, n) else NULL
  fit <- gselect(train, sample_null(name, train[, 1]), families[[name]], weights = w,
                 always = 1L, ic = "custom", custom_penalty = 0, ncores = 1L)
  stopifnot(identical(unname(fit$selected), "candidate"))
  rejected <- unavailable <- failed <- draws <- 0L
  for (i in seq_len(reps)) {
    y <- sample_null(name, X[, 1])
    z <- validate_groups(fit, X, y, weights_val = w, method = "auto", B = B,
                         seed = 100000L * match(name, names(families)) + i,
                         ncores = ncores)
    rejected <- rejected + z$confirmed
    unavailable <- unavailable + is.na(z$p_value)
    failed <- failed + z$failed
    draws <- draws + z$B
    if (i %% 100L == 0L) message(name, " ", i, "/", reps, " at ", format(Sys.time(), "%H:%M:%S"))
  }
  ci <- binom.test(rejected, reps)$conf.int
  data.frame(family = name, validation_n = n, repetitions = reps,
             B = if (name == "Gaussian") 0L else B, nominal = 0.05,
             rejections = rejected, rate = rejected / reps,
             lower95 = ci[1], upper95 = ci[2], unavailable, failed, draws)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  output <- if (length(args)) args[1] else "null_calibration.csv"
  reps <- if (length(args) > 1L) as.integer(args[2]) else 1000L
  B <- if (length(args) > 2L) as.integer(args[3]) else 199L
  cores <- if (length(args) > 3L) as.integer(args[4]) else 8L
  which <- if (length(args) > 4L) args[-(1:4)] else names(families)
  stopifnot(all(which %in% names(families)), reps > 0, B > 0)
  results <- list()
  for (name in which) {
    results[[name]] <- calibrate(name, reps, B, cores)
    print(results[[name]], row.names = FALSE)
    write.csv(do.call(rbind, results), output, row.names = FALSE)
  }
}
