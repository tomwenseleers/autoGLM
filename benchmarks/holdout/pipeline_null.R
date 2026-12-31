# Six inactive candidates, an active mandatory nuisance term, AIC discovery
# in each split and held-out Holm tests. Run from the repository root.
source("benchmarks/holdout/calibrate.R")
check_pipeline <- function(name, sims = 1000L, B = 599L, ncores = 4L) {
  # Retain the original Gaussian and binary experiments and random streams.
  set.seed(switch(name, Gaussian = 3171L, binomial = 3172L,
                  73000L + match(name, names(families))))
  n <- 300L
  X <- matrix(rnorm(n * 7), n, 7)
  X[, 2:7] <- X[, 2:7] + 0.4 * X[, 1L]
  nuisance <- 0.65 * X[, 1L] - 0.2
  family <- families[[name]]
  w <- if (name == "quasi_binomial") rep(10, n) else NULL
  reject <- tested <- aborted <- matrix(FALSE, sims, 2L)
  draws <- failures <- comparisons <- matrix(0, sims, 2L)
  for (i in seq_len(sims)) {
    y <- switch(name, binomial = rbinom(n, 1, plogis(nuisance)),
                Gaussian = rnorm(n, nuisance), sample_null(name, X[, 1L]))
    z <- autoreg_holdout(X, y, family, always = 1L, folds = 3L, ic = "aic",
                         weights = w, method = "auto", seed = 62000L + i, B = B,
                         ncores = ncores)
    first <- z$tests[z$tests$fold == 1L, ]
    tested[i, ] <- c(nrow(first) > 0L, nrow(z$groups) > 0L)
    reject[i, ] <- c(any(first$adjusted <= 0.05, na.rm = TRUE), any(z$groups$confirmed))
    aborted[i, ] <- c(anyNA(first$p_value), anyNA(z$tests$p_value))
    comparisons[i, ] <- c(nrow(first), nrow(z$tests))
    failures[i, ] <- c(sum(first$failed), sum(z$tests$failed))
    draws[i, ] <- c(sum(first$B), sum(z$tests$B))
    if (i %% 50L == 0L) message(name, " ", i, "/", sims, " at ", format(Sys.time(), "%H:%M:%S"))
  }
  ci <- vapply(colSums(reject), function(x) binom.test(x, sims)$conf.int, numeric(2))
  data.frame(family = name, n, candidates = 6L, repetitions = sims,
             B = if (name == "Gaussian") 0L else B, folds = c(1L, 3L), nominal = 0.05,
             with_selection = colSums(tested), any_untestable = colSums(aborted),
             any_rejection = colSums(reject), fwer = colMeans(reject),
             lower95 = ci[1L, ], upper95 = ci[2L, ], tests = colSums(comparisons),
             failed = colSums(failures), draws = colSums(draws))
}
if (sys.nframe() == 0L) {
  a <- commandArgs(TRUE)
  output <- if (length(a)) a[1] else "pipeline_null.csv"
  sims <- if (length(a) > 1L) as.integer(a[2]) else 1000L
  B <- if (length(a) > 2L) as.integer(a[3]) else 599L
  cores <- if (length(a) > 3L) as.integer(a[4]) else 4L
  which <- if (length(a) > 4L) a[-(1:4)] else names(families)
  stopifnot(all(which %in% names(families)), sims > 0, B > 0)
  results <- list()
  for (name in which) {
    t <- system.time(row <- check_pipeline(name, sims, B, cores))["elapsed"]
    results[[name]] <- row
    message(name, " complete in ", t, " s")
    print(row, row.names = FALSE)
    write.csv(do.call(rbind, unname(results)), output, row.names = FALSE)
  }
}
