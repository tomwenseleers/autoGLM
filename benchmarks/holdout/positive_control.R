# From the repository root. The two active coefficients form a single group.
source("benchmarks/holdout/calibrate.R")

positive_control <- function(i, reps = 100L, B = 199L, n = 300L, ncores = 4L) {
  set.seed(904101L + i)
  name <- names(families)[i]
  groups <- c("adjust", "target", "target", "a", "b", "c", "d")
  w <- if (name == "quasi_binomial") rep(10, n) else NULL
  df <- switch(name, Dirichlet_multinomial = 6L, multinomial = 4L, 2L)
  measures <- c("selected", "rejected", "other_rejected", "tests", "draws", "failed", "na")
  results <- matrix(0, reps, length(measures), dimnames = list(NULL, measures))
  for (r in seq_len(reps)) {
    X <- matrix(rnorm(n * 7), n, 7)
    colnames(X) <- c("adjust", "one", "two", "a", "b", "c", "d")
    # sample_null() multiplies this linear predictor by 0.6.
    y <- sample_null(name, 0.5 * X[, 1L] + X[, 2L] - 0.75 * X[, 3L])
    z <- autoreg_holdout(X, y, families[[i]], group = groups, always = "adjust",
                         ic = "aic", weights = w, method = "partial_F",
                         seed = i * 10000L + r, B = B, ncores = ncores)
    g <- z$groups
    t <- z$tests
    stopifnot(all(t$df1[t$group == "target"] == df), !any(t$group == "adjust"))
    results[r, ] <- c("target" %in% g$group,
                      any(g$group == "target" & g$confirmed),
                      any(g$group != "target" & g$confirmed),
                      nrow(t), sum(t$B), sum(t$failed), sum(is.na(t$p_value)))
  }
  data.frame(family = name, reps = reps, t(colSums(results)))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  output <- if (length(args)) args[1L] else "positive_control.csv"
  results <- do.call(rbind, lapply(seq_along(families), positive_control))
  print(results, row.names = FALSE)
  write.csv(results, output, row.names = FALSE)
}
