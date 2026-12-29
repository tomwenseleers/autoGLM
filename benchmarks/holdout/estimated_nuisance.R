# Repeat discovery to re-estimate the NB2 size or the Tobit threshold.
source("benchmarks/holdout/calibrate.R")

check_pilot <- function(name, reps = 1000L, B = 199L, ncores = 4L) {
  set.seed(68218L + match(name, names(families)))
  family <- switch(name, NB2 = select_nb(), ZINB = select_zinb(), Tobit = select_tobit())
  n <- 480L
  X <- cbind(nuisance = runif(n, -1, 1), candidate = rnorm(n))
  sims <- vapply(seq_len(reps), function(i) {
    y <- sample_null(name, X[, 1L])
    z <- gselect_holdout(X, y, family, always = 1L, keep_fits = TRUE,
                         ic = "custom", custom_penalty = 0, validation = 321:480,
                         B = B, seed = 21713L + i, ncores = ncores)
    fit <- z$fits[[1L]]
    c(selected = nrow(z$tests), rejected = sum(z$groups$confirmed),
      untestable = sum(is.na(z$tests$p_value)), failed = sum(z$tests$failed),
      pilot = unname(if (name == "Tobit") fit$lod else fit$theta))
  }, numeric(5L))
  totals <- rowSums(sims[1:4, ])
  ci <- binom.test(totals["rejected"], reps)$conf.int
  data.frame(family = name, repetitions = reps, discovery = 320L, validation = 160L,
             B = B, nominal = 0.05, t(totals), rate = unname(totals["rejected"]) / reps,
             lower95 = ci[1], upper95 = ci[2], median_estimate = median(sims["pilot", ]))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  output <- if (length(args)) args[1L] else "estimated_nuisance.csv"
  result <- do.call(rbind, lapply(c("NB2", "Tobit", "ZINB"), check_pilot))
  print(result, row.names = FALSE)
  write.csv(result, output, row.names = FALSE)
}
