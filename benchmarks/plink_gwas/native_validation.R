# Recheck the public hold-out API against the independent base R analyses.
# Run in the private working directory after infer.R, bootstrap.R and
# probit_check.R. Only the aggregate table belongs in the repository.
library(autoSelect)
native_validation <- function(threads = 8L) {
  parts <- list()
  for (panel in c("founders", "qwas")) for (trait in c("quant1", "qual1")) {
    key <- paste("private", panel, trait, sep = "_")
    binary <- trait == "qual1"
    all <- list()
    for (fold in 1:3) {
      stem <- paste0(key, "_", fold)
      info <- read.csv(paste0(stem, "_tests.csv"))
      if (!nrow(info)) next
      u <- readRDS(paste0(stem, "_validation.rds"))
      ref <- read.csv(paste0(stem, "_boot.csv"))
      seed <- 20261229L + fold
      B <- if (binary) 19999L else 99999L
      validate <- function(method, cores, draws = B) {
        validate_groups(u$obj$fit, u$obj$X, u$y, method = method,
                        B = draws, seed = seed, ncores = cores)
      }
      stopifnot(identical(validate("bootstrap", 1L, 199L),
                          validate("bootstrap", threads, 199L)))
      t <- system.time(z <- validate("bootstrap", threads))[["elapsed"]]
      stopifnot(identical(z$group, ref$ID), identical(z$group, info$ID),
                all(z$status == "ok"), all(z$B == B),
                all(z$p_value == (1 + z$exceedances + z$failed) / (B + 1)))
      p <- if (binary) pchisq(z$stat, z$df1, lower.tail = FALSE) else
        validate("partial_F", threads)$p_value
      err <- abs(z$stat - ref$observed)
      stopifnot(max(err) < 1e-6, max(abs(p - info$p_holdout)) < 1e-8)
      message(paste(stem, nrow(z), "tests,", t, "seconds,", sum(z$failed), "failed draws"))
      all[[fold]] <- data.frame(ID = z$group, statistic_error = err, failed = z$failed,
                                p_error = abs(p - info$p_holdout), p = z$p_value,
                                adjusted = z$adjusted, seconds = t / nrow(z))
    }
    res <- do.call(rbind, all)
    z <- read.csv(paste0(key, "_boot_results.csv"), na.strings = "")
    v <- tapply(res$adjusted, res$ID, min)
    p <- pmin(1, 3 * as.numeric(v[match(z$ID, names(v))]))
    confirmed <- !is.na(p) & p <= 0.05
    old <- !is.na(z$p_boot_across_folds) & z$p_boot_across_folds <= 0.05
    stopifnot(all(is.na(p) == (z$times_selected == 0L)))
    parts[[key]] <- data.frame(
      panel, outcome = trait, tests = nrow(res), draws_per_test = B,
      max_stat_error = max(res$statistic_error), max_reference_p_error = max(res$p_error),
      failed = sum(res$failed), tested = sum(!is.na(p)), confirmed = sum(confirmed),
      full_fit = sum(z$in_full_fit), full_retested = sum(!is.na(p) & z$in_full_fit),
      full_confirmed = sum(confirmed & z$in_full_fit),
      different_decisions = sum(confirmed != old), threads, seconds = sum(res$seconds),
      adjusted_single_test = if (nrow(res) == 1L) 3 * res$p else NA_real_)
  }
  do.call(rbind, unname(parts))
}
if (sys.nframe() == 0L) {
  a <- commandArgs(TRUE)
  x <- native_validation(if (length(a)) as.integer(a[1]) else 8L)
  print(x, row.names = FALSE)
  write.csv(x, if (length(a) > 1L) a[2] else "native_validation.csv", row.names = FALSE, na = "")
}
