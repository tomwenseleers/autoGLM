# Self-contained verification of aggregate results. No individual data needed.
argv <- commandArgs(trailingOnly = TRUE)
path <- if (length(argv)) argv[1L] else "results"
get <- function(stem) read.csv(file.path(path, paste0(stem, ".csv")), stringsAsFactors = FALSE)
d <- get("observed")
stopifnot(nrow(d) == 24L, all(d$exact + d$other == d$selected),
          all(d$exact + d$missed == d$signals), all(d$seconds > 0),
          all(d$signals == ifelse(d$outcome == "quant1", 49L, 23L)),
          all(d$p == ifelse(d$subset %in% c("qwas", "founders"), 1910654L, 10000L)),
          all(d$n == ifelse(d$subset == "founders", 2583L, 3202L)),
          all(abs(d$recall_pct - 100 * d$exact / d$signals) < 0.00051),
          all(abs(d$precision_pct - 100 * d$exact / d$selected) < 0.00051))
stopifnot(!anyDuplicated(d[, c("outcome", "subset", "PCs", "cutoff")]))
for (panel in split(d, list(d$outcome, d$subset, d$PCs), drop = TRUE)) {
  p <- panel[panel$method == "PLINK2", ]
  a <- panel[panel$method == "autoSelect", ]
  stopifnot(nrow(p) == 2L, nrow(a) == 1L, a$cutoff == "support",
            identical(sort(p$cutoff), c("Bonferroni", "tutorial")),
            length(unique(p$seconds)) == 1L)
}
for (label in c("qwas", "founders")) {
  adj <- if (label == "qwas") 0L else 10L
  z <- d[d$method == "autoSelect" & d$subset == label & d$PCs == adj, ]
  z <- z[match(c("quant1", "qual1"), z$outcome), ]
  expected <- if (adj == 0L) c(49, 12, 0, 0) else c(48, 9, 1, 0)
  stopifnot(identical(as.numeric(c(z$exact, z$other)), expected))
}
c1 <- get("clumping")
m <- merge(c1, d[d$method == "PLINK2" & d$PCs == 10L, ], by = c("outcome", "cutoff"))
stopifnot(nrow(m) == nrow(c1), nrow(m) == 4L, all(m$raw == m$selected),
          all(m$raw_exact == m$exact), all(m$lead <= m$raw),
          all(m$lead_exact <= m$exact), all(m$lead_exact + m$lead_other == m$lead))
r <- get("locus_check")
stopifnot(r$n == 2583L, r$same_chr, r$distance_bp == 41118,
          round(r$r2, 3) == 0.939, round(r$partial_r2, 3) == 0.921)
times <- merge(get("repeat_scans"), d[d$method == "PLINK2" & d$cutoff == "tutorial" &
                 d$PCs == 10L, ], by = c("method", "outcome", "PCs"))
stopifnot(nrow(times) == 2L, all(times$original_seconds == times$seconds),
          all(times$repeat_seconds > 0))
folds <- get("fold_counts")
stopifnot(nrow(folds) == 12L, all(folds$n_train + folds$n_test ==
            ifelse(folds$panel == "founders", 2583L, 3202L)))
z <- merge(get("confirmation"), get("bootstrap_counts"),
           by = c("panel", "outcome", "focus", "candidates", "tested"))
stopifnot(nrow(z) == 8L, all(z$tested + z$untested == z$candidates),
          all(z$universal <= z$tested), all(z$universal_planted <= z$universal),
          all(z$holm <= z$tested), all(z$confirmed <= z$tested), all(z$planted <= z$confirmed),
          all(z$failed_draws_all_tests == 0))
x <- merge(z[z$focus == "also_in_full_fit", ], get("marginal_overlap"),
           by = c("panel", "outcome"))
stopifnot(nrow(x) == 4L, all(x$candidates == x$selected),
          all(x$genome_bonf <= x$tutorial), all(x$tutorial <= x$selected))
j <- z[z$focus == "also_in_full_fit", ]
o <- match(c("qwas quant1", "founders quant1", "qwas qual1", "founders qual1"), paste(j$panel, j$outcome))
stopifnot(all(j$tested[o] == c(49, 49, 9, 1)), all(j$confirmed[o] == c(49, 49, 9, 1)),
          all(j$universal[o] == c(49, 48, 3, 0)))
cal <- get("calibration")
stopifnot(nrow(cal) == 4L, all(cal$null_samples == 1000L), all(cal$nominal == 0.05))
for (i in seq_len(nrow(cal))) {
  ci <- binom.test(cal$rejections[i], cal$null_samples[i])$conf.int
  stopifnot(cal$rate[i] == cal$rejections[i] / cal$null_samples[i],
            max(abs(ci - c(cal$lower95[i], cal$upper95[i]))) < 1e-8)
}
proxy <- get("proxy_check")
stopifnot(nrow(proxy) == 3L, all(proxy$p < 3e-18), all(proxy$plus_missing_r2 < 0.0012),
          all(proxy$plus_missing_p > 0.3), all(proxy$plus_truth_p > 0.5))
pr <- get("probit_check")
stopifnot(pr$B == 19999, abs(pr$p - (1 + pr$exceedances) / (1 + pr$B)) < 1e-10,
          abs(pr$adjusted - min(1, pr$p*3)) < 1e-10, pr$n == 873, pr$cases == 93,
          abs(pr$logit_refit_gain - pr$logit_frozen_loss - pr$logit_log_e) < 1e-10,
          round(pr$logit_refit_nuisance, 2) == 4.99, pr$failed == 0L)
fam <- get("family_null")
stopifnot(nrow(fam) == 10L, sum(fam$null_samples == 10000L) == 2L,
          all(fam$failed == 0L), all(abs(fam$markers * fam$first_cutoff - fam$fold_alpha) < 1e-10))
bs <- fam[fam$method == "bootstrap", ]
stopifnot(nrow(bs) == 5L, all(abs((bs$max_draws + 1) * bs$first_cutoff - 6) < 1e-8))
for (i in seq_len(nrow(fam))) {
  ci <- binom.test(fam$rejections[i], fam$null_samples[i])$conf.int
  stopifnot(fam$rate[i] == fam$rejections[i] / fam$null_samples[i],
            max(abs(ci - c(fam$lower95[i], fam$upper95[i]))) < 1e-8)
}
cat("Verified the selection, linkage, inference and calibration tables.\n")
