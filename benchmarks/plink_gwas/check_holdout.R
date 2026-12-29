# Optional end-to-end streamed test on the 10,000-variant tutorial panels.
# Run in a private copy with holdout.R, the two .bed panels, and qwas.fam.
library(autoSelect)
source("holdout.R")
fold <- pedigree_folds()
results <- list()
for (trait in c("quant1", "qual1")) {
  ids <- read.table(paste0(trait, ".fam"), colClasses="character", comment.char="")[[2]]
  ph <- read.csv(paste0("simgwas_", trait, ".pheno"), colClasses=c("character","numeric"))
  y <- ph[[2]][match(ids, ph$IID)]
  split <- unname(fold[ids])
  binary <- trait == "qual1"
  if (binary) y <- y - 1
  stopifnot(!anyDuplicated(ids), !anyNA(y), !anyNA(split))
  bed <- paste0(trait, ".bed")
  z <- gselect_holdout(bed, y, family = if (binary) binomial() else gaussian(),
                       folds = split, ic = "support", B = 1999, seed = 581,
                       max_groups = 128L, screen_k = 1024L, max_isis = 5L,
                       ncores = 6L, keep_fits = TRUE)
  for (h in 1:3) {
    fit <- z$fits[[h]]
    rows <- which(split == h)
    observed <- z$tests[z$tests$fold == h, ]
    stopifnot(fit$n_obs == length(y) - length(rows), fit$G == 10000L,
              fit$engine == "plink_isis_splicing",
              identical(observed$group, unname(fit$selected)))
    if (!nrow(observed)) next
    reference <- check_heldout(validation_model(fit, bed, rows), y[rows])
    p <- if (binary) pchisq(observed$stat, observed$df1, lower.tail = FALSE) else observed$p_value
    err <- max(abs(p - reference$p_holdout))
    stopifnot(err < 1e-7, all(observed$status == "ok"))
    print(data.frame(trait, fold = h, tests = length(p), max_reference_p_error = err,
                     failed = sum(observed$failed)))
  }
  results[[trait]] <- data.frame(trait, subjects = length(y), candidate_SNPs = fit$G,
                                 tests = nrow(z$tests), distinct = nrow(z$groups),
                                 confirmed = sum(z$groups$confirmed))
}
print(do.call(rbind, results), row.names = FALSE)
