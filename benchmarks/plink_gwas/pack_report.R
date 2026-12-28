# A private, per-variant report. Contains no sample identifiers or genotypes.
files <- character()
for (panel in c("founders", "qwas")) for (trait in c("quant1", "qual1")) {
  k <- paste("private", panel, trait, sep = "_")
  full <- read.csv(paste0(k, "_marginal.csv"), colClasses = c("character", "numeric", "numeric"))
  pooled <- read.csv(paste0(k, "_boot_results.csv"), na.strings = "")
  z <- merge(full, pooled, by = "ID", all.x = TRUE)
  stopifnot(nrow(z) == nrow(full), all(z$in_full_fit), !anyDuplicated(z$ID))
  for (h in 1:3) {
    t <- read.csv(paste0(k, "_", h, "_tests.csv"))
    t <- t[, c("ID", "beta_discovery", "beta_holdout", "p_holdout", "p_holm", "p_universal", "p_eBonf")]
    names(t)[-1] <- paste0(names(t)[-1], "_fold", h)
    z <- merge(z, t, by = "ID", all.x = TRUE)
    if (nrow(t)) {
      b <- read.csv(paste0(k, "_", h, "_boot.csv"))[, c("ID", "p_boot", "p_boot_holm")]
      names(b)[-1L] <- paste0(names(b)[-1L], "_fold", h)
      z <- merge(z, b, by = "ID", all.x = TRUE)
    }
  }
  z$in_full_fit <- NULL
  z <- z[order(z$p_universal_across_folds, z$p_Holm_across_folds, z$ID, na.last = TRUE), ]
  outfile <- paste0(k, "_full_selections.csv")
  write.csv(z, outfile, row.names = FALSE, na = "")
  files <- c(files, outfile)
  cat(panel, trait, nrow(z), "full-fit SNPs,", sum(z$times_selected > 0),
      "reselected,", sum(z$confirmation == "yes"), "confirmed by universal tests\n")
}
stopifnot(length(files) == 4L)
