# Match held-out hypotheses to the previous full-panel fits only after testing.
source("holdout.R")
K <- 3L
by_fold <- list()
totals <- list()
for (panel in c("founders", "qwas")) for (trait in c("quant1", "qual1")) {
  adj <- if (panel == "founders") "pc" else "raw"
  full <- readLines(paste0("subset_", trait, "_", panel, "_", adj, "_support.ids"))
  ef <- read.csv(paste0("simgwas_", trait, ".effects"))
  truth <- ef$ID[ef$x != 0]
  stopifnot(!anyDuplicated(full), !anyDuplicated(truth))
  prefix <- paste("private", panel, trait, sep = "_")
  per_fold <- list()
  for (h in seq_len(K)) {
    info <- read.csv(paste0(prefix, "_", h, "_stats.csv"))
    z <- read.csv(paste0(prefix, "_", h, "_tests.csv"))
    stopifnot(nrow(z) == info$selected, all(z$selected == nrow(z)),
              !anyDuplicated(z$ID), all(z$fold == h))
    exact <- z$ID %in% truth
    holm <- z$p_holm <= 0.05
    uni <- z$p_eBonf <= 0.05
    per_fold[[h]] <- z
    by_fold[[length(by_fold) + 1L]] <- data.frame(
      info, planted = sum(exact), holm = sum(holm), holm_planted = sum(exact & holm),
      universal = sum(uni), universal_planted = sum(uni & exact))
  }
  tested <- do.call(rbind, per_fold)
  pooled <- combine_folds(tested, K)
  if (is.null(pooled)) {
    pooled <- data.frame(ID = character(), times_selected = integer(),
                         p_Holm_across_folds = numeric(), log_weighted_mean_e = numeric(),
                         p_universal_across_folds = numeric())
  }
  z <- merge(data.frame(ID = union(full, pooled$ID)), pooled, by = "ID", all.x = TRUE)
  z$times_selected[is.na(z$times_selected)] <- 0L
  z$in_full_fit <- z$ID %in% full
  z$planted <- z$ID %in% truth
  z$confirmation <- ifelse(z$times_selected == 0L, "untested",
                           ifelse(z$p_universal_across_folds <= 0.05, "yes", "no"))
  stopifnot(!anyDuplicated(z$ID), sum(z$in_full_fit) == length(full),
            all(z$times_selected <= K), sum(z$times_selected) == nrow(tested))
  write.csv(z, paste0(prefix, "_results.csv"), row.names = FALSE, na = "")
  for (focus in c("all_split_selections", "also_in_full_fit")) {
    keep <- if (focus == "also_in_full_fit") z$in_full_fit else z$times_selected > 0L
    zz <- z[keep, ]
    exact <- zz$planted
    uni <- zz$confirmation == "yes"
    holm <- !is.na(zz$p_Holm_across_folds) & zz$p_Holm_across_folds <= 0.05
    totals[[length(totals) + 1L]] <- data.frame(
      panel, outcome = trait, focus, candidates = nrow(zz), tested = sum(zz$times_selected > 0L),
      tested_all_folds = sum(zz$times_selected == K), untested = sum(zz$times_selected == 0L),
      holm = sum(holm), holm_planted = sum(holm & exact),
      universal = sum(uni), universal_planted = sum(uni & exact))
  }
}
write.csv(do.call(rbind, by_fold), "fold_counts.csv", row.names = FALSE, na = "")
counts <- do.call(rbind, totals)
write.csv(counts, "confirmation.csv", row.names = FALSE)
print(counts, row.names = FALSE)
