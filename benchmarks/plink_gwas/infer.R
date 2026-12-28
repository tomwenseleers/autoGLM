# Run in a private working copy after run.py. Outputs beginning "private_"
# contain variant identifiers. Publish only the aggregate summary tables.
suppressPackageStartupMessages(library(autoSelect))
args <- commandArgs(trailingOnly = TRUE)
source("holdout.R")
K <- 3L
blocks <- pedigree_folds(K = K)
for (panel in c("founders", "qwas")) {
  if (length(args) && !panel %in% args) next
  ids <- read.table(paste0(panel, ".fam"), colClasses = "character", comment.char = "")[[2L]]
  fold <- unname(blocks[ids])
  stopifnot(!anyDuplicated(ids), !anyNA(fold), length(unique(fold)) == K)
  bed <- paste0(panel, ".bed")
  pcs <- NULL
  if (panel == "founders") {
    eig <- read.table("pcs.eigenvec", header = TRUE, comment.char = "", check.names = FALSE)
    pcs <- as.matrix(eig[match(ids, eig$IID), paste0("PC", 1:10)])
    stopifnot(!anyDuplicated(eig$IID), all(is.finite(pcs)))
  }
  for (trait in c("quant1", "qual1")) {
    ph <- read.csv(paste0("simgwas_", trait, ".pheno"), colClasses = c("character", "numeric"))
    y <- ph[[2L]][match(ids, ph$IID)]
    binary <- trait == "qual1"
    if (binary) y <- y - 1
    stopifnot(!anyDuplicated(ph$IID), all(is.finite(y)), !binary || all(y %in% 0:1))
    cat("Joint discovery and validation", panel, trait, "\n")
    for (h in seq_len(K)) {
      out <- paste("private", panel, trait, h, sep = "_")
      if (file.exists(paste0(out, "_stats.csv")) && file.exists(paste0(out, "_tests.csv")) &&
          file.exists(paste0(out, "_validation.rds"))) next
      rows <- which(fold == h)
      set.seed(20261228L)
      invisible(gc())
      seconds <- system.time({
        fit <- gselect(bed, replace(y, rows, NA_real_),
                       family = if (binary) binomial() else gaussian(),
                       ic = "support", alpha = 0.05, covariates = pcs,
                       max_groups = 128L, screen_k = 1024L, max_isis = 5L,
                       ncores = 12L, keep_data = FALSE)
      })[["elapsed"]]
      stopifnot(fit$n_obs == length(y) - length(rows), fit$G == 1910654L,
                fit$status == "converged", length(fit$selected) < fit$max_groups,
                fit$engine == "plink_isis_splicing")
      if (length(fit$selected)) {
        info_replay <- validation_model(fit, bed, rows, pcs)
        saveRDS(list(obj = info_replay, y = y[rows]), paste0(out, "_validation.rds"))
      }
      elapsed <- system.time({
        z <- validate_fold(fit, bed, rows, pcs, y)
      })[["elapsed"]]
      info <- data.frame(panel = panel, outcome = trait, fold = h, n_train = fit$n_obs,
                         n_test = length(rows), cases_test = if (binary) sum(y[rows]) else NA_integer_,
                         selected = length(fit$selected), fit_s = seconds, validate_s = elapsed)
      if (!is.null(z)) {
        z <- data.frame(fold = h, selected = nrow(z), z)
        write.csv(z, paste0(out, "_tests.csv"), row.names = FALSE)
      } else {
        writeLines("fold,selected,ID,beta_discovery,beta_holdout,p_holdout,p_holm,log_e,log_e_difference,p_universal,p_eBonf",
                   paste0(out, "_tests.csv"))
      }
      write.csv(info, paste0(out, "_stats.csv"), row.names = FALSE)
      print(info)
      flush.console()
      rm(fit)
    }
  }
}
