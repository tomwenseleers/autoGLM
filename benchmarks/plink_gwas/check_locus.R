# Diagnostic only. Neither the effect file nor the locus check enters selection.
source("holdout.R")
panel <- "founders"
trait <- "quant1"
selected <- readLines("subset_quant1_founders_pc_support.ids")
ef <- read.csv("simgwas_quant1.effects")
truth <- ef$ID[ef$x != 0]
pair <- c(setdiff(selected, truth), setdiff(truth, selected))
if (length(pair) == 2L && length(selected) == length(truth)) {
  bim <- read.table("founders.bim", colClasses = c("character", "character", "NULL",
                    "integer", "NULL", "NULL"), quote = "", comment.char = "")
  i <- match(pair, bim[[2L]])
  stopifnot(!anyNA(i))
  eig <- read.table("pcs.eigenvec", header = TRUE, comment.char = "", check.names = FALSE)
  ids <- read.table("founders.fam", colClasses = "character", comment.char = "")[[2L]]
  pcs <- as.matrix(eig[match(ids, eig$IID), paste0("PC", 1:10)])
  stopifnot(all(is.finite(pcs)))
  shared <- intersect(selected, truth)
  G <- selected_genotypes("founders.bed", length(ids), c(i, match(shared, bim[[2L]])), seq_along(ids))
  adjust <- function(X) cor(qr.resid(qr(X), G[, 1:2]))[1, 2]^2
  s <- data.frame(n = nrow(G), same_chr = length(unique(bim[[1L]][i])) == 1L,
                  distance_bp = abs(diff(bim[[3L]][i])), r2 = cor(G[, 1L], G[, 2L])^2,
                  r2_pc = adjust(cbind(1, pcs)),
                  partial_r2 = adjust(cbind(1, pcs, G[, -(1:2), drop = FALSE])))
  if (!s$same_chr) s$distance_bp <- NA_integer_
  write.csv(s, "locus_check.csv", row.names = FALSE)
  print(s)
}
