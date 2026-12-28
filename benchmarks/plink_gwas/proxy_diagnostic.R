# A post hoc diagnostic using the known simulated effects, never an input
# for discovery. Compare the PC-adjusted founder proxy before and after the
# 49 true effects are included. These checks are descriptive.
source("holdout.R")
out <- read.csv("private_founders_quant1_full_selections.csv")
effects <- read.csv("simgwas_quant1.effects")
truth <- effects$ID[effects$x != 0]
proxy <- setdiff(out$ID, truth)
missed <- setdiff(truth, out$ID)
stopifnot(length(proxy) == 1, length(missed) == 1, length(truth) == 49)
fam <- function(p) read.table(paste0(p, ".fam"), colClasses = "character", comment.char = "")[[2]]
ids <- fam("founders")
fold <- unname(pedigree_folds()[ids])
ip <- fam("quant1")
bim <- read.table("quant1.bim", colClasses = "character", comment.char = "")
idx <- match(truth, bim[[2]])
stopifnot(!anyNA(idx), all(paste0(bim[[1]][idx], ":", bim[[4]][idx], bim[[6]][idx],
                                  ",", bim[[5]][idx]) == truth))
G <- selected_genotypes("quant1.bed", length(ip), idx, seq_along(ip))
colnames(G) <- truth
pc <- read.table("pcs.eigenvec", header = TRUE, comment.char = "", check.names = FALSE)
V <- as.matrix(pc[match(ids, pc$IID), paste0("PC", 1:10)])
# An additive Gaussian model as in the tutorial, using a score with equal
# weights on standardised genotypes. Compare both allele orientations.
score <- drop(scale(rowSums(scale(G))))
phen <- read.csv("simgwas_quant1.pheno")
y <- phen[[2]][match(ip, phen$IID)]
cat("R-squared between standardised score and supplied phenotype", cor(score, y)^2, "\n")
g <- G[match(ids, ip), ]
partial <- function(M, x, y) {
  X <- qr(M)
  u <- qr.resid(X, x)
  v <- qr.resid(X, y)
  r <- drop(crossprod(u, v) / sqrt(sum(u^2) * sum(v^2)))
  df <- length(v) - X$rank - 1L
  c(r2 = r^2, t = abs(r) * sqrt(df / (1 - r^2)), p = 2*pt(-abs(r)*sqrt(df / (1 - r^2)), df))
}
d <- lapply(1:3, function(h) {
  u <- readRDS(paste0("private_founders_quant1_", h, "_validation.rds"))
  D <- cbind(1, u$obj$X)
  j <- match(proxy, colnames(D))
  x <- D[, j]
  r <- which(fold == h)
  stopifnot(!is.na(j), !missed %in% colnames(D), length(r) == length(x),
            max(abs(u$y - y[match(ids[r], ip)])) < 1e-8)
  original <- partial(D[, -j], x, u$y)
  added <- partial(cbind(D[, -j], g[r, missed]), x, u$y)
  oracle <- partial(cbind(1, V[r, ], g[r, ]), x, u$y)
  stopifnot(abs(log(original["p"]) - log(out[[paste0("p_holdout_fold", h)]][out$ID == proxy])) < 1e-5)
  data.frame(fold = h, n = length(r), partial_r2 = original["r2"], plus_missing_r2 = added["r2"],
             plus_truth_r2 = oracle["r2"], p = original["p"], plus_missing_p = added["p"], plus_truth_p = oracle["p"])
})
d <- do.call(rbind, d)
write.csv(d, "proxy_check.csv", row.names = FALSE)
print(d, row.names = FALSE)
