# 2-bit PLINK .bed/.bim/.fam I/O + zero-expansion out-of-core multilocus GWAS
set.seed(221)

# Simulate diploid genotypes (160 individuals x 200 SNPs, 2 causal loci)
n <- 160L; p <- 200L
maf <- runif(p, 0.15, 0.45)
G <- sapply(maf, function(f) rbinom(n, 2L, f))
rownames(G) <- paste0("ID", seq_len(n))
colnames(G) <- paste0("rs", seq_len(p))
# Introduce 1% missing genotype calls
G[sample.int(length(G), round(0.01 * length(G)))] <- NA

# Quantitative trait with population-structure PC1 + 2 causal SNPs (rs15, rs120)
pc1 <- rnorm(n)
G_imp <- G
for (j in seq_len(p)) G_imp[is.na(G_imp[, j]), j] <- mean(G_imp[, j], na.rm = TRUE)
y_gwas <- 1.0 + 0.8 * pc1 + 1.4 * G_imp[, 15] - 1.3 * G_imp[, 120] + rnorm(n, sd = 0.9)

# Write 2-bit PLINK triplet and verify round-trip decoding with mean imputation
pref <- tempfile("gwas_cohort_")
write_plink(G, pref)
G_back <- read_plink(pref, impute = "mean")
c(dim = paste(dim(G_back), collapse = "x"),
  n_missing = attr(G_back, "n_missing"))

# Zero-expansion out-of-core 2-bit streaming GWAS directly from the .bed prefix
fit_gwas <- autoglm(
  pref, y_gwas, covariates = cbind(PC1 = pc1),
  ic = "support", alpha = 0.05, ncores = 1L
)
print(fit_gwas)
fit_gwas$bim_selected

unlink(paste0(pref, c(".bed", ".bim", ".fam")))
