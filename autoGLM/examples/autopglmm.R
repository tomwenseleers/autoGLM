# Phylogenetic & Pedigree GLMM (autopglmm) with L0 feature selection
set.seed(112)

# 1. Quantitative genetics / pedigree Poisson count PGLMM via kinship matrix K
n <- 60L
# Simulate an additive kinship matrix from 120 diploid genetic markers
G_mk <- matrix(rbinom(n * 120L, 2L, 0.35), n, 120L)
G_sc <- scale(G_mk)
K <- tcrossprod(G_sc) / ncol(G_sc)
diag(K) <- diag(K) + 0.05
rownames(K) <- colnames(K) <- paste0("Line", seq_len(n))

L_k <- t(chol(K))
u_gen <- as.numeric(L_k %*% rnorm(n, sd = 0.65))
breed <- data.frame(
  nitrogen = rnorm(n),
  irrigation = rnorm(n),
  noise1 = rnorm(n),
  noise2 = rnorm(n),
  noise3 = rnorm(n),
  row.names = rownames(K)
)
breed$yield_count <- rpois(
  n, exp(1.8 + 0.6 * breed$nitrogen - 0.5 * breed$irrigation + u_gen)
)

fit_ped <- autopglmm(
  yield_count ~ nitrogen + irrigation + noise1 + noise2 + noise3,
  data = breed, K = K, family = poisson(), ic = "support", ncores = 1L
)
print(fit_ped)
c(h2 = round(fit_ped$h2, 3),
  selected = paste(fit_ped$selected, collapse = ", "))

# 2. Comparative biology: binary ecological trait on an ape::phylo tree
if (requireNamespace("ape", quietly = TRUE)) {
  tr <- ape::rcoal(50L)
  V <- phylo_cov(tr, model = "brownian")
  u_ph <- as.numeric(t(chol(V)) %*% rnorm(50L, sd = 0.9))
  sp_df <- data.frame(
    habitat = rnorm(50L),
    body_len = rnorm(50L),
    noise = rnorm(50L),
    row.names = tr$tip.label
  )
  sp_df$migratory <- rbinom(50L, 1L, plogis(1.4 * sp_df$habitat + u_ph))
  fit_ph <- autopglmm(migratory ~ habitat + body_len + noise,
                      data = sp_df, phylo = tr, family = binomial(),
                      ic = "support", ncores = 1L)
  c(phylo_h2 = round(fit_ph$h2, 3),
    selected = paste(fit_ph$selected, collapse = ", "))
}
