# Phylogenetic covariance matrices: Brownian motion, Pagel's lambda, and OU
if (requireNamespace("ape", quietly = TRUE)) {
  set.seed(151)
  tree <- ape::rcoal(16L)

  V_bm  <- phylo_cov(tree, model = "brownian", corr = TRUE)
  V_lam <- phylo_cov(tree, model = "lambda", param = 0.6, corr = TRUE)
  V_ou  <- phylo_cov(tree, model = "ou", param = 1.5, corr = TRUE)

  # Inspect off-diagonal phylogenetic correlation attenuation across models
  off <- upper.tri(V_bm)
  round(c(
    mean_corr_BM = mean(V_bm[off]),
    mean_corr_lambda0.6 = mean(V_lam[off]),
    mean_corr_OU1.5 = mean(V_ou[off]),
    min_eig_OU = min(eigen(V_ou, symmetric = TRUE, only.values = TRUE)$values)
  ), 4)
}
