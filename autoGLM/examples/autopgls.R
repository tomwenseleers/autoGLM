# Comparative evolutionary biology: Phylogenetic GLS with Pagel's lambda
if (requireNamespace("ape", quietly = TRUE)) {
  set.seed(55)
  n_sp <- 64L
  tree <- ape::rcoal(n_sp)
  V_true <- phylo_cov(tree, model = "lambda", param = 0.8)
  L <- t(chol(V_true))

  # Evolve ecological covariates and a phylogenetically conserved trait
  traits <- data.frame(
    temperature = as.numeric(L %*% rnorm(n_sp)),
    precipitation = as.numeric(L %*% rnorm(n_sp)),
    latitude = as.numeric(L %*% rnorm(n_sp)),
    noise1 = as.numeric(L %*% rnorm(n_sp)),
    noise2 = as.numeric(L %*% rnorm(n_sp)),
    row.names = tree$tip.label
  )
  traits$log_mass <- 3.2 + 0.95 * traits$temperature -
    0.80 * traits$precipitation + as.numeric(L %*% rnorm(n_sp, sd = 0.5))

  # Automatic REML profiling of Pagel's lambda + L0 support selection
  fit_pgls <- autopgls(
    log_mass ~ temperature + precipitation + latitude + noise1 + noise2,
    data = traits, phylo = tree, phylo_model = "lambda",
    ic = "support", ncores = 1L
  )
  print(fit_pgls)
  c(est_lambda = round(fit_pgls$phylo_lambda, 3),
    selected = paste(fit_pgls$selected, collapse = ", "))
}
