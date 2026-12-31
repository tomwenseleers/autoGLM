# Phylogenetic GEE for non-Gaussian count traits across a species phylogeny
if (requireNamespace("ape", quietly = TRUE)) {
  set.seed(63)
  n_sp <- 64L
  tree <- ape::rcoal(n_sp)
  V_ph <- phylo_cov(tree, model = "brownian")
  L <- t(chol(V_ph))

  # Clade-correlated parasite load across host species
  host <- data.frame(
    group_size = rnorm(n_sp),
    range_area = rnorm(n_sp),
    noise1 = rnorm(n_sp),
    noise2 = rnorm(n_sp),
    noise3 = rnorm(n_sp),
    row.names = tree$tip.label
  )
  u_phylo <- as.numeric(L %*% rnorm(n_sp, sd = 0.45))
  host$parasites <- rpois(
    n_sp, exp(1.3 + 0.75 * host$group_size - 0.55 * host$range_area + u_phylo)
  )

  fit_pgee <- autopgee(
    parasites ~ group_size + range_area + noise1 + noise2 + noise3,
    data = host, phylo = tree, family = poisson(),
    ic = "support", ncores = 1L
  )
  print(fit_pgee)
  fit_pgee$selected
}
