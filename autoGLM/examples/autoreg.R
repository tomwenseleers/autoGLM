# Unified autoreg() dispatcher across GLM, GLMM, GEE, and Phylogenetic GLS
set.seed(11)

# 1. Ecology survey across 15 field sites (n = 150 plots)
n <- 150L
df <- data.frame(
  site = factor(rep(paste0("S", 1:15), each = 10L)),
  temp = rnorm(n),
  moisture = rnorm(n),
  soil_pH = rnorm(n),
  noise1 = rnorm(n),
  noise2 = rnorm(n)
)
u_site <- rnorm(15L, sd = 0.5)[df$site]
df$richness <- rpois(n, exp(1.1 + 0.65 * df$temp - 0.55 * df$moisture + u_site))

# (a) Plain GLM dispatch (no random effects, cluster, or phylogeny)
fit_glm <- autoreg(richness ~ temp + moisture + soil_pH + noise1 + noise2,
                   data = df, family = poisson(), ic = "support", ncores = 1L)
fit_glm$selected

# (b) Automatic GLMM dispatch triggered by (1 | site)
fit_glmm <- autoreg(
  richness ~ temp + moisture + soil_pH + noise1 + noise2 + (1 | site),
  data = df, family = poisson(), ic = "support", ncores = 1L
)
class(fit_glmm)
fit_glmm$selected

# (c) Automatic clustered GEE dispatch triggered by `cluster`
fit_gee <- autoreg(
  richness ~ temp + moisture + soil_pH + noise1 + noise2,
  data = df, family = poisson(), cluster = "site",
  corstr = "exchangeable", ic = "support", ncores = 1L
)
c(class = class(fit_gee)[1L], rho = round(fit_gee$rho, 3))

# (d) Automatic Phylogenetic GLS dispatch triggered by `phylo`
if (requireNamespace("ape", quietly = TRUE)) {
  tr <- ape::rcoal(40L)
  V <- phylo_cov(tr, model = "lambda", param = 0.8)
  L <- t(chol(V))
  trait_df <- data.frame(
    climate = rnorm(40L),
    diet_idx = rnorm(40L),
    noise = rnorm(40L)
  )
  trait_df$body_mass <- 2.0 + 1.1 * trait_df$climate +
    as.numeric(L %*% rnorm(40L, sd = 0.5))
  fit_pgls <- autoreg(body_mass ~ climate + diet_idx + noise,
                      data = trait_df, phylo = tr, ic = "support", ncores = 1L)
  c(class = class(fit_pgls)[1L],
    lambda = round(fit_pgls$phylo_lambda, 2),
    selected = paste(fit_pgls$selected, collapse = ", "))
}
