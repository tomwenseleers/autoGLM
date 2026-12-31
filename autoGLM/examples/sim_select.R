# Grouped AR(1) and multi-class/survival sparse regression benchmarks
set.seed(231)

# 1. Grouped AR(1) Gaussian benchmark (40 groups of 3 correlated predictors)
sim_g <- sim_select(n = 200L, p = 120L, s = 3L, group_size = 3L,
                    rho = 0.5, signal = 0.9, sigma = 0.8, seed = 10L)
fit_g <- autoglm(sim_g$X, sim_g$y, group = sim_g$group,
                 ic = "support", ncores = 1L)
list(true_groups = sim_g$active_groups, selected = fit_g$selected)

# 2. Multi-class (4-class) multinomial tumour classification benchmark
sim_m <- sim_select(n = 240L, p = 20L, s = 3L, m = 4L,
                    family = multinomial(), signal = 1.2, seed = 15L)
fit_m <- autoglm(sim_m$X, sim_m$y, family = multinomial(),
                 ic = "support", ncores = 1L)
list(true_markers = sim_m$active_groups, selected = fit_m$selected)

# 3. Right-censored Cox proportional hazards benchmark
sim_c <- sim_select(n = 200L, p = 20L, s = 3L,
                    family = cox(), signal = 0.9, seed = 20L)
fit_c <- autoglm(sim_c$X, sim_c$y, family = cox(),
                 ic = "support", ncores = 1L)
list(true_risk = sim_c$active_groups, selected = fit_c$selected)
