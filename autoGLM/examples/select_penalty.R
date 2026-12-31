# Comparing Fisher-information and Kraft-coded L0 group penalties across criteria
G <- 200L
n <- 300L
criteria <- c("prediction", "support", "fdr", "bic", "ebic", "gic", "aic")

# 1. Single-predictor penalty at s = 1 and s = 5 active variables
tbl <- sapply(criteria, function(cr) {
  p <- select_penalty(G = G, group_df = 1L, n = n, ic = cr, alpha = 0.05,
                      max_groups = 10L)
  c(
    unit_price = p$unit_price[1L],
    total_s1 = p$unit_price[1L] + p$size_cost[2L],
    total_s5 = 5 * p$unit_price[1L] + p$size_cost[6L]
  )
})
round(tbl, 2)

# 2. Nonnegative half-space cone adjustment for multichannel spectroscopy (m = 50)
p_signed <- select_penalty(G = 500L, group_df = 50L, n = 500L,
                           ic = "support", nonnegative = FALSE)
p_nonneg <- select_penalty(G = 500L, group_df = 50L, n = 500L,
                           ic = "support", nonnegative = TRUE)
round(c(signed_support = p_signed$unit_price[1L],
        nonneg_support = p_nonneg$unit_price[1L]), 2)

# 3. Cluster-robust GEE variance inflation scaling
p_gee <- select_penalty(G = 20L, group_df = 1L, n = 40L,
                        ic = "support", inflation = rep(2.0, 20L))
round(c(uninflated = select_penalty(20L, 1L, 40L, "support")$unit_price[1L],
        inflated_2x = p_gee$unit_price[1L]), 2)
