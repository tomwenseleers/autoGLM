# Out-of-sample prediction across Gaussian, multinomial, and Cox survival fits
set.seed(88)

# 1. Gaussian clinical score: raw vs James-Stein shrunk test RMSE
n <- 220L
X <- matrix(rnorm(n * 12L), n, 12L, dimnames = list(NULL, paste0("x", 1:12)))
y <- 1.5 + 0.9 * X[, 1] - 0.8 * X[, 4] + 0.6 * X[, 9] + rnorm(n, sd = 1.1)
df <- data.frame(y = y, X)
fit_g <- autoglm(y ~ ., data = df[1:140, ], ic = "prediction", ncores = 1L)

pred_raw <- predict(fit_g, newdata = df[141:220, ], type = "response")
pred_eb  <- predict(fit_g, newdata = df[141:220, ], type = "response", shrink = TRUE)
round(c(
  rmse_raw = sqrt(mean((df$y[141:220] - pred_raw)^2)),
  rmse_shrunk = sqrt(mean((df$y[141:220] - pred_eb)^2))
), 3)

# 2. Multi-class tumour classification: probabilities and class labels
sim_m <- sim_select(n = 210L, p = 10L, s = 2L, m = 3L,
                    family = multinomial(), signal = 1.4, seed = 19L)
fit_m <- autoglm(sim_m$X[1:150, ], sim_m$y[1:150],
                 family = multinomial(), ic = "support", ncores = 1L)
probs <- predict(fit_m, newdata = sim_m$X[151:210, ], type = "response")
cls   <- predict(fit_m, newdata = sim_m$X[151:210, ], type = "class")
head(round(probs, 3))
c(test_accuracy = round(mean(cls == as.character(sim_m$y[151:210])), 3))

# 3. Cox proportional hazards: linear risk index and relative hazard
sim_c <- sim_select(n = 180L, p = 8L, s = 2L,
                    family = cox(), signal = 1.0, seed = 25L)
fit_c <- autoglm(sim_c$X[1:130, ], sim_c$y[1:130, ],
                 family = cox(), ic = "support", ncores = 1L)
head(round(predict(fit_c, newdata = sim_c$X[131:180, ], type = "response"), 3))
