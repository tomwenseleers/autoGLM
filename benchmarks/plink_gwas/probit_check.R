# Sensitivity check for the single PC-adjusted binary test. The tutorial
# creates binary cases by thresholding a continuous Gaussian trait.
d <- readRDS("private_founders_qual1_1_validation.rds")
X <- cbind(1, d$obj$X)
j <- which(d$obj$fit$group_id != 0L)
stopifnot(length(j) == 1L, ncol(X) == 12L, qr(X)$rank == ncol(X))
M0 <- qr.Q(qr(X[, -j]))
M1 <- qr.Q(qr(X))
family <- binomial("probit")
fit <- function(M, y) {
  f <- suppressWarnings(glm.fit(M, y, family = family, control = glm.control(epsilon = 1e-10, maxit = 100L)))
  if (!f$converged || f$boundary || f$rank != ncol(M)) stop("probit fit failed")
  f
}
p0 <- fit(M0, d$y)
p1 <- fit(M1, d$y)
lr <- p0$deviance - p1$deviance
stopifnot(lr > 0)
set.seed(20261230L)
B <- 19999L
stats <- replicate(B, {
  y <- rbinom(nrow(X), 1, p0$fitted.values)
  tryCatch(fit(M0, y)$deviance - fit(M1, y)$deviance, error = function(e) NA_real_)
})
bad <- !is.finite(stats) | stats < -1e-6
tail <- sum(bad) + sum(stats[!bad] >= lr)
p <- (1 + tail) / (B + 1)
res <- data.frame(panel = "founders", fold = 1L, n = nrow(X), cases = sum(d$y),
                  link = "probit", LR = lr, asymptotic = pchisq(lr, 1, lower.tail = FALSE),
                  B = B, exceedances = tail, failed = sum(bad), p = p, adjusted = min(1, 3 * p))
# Decompose the split log likelihood ratio from the primary logistic fit.
# Refitting nuisance coefficients below is only a diagnostic.
full <- glm.fit(X, d$y, family = binomial())
reduced <- glm.fit(X[, -j], d$y, family = binomial())
beta <- d$obj$fit$coefficients
frozen <- sum(dbinom(d$y, 1, plogis(drop(X %*% beta)), log = TRUE))
offset_fit <- glm.fit(X[, -j], d$y, family = binomial(), offset = X[, j] * beta[j])
stopifnot(full$converged, reduced$converged, offset_fit$converged)
res$logit_refit_gain <- (reduced$deviance - full$deviance) / 2
res$logit_frozen_loss <- -full$deviance / 2 - frozen
res$logit_refit_nuisance <- -offset_fit$deviance / 2 - frozen
res$logit_log_e <- frozen + reduced$deviance / 2
used <- read.csv("private_founders_qual1_1_tests.csv")
stopifnot(abs(res$logit_log_e - used$log_e) < 1e-4)
print(res)
write.csv(res, "probit_check.csv", row.names = FALSE)
