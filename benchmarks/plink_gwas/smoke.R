# Small deterministic check, no tutorial data required.
library(autoSelect)
source("holdout.R")
test <- function() {
  set.seed(141L)
  path <- tempfile("plinkcheck")
  n <- 901L
  p <- 220L
  G <- matrix(rbinom(n * p, 2, 0.3), nrow = n, ncol = p)
  colnames(G) <- paste0("v", seq_len(p))
  sid <- paste0("s", seq_len(n))
  fam <- data.frame(fid = 0, iid = sid, pat = "0", mat = "0", sex = 0, ph = -9)
  fam$pat[1:4] <- c("s8", "s8", "ghost", "ghost")
  fam$mat[5] <- "s2"
  write_plink(G, path, fam = fam)
  fold <- pedigree_folds(paste0(path, ".fam"))
  stopifnot(fold[3] == fold[4], fold[2] == fold[8], fold[8] == fold[5])
  z <- cbind(PC1 = rnorm(n), PC2 = rnorm(n))
  logit <- -0.5 + 2.15 * G[, 7] - 1.65 * G[, 131] + 0.24 * z[, 1]
  gaussian_y <- logit + rnorm(n)
  binary_y <- rbinom(n, 1, plogis(logit))
  cols <- c(1L, 131L, 7L, 220L, 112L)
  idx <- unname(which(fold == 1L))
  decoded <- selected_genotypes(paste0(path, ".bed"), n, cols, idx)
  stopifnot(all(decoded == G[idx, cols]))
  for (binary in c(FALSE, TRUE)) for (use_pc in c(FALSE, TRUE)) {
    y <- if (binary) binary_y else gaussian_y
    pcs <- if (use_pc) z else NULL
    out <- lapply(1:3, function(h) {
      rows <- unname(which(fold == h))
      fit <- gselect(paste0(path, ".bed"), replace(y, rows, NA_real_),
                     covariates = pcs, family = if (binary) binomial() else gaussian(),
                     ic = "support", alpha = 0.05, screen_k = 66L, max_groups = 10L,
                     ncores = 2L, keep_data = FALSE)
      stopifnot(all(c("v7", "v131") %in% fit$selected), fit$n_obs == n - length(rows))
      res <- validate_fold(fit, paste0(path, ".bed"), rows, pcs, y)
      stopifnot(all(res$p_holm >= res$p_holdout), all(res$p_eBonf >= res$p_universal))
      data.frame(fold = h, selected = nrow(res), res)
    })
    t <- do.call(rbind, out)
    s <- combine_folds(t)
    stopifnot(all(s$times_selected[s$ID %in% c("v7", "v131")] == 3L))
    cat("Verified three held-out folds. Binary", binary, "PCs", use_pc, "\n")
  }
}
test()

# Check bootstrap counts and the early stopping rule on synthetic data.
# Use the same draws as the script but refit on the original, unrotated design.
source("bootstrap.R")
check_tail <- function() {
  set.seed(30L)
  n <- 301L
  X <- cbind(1, rnorm(n), rbinom(n, 2L, 0.4))
  N <- X[, -3L, drop = FALSE]
  y <- rbinom(n, 1, plogis(-1 + 0.25 * X[, 2L] + 0.1 * X[, 3L]))
  stat <- function(z) glm.fit(N, z, family = binomial())$deviance -
    glm.fit(X, z, family = binomial())$deviance
  p0 <- glm.fit(N, y, family = binomial())$fitted.values
  B <- 59L
  job <- list(X = X, y = y, B = B, j = 3L, ID = "v", seed = 193L, binary = TRUE,
              check = pchisq(stat(y), 1L, lower.tail = FALSE))
  set.seed(job$seed)
  draws <- replicate(B, stat(rbinom(n, 1L, p0)))
  ans <- one_test(job)
  stopifnot(ans$failed == 0L, ans$tail == sum(draws >= stat(y)),
            abs(ans$p_boot - (ans$tail + 1)/(B + 1)) < 1e-12)
  for (alpha in c(0.05, 0.05 / 3, 0.05 / 9, 0.9)) {
    short <- one_test(c(job, list(alpha = alpha)))
    stopifnot(short["bootstrap"] == (ans$p_boot <= alpha))
  }
  job$binary <- FALSE
  job$y <- rnorm(n) + X[, 2L]
  job$check <- unname(summary(lm(job$y ~ X - 1))$coefficients[3L, 4L])
  ans <- one_test(job)
  set.seed(job$seed)
  stopifnot(ans$tail == sum(rf(B, 1L, n - ncol(X)) >= ans$observed))
  cat("Verified the Gaussian pivot, logistic bootstrap and early stopping.\n")
}
check_tail()
