# A parametric *null* bootstrap of the held-out partial test. The validation
# outcome never entered selection. No phenotype is bootstrapped on its own.
one_test <- function(job) {
  set.seed(job$seed)
  X <- job$X
  y <- job$y
  B <- job$B
  if (!is.null(job$null_mu)) y <- rbinom(nrow(X), 1L, job$null_mu)
  N <- X[, -job$j, drop = FALSE]
  n <- length(y)
  if (job$binary) {
    control <- glm.control(epsilon = 1e-10, maxit = 80L)
    family <- binomial()
    Q0 <- qr.Q(qr(N))
    Q1 <- qr.Q(qr(X))
    fit <- function(M, y) {
      f <- suppressWarnings(glm.fit(M, y, family = family, control = control))
      if (f$converged && !f$boundary && f$rank == ncol(M) &&
          max(abs(crossprod(M, y - f$fitted.values))) < 1e-6) return(f)
      # A very large fitted logit in an imbalanced resample can make IRLS
      # overshoot. Retry with a smooth convex objective and line search.
      loss <- function(b) {
        z <- drop(M %*% b)
        sum(pmax(z, 0) - y * z + log1p(exp(-abs(z))))
      }
      grad <- function(b) drop(crossprod(M, plogis(drop(M %*% b)) - y))
      opt <- optim(numeric(ncol(M)), loss, grad, method = "BFGS",
                   control = list(reltol = 1e-13, maxit = 500L))
      if (max(abs(grad(opt$par))) > 1e-5) return(NULL)
      list(deviance = 2 * opt$value, fitted.values = plogis(drop(M %*% opt$par)))
    }
    null <- fit(Q0, y)
    full <- fit(Q1, y)
    stopifnot(!is.null(null), !is.null(full))
    stat <- max(0, null$deviance - full$deviance)
    base_p <- pchisq(stat, 1, lower.tail = FALSE)
    p0 <- null$fitted.values
    # Fit the null and alternative afresh in every replication. A failed
    # fit is counted as a tail draw, which can only increase the p-value.
    draw <- function() {
      y0 <- rbinom(n, 1L, p0)
      r <- fit(Q0, y0)
      f <- fit(Q1, y0)
      if (is.null(r) || is.null(f) || r$deviance < f$deviance - 1e-6) return(NA_real_)
      max(0, r$deviance - f$deviance)
    }
    if (!is.null(job$null_mu) || !is.null(job$alpha)) {
      alpha <- if (is.null(job$alpha)) 0.05 else job$alpha
      limit <- floor((B + 1) * alpha + 1e-10)
      # Calibration only. Once the final rejection decision at alpha is
      # irreversible there is no need to evaluate the remaining draws.
      tail <- 0L
      fail <- 0L
      for (b in seq_len(B)) {
        z <- tryCatch(draw(), error = function(e) NA_real_)
        if (!is.finite(z)) fail <- fail + 1L
        if (!is.finite(z) || z >= stat) tail <- tail + 1L
        if (tail + 1 > limit) break
      }
      return(c(bootstrap = tail + 1 <= limit, chisq = base_p <= alpha,
               failed = fail, draws = b))
    }
    z <- replicate(B, tryCatch(draw(), error = function(e) NA_real_))
  } else {
    # Under a Gaussian reduced model the usual studentised partial F has
    # an exact pivot. Simulating it directly gives the same null law as
    # simulating a Gaussian response and re-fitting the two nested models.
    df <- n - ncol(X)
    rss0 <- sum(lm.fit(N, y)$residuals^2)
    rss1 <- sum(lm.fit(X, y)$residuals^2)
    stat <- max(0, (rss0 - rss1) * df / rss1)
    base_p <- pf(stat, 1L, df, lower.tail = FALSE)
    z <- rf(B, 1L, df)
  }
  stopifnot(abs(base_p - job$check) < 1e-6)
  fail <- sum(!is.finite(z))
  tail <- fail + sum(z[is.finite(z)] >= stat)
  data.frame(ID = job$ID, B = B, tail = tail, failed = fail, observed = stat,
             p_boot = (tail + 1) / (B + 1))
}

run_null_bootstrap <- function(workers = 4L, binary_B = 19999L, gaussian_B = 99999L) {
  stopifnot(workers >= 1L, binary_B >= 1L, gaussian_B >= 1L)
  if (workers > 1L) {
    cl <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(cl))
  }
  K <- 3L
  start <- 20261228L
  summaries <- list()
  for (panel in c("founders", "qwas")) for (trait in c("quant1", "qual1")) {
    key <- paste("private", panel, trait, sep = "_")
    binary <- trait == "qual1"
    tests <- list()
    for (fold in seq_len(K)) {
      stem <- paste0(key, "_", fold)
      info <- read.csv(paste0(stem, "_tests.csv"))
      if (!nrow(info)) next
      u <- readRDS(paste0(stem, "_validation.rds"))
      X <- cbind(1, u$obj$X)
      cols <- which(u$obj$fit$group_id != 0L)
      stopifnot(identical(info$ID, unname(colnames(X)[cols])))
      B <- if (binary) binary_B else gaussian_B
      jobs <- lapply(seq_along(cols), function(i) {
        list(X = X, y = u$y, ID = info$ID[i], j = cols[i], B = B,
             check = info$p_holdout[i], binary = binary, seed = start + i)
      })
      start <- start + length(cols)
      message(paste(stem, length(cols), "markers,", B, "draws"))
      replicates <- if (workers > 1L) parallel::parLapplyLB(cl, jobs, one_test) else lapply(jobs, one_test)
      d <- do.call(rbind, replicates)
      d$fold <- fold
      d$p_boot_holm <- p.adjust(d$p_boot, "holm")
      write.csv(d, paste0(stem, "_boot.csv"), row.names = FALSE)
      tests[[fold]] <- d
    }
    d <- do.call(rbind, tests)
    z <- read.csv(paste0(key, "_results.csv"), na.strings = "")
    z$p_boot_across_folds <- NA_real_
    if (nrow(z) && !is.null(d)) {
      v <- tapply(d$p_boot_holm, d$ID, min)
      z$p_boot_across_folds <- pmin(1, K * as.numeric(v[match(z$ID, names(v))]))
    }
    stopifnot(all(is.na(z$p_boot_across_folds) == (z$times_selected == 0L)))
    write.csv(z, paste0(key, "_boot_results.csv"), row.names = FALSE, na = "")
    for (scope in c("all_split_selections", "also_in_full_fit")) {
      ok <- if (scope == "also_in_full_fit") z$in_full_fit else z$times_selected > 0L
      reject <- ok & !is.na(z$p_boot_across_folds) & z$p_boot_across_folds <= 0.05
      summaries[[length(summaries) + 1L]] <- data.frame(
        panel, outcome = trait, focus = scope, candidates = sum(ok),
        tested = sum(ok & z$times_selected > 0L), confirmed = sum(reject),
        planted = sum(reject & z$planted), B = if (binary) binary_B else gaussian_B,
        failed_draws_all_tests = sum(d$failed))
    }
  }
  s <- do.call(rbind, summaries)
  write.csv(s, "bootstrap_counts.csv", row.names = FALSE)
  print(s, row.names = FALSE)
}
if (sys.nframe() == 0L) {
  a <- commandArgs(trailingOnly = TRUE)
  run_null_bootstrap(if (length(a)) as.integer(a[1L]) else 4L)
}
