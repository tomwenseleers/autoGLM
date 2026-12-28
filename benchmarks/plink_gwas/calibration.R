# A local calibration experiment. The design and discovery support stay fixed.
# No GWAS is repeated under the null. The estimand is the per-marker rejection
# probability under a specified reduced logistic model, before multiplicity.
source("bootstrap.R")
check_null <- function(panel, n_sim = 1000L, B = 999L, workers = 4L) {
  # The first selected SNP by marker index in fold 1. No p-values are used
  # to choose the SNP, conditioning set or simulator.
  data <- readRDS(paste0("private_", panel, "_qual1_1_validation.rds"))
  X <- cbind(1, data$obj$X)
  j <- which(data$obj$fit$group_id != 0L)[1L]
  stopifnot(is.finite(j), n_sim >= 1L)
  M <- X[, -j, drop = FALSE]
  model <- glm.fit(M, data$y, family = binomial())
  stopifnot(model$converged, model$rank == ncol(M))
  tmpl <- list(X = X, j = j, B = B, null_mu = model$fitted.values, binary = TRUE)
  seed0 <- if (panel == "founders") 7100000L else 8100000L
  jobs <- lapply(seq_len(n_sim), function(i) c(tmpl, list(seed = seed0 + i)))
  if (workers > 1L) {
    cl <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(cl))
  }
  dat <- vector("list", n_sim)
  for (start in seq(1L, n_sim, 100L)) {
    idx <- seq(start, min(start + 99L, n_sim))
    part <- if (workers > 1L) parallel::parLapplyLB(cl, jobs[idx], one_test, chunk.size = 2L) else
      lapply(jobs[idx], one_test)
    dat[idx] <- part
    message(panel, " ", max(idx), "/", n_sim, " at ", format(Sys.time(), "%H:%M:%S"))
  }
  test <- do.call(rbind, dat)
  do.call(rbind, lapply(c("bootstrap", "chisq"), function(method) {
    n <- sum(test[, method])
    ci <- binom.test(n, n_sim)$conf.int
    data.frame(panel, validation_n = nrow(X), nuisance_terms = ncol(M), method, nominal = 0.05,
               null_samples = n_sim, max_draws = if (method == "bootstrap") B else 0L,
               rejections = n, rate = n / n_sim, lower95 = ci[1], upper95 = ci[2],
               failed = if (method == "bootstrap") sum(test[, "failed"]) else 0L)
  }))
}
if (sys.nframe() == 0L) {
  a <- commandArgs(trailingOnly = TRUE)
  workers <- if (length(a)) as.integer(a[1L]) else 4L
  out <- lapply(c("founders", "qwas"), function(panel) {
    z <- check_null(panel, workers = workers)
    print(z)
    write.csv(z, paste0(panel, "_calibration.csv"), row.names = FALSE)
    z
  })
  write.csv(do.call(rbind, out), "calibration.csv", row.names = FALSE)
}
