# A complete-null check on the fixed validation designs. Each response draw
# is shared across tests within its fold. Discovery is not repeated here.
source("bootstrap.R")
family_rep <- function(job) {
  set.seed(job$seed)
  y <- rbinom(nrow(job$X), 1, job$p)
  ts <- lapply(seq_along(job$cols), function(i) {
    one_test(list(X = job$X, y = y, B = job$B, j = job$cols[i], binary = TRUE,
                  seed = job$seed + i, alpha = job$alpha))
  })
  tests <- do.call(rbind, ts)
  c(bootstrap = as.integer(any(tests[, "bootstrap"] == 1)),
    chisq = as.integer(any(tests[, "chisq"] == 1)),
    failed = sum(tests[, "failed"]), draws = sum(tests[, "draws"]))
}
family_null <- function(panel, h, cl = NULL, n_sim = 1000L, seed0 = NULL) {
  file <- paste0("private_", panel, "_qual1_", h, "_validation.rds")
  stats <- read.csv(paste0("private_", panel, "_qual1_", h, "_stats.csv"))
  if (!stats$selected) return(NULL)
  d <- readRDS(file)
  X <- cbind(1, d$obj$X)
  cols <- which(d$obj$fit$group_id != 0L)
  m <- length(cols)
  stopifnot(m == stats$selected, m < 100L, qr(X)$rank == ncol(X))
  # All selected SNP coefficients are zero. Intercept and, if present,
  # genotype PCs reproduce case frequency and the PC-dependent risk.
  model <- glm.fit(X[, -cols, drop = FALSE], d$y, family = binomial())
  stopifnot(model$converged, model$rank == ncol(X) - m)
  # Under the complete null, Holm rejects at least once at 0.05/3 iff
  # the smallest raw p-value is at most 0.05/(3*m). This simulation uses
  # a grid with an integer number (6) of steps up to that threshold.
  B <- 60L * m * 6L - 1L
  alpha <- 0.05 / (3L * m)
  stopifnot(abs((B + 1L) * alpha - 6) < 1e-10)
  seed <- if (panel == "founders") 20000000L else 30000000L
  if (!is.null(seed0)) seed <- seed0
  jobs <- lapply(seq_len(n_sim), function(i)
    list(X = X, p = model$fitted.values, cols = cols, B = B, alpha = alpha,
         seed = seed + h * 1000000L + i * 100L))
  ans <- vector("list", n_sim)
  for (start in seq(1L, n_sim, 100L)) {
    idx <- seq(start, min(start + 99L, n_sim))
    ans[idx] <- if (is.null(cl)) lapply(jobs[idx], family_rep) else
      parallel::parLapplyLB(cl, jobs[idx], family_rep, chunk.size = 1L)
    message(panel, " ", h, " ", max(idx), "/", n_sim, " at ", format(Sys.time(), "%H:%M:%S"))
  }
  out <- do.call(rbind, ans)
  do.call(rbind, lapply(c("bootstrap", "chisq"), function(method) {
    n <- sum(out[, method])
    ci <- binom.test(n, n_sim)$conf.int
    data.frame(panel, fold = h, validation_n = nrow(X), markers = m, method = method,
               fold_alpha = 0.05 / 3, first_cutoff = alpha, null_samples = n_sim,
               max_draws = if (method == "bootstrap") B else 0L, rejections = n,
               rate = n / n_sim, lower95 = ci[1], upper95 = ci[2],
               failed = if (method == "bootstrap") sum(out[, "failed"]) else 0L)
  }))
}
check_families <- function(workers = 4L, n_sim = 1000L) {
  stopifnot(workers >= 1L, n_sim >= 1L, n_sim < 10000L)
  cl <- NULL
  if (workers > 1L) {
    cl <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(cl))
    parallel::clusterExport(cl, "one_test")
  }
  ans <- list()
  for (panel in c("founders", "qwas")) for (h in 1:3) {
    out <- family_null(panel, h, cl, n_sim)
    if (is.null(out)) next
    print(out)
    ans[[length(ans) + 1L]] <- out
    write.csv(do.call(rbind, ans), "family_null.csv", row.names = FALSE)
  }
  invisible(do.call(rbind, ans))
}
if (sys.nframe() == 0L) {
  a <- commandArgs(trailingOnly = TRUE)
  workers <- if (length(a)) as.integer(a[1L]) else 4L
  initial <- check_families(workers)
  # We repeated the founder design after seeing a high rejection count.
  # The follow-up uses an independent seed range and is reported separately.
  cl <- if (workers > 1L) parallel::makeCluster(workers) else NULL
  if (!is.null(cl)) parallel::clusterExport(cl, "one_test")
  out <- tryCatch(family_null("founders", 1L, cl, 10000L, seed0 = 41000000L),
                  finally = if (!is.null(cl)) parallel::stopCluster(cl))
  write.csv(rbind(initial, out), "family_null.csv", row.names = FALSE)
  print(out)
}
