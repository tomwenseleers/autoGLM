# Validation conditional on a genome-wide discovery split.
# The cuts use only the recorded pedigree, before inspecting any phenotypes.
pedigree_folds <- function(file = "qwas.fam", K = 3L, seed = 20261228L) {
  fam <- read.table(file, colClasses = "character", comment.char = "", quote = "")
  stopifnot(!anyDuplicated(fam[[2L]]), !any(fam[[2L]] == "0"))
  # Include parents who have identifiers but are absent from this panel.
  edges <- cbind(rep(fam[[2L]], 2L), c(fam[[3L]], fam[[4L]]))
  edges <- edges[edges[, 2L] != "0", , drop = FALSE]
  nodes <- unique(c(fam[[2L]], edges[, 2L]))
  comps <- setNames(seq_along(nodes), nodes)
  for (i in seq_len(nrow(edges))) {
    ab <- comps[edges[i, ]]
    if (ab[1L] != ab[2L]) comps[comps == ab[2L]] <- ab[1L]
  }
  block <- match(comps, unique(comps))
  stopifnot(max(block) >= K)
  set.seed(seed)
  splits <- sample(rep_len(seq_len(K), max(block)))
  fold <- setNames(splits[block], nodes)
  stopifnot(all(fold[edges[, 1L]] == fold[edges[, 2L]]))
  fold[fam[[2L]]]
}

# Decode only the held-out rows of the selected .bed columns. This uses the
# documented SNP-major two-bit encoding and counts copies of allele 1.
selected_genotypes <- function(bed, n, cols, rows) {
  f <- file(bed, "rb")
  on.exit(close(f))
  stopifnot(identical(as.integer(readBin(f, "raw", 3L)), c(108L, 27L, 1L)),
            all(cols >= 1L), all(rows >= 1L & rows <= n))
  width <- ceiling(n / 4)
  byte <- (rows - 1L) %/% 4L + 1L
  shift <- 2L * ((rows - 1L) %% 4L)
  vapply(cols, function(j) {
    seek(f, where = 3 + (j - 1) * width, origin = "start")
    raw <- readBin(f, "raw", width)
    stopifnot(length(raw) == width)
    z <- bitwAnd(3L, bitwShiftR(as.integer(raw[byte]), shift))
    x <- c(2, NA_real_, 1, 0)[z + 1L]
    if (anyNA(x)) x[is.na(x)] <- mean(x, na.rm = TRUE)
    stopifnot(all(is.finite(x)))
    x
  }, numeric(length(rows)))
}

# Materialise the selected submodel, retaining all mandatory terms and frozen
# training coefficients. Always profile unknown Gaussian variance in the null.
validation_model <- function(fit, bed, rows, pcs = NULL) {
  stopifnot(fit$engine == "plink_isis_splicing", fit$intercept, fit$m == 1L,
            fit$fspec$id %in% c(0L, 2L), !fit$nonnegative,
            identical(as.integer(fit$na_rows), as.integer(rows)))
  fixed <- which(fit$group_id == 0L)
  k <- length(fixed)
  n_pcs <- if (is.null(pcs)) 0L else ncol(pcs)
  stopifnot(identical(unname(fixed), seq_len(k)), k == 1L + n_pcs)
  B <- as.matrix(fit$coefficients[c(fixed, k + fit$support), , drop = FALSE])
  stopifnot(identical(rownames(B)[-fixed], unname(fit$selected)))
  X <- selected_genotypes(bed, fit$n, fit$support, rows)
  colnames(X) <- fit$selected
  if (!is.null(pcs)) X <- cbind(pcs[rows, , drop = FALSE], X)
  stopifnot(max(abs(cbind(1, X) %*% B - fit$eta[rows, , drop = FALSE])) < 1e-7)
  g <- seq_along(fit$selected)
  model <- structure(list(coefficients = B, intercept = TRUE, m = 1L,
                          support = g, selected = fit$selected,
                          group_id = c(integer(k), g), fspec = fit$fspec,
                          dispersion = fit$dispersion,
                          data = list(known_phi = fit$fspec$id == 2L)),
                     class = "autoSelect")
  list(fit = model, X = X)
}

# Independently profile each omitted-SNP null and compute an ordinary held-out
# partial test. Use least-squares t tests or asymptotic logistic likelihood ratios.
check_heldout <- function(obj, y) {
  fit <- obj$fit
  X <- cbind(1, obj$X)
  n <- length(y)
  q <- ncol(X)
  tested <- unname(which(fit$group_id != 0L))
  stopifnot(n > q, qr(X)$rank == q, length(tested) > 0L)
  eta <- drop(X %*% fit$coefficients)
  if (fit$fspec$id == 0L) {
    v <- fit$dispersion[1L]
    frozen <- sum((y - eta)^2)
    full <- lm.fit(X, y)
    rss <- sum(full$residuals^2)
    df <- n - q
    coefs <- full$coefficients[tested]
    drop1 <- vapply(tested, function(j) {
      sum(lm.fit(X[, -j, drop = FALSE], y)$residuals^2)
    }, numeric(1L))
    p <- pf(pmax(0, drop1 - rss) * df / rss, 1, df, lower.tail = FALSE)
    log_e <- n / 2 * (1 + log(drop1 / (n * v))) - frozen / (2 * v)
  } else {
    refit <- function(M) {
      m <- glm.fit(M, y, family = binomial(), control = glm.control(epsilon = 1e-11, maxit = 100L))
      stopifnot(m$converged, m$rank == ncol(M), !m$boundary,
                max(abs(crossprod(M, y - m$fitted.values))) < 1e-6)
      m
    }
    full <- refit(X)
    coefs <- full$coefficients[tested]
    # A feasible dual vector gives an upper bound on the logistic null
    # likelihood. This guards against early termination of the null IRLS.
    drop1 <- vapply(tested, function(j) {
      M <- X[, -j, drop = FALSE]
      m <- refit(M)
      q <- m$fitted.values + qr.fitted(qr(M), y - m$fitted.values)
      stopifnot(all(q > 0 & q < 1), max(abs(crossprod(M, y - q))) < 1e-8)
      upper <- sum(q * log(q) + (1 - q) * log1p(-q))
      stopifnot(abs(upper + m$deviance / 2) < 1e-7)
      -2 * upper
    }, numeric(1L))
    p <- pchisq(pmax(0, drop1 - full$deviance), 1, lower.tail = FALSE)
    log_e <- sum(dbinom(y, 1L, plogis(eta), log = TRUE)) + drop1 / 2
  }
  data.frame(beta_holdout = unname(coefs), p_holdout = p,
             p_holm = p.adjust(p, method = "holm"), log_e_ref = log_e)
}

validate_fold <- function(fit, bed, rows, pcs, y) {
  if (!length(fit$selected)) return(NULL)
  obj <- validation_model(fit, bed, rows, pcs)
  ref <- check_heldout(obj, y[rows])
  ans <- autoSelect::validate_groups(obj$fit, obj$X, y[rows], null = "subspace",
                                     control = "FWER", alpha = 0.05)
  stopifnot(identical(ans$group, unname(fit$selected)), all(is.finite(ans$log_e)),
            all(is.finite(ref$log_e_ref)))
  # Cross-check the package calculation and use the smaller e-value.
  delta <- ans$log_e - ref$log_e_ref
  message("Maximum absolute log-e discrepancy ", signif(max(abs(delta)), 6))
  if (fit$fspec$id == 0L) stopifnot(max(abs(delta)) < 1e-5)
  log_e <- pmin(ans$log_e, ref$log_e_ref)
  data.frame(ID = ans$group, beta_discovery = tail(as.numeric(obj$fit$coefficients), nrow(ans)),
             ref[, c("beta_holdout", "p_holdout", "p_holm")],
             log_e = log_e, log_e_difference = delta, p_universal = exp(pmin(0, -log_e)),
             p_eBonf = exp(pmin(0, log(nrow(ans)) - log_e)))
}

# Adjust across all three discovery splits, including those in which the
# marker never entered. Weights depend solely on the corresponding discovery set.
combine_folds <- function(tbl, K = 3L) {
  if (is.null(tbl) || !nrow(tbl)) return(NULL)
  stopifnot(all(tbl$fold %in% seq_len(K)), !anyDuplicated(tbl[, c("fold", "ID")]))
  pieces <- split(tbl, tbl$ID)
  result <- lapply(pieces, function(z) {
    t <- z$log_e - log(z$selected)
    log_mean <- max(t) + log(sum(exp(t - max(t))) / K)
    data.frame(ID = z$ID[1L], times_selected = nrow(z),
               p_Holm_across_folds = min(1, K * min(z$p_holm)),
               log_weighted_mean_e = log_mean,
               p_universal_across_folds = exp(min(0, -log_mean)))
  })
  do.call(rbind, unname(result))
}
