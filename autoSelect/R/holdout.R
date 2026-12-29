# Shared by validation of an existing fit and discovery within each split.
.holdout_integer <- function(x, name, min = 1L) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < min || x > .Machine$integer.max || x != floor(x))
    stop(name, " must be an integer >= ", min, ".", call. = FALSE)
  as.integer(x)
}

.holdout_spec <- function(family) {
  if (is.function(family)) family <- family()
  fs <- .parse_family(family)
  ext <- attr(family, "as_ext")
  if (!is.null(ext)) fs$name <- if (ext == "dm") "dirichlet_multinomial" else ext
  fs
}

.holdout_options <- function(fs, method, control, alpha, B, seed, ncores) {
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 1)
    stop("alpha must be between 0 and 1.")
  fid <- switch(fs$name, zip = 8L, zinb = 9L, dirichlet_multinomial = 10L,
                student_t = 11L, tobit = 12L, fs$id)
  exact <- fid == 0L && fs$link_id == 0L
  if (!is.null(ncores)) ncores <- .holdout_integer(ncores, "ncores")
  if (method == "auto") method <- if (exact) "partial_F" else "bootstrap"
  list(method = method, control = control, alpha = alpha, B = .holdout_integer(B, "B"),
       seed = .holdout_integer(seed, "seed", 0L), ncores = .check_ncores(ncores),
       fid = fid, link = fs$link_id, exact = exact, joint = fid %in% c(6L, 10L),
       quasi = isTRUE(fs$quasi))
}

.holdout_response <- function(y, opt, labels = NULL) {
  if (opt$fid == 6L && is.null(dim(y))) {
    z <- as.factor(y)
    if (is.null(labels)) labels <- levels(z)
    if (any(!is.na(z) & !as.character(z) %in% labels))
      stop("Validation classes must match the fitted classes.")
    y <- outer(as.character(z), labels, "==")
    colnames(y) <- labels
  }
  if (inherits(y, "Surv") && (opt$fid != 7L || attr(y, "type") != "right"))
    stop("Use right-censored survival outcomes for Cox regression.")
  y <- as.matrix(y)
  if (!(is.numeric(y) || is.logical(y)) || any(is.infinite(y)) || ncol(y) < 1L)
    stop("Supply numeric responses or a factor for select_multinom().")
  storage.mode(y) <- "double"
  if (opt$joint) {
    if (ncol(y) < 2L || any(y < 0 | y != floor(y), na.rm = TRUE) ||
        any(rowSums(y) > .Machine$integer.max, na.rm = TRUE))
      stop("Joint count models require at least two columns of nonnegative integer counts.")
    if (!is.null(labels) && !is.null(colnames(y)) && !identical(labels, colnames(y)))
      stop("Validation categories and their order must match the fit.")
  }
  if (!opt$joint && opt$fid != 7L && ncol(y) > 1L &&
      !is.null(labels) && !is.null(colnames(y)) && !identical(labels, colnames(y)))
    stop("Validation outcome names and their order must match the fit.")
  if (opt$fid == 7L && (ncol(y) != 2L || any(y[, 1L] <= 0, na.rm = TRUE) ||
      any(!is.na(y[, 2L]) & !y[, 2L] %in% 0:1)))
    stop("Use cbind(time, status) with positive follow-up times and status 0 or 1.")
  if (opt$fid %in% c(3L, 4L) && any(y <= 0, na.rm = TRUE))
    stop("Gamma and inverse Gaussian validation responses must be positive.")
  if (opt$fid %in% c(1L, 5L, 8L, 9L) &&
      any(y < 0 | (!opt$quasi & y != floor(y)), na.rm = TRUE))
    stop("Use nonnegative counts, integer unless quasi-Poisson.")
  y
}

.holdout_data <- function(y, n, m, offset, weights, opt, labels = NULL) {
  y <- .holdout_response(y, opt, labels)
  if (nrow(y) != n || ncol(y) != (if (opt$fid == 7L) 2L else m))
    stop("Response rows and columns must match the design and fitted outcome.")
  expand <- function(x, default, label) {
    if (is.null(x)) return(matrix(default, n, m))
    if (!is.numeric(x) || any(!is.finite(x)) ||
        (is.null(dim(x)) && !length(x) %in% c(1L, n)) ||
        (!is.null(dim(x)) && (length(dim(x)) != 2L || nrow(x) != n ||
                               !ncol(x) %in% c(1L, m))))
      stop("Invalid ", label, ". Supply a finite scalar, vector of length n, ",
           "or matrix with n rows and one column or one column per outcome.")
    matrix(as.numeric(x), n, m)
  }
  off_default <- if (opt$fid == 1L && opt$link == 0L) 1e-8 else 0
  off <- expand(offset, off_default, "offset")
  w <- expand(weights, 1, "weights")
  if (any(w < 0)) stop("Weights must be nonnegative.")
  if (opt$fid == 2L) {
    frac <- abs(y * w - round(y * w)) > 1e-7
    if (any(w != floor(w) | w > .Machine$integer.max) ||
        any(y < 0 | y > 1, na.rm = TRUE) ||
        (any(frac, na.rm = TRUE) && !(opt$quasi && all(w %in% 0:1))))
      stop("Use binary 0/1 responses or proportions with integer binomial trial counts.")
  }
  if (opt$fid %in% c(1L, 5:10) && any(!w %in% 0:1))
    stop("Use unit weights or zero masks for count, composition and survival outcomes.")
  if (opt$joint && any(w != w[, 1L]))
    stop("A joint count outcome must use the same row mask across categories.")
  list(y = y, off = off, w = w)
}

# Map to compact group numbers without expanding a sparse design or coefficients.
.holdout_columns <- function(fit) {
  g <- fit$group_id
  if (fit$intercept) g <- g[-1L]
  map <- match(g, c(0L, fit$support))
  cols <- which(!is.na(map))
  list(cols = cols, group = map[cols] - 1L, p = length(g))
}

.holdout_design <- function(fit, X_val, spec) {
  if (is.null(dim(X_val))) X_val <- as.matrix(X_val)
  cols <- spec$cols
  nm <- rownames(fit$coefficients)
  if (fit$intercept) nm <- nm[-1L]
  if (!is.null(nm) && !is.null(colnames(X_val)) && !identical(nm, colnames(X_val))) {
    val <- colnames(X_val)
    # cbind() can leave blank labels for unnamed PCs next to named SNPs
    # (or conversely). Only reconstruct the labels that discovery generated
    # in those positions, and only on a full design in training order.
    blank <- is.na(val) | !nzchar(val)
    if (length(val) == length(nm) && any(blank) &&
        identical(val[!blank], nm[!blank]) &&
        all(nm[blank] == paste0("cov", which(blank)) | nm[blank] == paste0("x", which(blank))))
      val[blank] <- nm[blank]
    cols <- match(nm[cols], val)
    if (anyNA(cols) || anyDuplicated(cols) || anyDuplicated(val))
      stop("Match the selected and mandatory validation column names to the fit.")
  } else if (ncol(X_val) != spec$p) {
    stop("Validation columns must match the fit or name all active and mandatory columns.")
  }
  as.matrix(X_val[, cols, drop = FALSE])
}

.holdout_qr <- function(x) {
  # Scaling makes the numerical rank insensitive to predictor units. R's
  # dqrdc2 keeps independent columns in order, moving aliases to the end.
  s <- sqrt(colSums(x * x))
  if (any(!is.finite(s))) stop("Rescale the validation predictors.")
  s[s == 0] <- 1
  qr(sweep(x, 2L, s, "/"), tol = 1e-9, LAPACK = FALSE)
}

.holdout_frame <- function(labels, n, method) {
  k <- length(labels)
  data.frame(group = as.character(labels), n = rep.int(n, k), stat = rep(NA_real_, k),
             df1 = rep(NA_integer_, k), df2 = rep(NA_integer_, k),
             calibration = rep("", k), scale = rep(NA_real_, k),
             p_value = rep(NA_real_, k), B = integer(k), exceedances = integer(k),
             failed = integer(k), status = rep("ok", k), method = rep(method, k),
             stringsAsFactors = FALSE)
}

.holdout_gaussian <- function(ans, x, group, y, opt) {
  ans$calibration <- if (opt$method == "partial_F") "F" else "Gaussian pivot"
  q <- .holdout_qr(x)
  df <- nrow(x) - q$rank
  ans$df2 <- df
  if (df <= 0L) {
    ans$status <- "no_residual_df"
    return(ans)
  }
  z <- qr.qty(q, y)
  rss <- sum(z[seq.int(q$rank + 1L, nrow(x))]^2)
  if (q$rank == ncol(x)) {
    ans$df1 <- tabulate(group, nrow(ans))
    extra <- partial_ss_cpp(qr.R(q), z[seq_len(q$rank)], group[q$pivot],
                            nrow(ans), opt$ncores)
  } else {
    # Under aliasing each reduction can have a different rank loss.
    # Work in the fitted space so there is no subtraction of two large RSSs.
    mu <- qr.fitted(q, y)
    extra <- numeric(nrow(ans))
    for (g in seq_len(nrow(ans))) {
      z0 <- x[, group != g, drop = FALSE]
      q0 <- if (ncol(z0)) .holdout_qr(z0) else list(rank = 0L)
      ans$df1[g] <- q$rank - q0$rank
      extra[g] <- sum((if (q0$rank) qr.resid(q0, mu) else mu)^2)
    }
  }
  ans$status[ans$df1 <= 0L] <- "aliased"
  if (!is.finite(rss) || rss <= .Machine$double.eps^2 * max(1, nrow(x)) * sum(y^2))
    ans$status[] <- "zero_residual_variance"
  ok <- ans$status == "ok"
  ans$stat[ok] <- (extra[ok] / ans$df1[ok]) / (rss / df)
  ans$status[ok & !is.finite(ans$stat)] <- "numerical_failure"
  ok <- ans$status == "ok"
  if (opt$method == "partial_F") {
    ans$p_value[ok] <- stats::pf(ans$stat[ok], ans$df1[ok], df, lower.tail = FALSE)
  } else if (any(ok)) {
    ans$B[ok] <- opt$B
    ans$exceedances[ok] <- bootstrap_f_cpp(ans$stat[ok], ans$df1[ok], df, opt$B,
                                           opt$seed, opt$ncores)
    ans$p_value[ok] <- (1 + ans$exceedances[ok]) / (opt$B + 1)
  }
  ans
}

# Starting values use the reduced model only. Q has orthonormal columns.
.holdout_start <- function(Q, p0, y, off, w, family, opt) {
  fid <- opt$fid
  n <- nrow(Q)
  k <- ncol(off) - (fid == 6L)
  b <- matrix(0, ncol(Q), k)
  value <- numeric(k)
  extra <- numeric()
  if (opt$joint) {
    freq <- (colSums(y) + 0.5) / (sum(y) + ncol(y) * 0.5)
    value <- if (fid == 6L) log(freq[seq_len(k)] / freq[k + 1L]) else log(5 * freq)
  } else if (fid != 7L) {
    u <- if (fid == 2L) sum(y) / sum(w) else mean(y)
    if (fid %in% 8:9) {
      pi <- min(0.75, max(0.05, mean(y == 0) - exp(-u)))
      extra <- stats::qlogis(pi)
      u <- u / (1 - pi)
    }
    if (fid %in% 11:12) extra <- log(max(1e-6, stats::sd(y)))
    if (fid == 2L) u <- max(0.01, min(0.99, u))
    if (fid %in% c(1L, 3:5, 8:9) || opt$link %in% c(1L, 7L)) u <- max(1e-5, u)
    if (opt$link == 6L && u == 0) u <- 1
    value <- family$linkfun(u)
  }
  if (p0 && fid != 7L) {
    null <- Q[, seq_len(p0), drop = FALSE]
    target <- matrix(rep(value, each = n), n, k)
    b[seq_len(p0), ] <- crossprod(null, target - off[, seq_len(k), drop = FALSE])
  }
  c(b, sqrt(n) * extra)
}

.holdout_boot <- function(ans, x, group, y, off, w, fit, k, opt) {
  fid <- opt$fid
  law <- 0L
  if (opt$quasi) {
    law <- if (fid == 1L) 1L else if (any(abs(w * y - round(w * y)) > 1e-7)) 3L else 2L
  }
  ans$calibration <- if (law > 0L) {
    c("scaled Poisson", "beta-binomial", "beta")[law]
  } else {
    c("Gaussian", "Poisson", "binomial", "Gamma", "inverse Gaussian", "NB2",
      "multinomial", "Cox + independent censoring", "ZIP", "ZINB",
      "Dirichlet-multinomial", "Student t", "Tobit")[fid + 1L]
  }
  if (opt$method == "partial_F") ans$method <- "bootstrap_F"
  if (fid == 2L && law != 3L && all(w == 1)) ans$calibration <- "Bernoulli"
  if (opt$joint && any(colSums(y) == 0)) {
    ans$status <- "missing_category"
    return(ans)
  }
  if (fid == 10L && all(rowSums(y) == 1L)) {
    ans$status <- "unidentified_concentration"
    return(ans)
  }
  if (fid == 2L && law != 3L) y <- round(y * w)
  theta <- if (fid %in% c(5L, 9L)) rep_len(fit$theta, fit$m)[k] else 1
  if (!is.finite(theta) || theta <= 0) stop("The fitted NB size must be positive.")
  nu <- if (fid == 11L) attr(fit$family, "as_df") else 4
  lod <- if (fid == 12L) fit$lod[k] else 0
  if (fid == 12L && !length(lod)) lod <- attr(fit$family, "as_lod")
  if (fid == 12L && (!length(lod) || !is.finite(lod))) stop("Refit to retain the censoring limit.")
  if (fid == 12L && any(y < lod)) stop("Tobit responses below the censoring limit.")
  if ((fid == 12L && all(y <= lod)) || (fid == 7L && !any(y[, 2L] == 1))) {
    ans$status <- "no_events"
    return(ans)
  }
  if (fid == 7L) x <- sweep(x, 2L, colMeans(x), "-")
  fast <- (fid == 2L && opt$link %in% 2:4) || (fid %in% c(1L, 5L) && opt$link == 1L)
  # Removing an offset constant absorbed by the intercept keeps exponential
  # means in range during initial Newton steps with large log exposures.
  if (fast && fit$intercept && max(abs(off)) > 20) off <- off - mean(off)
  terms <- if (opt$joint) ncol(y) - (fid == 6L) else 1L
  for (g in seq_len(nrow(ans))) {
    # Put the omitted term last. Its additional independent columns follow
    # a basis for the entire null model, including the mandatory terms.
    j <- which(group == g)
    q <- .holdout_qr(x[, c(which(group != g), j), drop = FALSE])
    p0 <- sum(q$pivot[seq_len(q$rank)] <= ncol(x) - length(j))
    ans$df1[g] <- (q$rank - p0) * terms
    if (!ans$df1[g] || q$rank >= nrow(x)) {
      ans$status[g] <- if (!ans$df1[g]) "aliased" else "no_residual_df"
      next
    }
    basis <- qr.Q(q)[, seq_len(q$rank), drop = FALSE]
    if (fast) {
      z <- bootstrap_lrt_cpp(basis, p0, as.numeric(y), as.numeric(off), w, fid,
                             opt$link, theta, law, opt$B, opt$seed, g, opt$ncores)
    } else {
      start <- .holdout_start(basis, p0, y, off, w, fit$family, opt)
      z <- bootstrap_model_cpp(basis, p0, y, off, w, fid, opt$link, law, theta,
                               nu, lod, start, opt$B, opt$seed, g, opt$ncores)
    }
    ans$status[g] <- z$status
    if (z$status != "ok") next
    ans$stat[g] <- z$stat
    ans$scale[g] <- z$scale
    # Rescaling a gain by the same positive constant in all draws does
    # not change its tail probability. No F reference outside linear models.
    if (opt$method == "partial_F") {
      phi <- if (fid %in% c(0L, 3:4) || law %in% c(1L, 3L)) z$scale else 1
      if (law == 2L) phi <- 1 + (mean(w) - 1) * z$scale
      ans$stat[g] <- z$stat / (ans$df1[g] * phi)
    }
    ans$B[g] <- opt$B
    ans$exceedances[g] <- z$exceedances
    ans$failed[g] <- z$failed
    ans$p_value[g] <- (1 + z$exceedances + z$failed) / (opt$B + 1)
  }
  ans
}

# Binomial Monte Carlo intervals for the simulated tail probability. Allow
# every failed replicate to be on either side of the observed statistic.
.holdout_mc <- function(ans) {
  B <- ans$B
  ans$mc_lower <- rep(NA_real_, nrow(ans))
  ans$mc_upper <- ans$mc_lower
  i <- B > 0
  ans$mc_lower[i] <- 0
  ans$mc_upper[i] <- 1
  lo <- ans$exceedances
  hi <- lo + ans$failed
  j <- i & lo > 0
  ans$mc_lower[j] <- stats::qbeta(0.025, lo[j], B[j] - lo[j] + 1)
  j <- i & hi < B
  ans$mc_upper[j] <- stats::qbeta(0.975, hi[j] + 1, B[j] - hi[j])
  ans
}

# Assign each combination of fold and response a separate stream.
.holdout_seed <- function(seed, index) {
  as.integer((seed + 104729 * (index - 1)) %% 2147483648)
}

.holdout_refit <- function(fit, x, group, dat, opt, cov_val = NULL, intercept = fit$intercept) {
  if (isTRUE(fit$is_gee) && is.null(cov_val))
    warning("Refits assume independent validation rows. For clustered validation data ",
            "a working correlation alone does not determine a joint null law.")
  if (isTRUE(fit$is_gls) && is.null(cov_val))
    stop("Supply the validation covariance cov_val for a GLS fit.")
  if (!is.null(cov_val)) {
    if (!opt$exact || is.null(dim(cov_val)) || !isSymmetric(unname(as.matrix(cov_val))) ||
        nrow(cov_val) != nrow(x) || !all(dat$w %in% 0:1))
      stop("cov_val requires Gaussian identity, a matching symmetric covariance and unit weights.")
    cov_val <- as.matrix(cov_val)
  }
  if (isTRUE(intercept)) {
    x <- cbind(1, x)
    group <- c(0L, group)
  }
  if (!(is.numeric(x) || is.logical(x)) || any(!is.finite(x)) ||
      ncol(x) != length(group) || any(!seq_along(fit$selected) %in% group))
    stop("The active validation predictors must be numeric, complete and match the fit.")
  storage.mode(x) <- "double"
  channels <- colnames(dat$y)
  if (is.null(channels)) channels <- paste0("y", seq_len(fit$m))
  nc <- if (opt$joint) 1L else fit$m
  each <- lapply(seq_len(nc), function(k) {
    keep <- dat$w[, k] > 0
    if (opt$joint || opt$fid == 7L) {
      keep <- keep & stats::complete.cases(dat$y)
      if (opt$joint) keep <- keep & rowSums(dat$y) > 0
    } else keep <- keep & !is.na(dat$y[, k])
    z <- .holdout_frame(fit$selected, sum(keep), opt$method)
    if (!nrow(z)) return(z)
    if (!any(keep)) {
      z$status <- "no_observations"
      return(z)
    }
    opt$seed <- .holdout_seed(opt$seed, k)
    X <- x[keep, , drop = FALSE]
    w <- dat$w[keep, k]
    if (opt$exact) {
      y <- dat$y[keep, k] - dat$off[keep, k]
      if (!is.null(cov_val)) {
        L <- t(chol(cov_val[keep, keep, drop = FALSE]))
        X <- forwardsolve(L, X)
        y <- drop(forwardsolve(L, y))
      }
      return(.holdout_gaussian(z, sqrt(w) * X, group, sqrt(w) * y, opt))
    }
    y <- if (opt$joint || opt$fid == 7L) dat$y[keep, , drop = FALSE] else dat$y[keep, k, drop = FALSE]
    off <- if (opt$joint) dat$off[keep, , drop = FALSE] else dat$off[keep, k, drop = FALSE]
    .holdout_boot(z, X, group, y, off, w, fit, k, opt)
  })
  each <- lapply(each, .holdout_mc)
  ans <- each[[1L]]
  if (nc > 1L) {
    # Omnibus group test under arbitrary cross-outcome dependence.
    p <- do.call(cbind, lapply(each, function(z) z$p_value))
    tested <- rowSums(!is.na(p))
    p[is.na(p)] <- 1
    ans <- ans["group"]
    ans$tested_outcomes <- tested
    ans$p_value <- if (nrow(p)) pmin(1, nc * apply(p, 1L, min)) else numeric()
    ans$p_value[tested == 0L] <- NA_real_
    ans$status <- ifelse(tested == nc, "ok", ifelse(tested > 0L, "partial", "untestable"))
    label <- if (opt$method == "partial_F" && !opt$exact) "bootstrap_F" else opt$method
    ans$method <- rep(paste0(label, " (Bonferroni across outcomes)"), nrow(ans))
    for (k in seq_along(each)) each[[k]]$outcome <- rep(channels[k], nrow(ans))
  }
  # Keep untestable hypotheses in the multiplicity count, with missing p-values.
  adj <- if (opt$control == "FWER") "holm" else "BY"
  ans$adjusted <- stats::p.adjust(ans$p_value, adj, n = nrow(ans))
  ans$confirmed <- !is.na(ans$adjusted) & ans$adjusted <= opt$alpha
  ans$control <- rep(if (adj == "holm") "FWER (Holm)" else "FDR (Benjamini-Yekutieli)",
                     nrow(ans))
  ans$target <- rep("subspace", nrow(ans))
  if (nc > 1L) attr(ans, "by_response") <- do.call(rbind, each)
  ans
}
