# =============================================================================
# ecosystem.R — Standard stats S3 Methods (vcov, confint, logLik, nobs,
#               df.residual, sigma, terms, formula, model.frame, model.matrix,
#               family, simulate) + emmeans, marginaleffects, DHARMa, and broom
#               Interoperability for autoGLM / autoglm / autoglmm Objects
# =============================================================================

#' @importFrom stats coef confint df.residual family fitted formula logLik
#'   model.frame model.matrix nobs predict residuals sigma simulate terms vcov
NULL

.onLoad <- function(libname, pkgname) {
  cls <- c("autoreg", "autoglm", "autogls", "autopgls", "autogee",
           "autopgee", "autoglmm", "autopglmm")
  options(marginaleffects_model_classes = unique(c(
    getOption("marginaleffects_model_classes"), cls
  )))
}

# Helper: extract named univariate coefficient vector (or column `response` if m > 1)
.aglm_coef_vec <- function(object, response = 1L, shrink = FALSE) {
  if (inherits(object, "autoglmm")) {
    return(object$coefficients)
  }
  B <- coef.autoreg(object, shrink = shrink)
  if (is.matrix(B) || inherits(B, "Matrix")) {
    B <- as.matrix(B)
    v <- as.numeric(B[, response])
    names(v) <- rownames(B)
    return(v)
  }
  B
}

#' @rdname coef.autoreg
#' @export
coef.autoglm <- function(object, shrink = FALSE, drop = TRUE, ...) {
  B <- coef.autoreg(object, shrink = shrink)
  if (isTRUE(drop) && object$m == 1L &&
      (is.matrix(B) || (inherits(B, "Matrix") && nrow(B) <= 5000L))) {
    v <- as.numeric(B[, 1L])
    names(v) <- rownames(B)
    return(v)
  }
  B
}

#' Variance-Covariance Matrix for Fitted autoGLM Models
#'
#' Extracts the parameter variance-covariance matrix on the model scale
#' (\code{"model"}, inverse Fisher / GLS information), cluster- or HC-robust
#' sandwich scale (\code{"sandwich"}), or strictly valid post-selection holdout
#' scale (\code{"holdout"}, when fitted via \code{\link{autoreg_holdout}}).
#' Unselected zeroed coefficients carry \code{0} variance unless
#' \code{active_only = TRUE}.
#'
#' @param object A fitted \code{"autoreg"} or \code{"autoglm"} object.
#' @param type Variance estimator: \code{"auto"} (defaults to \code{"holdout"}
#'   if a holdout covariance is attached, \code{"sandwich"} for GEE/PGEE, and
#'   \code{"model"} otherwise), \code{"model"}, \code{"sandwich"}, or
#'   \code{"holdout"}.
#' @param response Integer outcome column index for multichannel fits (default \code{1L}).
#' @param active_only Logical; return only active (selected + mandatory) rows/columns
#'   (default \code{FALSE}, padding inactive coefficients with 0 so dimensions
#'   match \code{coef(object)}).
#' @param ... Unused.
#' @return A symmetric named numeric matrix.
#' @example examples/vcov.autoreg.R
#' @export
vcov.autoreg <- function(object, type = c("auto", "model", "sandwich", "holdout"),
                            response = 1L, active_only = FALSE, ...) {
  type <- match.arg(type)
  if (type == "auto") {
    type <- if (!is.null(object$vcov_holdout)) "holdout"
      else if (isTRUE(object$is_gee)) "sandwich"
      else "model"
  }
  b_full <- .aglm_coef_vec(object, response = response)
  p_tot <- length(b_full)
  nm <- names(b_full)

  if (type == "holdout") {
    if (is.null(object$vcov_holdout)) {
      stop("No holdout covariance attached. Fit via autoreg_holdout() or use type = 'model' / 'sandwich'.",
           call. = FALSE)
    }
    V <- object$vcov_holdout
    if (active_only) {
      act <- which(object$group_id == 0L | object$group_id %in% object$support)
      return(V[act, act, drop = FALSE])
    }
    return(V)
  }

  # Fast cached model vcov from autoglm_fit() when ic == "none"
  if (type == "model" && !is.null(object$vcov_model) && response == 1L &&
      nrow(object$vcov_model) == p_tot) {
    V <- object$vcov_model
    dimnames(V) <- list(nm, nm)
    if (active_only) {
      act <- which(object$group_id == 0L | object$group_id %in% object$support)
      return(V[act, act, drop = FALSE])
    }
    return(V)
  }

  if (is.null(object$data)) {
    stop("Refit with keep_data = TRUE (default for p <= 2000) to compute vcov().", call. = FALSE)
  }

  d <- object$data
  gid <- object$group_id
  supp <- if (isTRUE(object$grouped) || object$m == 1L) object$support else object$support_by_response[[response]]
  act_cols <- which(gid == 0L | gid %in% supp)
  V_full <- matrix(0.0, p_tot, p_tot, dimnames = list(nm, nm))
  if (!length(act_cols)) return(if (active_only) V_full[0, 0, drop = FALSE] else V_full)

  Xa <- as.matrix(d$X_work[, act_cols, drop = FALSE])
  n <- nrow(Xa); k <- ncol(Xa)
  fspec <- object$fspec
  c_idx <- min(as.integer(response), ncol(d$Y_fit))
  wc <- d$wt[, min(c_idx, ncol(d$wt))]
  yc <- d$Y_fit[, c_idx]
  Ba <- b_full[act_cols]
  ec <- as.numeric(d$O_fit[, c_idx] + Xa %*% Ba)
  phi_c <- object$dispersion[min(c_idx, length(object$dispersion))]
  phi_vec <- if (!is.null(object$dispersion_vec)) object$dispersion_vec else rep(phi_c, n)

  if (fspec$id == 7L) {
    # Cox partial-likelihood observed Hessian
    ex <- wc * exp(pmax(-25, pmin(25, ec)) - max(pmax(-25, pmin(25, ec))))
    S0 <- cumsum(ex)
    tt <- d$Y_fit[, 1L]; st <- d$Y_fit[, 2L]
    rle_t <- rle(tt); ends <- cumsum(rle_t$lengths)
    S0 <- rep(S0[ends], rle_t$lengths)
    d_by_t <- tapply(wc * (st > 0.5), rep(seq_along(ends), rle_t$lengths), sum)
    h1 <- rep(rev(cumsum(rev(as.numeric(d_by_t) / pmax(1e-30, S0[ends])))), rle_t$lengths)
    w_irls <- pmax(1e-10, ex * h1)
    r_sc <- ifelse(st > 0.5, wc, 0) - ex * h1
  } else if (fspec$id %in% c(8L, 9L, 10L)) {
    # Exact Fisher weights via fast_glm_dense_cpp helper
    tmp <- fast_glm_dense_cpp(
      X = Xa, y = as.numeric(yc), O = as.numeric(d$O_fit[, c_idx]),
      wt = as.numeric(wc), phi_vec = as.numeric(phi_vec),
      fid = fspec$id, lid = fspec$link_id,
      theta = if (!is.null(object$theta)) object$theta[1L] else phi_c,
      start_beta = as.numeric(Ba), intercept_col = if (object$intercept) 0L else -1L,
      ridge = 0.0, firth_guard = FALSE, max_iter = 1L, tol = 1e-12,
      ncores = 1L, compute_vcov = TRUE
    )
    w_irls <- tmp$weights_irls
    r_sc <- tmp$score_obs
  } else {
    mu <- fspec$f$linkinv(ec)
    if (fspec$id == 2L) mu <- pmax(1e-8, pmin(1 - 1e-8, mu))
    if (fspec$id %in% c(1L, 3L, 4L, 5L, 11L)) mu <- pmax(1e-8, mu)
    dm <- fspec$f$mu.eta(ec)
    vm <- pmax(1e-12, fspec$f$variance(mu))
    w_irls <- wc * dm^2 / (phi_vec * vm)
    r_sc <- wc * (yc - mu) * dm / (phi_vec * vm)
  }

  H <- crossprod(Xa, Xa * w_irls)
  H_reg <- H + diag(1e-10 * pmax(1.0, diag(H)), k)
  bread <- tryCatch(chol2inv(chol(H_reg)), error = function(e) MASS::ginv(H_reg))

  if (type == "model") {
    V_act <- bread
  } else {
    cl <- d$cl_id
    K <- max(cl)
    U <- Xa * r_sc
    U_cl <- rowsum(U, cl, reorder = FALSE)
    scale_cl <- (K / max(1, K - 1)) * ((n - 1) / max(1, n - k))
    meat <- crossprod(U_cl) * scale_cl
    V_act <- bread %*% meat %*% bread
  }

  V_act <- 0.5 * (V_act + t(V_act))
  if (active_only) {
    dimnames(V_act) <- list(nm[act_cols], nm[act_cols])
    return(V_act)
  }
  V_full[act_cols, act_cols] <- V_act
  V_full
}

#' @export
confint.autoreg <- function(object, parm, level = 0.95,
                               type = c("auto", "model", "sandwich", "holdout"),
                               response = 1L, ...) {
  type <- match.arg(type)
  cf <- .aglm_coef_vec(object, response = response)
  V <- vcov.autoreg(object, type = type, response = response)
  pnames <- names(cf)
  if (missing(parm)) parm <- pnames
  else if (is.numeric(parm)) parm <- pnames[parm]
  a <- (1 - level) / 2
  use_t <- !object$fspec$known_phi && object$fspec$id %in% c(0L, 3L, 4L) && !isTRUE(object$is_gee)
  df_r <- df.residual.autoreg(object)
  crit <- if (use_t && is.finite(df_r) && df_r > 0) stats::qt(1 - a, df = df_r) else stats::qnorm(1 - a)
  se <- sqrt(pmax(0, diag(V)))[parm]
  est <- cf[parm]
  pct <- paste(format(100 * c(a, 1 - a), trim = TRUE, digits = 3), "%")
  ci <- cbind(est - crit * se, est + crit * se)
  colnames(ci) <- pct
  rownames(ci) <- parm
  ci
}

#' @export
nobs.autoreg <- function(object, ...) as.integer(object$n_obs)

#' @export
df.residual.autoreg <- function(object, ...) {
  p_act <- sum(object$group_id == 0L) + sum(object$group_sizes[object$support])
  max(0L, as.integer(object$n_obs) - as.integer(p_act))
}

#' @export
sigma.autoreg <- function(object, ...) sqrt(as.numeric(object$dispersion[1L]))

#' @export
family.autoreg <- function(object, ...) object$family

#' @export
formula.autoreg <- function(x, ...) {
  if (!is.null(x$formula)) return(x$formula)
  if (!is.null(x$terms_full)) return(stats::formula(x$terms_full))
  stop("Formula is available only for formula-fitted models.", call. = FALSE)
}

#' @export
terms.autoreg <- function(x, ...) {
  if (!is.null(x$terms_full)) return(x$terms_full)
  if (!is.null(x$terms)) return(x$terms)
  stop("Terms are available only for formula-fitted models.", call. = FALSE)
}

#' @export
model.frame.autoreg <- function(formula, ...) {
  if (!is.null(formula$model)) return(formula$model)
  stop("Model frame not stored (refit with formula interface on n <= 50,000).", call. = FALSE)
}

#' @export
model.matrix.autoreg <- function(object, ...) {
  if (!is.null(object$terms_full) && !is.null(object$model)) {
    return(stats::model.matrix(object$terms_full, object$model, contrasts.arg = object$contrasts))
  }
  if (!is.null(object$data$X_work)) return(as.matrix(object$data$X_work))
  stop("Design matrix not available (refit with keep_data = TRUE or formula interface).", call. = FALSE)
}

#' @export
logLik.autoreg <- function(object, ...) {
  fid <- object$fspec$id
  n <- as.integer(object$n_obs)
  p_act <- sum(object$group_id == 0L) + sum(object$group_sizes[object$support])
  extra_df <- if (!object$fspec$known_phi || fid %in% c(5L, 8L, 9L, 10L)) 1L else if (fid == 11L) 2L else 0L
  df_tot <- as.integer(p_act * (if (fid == 6L) max(1L, object$m - 1L) else object$m) + extra_df)

  ll <- NA_real_
  if (!is.null(object$data) && object$m == 1L) {
    d <- object$data
    y <- as.numeric(d$Y_fit[, 1L])
    mu <- as.numeric(object$fitted.values)
    if (length(mu) != length(y) && length(object$na_rows)) mu <- mu[-object$na_rows]
    wt <- as.numeric(d$wt[, 1L])
    phi <- object$dispersion[1L]
    phi_v <- if (!is.null(object$dispersion_vec)) object$dispersion_vec else rep(phi, length(y))
    if (fid == 0L) {
      ll <- sum(-0.5 * (log(2 * pi * phi_v / pmax(1e-12, wt)) + wt * (y - mu)^2 / phi_v))
    } else if (fid == 1L) {
      ll <- sum(wt * stats::dpois(round(y), lambda = pmax(1e-12, mu), log = TRUE))
    } else if (fid == 2L) {
      ll <- sum(stats::dbinom(round(y * wt), size = round(wt), prob = pmin(1 - 1e-12, pmax(1e-12, mu)), log = TRUE))
    } else if (fid == 3L) {
      sh <- wt / phi_v
      ll <- sum(stats::dgamma(pmax(1e-12, y), shape = sh, scale = pmax(1e-12, mu) / sh, log = TRUE))
    } else if (fid %in% c(5L, 8L, 9L, 10L, 11L)) {
      th <- if (!is.null(object$theta)) object$theta[1L] else phi
      ll <- exact_family_loglik_cpp(y, mu, wt, phi_v, fid, th, 1L)
    } else if (fid == 7L) {
      ll <- -0.5 * object$deviance
    }
  }
  if (!is.finite(ll)) {
    ll <- if (fid == 0L) {
      -0.5 * n * (log(2 * pi * max(1e-12, object$dispersion[1L])) + 1)
    } else {
      -0.5 * object$deviance
    }
  }
  structure(ll, nobs = n, df = df_tot, class = "logLik")
}

#' Simulate Parametric Responses from Fitted autoGLM Models (DHARMa-Compatible)
#'
#' Generates parametric draws from the fitted response distribution, enabling
#' direct residual diagnostics via \code{DHARMa::createDHARMa()} or
#' \code{DHARMa::simulateResiduals()}.
#'
#' @param object A fitted \code{"autoreg"} or \code{"autoglm"} object.
#' @param nsim Number of response vectors to simulate (default \code{1L}).
#' @param seed Optional random seed.
#' @param ... Unused.
#' @return A data frame of \code{nsim} simulated response columns.
#' @example examples/simulate.autoreg.R
#' @export
simulate.autoreg <- function(object, nsim = 1, seed = NULL, ...) {
  if (!is.null(seed)) {
    old_seed <- if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv) else NULL
    on.exit({
      if (is.null(old_seed)) rm(".Random.seed", envir = .GlobalEnv)
      else assign(".Random.seed", old_seed, envir = .GlobalEnv)
    }, add = TRUE)
    set.seed(seed)
  }
  mu <- as.numeric(object$fitted.values)
  n <- length(mu)
  fid <- object$fspec$id
  fname <- object$fspec$name
  phi <- object$dispersion[1L]
  phi_v <- if (!is.null(object$dispersion_vec)) object$dispersion_vec else rep(phi, n)
  wt <- if (!is.null(object$data)) as.numeric(object$data$wt[, 1L]) else rep(1.0, n)
  if (length(wt) != n) wt <- rep(1.0, n)
  zi_p <- if (!is.null(object$zi_prob)) as.numeric(object$zi_prob) else if (!is.null(object$pi0)) rep(object$pi0[1L], n) else NULL

  draw_one <- function() {
    y_sim <- if (fid == 0L) {
      stats::rnorm(n, mean = mu, sd = sqrt(pmax(1e-12, phi_v / pmax(1e-12, wt))))
    } else if (fid == 1L) {
      stats::rpois(n, lambda = pmax(1e-12, mu))
    } else if (fid == 2L) {
      stats::rbinom(n, size = pmax(1L, round(wt)), prob = pmin(1 - 1e-12, pmax(1e-12, mu))) / pmax(1L, round(wt))
    } else if (fid == 3L) {
      sh <- wt / pmax(1e-8, phi_v)
      stats::rgamma(n, shape = sh, scale = pmax(1e-12, mu) / sh)
    } else if (fid == 5L) {
      stats::rnbinom(n, mu = pmax(1e-12, mu), size = object$theta[1L])
    } else if (fid == 8L) {
      stats::rnbinom(n, mu = pmax(1e-12, mu), size = pmax(1e-6, mu / pmax(1e-6, phi_v)))
    } else if (fid == 9L) {
      a <- pmax(1e-4, mu * phi_v); b <- pmax(1e-4, (1 - mu) * phi_v)
      stats::rbeta(n, shape1 = a, shape2 = b)
    } else if (fid == 10L) {
      a <- pmax(1e-4, mu * phi_v); b <- pmax(1e-4, (1 - mu) * phi_v)
      p_draw <- stats::rbeta(n, shape1 = a, shape2 = b)
      mt <- pmax(1L, round(wt))
      stats::rbinom(n, size = mt, prob = p_draw) / mt
    } else if (fid == 11L) {
      p_tw <- object$theta[1L]
      lam <- pmax(1e-12, mu)^(2 - p_tw) / (phi_v * (2 - p_tw))
      al <- (2 - p_tw) / (p_tw - 1)
      sc <- phi_v * (p_tw - 1) * pmax(1e-12, mu)^(p_tw - 1)
      N_p <- stats::rpois(n, lambda = lam)
      ifelse(N_p > 0L, stats::rgamma(n, shape = pmax(1e-8, N_p * al), scale = sc), 0.0)
    } else {
      stats::rnorm(n, mean = mu, sd = sqrt(pmax(1e-12, phi_v)))
    }
    if (!is.null(zi_p) && fname %in% c("zip", "zinb")) {
      y_sim <- ifelse(stats::rbinom(n, 1L, pmin(1, pmax(0, zi_p))) == 1L, 0, y_sim)
    }
    if (identical(fname, "tobit") && !is.null(object$lod)) {
      y_sim <- pmax(y_sim, object$lod[1L])
    }
    y_sim
  }
  out <- as.data.frame(replicate(as.integer(nsim), draw_one(), simplify = FALSE))
  names(out) <- paste0("sim_", seq_len(as.integer(nsim)))
  out
}

# =============================================================================
# emmeans Delayed S3 Methods (Zero Hard Dependency — emmeans in Suggests)
# =============================================================================

#' @rawNamespace S3method(emmeans::recover_data, autoreg)
recover_data.autoreg <- function(object, ...) {
  if (is.null(object$terms)) {
    stop("emmeans requires a formula-fitted model (e.g. autoglm(y ~ ..., data = df)).", call. = FALSE)
  }
  fcall <- object$call
  if (!is.null(object$formula)) fcall$formula <- object$formula
  trms <- stats::delete.response(terms.autoreg(object))
  emmeans::recover_data(fcall, trms, object$na.action, frame = object$model, ...)
}

#' @rawNamespace S3method(emmeans::emm_basis, autoreg)
emm_basis.autoreg <- function(object, trms, xlev, grid,
                                 vcov. = NULL, response = 1L, ...) {
  m_frame <- stats::model.frame(trms, grid, na.action = stats::na.pass, xlev = xlev)
  X <- stats::model.matrix(trms, m_frame, contrasts.arg = object$contrasts)
  bhat <- .aglm_coef_vec(object, response = response)

  # Align X columns strictly with bhat names (handles intercept / order differences safely)
  if (!identical(colnames(X), names(bhat))) {
    b_aligned <- stats::setNames(numeric(ncol(X)), colnames(X))
    common <- intersect(colnames(X), names(bhat))
    b_aligned[common] <- bhat[common]
    bhat <- b_aligned
  }

  V <- if (is.null(vcov.)) {
    vcov.autoreg(object, response = response)
  } else if (is.function(vcov.)) {
    vcov.(object)
  } else {
    as.matrix(vcov.)
  }
  if (!identical(colnames(V), names(bhat))) {
    V_aligned <- matrix(0.0, length(bhat), length(bhat), dimnames = list(names(bhat), names(bhat)))
    common <- intersect(names(bhat), colnames(V))
    V_aligned[common, common] <- V[common, common]
    V <- V_aligned
  }

  # Transparent post-selection note when in-sample selection occurred without holdout vcov
  if (!identical(object$ic, "none") && is.null(object$vcov_holdout) && is.null(vcov.)) {
    if (!isTRUE(getOption("autoGLM.quiet_post_selection", FALSE))) {
      message("Note: emmeans SEs use the active selected support. For finite-sample valid post-selection CIs, fit via autoreg_holdout() or force inferential terms via `always`.")
    }
  }

  nbasis <- matrix(NA_real_, nrow = 1L, ncol = 1L)
  use_t <- !object$fspec$known_phi && object$fspec$id %in% c(0L, 3L, 4L) && !isTRUE(object$is_gee)
  df_val <- if (use_t) df.residual.autoreg(object) else Inf
  dfargs <- list(df = df_val)
  dffun <- function(k, dfargs) dfargs$df

  misc <- emmeans::.std.link.labels(object$family, list())
  list(X = X, bhat = bhat, nbasis = nbasis, V = V, dffun = dffun, dfargs = dfargs, misc = misc)
}

# =============================================================================
# marginaleffects Delayed S3 Methods (Zero Hard Dependency — in Suggests)
# =============================================================================

#' @rawNamespace S3method(marginaleffects::get_coef, autoreg)
get_coef.autoreg <- function(model, ...) {
  .aglm_coef_vec(model, response = 1L)
}

#' @rawNamespace S3method(marginaleffects::set_coef, autoreg)
set_coef.autoreg <- function(model, coefs, ...) {
  out <- model
  if (is.matrix(out$coefficients) || inherits(out$coefficients, "Matrix")) {
    B <- as.matrix(out$coefficients)
    common <- intersect(rownames(B), names(coefs))
    B[common, 1L] <- coefs[common]
    out$coefficients <- B
  } else {
    common <- intersect(names(out$coefficients), names(coefs))
    out$coefficients[common] <- coefs[common]
  }
  out
}

#' @rawNamespace S3method(marginaleffects::get_vcov, autoreg)
get_vcov.autoreg <- function(model, vcov = NULL, ...) {
  if (is.null(vcov) || isTRUE(vcov)) {
    return(vcov.autoreg(model, type = "auto"))
  }
  if (is.character(vcov) && length(vcov) == 1L) {
    if (vcov %in% c("auto", "model", "sandwich", "holdout")) {
      return(vcov.autoreg(model, type = vcov))
    }
    if (tolower(vcov) %in% c("hc", "hc0", "hc1", "hc2", "hc3", "robust")) {
      return(vcov.autoreg(model, type = "sandwich"))
    }
  }
  if (is.matrix(vcov)) return(vcov)
  if (is.function(vcov)) return(vcov(model))
  vcov.autoreg(model, type = "auto")
}

#' @rawNamespace S3method(marginaleffects::get_predict, autoreg)
get_predict.autoreg <- function(model, newdata, type = "response", ...) {
  if (is.null(type) || identical(type, "invlink(link)")) type <- "response"
  p_val <- stats::predict(model, newdata = newdata, type = type, ...)
  if (is.matrix(p_val)) p_val <- as.numeric(p_val[, 1L])
  data.frame(
    rowid = seq_len(nrow(newdata)),
    estimate = as.numeric(p_val),
    stringsAsFactors = FALSE
  )
}

#' @rawNamespace S3method(insight::get_data, autoreg)
get_data.autoreg <- function(x, ...) {
  if (!is.null(x$model)) return(x$model)
  NULL
}

# =============================================================================
# effects Package Delayed S3 Methods (effSources & Effect -> allEffects / plot)
# =============================================================================

.aglm_effects_family <- function(mod) {
  fam <- mod$family
  fspec <- mod$fspec
  ext_tag <- if (!is.null(fam) && !is.function(fam)) attr(fam, "aglm_ext") else NULL
  lnk <- if (!is.null(fam) && !is.null(fam$link)) as.character(fam$link[1L]) else "identity"
  if (!is.null(fspec)) {
    fid <- fspec$id
    if (fid %in% c(0L, 1L, 2L, 3L, 4L) && is.null(ext_tag) &&
        inherits(fam, "family") && !is.null(fam$variance) &&
        length(formals(fam$variance)) <= 1L) {
      return(fam)
    }
    if (fid %in% c(5L, 8L, 11L) || identical(ext_tag, "zip") || identical(ext_tag, "zinb")) {
      if (lnk %in% c("log", "identity", "sqrt")) return(stats::quasipoisson(link = lnk))
      return(stats::gaussian(link = lnk))
    }
    if (fid %in% c(9L, 10L)) {
      if (lnk %in% c("logit", "probit", "cloglog", "cauchit")) return(stats::quasibinomial(link = lnk))
      return(stats::gaussian(link = "identity"))
    }
    if (fid == 7L) return(stats::quasipoisson(link = "log"))
  }
  if (inherits(fam, "family") && !is.null(fam$variance) && length(formals(fam$variance)) <= 1L) {
    return(fam)
  }
  if (lnk %in% c("logit", "probit", "cloglog")) return(stats::quasibinomial(link = lnk))
  if (lnk == "log") return(stats::quasipoisson(link = "log"))
  stats::gaussian(link = "identity")
}

.aglm_effects_sources <- function(mod, type = "auto", response = 1L) {
  if (is.null(mod$terms_full) && is.null(mod$terms)) {
    stop("effects::Effect() / allEffects() requires a formula-fitted autoGLM model.", call. = FALSE)
  }
  if (!identical(mod$ic, "none") && is.null(mod$vcov_holdout) &&
      !isTRUE(getOption("autoGLM.quiet_post_selection", FALSE))) {
    warning("Effect bands are computed on an in-sample selected model; use refit_holdout(fit, data_val) for valid post-selection coverage.",
            call. = FALSE)
  }
  f_fix <- if (!is.null(mod$fixed_formula)) mod$fixed_formula else formula.autoreg(mod)
  df_mod <- model.frame.autoreg(mod)
  fam_eff <- .aglm_effects_family(mod)
  cf <- .aglm_coef_vec(mod, response = response)
  V <- as.matrix(if (inherits(mod, "autoglmm")) stats::vcov(mod) else vcov.autoreg(mod, type = type, response = response))

  # Ensure dummy response is always in-domain for non-standard/extended families or matrix/Surv LHS
  f_eff <- f_fix
  df_eff <- df_mod
  fspec_id <- if (!is.null(mod$fspec)) mod$fspec$id else 0L
  ext_tag <- if (!is.null(mod$family) && !is.function(mod$family)) attr(mod$family, "aglm_ext") else NULL
  lhs_val <- if (ncol(df_mod) >= 1L) df_mod[[1L]] else NULL
  need_dummy <- is.null(lhs_val) || is.matrix(lhs_val) || inherits(lhs_val, "Matrix") ||
    inherits(lhs_val, "Surv") || is.factor(lhs_val) ||
    fspec_id %in% c(5L, 6L, 7L, 8L, 9L, 10L, 11L) || !is.null(ext_tag)
  if (need_dummy) {
    df_eff$.aglm_eff_y <- if (fam_eff$family == "binomial") rep(c(0, 1), length.out = nrow(df_eff)) else if (fam_eff$family == "quasibinomial") rep(0.5, nrow(df_eff)) else rep(1.0, nrow(df_eff))
    f_eff <- stats::update(f_fix, .aglm_eff_y ~ .)
  }
  cl <- call("glm", formula = f_eff, data = df_eff, family = fam_eff)
  if (!is.null(mod$contrasts)) cl$contrasts <- mod$contrasts
  list(
    formula = f_eff,
    call = cl,
    family = fam_eff,
    coefficients = cf,
    vcov = V
  )
}

#' @rawNamespace S3method(effects::effSources, autoreg)
effSources.autoreg <- function(mod) {
  .aglm_effects_sources(mod)
}

#' @rawNamespace S3method(effects::Effect, autoreg)
Effect.autoreg <- function(focal.predictors, mod, vcov_type = "auto", response = 1L, ...) {
  src <- .aglm_effects_sources(mod, type = vcov_type, response = response)
  effects::Effect.default(focal.predictors, mod, ..., sources = src)
}

# =============================================================================
# broom / generics Delayed S3 Methods (tidy & glance)
# =============================================================================

#' @rawNamespace S3method(generics::tidy, autoreg)
tidy.autoreg <- function(x, conf.int = FALSE, conf.level = 0.95,
                            vcov_type = "auto", response = 1L, ...) {
  cf <- .aglm_coef_vec(x, response = response)
  V <- tryCatch(vcov.autoreg(x, type = vcov_type, response = response),
                error = function(e) matrix(NA_real_, length(cf), length(cf)))
  se <- sqrt(pmax(0, diag(V)))
  stat <- ifelse(is.finite(se) & se > 0, cf / se, NA_real_)
  use_t <- !x$fspec$known_phi && x$fspec$id %in% c(0L, 3L, 4L) && !isTRUE(x$is_gee)
  df_r <- df.residual.autoreg(x)
  pv <- ifelse(is.finite(stat),
               if (use_t && df_r > 0) 2 * stats::pt(-abs(stat), df = df_r) else 2 * stats::pnorm(-abs(stat)),
               NA_real_)
  out <- data.frame(
    term = names(cf),
    estimate = unname(cf),
    std.error = unname(se),
    statistic = unname(stat),
    p.value = unname(pv),
    selected = (cf != 0),
    stringsAsFactors = FALSE
  )
  if (isTRUE(conf.int)) {
    ci <- confint.autoreg(x, level = conf.level, type = vcov_type, response = response)
    out$conf.low <- ci[, 1L]
    out$conf.high <- ci[, 2L]
  }
  out
}

#' @rawNamespace S3method(generics::glance, autoreg)
glance.autoreg <- function(x, ...) {
  ll <- logLik.autoreg(x)
  data.frame(
    nobs = nobs.autoreg(x),
    df = attr(ll, "df"),
    df.residual = df.residual.autoreg(x),
    logLik = as.numeric(ll),
    deviance = x$deviance,
    AIC = stats::AIC(ll),
    BIC = stats::BIC(ll),
    selected_groups = length(x$support),
    total_groups = x$G,
    ic = x$ic,
    stringsAsFactors = FALSE
  )
}

#' Refit a Selected Model on Independent Holdout Data for Valid Post-Selection Inference
#'
#' Refits the selected active support of a discovery \code{"autoGLM"} /
#' \code{"autoglm"} model on an independent validation dataset \code{data_val}
#' without re-running selection. The returned object carries exact finite-sample
#' valid post-selection coefficients and \code{vcov_holdout}, enabling valid
#' contrasts via \code{emmeans::emmeans()} and valid marginal effects via
#' \code{marginaleffects::avg_slopes()} / \code{avg_comparisons()}.
#'
#' @param fit A fitted formula-based \code{"autoGLM"} / \code{"autoglm"} object
#'   trained on discovery data.
#' @param data_val Data frame of independent validation observations.
#' @param vcov_type Covariance type for the held-out refit: \code{"model"}
#'   (default) or \code{"sandwich"}.
#' @param ... Additional arguments forwarded to \code{\link{autoglm}}.
#' @return A fitted \code{c("autoglm", "autoreg")} object with
#'   \code{vcov_holdout} populated for exact post-selection inference.
#' @example examples/refit_holdout.R
#' @export
refit_holdout <- function(fit, data_val, vcov_type = c("model", "sandwich"), ...) {
  vcov_type <- match.arg(vcov_type)
  if (is.null(fit$terms_full)) {
    stop("refit_holdout() requires a formula-fitted model.", call. = FALSE)
  }
  resp_expr <- deparse(fit$formula[[2L]])
  # Collect active terms: compulsory non-intercept terms + selected groups
  tt_orig <- fit$terms_full
  t_labs <- attr(tt_orig, "term.labels")
  act_terms <- character(0)
  if (!is.null(fit$assign) && length(t_labs)) {
    a_no_int <- fit$assign[fit$assign > 0L]
    gid_no_int <- if (fit$intercept) fit$group_id[-1L] else fit$group_id
    act_cols <- which(gid_no_int == 0L | gid_no_int %in% fit$support)
    act_terms <- unique(t_labs[a_no_int[act_cols]])
  }
  rhs <- if (length(act_terms) > 0L) paste(act_terms, collapse = " + ") else "1"
  if (!fit$intercept) rhs <- paste0("0 + ", rhs)
  if (inherits(fit, "autoglmm") && !is.null(fit$re_formula_rhs) && nzchar(fit$re_formula_rhs)) {
    f_refit <- stats::as.formula(paste(resp_expr, "~", rhs, "+", fit$re_formula_rhs), env = environment(fit$formula))
    hfit <- autoglmm(f_refit, data = data_val, family = fit$family, ic = "none",
                     hierarchy = FALSE, reml = fit$reml, ...)
    hfit$vcov_holdout <- stats::vcov(hfit)
    hfit$discovery_selected <- fit$selected
    hfit$discovery_call <- fit$call
    return(hfit)
  }
  f_refit <- stats::as.formula(paste(resp_expr, "~", rhs), env = environment(fit$formula))
  hfit <- autoglm(f_refit, data = data_val, family = fit$family, ic = "none",
                  hierarchy = FALSE, ...)
  V_h <- vcov.autoreg(hfit, type = vcov_type)
  hfit$vcov_holdout <- V_h
  hfit$discovery_selected <- fit$selected
  hfit$discovery_call <- fit$call
  hfit
}
