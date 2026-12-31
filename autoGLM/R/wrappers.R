# =============================================================================
# wrappers.R — Fast Direct GLM Engine (autoglm_fit) + Discoverable Dual-Dispatch
#              Wrappers (autoglm, autogls, autopgls, autogee, autopgee,
#              autoglm_many) Supporting Both Formula & Zero-Overhead Matrix APIs
# =============================================================================

# Profile dispersion / precision / Tweedie power parameter using C++17 OpenMP exact LL
.profile_family_nuisance <- function(y, mu, wt, fspec, phi_cur, theta_cur, ncores = 1L) {
  fid <- fspec$id
  n <- length(y)
  if (fid == 5L && isTRUE(fspec$auto_theta)) {
    fobj_nb2 <- function(lt) {
      -exact_family_loglik_cpp(y, mu, wt, rep(1.0, n), 5L, exp(lt), ncores)
    }
    opt <- tryCatch(stats::optimize(fobj_nb2, c(-6, 10), tol = 1e-4),
                    error = function(e) list(minimum = log(theta_cur)))
    return(list(phi = phi_cur, theta = exp(opt$minimum)))
  }
  if (fid == 8L && isTRUE(fspec$auto_phi)) {
    fobj_nb1 <- function(la) {
      -exact_family_loglik_cpp(y, mu, wt, rep(exp(la), n), 8L, exp(la), ncores)
    }
    opt <- tryCatch(stats::optimize(fobj_nb1, c(-6, 8), tol = 1e-4),
                    error = function(e) list(minimum = log(phi_cur)))
    ph <- exp(opt$minimum)
    return(list(phi = ph, theta = ph))
  }
  if (fid %in% c(9L, 10L) && isTRUE(fspec$auto_phi)) {
    fobj_prec <- function(lp) {
      -exact_family_loglik_cpp(y, mu, wt, rep(exp(lp), n), fid, exp(lp), ncores)
    }
    opt <- tryCatch(stats::optimize(fobj_prec, c(-4, 10), tol = 1e-4),
                    error = function(e) list(minimum = log(phi_cur)))
    ph <- exp(opt$minimum)
    return(list(phi = ph, theta = ph))
  }
  if (fid == 11L && (isTRUE(fspec$auto_theta) || isTRUE(fspec$auto_phi))) {
    # Profile Tweedie (p, phi) via exact Dunn-Smyth series log-likelihood
    eval_tweedie <- function(p_val) {
      # Fast closed-form Pearson/deviance initial phi given p_val
      m_safe <- pmax(1e-10, mu)
      yp <- pmax(0, y)
      t1 <- ifelse(yp > 0, yp^(2 - p_val) / ((1 - p_val) * (2 - p_val)), 0)
      t2 <- ifelse(yp > 0, yp * m_safe^(1 - p_val) / (1 - p_val), 0)
      t3 <- m_safe^(2 - p_val) / (2 - p_val)
      phi_init <- max(1e-4, mean(2 * wt * pmax(0, t1 - t2 + t3)))
      if (isTRUE(fspec$auto_phi)) {
        f_phi <- function(lph) {
          -exact_family_loglik_cpp(y, m_safe, wt, rep(exp(lph), n), 11L, p_val, ncores)
        }
        lo <- max(-8, log(phi_init) - 3)
        hi <- min(8, log(phi_init) + 3)
        opt_ph <- tryCatch(stats::optimize(f_phi, c(lo, hi), tol = 1e-3),
                           error = function(e) list(minimum = log(phi_init), objective = 1e30))
        list(nll = opt_ph$objective, phi = exp(opt_ph$minimum))
      } else {
        list(nll = -exact_family_loglik_cpp(y, m_safe, wt, rep(phi_cur, n), 11L, p_val, ncores),
             phi = phi_cur)
      }
    }
    if (isTRUE(fspec$auto_theta)) {
      # Coarse 9-point grid + local Brent refinement on p in (1.05, 1.95)
      p_grid <- seq(1.10, 1.90, by = 0.10)
      vals <- vapply(p_grid, function(pv) eval_tweedie(pv)$nll, 0.0)
      best_i <- which.min(vals)
      lo_p <- max(1.03, p_grid[best_i] - 0.12)
      hi_p <- min(1.97, p_grid[best_i] + 0.12)
      opt_p <- tryCatch(stats::optimize(function(pv) eval_tweedie(pv)$nll, c(lo_p, hi_p), tol = 2e-3),
                        error = function(e) list(minimum = p_grid[best_i]))
      res_best <- eval_tweedie(opt_p$minimum)
      return(list(phi = res_best$phi, theta = opt_p$minimum))
    } else {
      res_best <- eval_tweedie(theta_cur)
      return(list(phi = res_best$phi, theta = theta_cur))
    }
  }
  list(phi = phi_cur, theta = theta_cur)
}

# Fit covariate-dependent log-dispersion submodel: log(phi_i) = Z_disp %*% gamma_d
.fit_disp_submodel <- function(y, mu, wt, Z_disp, fspec, theta, ncores = 1L) {
  n <- length(y)
  Zd <- as.matrix(Z_disp)
  storage.mode(Zd) <- "double"
  if (is.null(colnames(Zd))) colnames(Zd) <- paste0("disp", seq_len(ncol(Zd)))
  int_c <- if (ncol(Zd) >= 1L && all(abs(Zd[, 1L] - 1.0) < 1e-12)) 0L else -1L
  fid <- fspec$id

  if (fid %in% c(0L, 3L, 4L, 11L)) {
    # Exact Gamma-log GLM on unit deviances d_i ~ Gamma(mean = phi_i, shape = 1/2)
    d_i <- pmax(1e-8, as.numeric(fspec$f$dev.resids(y, mu, rep(1.0, n))))
    fit_d <- fast_glm_dense_cpp(
      X = Zd, y = d_i, O = rep(0.0, n), wt = as.numeric(wt), phi_vec = rep(2.0, n),
      fid = 3L, lid = 1L, theta = 1.0, start_beta = numeric(0),
      intercept_col = int_c, ridge = 1e-4, firth_guard = FALSE,
      max_iter = 25L, tol = 1e-7, ncores = ncores, compute_vcov = FALSE
    )
    return(list(
      coefficients = stats::setNames(as.numeric(fit_d$coefficients), colnames(Zd)),
      phi_vec = pmax(1e-6, as.numeric(fit_d$fitted))
    ))
  }
  if (fid %in% c(8L, 9L, 10L)) {
    # Quasi-Newton BFGS on exact C++17 log-likelihood wrt gamma_d (log phi_i = Zd %*% gamma_d)
    p_d <- ncol(Zd)
    g0 <- numeric(p_d)
    if (int_c == 0L) g0[1L] <- log(max(0.5, fspec$phi_init))
    obj_fn <- function(g) {
      lp <- pmax(-8, pmin(10, as.numeric(Zd %*% g)))
      -exact_family_loglik_cpp(y, mu, wt, exp(lp), fid, theta, ncores) + 1e-4 * sum(g[-1L]^2)
    }
    opt <- stats::optim(g0, obj_fn, method = "BFGS", control = list(maxit = 40L, reltol = 1e-6))
    lp <- pmax(-8, pmin(10, as.numeric(Zd %*% opt$par)))
    return(list(
      coefficients = stats::setNames(as.numeric(opt$par), colnames(Zd)),
      phi_vec = exp(lp)
    ))
  }
  # NB2: Gamma-log approximation on squared Pearson excess for size theta_i = 1 / alpha_i
  r2 <- pmax(1e-8, ((y - mu)^2 - mu) / pmax(1e-6, mu^2))
  fit_d <- fast_glm_dense_cpp(
    X = Zd, y = r2, O = rep(0.0, n), wt = as.numeric(wt), phi_vec = rep(2.0, n),
    fid = 3L, lid = 1L, theta = 1.0, start_beta = numeric(0),
    intercept_col = int_c, ridge = 1e-3, firth_guard = FALSE,
    max_iter = 20L, tol = 1e-6, ncores = ncores, compute_vcov = FALSE
  )
  list(
    coefficients = stats::setNames(as.numeric(fit_d$coefficients), colnames(Zd)),
    phi_vec = pmax(1e-4, as.numeric(fit_d$fitted))
  )
}

#' Ultra-Fast Compiled C++17 OpenMP GLM Engine (Zero Formula Overhead)
#'
#' Direct matrix/sparse GLM solver analogous to \code{stats::glm.fit()} and
#' \code{fastglm::fastglmPure()}, bypassing R formula parsing completely. Uses
#' cache-blocked OpenMP upper-triangle \eqn{X^\top W X} assembly, fused
#' single-pass link/weight/deviance evaluation, equilibrated LAPACK Cholesky
#' (\code{dpotrf}) with pivoted \eqn{LDL^\top} fallback, Marschner (2011)
#' step-halving, optional internal predictor scaling/centering, and optional
#' Firth/Jeffreys separation protection.
#'
#' @param X Design matrix (\code{n x p}, dense numeric \code{matrix} or sparse
#'   \code{Matrix::dgCMatrix}). Should include an intercept column if desired
#'   unless \code{add_intercept = TRUE}.
#' @param y Numeric response vector of length \code{n}.
#' @param family Any base-R GLM family or \pkg{autoGLM} family
#'   (\code{nbinom2()}, \code{nbinom1()}, \code{beta_family()},
#'   \code{betabinomial()}, \code{tweedie()}).
#' @param weights Optional nonnegative observation weights (trial counts for
#'   binomial/beta-binomial proportions).
#' @param offset Optional numeric offset on the link scale.
#' @param add_intercept Logical; prepend an intercept column of ones to \code{X}
#'   (default \code{FALSE}, matching \code{glm.fit} and \code{fastglm}).
#' @param scale_X Logical; internally centre and scale non-constant columns of
#'   \code{X} for numerical conditioning and back-transform coefficients and
#'   covariance identically to the original scale (default \code{FALSE}).
#' @param separation_guard Separation safeguard: \code{"none"} (pure MLE,
#'   default), \code{"auto"} (activates mild Jeffreys/Firth-scale ridge only
#'   if complete separation is detected), or \code{"firth"} (always applies
#'   mild Jeffreys-scale stabilisation).
#' @param ridge Optional nonnegative \eqn{L_2} ridge penalty on non-intercept
#'   slopes (default \code{0}).
#' @param disp_X Optional dispersion design matrix for covariate-dependent
#'   dispersion \eqn{\log \phi_i = Z_i^\top \gamma_d}.
#' @param start Optional starting coefficient vector.
#' @param max_iter Maximum IRLS iterations (default \code{25L}).
#' @param tol Relative deviance and Fisher-decrement convergence tolerance
#'   (default \code{1e-8}).
#' @param ncores Number of OpenMP threads (defaults to \code{.check_ncores(NULL)}).
#' @param compute_vcov Logical; compute exact inverse Fisher covariance matrix
#'   (default \code{TRUE}; set \code{FALSE} for maximum raw speed when only
#'   coefficients are needed).
#' @return A lean list with \code{coefficients}, \code{eta},
#'   \code{fitted.values}, \code{deviance}, \code{dispersion}, \code{theta},
#'   \code{rank}, \code{iter}, \code{converged}, \code{separation},
#'   \code{vcov}, \code{weights_irls}, \code{score_obs}, and \code{elapsed}.
#' @example examples/autoglm_fit.R
#' @export
autoglm_fit <- function(X, y, family = stats::gaussian(),
                        weights = NULL, offset = NULL,
                        add_intercept = FALSE,
                        scale_X = FALSE,
                        separation_guard = c("none", "auto", "firth"),
                        ridge = 0.0, disp_X = NULL,
                        start = NULL, max_iter = 25L, tol = 1e-8,
                        ncores = NULL, compute_vcov = TRUE) {
  t0 <- proc.time()[3L]
  separation_guard <- match.arg(separation_guard)
  ncores <- .check_ncores(ncores)
  fspec <- .parse_family(family)
  if (fspec$id %in% c(6L, 7L)) {
    stop("For multinomial() or cox(), use autoglm() or autoreg().", call. = FALSE)
  }

  is_sp <- inherits(X, "sparseMatrix")
  if (is_sp) {
    if (!inherits(X, "dgCMatrix")) X <- methods::as(X, "dgCMatrix")
  } else {
    if (!is.matrix(X)) X <- as.matrix(X)
    if (storage.mode(X) != "double") storage.mode(X) <- "double"
  }
  n <- nrow(X)
  y <- as.numeric(y)
  if (length(y) != n) stop("nrow(X) and length(y) must match.", call. = FALSE)

  if (isTRUE(add_intercept)) {
    if (is_sp) {
      X <- cbind(Matrix::Matrix(1.0, n, 1L, sparse = TRUE), X)
      colnames(X)[1L] <- "(Intercept)"
    } else {
      X <- cbind(`(Intercept)` = 1.0, X)
    }
  }
  p <- ncol(X)
  cnames <- colnames(X)
  if (is.null(cnames)) cnames <- paste0("x", seq_len(p))

  # Detect intercept column (0-based for C++, -1 if none)
  int_col <- -1L
  if (p > 0L) {
    if (identical(cnames[1L], "(Intercept)")) {
      int_col <- 0L
    } else if (!is_sp && all(X[, 1L] == 1.0)) {
      int_col <- 0L
    }
  }

  # Optional internal scaling/centering (dense only, with exact back-transformation)
  did_scale <- FALSE
  col_mu <- numeric(p)
  col_sd <- rep(1.0, p)
  X_use <- X
  if (isTRUE(scale_X) && !is_sp && p > 1L) {
    cm <- colMeans(X)
    cs <- apply(X, 2L, stats::sd)
    scale_idx <- which(seq_len(p) != (int_col + 1L) & is.finite(cs) & cs > 1e-12)
    if (length(scale_idx) > 0L) {
      X_use <- X
      for (j in scale_idx) {
        X_use[, j] <- (X[, j] - cm[j]) / cs[j]
        col_mu[j] <- cm[j]
        col_sd[j] <- cs[j]
      }
      did_scale <- TRUE
    }
  }

  wt_v <- if (is.null(weights)) rep(1.0, n) else rep_len(as.numeric(weights), n)
  off_v <- if (is.null(offset)) rep(0.0, n) else rep_len(as.numeric(offset), n)
  start_v <- if (is.null(start)) numeric(0) else as.numeric(start)
  if (did_scale && length(start_v) == p) {
    # Map start onto scaled coordinates
    s_new <- start_v * col_sd
    if (int_col >= 0L) s_new[int_col + 1L] <- start_v[int_col + 1L] + sum(start_v[- (int_col + 1L)] * col_mu[- (int_col + 1L)])
    start_v <- s_new
  }

  firth_flag <- (separation_guard != "none")
  eff_ridge <- if (separation_guard == "firth") max(as.numeric(ridge), 0.05) else as.numeric(ridge)

  phi_cur <- if (fspec$id %in% c(8L, 9L, 10L, 11L)) fspec$phi_init else 1.0
  theta_cur <- fspec$theta
  phi_vec <- rep(phi_cur, n)
  disp_coef <- NULL

  need_outer <- (!is.null(disp_X)) ||
    (fspec$id == 5L && isTRUE(fspec$auto_theta)) ||
    (fspec$id %in% c(8L, 9L, 10L) && isTRUE(fspec$auto_phi)) ||
    (fspec$id == 11L && (isTRUE(fspec$auto_theta) || isTRUE(fspec$auto_phi)))
  n_outer <- if (need_outer) 6L else 1L

  raw <- NULL
  for (out_it in seq_len(n_outer)) {
    if (is_sp) {
      raw <- fast_glm_sparse_cpp(
        sp_p = X_use@p, sp_i = X_use@i, sp_x = X_use@x,
        n = n, p = p, y = y, O = off_v, wt = wt_v, phi_vec = phi_vec,
        fid = fspec$id, lid = fspec$link_id, theta = theta_cur,
        start_beta = start_v, intercept_col = int_col, ridge = eff_ridge,
        firth_guard = firth_flag, max_iter = as.integer(max_iter),
        tol = as.numeric(tol), ncores = ncores,
        compute_vcov = isTRUE(compute_vcov) && (out_it == n_outer || !need_outer)
      )
    } else {
      raw <- fast_glm_dense_cpp(
        X = X_use, y = y, O = off_v, wt = wt_v, phi_vec = phi_vec,
        fid = fspec$id, lid = fspec$link_id, theta = theta_cur,
        start_beta = start_v, intercept_col = int_col, ridge = eff_ridge,
        firth_guard = firth_flag, max_iter = as.integer(max_iter),
        tol = as.numeric(tol), ncores = ncores,
        compute_vcov = isTRUE(compute_vcov) && (out_it == n_outer || !need_outer)
      )
    }
    if (!need_outer) break
    start_v <- raw$coefficients
    if (!is.null(disp_X)) {
      dfit <- .fit_disp_submodel(y, raw$fitted, wt_v, disp_X, fspec, theta_cur, ncores)
      disp_coef <- dfit$coefficients
      rel_d <- max(abs(log(pmax(1e-8, dfit$phi_vec) / pmax(1e-8, phi_vec))))
      phi_vec <- dfit$phi_vec
      phi_cur <- mean(phi_vec)
      if (out_it >= 2L && rel_d < 1e-3) {
        if (isTRUE(compute_vcov)) {
          # One final vcov pass at converged dispersion
          raw <- if (is_sp) {
            fast_glm_sparse_cpp(X_use@p, X_use@i, X_use@x, n, p, y, off_v, wt_v, phi_vec,
                                fspec$id, fspec$link_id, theta_cur, start_v, int_col,
                                eff_ridge, firth_flag, 5L, tol, ncores, TRUE)
          } else {
            fast_glm_dense_cpp(X_use, y, off_v, wt_v, phi_vec, fspec$id, fspec$link_id,
                               theta_cur, start_v, int_col, eff_ridge, firth_flag,
                               5L, tol, ncores, TRUE)
          }
        }
        break
      }
    } else {
      nuis <- .profile_family_nuisance(y, raw$fitted, wt_v, fspec, phi_cur, theta_cur, ncores)
      rel_n <- max(abs(log(nuis$phi / max(1e-12, phi_cur))),
                   abs(log(nuis$theta / max(1e-12, theta_cur))))
      phi_cur <- nuis$phi
      theta_cur <- nuis$theta
      phi_vec <- rep(phi_cur, n)
      if (out_it >= 2L && rel_n < 1e-3) {
        if (isTRUE(compute_vcov)) {
          raw <- if (is_sp) {
            fast_glm_sparse_cpp(X_use@p, X_use@i, X_use@x, n, p, y, off_v, wt_v, phi_vec,
                                fspec$id, fspec$link_id, theta_cur, start_v, int_col,
                                eff_ridge, firth_flag, 5L, tol, ncores, TRUE)
          } else {
            fast_glm_dense_cpp(X_use, y, off_v, wt_v, phi_vec, fspec$id, fspec$link_id,
                               theta_cur, start_v, int_col, eff_ridge, firth_flag,
                               5L, tol, ncores, TRUE)
          }
        }
        break
      }
    }
  }

  # Estimate standard GLM dispersion phi for Gaussian / Gamma / IG / quasi
  df_res <- max(1L, sum(wt_v > 0) - raw$rank)
  if (is.null(disp_X) && !fspec$known_phi && !(fspec$id %in% c(8L, 9L, 10L, 11L))) {
    if (fspec$id == 0L && fspec$link_id == 0L) {
      phi_cur <- max(1e-12, raw$deviance / df_res)
    } else {
      vm <- pmax(1e-12, fspec$f$variance(raw$fitted))
      phi_cur <- sum(wt_v * (y - raw$fitted)^2 / vm) / df_res
      if (fspec$quasi) phi_cur <- max(1e-8, phi_cur)
    }
    if (isTRUE(compute_vcov) && length(raw$vcov) > 0L) {
      raw$vcov <- raw$vcov * phi_cur
    }
  }

  # Back-transform coefficients & vcov if internal scaling was used
  beta <- as.numeric(raw$coefficients)
  V <- raw$vcov
  if (did_scale) {
    # Transformation matrix T such that beta_orig = T %*% beta_scaled
    # beta_orig[j] = beta_scaled[j] / col_sd[j] for j != int_col+1
    # beta_orig[int] = beta_scaled[int] - sum_{j != int} (col_mu[j] / col_sd[j]) * beta_scaled[j]
    Tmat <- diag(1.0 / col_sd, p, p)
    if (int_col >= 0L) {
      ic1 <- int_col + 1L
      Tmat[ic1, ] <- -col_mu / col_sd
      Tmat[ic1, ic1] <- 1.0
    }
    beta <- as.numeric(Tmat %*% beta)
    if (isTRUE(compute_vcov) && nrow(V) == p) {
      V <- Tmat %*% V %*% t(Tmat)
    }
  }
  names(beta) <- cnames
  if (isTRUE(compute_vcov) && nrow(V) == p) {
    dimnames(V) <- list(cnames, cnames)
  }

  list(
    coefficients = beta,
    eta = as.numeric(raw$eta),
    fitted.values = as.numeric(raw$fitted),
    weights_irls = as.numeric(raw$weights_irls),
    score_obs = as.numeric(raw$score_obs),
    deviance = as.numeric(raw$deviance),
    dispersion = phi_cur,
    dispersion_vec = if (!is.null(disp_X)) phi_vec else NULL,
    disp_coefficients = disp_coef,
    theta = if (fspec$id %in% c(5L, 11L)) theta_cur else NULL,
    rank = as.integer(raw$rank),
    rank_mask = as.integer(raw$rank_mask),
    df.residual = df_res,
    iter = as.integer(raw$iter),
    converged = isTRUE(raw$converged),
    separation = isTRUE(raw$separation),
    vcov = V,
    family = fspec$f,
    fspec = fspec,
    elapsed = as.numeric(proc.time()[3L] - t0)
  )
}

# Internal helper: detect S4 Matrix::sparseMatrix on LHS of a formula before model.frame()
.extract_sparse_lhs <- function(formula, data = NULL) {
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    return(list(is_sparse_lhs = FALSE, formula = formula, y = NULL))
  }
  lhs_expr <- formula[[2L]]
  val <- tryCatch(
    if (is.data.frame(data) || is.list(data)) {
      eval(lhs_expr, envir = data, enclos = environment(formula))
    } else {
      eval(lhs_expr, envir = environment(formula))
    },
    error = function(e) NULL
  )
  if (inherits(val, "sparseMatrix") || inherits(val, "Matrix")) {
    rhs_f <- formula
    rhs_f[[2L]] <- NULL
    return(list(is_sparse_lhs = TRUE, formula = rhs_f, y = val))
  }
  list(is_sparse_lhs = FALSE, formula = formula, y = NULL)
}

# Internal helper: decide whether to build X via Matrix::sparse.model.matrix()
.should_use_sparse_mm <- function(mf, sparse = FALSE) {
  if (isTRUE(sparse) || identical(sparse, "always")) return(TRUE)
  if (identical(sparse, FALSE) || identical(sparse, "never")) return(FALSE)
  if (identical(sparse, "auto")) {
    n_dummy <- 0L
    max_lvl <- 0L
    for (col in mf) {
      if (is.factor(col)) {
        k <- nlevels(col)
        n_dummy <- n_dummy + max(0L, k - 1L)
        if (k > max_lvl) max_lvl <- k
      } else if (is.character(col)) {
        k <- length(unique(col))
        n_dummy <- n_dummy + max(0L, k - 1L)
        if (k > max_lvl) max_lvl <- k
      }
    }
    return(n_dummy >= 64L || max_lvl >= 32L)
  }
  FALSE
}

# Internal helper: build formula metadata and invoke .autoreg_core() cleanly with
# optional sparse.model.matrix(), sparse LHS Y, dispformula, ziformula,
# hierarchy enforcement, and cbind(succ, fail)
.fit_formula_model <- function(formula, data, family = stats::gaussian(),
                               always = NULL, ic = "prediction",
                               dispformula = NULL, ziformula = NULL,
                               hierarchy = TRUE, scale_X = FALSE,
                               separation_guard = "none",
                               sparse = FALSE,
                               weights = NULL, offset = NULL,
                               subset = NULL, na.action = stats::na.omit,
                               model_label = "autoglm", extra_class = "autoglm",
                               call_obj = NULL, ...) {
  sp_lhs <- .extract_sparse_lhs(formula, data)
  mf_call <- list(formula = sp_lhs$formula, data = data, na.action = na.action)
  if (!is.null(subset)) mf_call$subset <- subset
  mf <- do.call(stats::model.frame, mf_call)
  tt <- stats::terms(mf)
  if (isTRUE(sp_lhs$is_sparse_lhs)) {
    y <- sp_lhs$y
    na_act <- attr(mf, "na.action")
    if (!is.null(subset) || length(na_act) > 0L) {
      keep_idx <- seq_len(nrow(y))
      if (!is.null(subset)) keep_idx <- keep_idx[eval(substitute(subset), data, parent.frame())]
      if (length(na_act) > 0L) keep_idx <- keep_idx[-as.integer(na_act)]
      y <- y[keep_idx, , drop = FALSE]
    }
    if (ncol(y) == 1L) y <- as.numeric(y[, 1L])
  } else {
    y <- stats::model.response(mf)
  }
  off <- stats::model.offset(mf)
  if (is.null(off) && !is.null(offset)) off <- offset
  wt <- stats::model.weights(mf)
  if (is.null(wt) && !is.null(weights)) wt <- weights

  # Standard R binomial / betabinomial 2-column cbind(success, failure) response
  fspec_pre <- tryCatch(.parse_family(family), error = function(e) NULL)
  if (is.matrix(y) && ncol(y) == 2L && !is.null(fspec_pre) && fspec_pre$id %in% c(2L, 10L)) {
    n_tr <- y[, 1L] + y[, 2L]
    y <- ifelse(n_tr > 0, y[, 1L] / n_tr, 0)
    wt <- if (is.null(wt)) n_tr else wt * n_tr
  }

  use_sparse_mm <- .should_use_sparse_mm(mf, sparse)
  if (use_sparse_mm) {
    X_full <- Matrix::sparse.model.matrix(tt, mf)
    if (!inherits(X_full, "dgCMatrix")) X_full <- methods::as(X_full, "dgCMatrix")
  } else {
    X_full <- stats::model.matrix(tt, mf)
  }
  assign_vec <- attr(X_full, "assign")
  contr <- attr(X_full, "contrasts")
  term_labels <- attr(tt, "term.labels")
  has_int <- any(assign_vec == 0L)
  keep <- which(assign_vec > 0L)
  X <- X_full[, keep, drop = FALSE]
  grp <- term_labels[assign_vec[keep]]

  # Support always as character term names OR one-sided formula (~ trt + age)
  if (inherits(always, "formula")) {
    always <- attr(stats::terms(always, data = data), "term.labels")
  }
  always_cols <- if (!is.null(always)) which(grp %in% always) else NULL

  # Optional dispersion & zero-inflation formula matrices aligned to mf rows
  used_rows <- rownames(mf)
  data_sub <- if (is.data.frame(data) && all(used_rows %in% rownames(data))) {
    data[used_rows, , drop = FALSE]
  } else data

  disp_X <- NULL
  disp_terms <- NULL
  if (!is.null(dispformula)) {
    mf_d <- stats::model.frame(dispformula, data = data_sub, na.action = stats::na.pass)
    disp_terms <- stats::terms(mf_d)
    disp_X <- stats::model.matrix(disp_terms, mf_d)
  }
  Z_zi <- NULL
  zi_terms <- NULL
  if (!is.null(ziformula)) {
    mf_z <- stats::model.frame(ziformula, data = data_sub, na.action = stats::na.pass)
    zi_terms <- stats::terms(mf_z)
    Z_zi <- stats::model.matrix(zi_terms, mf_z)
    # Upgrade plain poisson() / nbinom2() automatically when ziformula is supplied
    if (is.null(attr(family, "aglm_ext")) && !is.null(fspec_pre)) {
      if (fspec_pre$id == 1L) family <- zip(link = fspec_pre$link)
      else if (fspec_pre$id == 5L) family <- zinb(theta = if (fspec_pre$auto_theta) NULL else fspec_pre$theta, link = fspec_pre$link)
    }
  }

  # Build strong-marginality parent map from terms factors matrix
  parent_map <- NULL
  if (isTRUE(hierarchy) && length(term_labels) > 1L) {
    fac <- attr(tt, "factors")
    ord_t <- attr(tt, "order")
    if (is.matrix(fac) && any(ord_t > 1L)) {
      parent_map <- stats::setNames(vector("list", length(term_labels)), term_labels)
      for (j in which(ord_t > 1L)) {
        v_j <- which(fac[, j] > 0L)
        pars <- character(0)
        for (k in seq_along(term_labels)) {
          if (ord_t[k] < ord_t[j]) {
            v_k <- which(fac[, k] > 0L)
            if (length(v_k) > 0L && all(v_k %in% v_j)) pars <- c(pars, term_labels[k])
          }
        }
        parent_map[[j]] <- pars
      }
    }
  }

  fit <- .autoreg_core(
    X = X, y = y, family = family,
    group = if (length(grp)) grp else NULL,
    always = always_cols, intercept = has_int,
    weights = wt, offset = off, ic = ic,
    scale_X = scale_X, separation_guard = separation_guard,
    disp_X = disp_X, Z_zi = Z_zi, parent_map = parent_map,
    ...
  )

  fit$formula <- formula
  fit$terms <- stats::delete.response(tt)
  fit$terms_full <- tt
  fit$xlevels <- stats::.getXlevels(tt, mf)
  fit$contrasts <- contr
  fit$assign <- assign_vec
  fit$na.action <- attr(mf, "na.action")
  fit$model <- if (nrow(mf) <= 50000L) mf else NULL
  fit$dispformula <- dispformula
  fit$disp_terms <- disp_terms
  fit$ziformula <- ziformula
  fit$zi_terms <- zi_terms
  fit$sparse_design <- isTRUE(use_sparse_mm)
  fit$model_type <- model_label
  fit$call <- if (is.null(call_obj)) match.call() else call_obj
  if (!is.null(extra_class) && !inherits(fit, extra_class)) {
    class(fit) <- unique(c(extra_class, class(fit)))
  }
  fit
}

# =============================================================================
# 0. autoreg() — Unified Generic Spanning All autoGLM Regression Models
# =============================================================================

#' Unified Regression Framework with Automatic Feature Selection
#'
#' Single unified S3 generic spanning every regression family in \pkg{autoGLM}:
#' \itemize{
#'   \item \strong{GLMMs (\code{\link{autoglmm}}):} dispatched automatically when
#'     a formula contains \code{lme4}-style random effects (\code{(1 | g)},
#'     \code{(1 + x | g)}, \code{(1 | a/b)}, \code{(1 | a) + (1 | b)}) or when
#'     \code{groups} is supplied in the matrix interface.
#'   \item \strong{Phylogenetic / Pedigree GLMMs (\code{\link{autopglmm}}):}
#'     dispatched when a relationship matrix \code{K} is supplied, or when
#'     \code{phylo} is supplied with a non-Gaussian family (unless
#'     \code{corstr = "phylo"}).
#'   \item \strong{Phylogenetic GLS (\code{\link{autopgls}}):} dispatched when
#'     \code{phylo} is supplied with a Gaussian identity-link model.
#'   \item \strong{Phylogenetic / Clustered GEE (\code{\link{autopgee}},
#'     \code{\link{autogee}}):} dispatched when \code{cluster} is supplied (or
#'     \code{phylo} with \code{corstr = "phylo"}).
#'   \item \strong{GLS (\code{\link{autogls}}):} dispatched when \code{cov} or
#'     \code{prec} is supplied.
#'   \item \strong{GLMs & High-Dimensional / Sparse / PLINK Selection
#'     (\code{\link{autoglm}}):} default for univariate and multichannel GLMs,
#'     out-of-core 2-bit PLINK \code{.bed} GWAS, 10x single-cell sparse counts,
#'     and sparse nonnegative multichannel deconvolution across all 19 outcome
#'     families.
#' }
#' Every returned object inherits from the unified base S3 class \code{"autoreg"}
#' and integrates seamlessly with \code{stats}, \pkg{emmeans},
#' \pkg{marginaleffects}, \pkg{effects}, \pkg{DHARMa}, and
#' \pkg{generics}/\pkg{broom}.
#'
#' @param x A model \code{formula}, dense numeric \code{matrix}, sparse
#'   \code{Matrix::dgCMatrix}, 10x single-cell path (\code{.mtx}/\code{.h5}/\code{.h5ad}),
#'   or 2-bit PLINK \code{.bed} path.
#' @param ... Arguments dispatched to \code{\link{autoglmm}},
#'   \code{\link{autopglmm}}, \code{\link{autopgls}}, \code{\link{autopgee}},
#'   \code{\link{autogee}}, \code{\link{autogls}}, or \code{\link{autoglm}}.
#' @return An object inheriting from S3 class \code{"autoreg"}.
#' @seealso \code{\link{autoglm}}, \code{\link{autoglmm}},
#'   \code{\link{autopglmm}}, \code{\link{autogls}}, \code{\link{autopgls}},
#'   \code{\link{autogee}}, \code{\link{autopgee}}, \code{\link{autoreg_holdout}}.
#' @example examples/autoreg.R
#' @export
autoreg <- function(x, ...) UseMethod("autoreg")

#' @param data Data frame containing variables in \code{x} (formula interface).
#' @param family Outcome distribution (default \code{gaussian()}; supports all
#'   19 \pkg{autoGLM} families).
#' @param phylo Optional \code{ape::phylo} phylogenetic tree.
#' @param K Optional \code{n x n} phylogenetic or pedigree covariance matrix.
#' @param cluster Optional cluster ID vector, column name, or one-sided formula.
#' @param cov,prec Optional \code{n x n} residual covariance or precision matrix.
#' @param corstr Optional GEE working correlation structure.
#' @rdname autoreg
#' @export
autoreg.formula <- function(x, data, family = stats::gaussian(),
                            phylo = NULL, K = NULL, cluster = NULL,
                            cov = NULL, prec = NULL, corstr = NULL, ...) {
  parsed <- .parse_re_formula(x)
  if (length(parsed$re_terms) > 0L) {
    return(autoglmm.formula(x = x, data = data, family = family, ...))
  }
  fspec <- tryCatch(.parse_family(family), error = function(e) NULL)
  is_gauss_id <- !is.null(fspec) && fspec$id == 0L && fspec$link_id == 0L
  if (!is.null(K)) {
    return(autopglmm.formula(x = x, data = data, K = K, family = family, ...))
  }
  if (!is.null(phylo)) {
    if (identical(corstr, "phylo")) {
      return(autopgee.formula(x = x, data = data, phylo = phylo, family = family, ...))
    }
    if (is_gauss_id) {
      return(autopgls.formula(x = x, data = data, phylo = phylo, ...))
    }
    return(autopglmm.formula(x = x, data = data, phylo = phylo, family = family, ...))
  }
  if (!is.null(cluster)) {
    cs <- if (is.null(corstr)) "exchangeable" else corstr
    return(autogee.formula(x = x, data = data, cluster = cluster, family = family, corstr = cs, ...))
  }
  if (!is.null(cov) || !is.null(prec)) {
    return(autogls.formula(x = x, data = data, cov = cov, prec = prec, ...))
  }
  autoglm.formula(x = x, data = data, family = family, ...)
}

#' @param y Response vector, matrix, sparse \code{dgCMatrix}, factor, or \code{Surv} object.
#' @param groups Optional grouping factor (or list of factors) triggering \code{\link{autoglmm}}.
#' @rdname autoreg
#' @export
autoreg.default <- function(x, y = NULL, family = stats::gaussian(),
                            groups = NULL, phylo = NULL, K = NULL,
                            cluster = NULL, cov = NULL, prec = NULL,
                            corstr = NULL, ...) {
  if (!is.null(groups)) {
    return(autoglmm.default(x = x, y = y, groups = groups, family = family, ...))
  }
  fspec <- tryCatch(.parse_family(family), error = function(e) NULL)
  is_gauss_id <- !is.null(fspec) && fspec$id == 0L && fspec$link_id == 0L
  if (!is.null(K)) {
    return(autopglmm.default(x = x, y = y, K = K, family = family, ...))
  }
  if (!is.null(phylo)) {
    if (identical(corstr, "phylo")) {
      return(autopgee.default(x = x, y = y, phylo = phylo, family = family, ...))
    }
    if (is_gauss_id) {
      return(autopgls.default(x = x, y = y, phylo = phylo, ...))
    }
    return(autopglmm.default(x = x, y = y, phylo = phylo, family = family, ...))
  }
  if (!is.null(cluster)) {
    cs <- if (is.null(corstr)) "exchangeable" else corstr
    return(autogee.default(x = x, y = y, cluster = cluster, family = family, corstr = cs, ...))
  }
  if (!is.null(cov) || !is.null(prec)) {
    return(autogls.default(x = x, y = y, cov = cov, prec = prec, ...))
  }
  autoglm.default(x = x, y = y, family = family, ...)
}

# =============================================================================
# 1. autoglm() — Generalised linear model with automatic feature selection
# =============================================================================

#' Generalised Linear Model with Automatic Feature Selection
#'
#' Fits a generalised linear model with unified \eqn{L_0} best subset or best
#' subset of groups selection (\code{ic = "prediction"}, \code{"support"}, or
#' \code{"fdr"}), or a pure high-speed unpenalised GLM (\code{ic = "none"} or
#' \code{select = FALSE}) powered by our cache-blocked OpenMP C++17 Cholesky
#' engine. Supports both an idiomatic R formula interface (with automatic
#' multi-column factor grouping, strong marginality hierarchy, \pkg{emmeans},
#' \pkg{marginaleffects}, \pkg{effects}, and \pkg{DHARMa} support) and a
#' zero-formula-overhead matrix / sparse \code{dgCMatrix} / 10x single-cell /
#' 2-bit PLINK \code{.bed} interface.
#'
#' All regression families share ONE Fisher-information penalised-deviance
#' objective:
#' \deqn{\mathcal{Q}_\bullet(S, B) = \sum_{k=1}^m \frac{D_k(Y_{\cdot k}, \widehat\mu_{\cdot k}(B))}{\phi_k} + \mathcal{P}_\bullet(S),}
#' targeting \strong{minimax predictive risk} (\code{ic = "prediction"}),
#' \strong{FWER-calibrated support recovery} (\code{ic = "support"}), or
#' \strong{FDR-calibrated support recovery} (\code{ic = "fdr"}).
#' For ultrahigh-dimensional dense designs (\eqn{p \gg n}, up to \eqn{p = 10^6})
#' and 2-bit PLINK \code{.bed} files, \code{autoglm()} automatically runs
#' OpenMP-parallelised Iterative Sure Independence Screening (ISIS) alternating
#' exact residual screening with compiled C++17 active-set splicing. For large
#' sparse nonnegative identity-link deconvolution (\code{dgCMatrix} with
#' \code{nonnegative = TRUE}, e.g. multichannel chromatography or bulk
#' deconvolution), it automatically dispatches to the lock-free channel-parallel
#' OpenMP sparse coordinate solver optimising the identical objective.
#'
#' @param x A model \code{formula} (e.g. \code{y ~ x1 * x2 + x3}) or a design
#'   matrix \code{X} (dense numeric \code{matrix}, sparse
#'   \code{Matrix::dgCMatrix}, 10x single-cell directory/\code{.mtx}/\code{.h5}/\code{.h5ad}
#'   path, or 2-bit PLINK \code{.bed} path/prefix). Do not include a manual
#'   intercept column in matrix mode when \code{intercept = TRUE}.
#' @param ... Additional arguments passed to the formula or matrix method
#'   (e.g. \code{scale_X}, \code{separation_guard}, \code{disp_X}, \code{Z_zi},
#'   \code{parent_map}).
#' @return An object of class \code{c("autoglm", "autoreg")}.
#' @seealso \code{\link{autoreg}}, \code{\link{autoglm_fit}},
#'   \code{\link{autoglm_many}}, \code{\link{autogls}}, \code{\link{autopgls}},
#'   \code{\link{autogee}}, \code{\link{autopgee}}, \code{\link{autoglmm}},
#'   \code{\link{autopglmm}}, \code{\link{autoreg_holdout}}.
#' @example examples/autoglm.R
#' @export
autoglm <- function(x, ...) UseMethod("autoglm")

#' @param data Data frame containing variables in \code{x} (when \code{x} is a formula).
#' @param family GLM family object or name (default \code{gaussian()}; supports
#'   all base-R families plus \code{\link{nbinom2}()}/\code{\link{nb}()},
#'   \code{\link{nbinom1}()}, \code{\link{beta_family}()},
#'   \code{\link{betabinomial}()}, \code{\link{tweedie}()},
#'   \code{\link{zip}()}, \code{\link{zinb}()},
#'   \code{\link{dirichlet_multinomial}()}/\code{\link{dm}()},
#'   \code{\link{multinomial}()}, \code{\link{cox}()},
#'   \code{\link{student_t}()}, and \code{\link{tobit}()}). Missing values
#'   (\code{NA}) in \code{y} (univariate and multichannel) are handled natively.
#' @param ic Information criterion: \code{"prediction"} (default), \code{"support"},
#'   \code{"fdr"}, \code{"gic"}, \code{"bic"}, \code{"ebic"}, \code{"aic"},
#'   \code{"custom"}, or \code{"none"} (no selection; full GLM).
#' @param select Logical convenience toggle; setting \code{select = FALSE} is
#'   equivalent to \code{ic = "none"}.
#' @param always Optional character vector of formula term names or one-sided
#'   formula (e.g. \code{~ treatment}), or integer/name predictor indices in
#'   matrix mode, forced into the model unpenalised.
#' @param dispformula Optional one-sided formula for covariate-dependent
#'   dispersion \eqn{\log \phi_i = Z_i^\top \gamma_d}.
#' @param ziformula Optional one-sided formula for covariate-dependent
#'   zero-inflation \eqn{\mathrm{logit}(\pi_i) = Z_i^\top \gamma_z}.
#' @param hierarchy Logical; enforce strong marginality hierarchy for formula
#'   interactions (default \code{TRUE}).
#' @param scale_X Logical; internally centre/scale continuous predictors for
#'   numerical stability (back-transformed cleanly to original scale).
#' @param separation_guard Separation safeguard: \code{"none"} (default),
#'   \code{"auto"}, or \code{"firth"}.
#' @param sparse Logical or \code{"auto"}: build the formula design matrix via
#'   \code{\link[Matrix]{sparse.model.matrix}} (zero dense expansion for
#'   high-cardinality factors/interactions). \code{"auto"} switches to sparse
#'   automatically when factor expansions exceed 64 dummy columns (or any factor
#'   has \eqn{\ge 32} levels). Defaults to \code{FALSE}. Sparse \code{dgCMatrix}
#'   outcomes on the LHS (\code{Y_sp ~ x1 + x2}) are also supported directly.
#' @param weights Optional nonnegative observation weights (length \code{n} or
#'   \code{n x m}; trial totals for binomial/beta-binomial proportions).
#' @param offset Optional numeric offset on the link scale (scalar, length
#'   \code{n}, or \code{n x m}).
#' @param subset,na.action Standard R model-frame arguments.
#' @rdname autoglm
#' @export
autoglm.formula <- function(x, data, family = stats::gaussian(),
                            ic = "prediction", select = TRUE,
                            always = NULL, dispformula = NULL, ziformula = NULL,
                            hierarchy = TRUE, scale_X = FALSE,
                            separation_guard = "none", sparse = FALSE,
                            weights = NULL, offset = NULL,
                            subset = NULL, na.action = stats::na.omit, ...) {
  if (!isTRUE(select)) ic <- "none"
  .fit_formula_model(
    formula = x, data = data, family = family, always = always, ic = ic,
    dispformula = dispformula, ziformula = ziformula, hierarchy = hierarchy,
    scale_X = scale_X, separation_guard = separation_guard, sparse = sparse,
    weights = weights, offset = offset, subset = subset, na.action = na.action,
    model_label = "autoglm", extra_class = "autoglm",
    call_obj = match.call(), ...
  )
}

#' @param y Response: numeric vector of length \code{n}, numeric or sparse
#'   matrix (\code{n x m}) for multichannel/multivariate outcomes, factor or
#'   count matrix for \code{\link{multinomial}()}, or
#'   \code{survival::Surv(time, status)} (or 2-column \code{cbind(time, status)})
#'   for \code{\link{cox}()}. May be \code{NULL} when \code{x} is a PLINK
#'   \code{.bed} path with a phenotype in column 6 of the \code{.fam} file.
#' @param group Optional length-\code{p} vector (integer, character, or factor)
#'   assigning predictor columns to selectable groups. Columns sharing a label
#'   enter or leave the model jointly. Defaults to one group per column.
#' @param grouped Logical; for multichannel outcomes (\eqn{m > 1}), select
#'   predictor groups jointly across all \eqn{m} channels (\code{TRUE}, default)
#'   or independently per outcome column (\code{FALSE}).
#' @param intercept Logical; include an unpenalised intercept (default
#'   \code{TRUE}; automatically \code{FALSE} for Cox models).
#' @param nonnegative Logical; constrain selectable coefficients to be
#'   nonnegative (\eqn{\beta_j \ge 0}; mandatory/intercept terms stay signed).
#' @param dispersion Optional positive dispersion scalar or length-\code{m}
#'   vector. Leave \code{NULL} to fix at 1 for Poisson/binomial/NB2/multinomial/Cox
#'   and estimate automatically for Gaussian/Gamma/IG/quasi models.
#' @param alpha Nominal FWER (\code{ic = "support"}) or FDR (\code{ic = "fdr"})
#'   level in \code{(0, 1)} (default \code{0.05}).
#' @param custom_penalty Optional per-group penalty vector when
#'   \code{ic = "custom"}.
#' @param covariates Optional \code{n x q} numeric matrix/data frame of
#'   unpenalised adjustment covariates (e.g. ancestry proportions \eqn{Q} from
#'   \pkg{autoCluster}, principal components, age, or batch) forced into the
#'   model alongside the intercept.
#' @param max_groups Maximum number of selectable groups allowed in the model.
#' @param exact Logical or \code{"auto"}; use exact exhaustive enumeration for
#'   small problems (\code{TRUE}, or \code{"auto"} when \eqn{G \le 10} and
#'   Gaussian/small GLM). Required for exact quadratic-ray
#'   \code{\link{selective_inference}}.
#' @param screen_k Maximum number of candidate groups carried in each ISIS
#'   working pool when \eqn{G} is large (default \code{min(G, max(120L, 4L * max_groups))}).
#' @param max_isis Maximum outer ISIS re-screening rounds (default \code{5L}).
#' @param pair_swaps Logical; enable 2-group combinatorial moves (2-add and
#'   1-out-2-in) to escape correlated suppressor traps (default \code{TRUE}
#'   when working pool \eqn{\le 120}).
#' @param ncores Positive integer number of OpenMP threads. Defaults to all
#'   physical cores (capped at 2 during \code{R CMD check}).
#' @param keep_data Logical; retain training design/response in the fitted
#'   object for \code{\link{selective_inference}} or \code{\link{sandwich_inference}}
#'   (default \code{FALSE} for large \eqn{p > 2000} to save RAM).
#' @param max_irls Maximum IRLS iterations per active-set refit (default \code{25L}).
#' @param tol Relative convergence tolerance (default \code{1e-7}).
#' @param staged_background Logical; in sparse grouped nonnegative Poisson
#'   identity-link deconvolution, estimate the background from quiet rows
#'   without significant excess counts and repeat selection if underfitted
#'   before a final joint refit (default \code{FALSE}).
#' @param ordered Logical; in grouped sparse deconvolution with adjacent
#'   predictors representing successive kernel shifts (e.g. a banded matrix of
#'   translated peak shapes), restrict joint shift and collapse refits to
#'   predictors overlapping the trial window directly (default \code{FALSE}).
#' @rdname autoglm
#' @export
autoglm.default <- function(x, y = NULL, family = stats::gaussian(),
                            ic = "prediction", select = TRUE,
                            group = NULL, grouped = TRUE, always = NULL,
                            intercept = TRUE, nonnegative = FALSE,
                            weights = NULL, offset = NULL, dispersion = NULL,
                            alpha = 0.05, custom_penalty = NULL,
                            covariates = NULL, max_groups = NULL, exact = "auto",
                            screen_k = NULL, max_isis = 5L, pair_swaps = NULL,
                            ncores = NULL, keep_data = NULL,
                            max_irls = 25L, tol = 1e-7,
                            staged_background = FALSE, ordered = FALSE, ...) {
  if (!isTRUE(select)) ic <- "none"
  fit <- .autoreg_core(
    X = x, y = y, family = family,
    group = group, grouped = grouped, always = always,
    intercept = intercept, nonnegative = nonnegative,
    weights = weights, offset = offset, dispersion = dispersion,
    ic = ic, alpha = alpha, custom_penalty = custom_penalty,
    covariates = covariates, max_groups = max_groups, exact = exact,
    screen_k = screen_k, max_isis = max_isis, pair_swaps = pair_swaps,
    ncores = ncores, keep_data = keep_data,
    max_irls = max_irls, tol = tol,
    staged_background = staged_background, ordered = ordered, ...
  )
  fit$model_type <- "autoglm"
  fit$call <- match.call()
  class(fit) <- unique(c("autoglm", class(fit)))
  fit
}

# =============================================================================
# 2. autogls() — Generalised least squares with automatic feature selection
# =============================================================================

#' Generalised Least Squares with Automatic Feature Selection
#'
#' Fits a generalised least squares (GLS) regression model with arbitrary
#' residual covariance \code{cov} or precision \code{prec} and unified
#' \eqn{L_0} best subset / best subset of groups selection (or full GLS with
#' \code{ic = "none"} / \code{select = FALSE}). Supports both formula and
#' zero-overhead matrix interfaces.
#'
#' @param x A model \code{formula} or design matrix \code{X}.
#' @param ... Additional arguments passed to the formula or matrix method.
#' @return An object of class \code{c("autogls", "autoglm", "autoreg")}.
#' @example examples/autogls.R
#' @export
autogls <- function(x, ...) UseMethod("autogls")

#' @param data Data frame for formula interface.
#' @param cov Optional \code{n x n} residual covariance matrix.
#' @param prec Optional \code{n x n} residual precision matrix.
#' @param ic Information criterion (default \code{"prediction"}; \code{"none"} for full GLS).
#' @param select Logical; set \code{FALSE} for full GLS without selection.
#' @param always Optional compulsory term names or one-sided formula.
#' @param hierarchy Logical; enforce strong marginality hierarchy (default \code{TRUE}).
#' @rdname autogls
#' @export
autogls.formula <- function(x, data, cov = NULL, prec = NULL,
                            ic = "prediction", select = TRUE,
                            always = NULL, hierarchy = TRUE, ...) {
  if (!isTRUE(select)) ic <- "none"
  .fit_formula_model(
    formula = x, data = data, family = stats::gaussian(),
    always = always, ic = ic, hierarchy = hierarchy,
    cov = cov, prec = prec,
    model_label = "autogls", extra_class = c("autogls", "autoglm"),
    call_obj = match.call(), ...
  )
}

#' @param y Numeric response vector or matrix.
#' @rdname autogls
#' @export
autogls.default <- function(x, y = NULL, cov = NULL, prec = NULL,
                            ic = "prediction", select = TRUE, ...) {
  if (!isTRUE(select)) ic <- "none"
  fit <- .autoreg_core(X = x, y = y, family = stats::gaussian(), cov = cov, prec = prec,
                 ic = ic, ...)
  fit$model_type <- "autogls"
  fit$call <- match.call()
  class(fit) <- unique(c("autogls", "autoglm", class(fit)))
  fit
}

# =============================================================================
# 3. autopgls() — Phylogenetic generalised least squares with automatic selection
# =============================================================================

#' Phylogenetic Generalised Least Squares with Automatic Feature Selection
#'
#' Fits a phylogenetic generalised least squares (PGLS) model with automatic
#' REML profiling of Pagel's \eqn{\lambda} (or Brownian / Ornstein--Uhlenbeck
#' correlation) and unified \eqn{L_0} best subset / group selection (or full
#' PGLS with \code{ic = "none"} / \code{select = FALSE}). Supports both formula
#' and zero-overhead matrix interfaces.
#'
#' @param x A model \code{formula} or design matrix \code{X}.
#' @param ... Additional arguments passed to the formula or matrix method.
#' @return An object of class \code{c("autopgls", "autogls", "autoglm", "autoreg")}.
#' @example examples/autopgls.R
#' @export
autopgls <- function(x, ...) UseMethod("autopgls")

#' @param data Data frame ordered by tip labels of \code{phylo}.
#' @param phylo An \code{ape::phylo} phylogenetic tree.
#' @param phylo_model Phylogenetic correlation model: \code{"lambda"} (default),
#'   \code{"brownian"}, or \code{"ou"}.
#' @param phylo_param Optional fixed parameter (\code{NULL} profiles Pagel's \eqn{\lambda}).
#' @param ic Information criterion (default \code{"prediction"}; \code{"none"} for full PGLS).
#' @param select Logical; set \code{FALSE} for full PGLS without selection.
#' @param always Optional compulsory term names or one-sided formula.
#' @param hierarchy Logical; enforce strong marginality hierarchy (default \code{TRUE}).
#' @rdname autopgls
#' @export
autopgls.formula <- function(x, data, phylo, phylo_model = "lambda",
                             phylo_param = NULL, ic = "prediction",
                             select = TRUE, always = NULL, hierarchy = TRUE, ...) {
  if (!isTRUE(select)) ic <- "none"
  .fit_formula_model(
    formula = x, data = data, family = stats::gaussian(),
    always = always, ic = ic, hierarchy = hierarchy,
    phylo = phylo, phylo_model = phylo_model, phylo_param = phylo_param,
    model_label = "autopgls", extra_class = c("autopgls", "autogls", "autoglm"),
    call_obj = match.call(), ...
  )
}

#' @param y Numeric response vector or matrix.
#' @rdname autopgls
#' @export
autopgls.default <- function(x, y = NULL, phylo, phylo_model = "lambda",
                             phylo_param = NULL, ic = "prediction",
                             select = TRUE, ...) {
  if (!isTRUE(select)) ic <- "none"
  fit <- .autoreg_core(X = x, y = y, family = stats::gaussian(),
                 phylo = phylo, phylo_model = phylo_model, phylo_param = phylo_param,
                 ic = ic, ...)
  fit$model_type <- "autopgls"
  fit$call <- match.call()
  class(fit) <- unique(c("autopgls", "autogls", "autoglm", class(fit)))
  fit
}

# =============================================================================
# 4. autogee() — Generalised estimating equations with automatic feature selection
# =============================================================================

#' Generalised Estimating Equations with Automatic Feature Selection
#'
#' Fits clustered Generalised Estimating Equations (GEE) with independence,
#' exchangeable, or AR(1) working correlation, sandwich-adjusted \eqn{L_0} best
#' subset / group selection (or full GEE with \code{ic = "none"} /
#' \code{select = FALSE}), and cluster-robust Liang--Zeger sandwich variance
#' matrices integrated directly with \code{vcov()}, \code{emmeans}, and
#' \code{marginaleffects}.
#'
#' @param x A model \code{formula} or design matrix \code{X}.
#' @param ... Additional arguments passed to the formula or matrix method.
#' @return An object of class \code{c("autogee", "autoglm", "autoreg")}.
#' @example examples/autogee.R
#' @export
autogee <- function(x, ...) UseMethod("autogee")

#' @param data Data frame containing variables in \code{x} (and optionally \code{cluster}).
#' @param cluster Cluster ID vector, column name in \code{data}, or one-sided formula (\code{~ id}).
#' @param family GLM family (default \code{gaussian()}).
#' @param corstr Working correlation structure: \code{"exchangeable"} (default),
#'   \code{"ar1"}, or \code{"independence"}.
#' @param rho Optional fixed working correlation (\code{NULL} estimates via moments).
#' @param ic Information criterion (default \code{"prediction"}; \code{"none"} for full GEE).
#' @param select Logical; set \code{FALSE} for full GEE without selection.
#' @param always Optional compulsory term names or one-sided formula.
#' @param hierarchy Logical; enforce strong marginality hierarchy (default \code{TRUE}).
#' @rdname autogee
#' @export
autogee.formula <- function(x, data, cluster, family = stats::gaussian(),
                            corstr = c("exchangeable", "ar1", "independence"),
                            rho = NULL, ic = "prediction", select = TRUE,
                            always = NULL, hierarchy = TRUE, ...) {
  corstr <- match.arg(corstr)
  if (!isTRUE(select)) ic <- "none"
  cl_vec <- if (inherits(cluster, "formula")) {
    data[[all.vars(cluster)[1L]]]
  } else if (is.character(cluster) && length(cluster) == 1L && cluster %in% names(data)) {
    data[[cluster]]
  } else cluster
  .fit_formula_model(
    formula = x, data = data, family = family,
    always = always, ic = ic, hierarchy = hierarchy,
    cluster = cl_vec, corstr = corstr, rho = rho,
    model_label = "autogee", extra_class = c("autogee", "autoglm"),
    call_obj = match.call(), ...
  )
}

#' @param y Response vector or matrix.
#' @rdname autogee
#' @export
autogee.default <- function(x, y = NULL, cluster, family = stats::gaussian(),
                            corstr = c("exchangeable", "ar1", "independence"),
                            rho = NULL, ic = "prediction", select = TRUE, ...) {
  corstr <- match.arg(corstr)
  if (!isTRUE(select)) ic <- "none"
  fit <- .autoreg_core(X = x, y = y, family = family, cluster = cluster,
                 corstr = corstr, rho = rho, ic = ic, ...)
  fit$model_type <- "autogee"
  fit$call <- match.call()
  class(fit) <- unique(c("autogee", "autoglm", class(fit)))
  fit
}

# =============================================================================
# 5. autopgee() — Phylogenetic GEE with automatic feature selection
# =============================================================================

#' Phylogenetic Generalised Estimating Equations with Automatic Feature Selection
#'
#' Fits non-Gaussian phylogenetic Generalised Estimating Equations (PGEE) with
#' clade-clustered sandwich variance inflation, unified \eqn{L_0} best subset /
#' group selection (or full PGEE with \code{ic = "none"} / \code{select = FALSE}),
#' and \code{emmeans} / \code{marginaleffects} compatibility.
#'
#' @param x A model \code{formula} or design matrix \code{X}.
#' @param ... Additional arguments passed to the formula or matrix method.
#' @return An object of class \code{c("autopgee", "autogee", "autoglm", "autoreg")}.
#' @example examples/autopgee.R
#' @export
autopgee <- function(x, ...) UseMethod("autopgee")

#' @param data Data frame ordered by tip labels of \code{phylo}.
#' @param phylo An \code{ape::phylo} phylogenetic tree.
#' @param family Non-Gaussian GLM family (default \code{poisson()}).
#' @param phylo_model Phylogenetic correlation model (\code{"lambda"}, \code{"brownian"}, \code{"ou"}).
#' @param phylo_param Optional correlation parameter.
#' @param ic Information criterion (default \code{"prediction"}; \code{"none"} for full PGEE).
#' @param select Logical; set \code{FALSE} for full PGEE without selection.
#' @param always Optional compulsory term names or one-sided formula.
#' @param hierarchy Logical; enforce strong marginality hierarchy (default \code{TRUE}).
#' @rdname autopgee
#' @export
autopgee.formula <- function(x, data, phylo, family = stats::poisson(),
                             phylo_model = "lambda", phylo_param = NULL,
                             ic = "prediction", select = TRUE,
                             always = NULL, hierarchy = TRUE, ...) {
  if (!isTRUE(select)) ic <- "none"
  .fit_formula_model(
    formula = x, data = data, family = family,
    always = always, ic = ic, hierarchy = hierarchy,
    phylo = phylo, phylo_model = phylo_model, phylo_param = phylo_param,
    corstr = "phylo",
    model_label = "autopgee", extra_class = c("autopgee", "autogee", "autoglm"),
    call_obj = match.call(), ...
  )
}

#' @param y Response vector or matrix.
#' @rdname autopgee
#' @export
autopgee.default <- function(x, y = NULL, phylo, family = stats::poisson(),
                             phylo_model = "lambda", phylo_param = NULL,
                             ic = "prediction", select = TRUE, ...) {
  if (!isTRUE(select)) ic <- "none"
  fit <- .autoreg_core(X = x, y = y, family = family, phylo = phylo,
                 phylo_model = phylo_model, phylo_param = phylo_param,
                 corstr = "phylo", ic = ic, ...)
  fit$model_type <- "autopgee"
  fit$call <- match.call()
  class(fit) <- unique(c("autopgee", "autogee", "autoglm", class(fit)))
  fit
}

# =============================================================================
# 6. autoglm_many() — High-Throughput Multi-Outcome GLM Screening (OpenMP)
# =============================================================================

#' High-Throughput Multi-Outcome Generalised Linear Model Screening
#'
#' Rapidly fits the same GLM (either pure \code{ic = "none"} or with automatic
#' \eqn{L_0} selection) across hundreds or thousands of outcome columns in
#' \code{Y} using compiled OpenMP C++17 kernels, returning a tidy per-outcome
#' summary table with built-in multiplicity control (\code{"BH"}, \code{"holm"},
#' or \code{"BY"}) analogous to \code{turboglmm::turboglmm_many()}.
#'
#' @param X Design matrix (\code{n x p}) or one-sided formula (\code{~ x1 + x2})
#'   when \code{data} is supplied.
#' @param Y Outcome matrix (\code{n x M}) where each column is a separate
#'   response (e.g., genes, metabolites, neuroimaging voxels).
#' @param data Optional data frame when \code{X} is a one-sided formula.
#' @param family GLM family (default \code{gaussian()}).
#' @param ic Information criterion (\code{"none"} for pure rapid multi-outcome
#'   GLMs, or \code{"prediction"} / \code{"support"} / \code{"fdr"} for
#'   per-outcome automatic selection).
#' @param focal Optional predictor name(s) or column index(es) to extract for
#'   multiplicity-adjusted inference (defaults to all non-intercept predictors).
#' @param p_adjust Multiplicity adjustment method passed to
#'   \code{\link[stats]{p.adjust}} (default \code{"BH"}).
#' @param weights,offset Optional observation weights and offsets.
#' @param intercept Logical; include intercept when \code{X} is a matrix (default \code{TRUE}).
#' @param sparse Logical or \code{"auto"}; when \code{X} is a formula, build the
#'   design matrix with \code{\link[Matrix]{sparse.model.matrix}} (default \code{FALSE}).
#' @param ncores Number of OpenMP threads.
#' @param ... Additional arguments passed to \code{\link{autoglm_fit}} or
#'   \code{\link{autoglm}}.
#' @return A list with \code{results} (tidy data frame with \code{outcome},
#'   \code{term}, \code{estimate}, \code{std_error}, \code{statistic},
#'   \code{p_value}, \code{p_adjusted}, \code{selected}), \code{coefficients}
#'   (\code{p x M} matrix), and \code{elapsed}.
#' @example examples/autoglm_many.R
#' @export
autoglm_many <- function(X, Y, data = NULL, family = stats::gaussian(),
                         ic = "none", focal = NULL, p_adjust = "BH",
                         weights = NULL, offset = NULL, intercept = TRUE,
                         sparse = FALSE, ncores = NULL, ...) {
  t0 <- proc.time()[3L]
  if (inherits(X, "formula")) {
    if (is.null(data)) stop("Supply `data` when `X` is a formula.", call. = FALSE)
    mf_x <- stats::model.frame(X, data = data, na.action = stats::na.pass)
    tt_x <- stats::terms(mf_x)
    if (.should_use_sparse_mm(mf_x, sparse)) {
      X_mat <- Matrix::sparse.model.matrix(tt_x, mf_x)
      if (!inherits(X_mat, "dgCMatrix")) X_mat <- methods::as(X_mat, "dgCMatrix")
    } else {
      X_mat <- stats::model.matrix(tt_x, mf_x)
    }
    add_int <- FALSE
  } else {
    X_mat <- if (inherits(X, "sparseMatrix")) X else as.matrix(X)
    add_int <- isTRUE(intercept)
  }
  Y_is_sp <- inherits(Y, "sparseMatrix")
  if (Y_is_sp) {
    if (!inherits(Y, "dgCMatrix")) Y <- methods::as(Y, "dgCMatrix")
    Y_mat <- Y
  } else {
    Y_mat <- as.matrix(Y)
    storage.mode(Y_mat) <- "double"
  }
  n <- nrow(Y_mat); M <- ncol(Y_mat)
  y_names <- colnames(Y_mat)
  if (is.null(y_names)) y_names <- paste0("y", seq_len(M))

  ncores <- .check_ncores(ncores)
  fspec <- .parse_family(family)
  use_df <- !fspec$known_phi && (fspec$id %in% c(0L, 3L, 4L))

  coef_list <- vector("list", M)
  rows_list <- vector("list", M)

  for (k in seq_len(M)) {
    # Slice one column at a time so huge sparse scRNA-seq Y matrices are never densified!
    yk <- as.numeric(Y_mat[, k])
    ok <- is.finite(yk)
    Xk <- if (all(ok)) X_mat else X_mat[ok, , drop = FALSE]
    yk_ok <- yk[ok]
    wk <- if (is.null(weights)) NULL else if (is.matrix(weights)) weights[ok, min(k, ncol(weights))] else weights[ok]
    ok_off <- if (is.null(offset)) NULL else if (is.matrix(offset)) offset[ok, min(k, ncol(offset))] else offset[ok]

    if (identical(ic, "none")) {
      fk <- autoglm_fit(Xk, yk_ok, family = family, weights = wk, offset = ok_off,
                        add_intercept = add_int, ncores = ncores, compute_vcov = TRUE, ...)
      b <- fk$coefficients
      se <- sqrt(pmax(0, diag(fk$vcov)))
      stat <- ifelse(se > 0, b / se, 0)
      pv <- if (use_df) 2 * stats::pt(-abs(stat), df = max(1L, fk$df.residual)) else 2 * stats::pnorm(-abs(stat))
      sel_flag <- rep(TRUE, length(b))
    } else {
      X_no_int <- if (!add_int && identical(colnames(Xk)[1L], "(Intercept)")) Xk[, -1L, drop = FALSE] else Xk
      fk <- .autoreg_core(X_no_int, yk_ok, family = family, weights = wk, offset = ok_off,
                    intercept = isTRUE(intercept), ic = ic, ncores = ncores, keep_data = TRUE, ...)
      b <- as.numeric(fk$coefficients[, 1L])
      names(b) <- rownames(fk$coefficients)
      V <- vcov(fk, type = "model")
      se <- sqrt(pmax(0, diag(V)))
      stat <- ifelse(se > 0, b / se, 0)
      pv <- ifelse(b != 0 & se > 0,
                   if (use_df) 2 * stats::pt(-abs(stat), df = max(1L, df.residual(fk))) else 2 * stats::pnorm(-abs(stat)),
                   1.0)
      sel_flag <- (b != 0)
    }
    coef_list[[k]] <- b
    keep_terms <- if (is.null(focal)) {
      which(names(b) != "(Intercept)")
    } else if (is.character(focal)) {
      which(names(b) %in% focal)
    } else as.integer(focal)
    if (length(keep_terms)) {
      rows_list[[k]] <- data.frame(
        outcome = y_names[k],
        term = names(b)[keep_terms],
        estimate = unname(b[keep_terms]),
        std_error = unname(se[keep_terms]),
        statistic = unname(stat[keep_terms]),
        p_value = unname(pv[keep_terms]),
        selected = unname(sel_flag[keep_terms]),
        stringsAsFactors = FALSE
      )
    }
  }

  res_df <- do.call(rbind, rows_list)
  if (!is.null(res_df) && nrow(res_df) > 0L) {
    # Adjust p-values per term across all M outcomes
    res_df$p_adjusted <- NA_real_
    for (tm in unique(res_df$term)) {
      idx <- which(res_df$term == tm)
      res_df$p_adjusted[idx] <- stats::p.adjust(res_df$p_value[idx], method = p_adjust)
    }
    rownames(res_df) <- NULL
  } else {
    res_df <- data.frame()
  }
  B_mat <- do.call(cbind, coef_list)
  colnames(B_mat) <- y_names

  list(
    results = res_df,
    coefficients = B_mat,
    elapsed = as.numeric(proc.time()[3L] - t0)
  )
}
