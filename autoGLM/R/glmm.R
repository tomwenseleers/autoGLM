# =============================================================================
# glmm.R — Fast C++17 OpenMP Generalised Linear Mixed Models & Phylogenetic
#          GLMMs with Automatic Feature Selection (autoglmm_fit, autoglmm,
#          autopglmm, autoglmm_many, average_effects, ranef, VarCorr)
#          + Full emmeans / marginaleffects / DHARMa / broom Interoperability
# =============================================================================

# Lightweight zero-dependency lme4-style formula parser:
# Splits `y ~ x1 + x2 + (1 | g1) + (1 + x1 | g2) + (1 | a/b)` into:
#   - fixed_formula: `y ~ x1 + x2`
#   - re_terms: list of list(lhs_formula, grp_expr, grp_name)
.parse_re_formula <- function(formula) {
  find_bars <- function(term) {
    if (is.name(term) || !is.language(term)) return(list())
    if (length(term) == 2L && identical(term[[1L]], as.name("("))) {
      inner <- term[[2L]]
      if (is.call(inner) && (identical(inner[[1L]], as.name("|")) || identical(inner[[1L]], as.name("||")))) {
        return(list(list(lhs = inner[[2L]], rhs = inner[[3L]], diag = identical(inner[[1L]], as.name("||")))))
      }
      return(find_bars(inner))
    }
    if (is.call(term) && (identical(term[[1L]], as.name("|")) || identical(term[[1L]], as.name("||")))) {
      return(list(list(lhs = term[[2L]], rhs = term[[3L]], diag = identical(term[[1L]], as.name("||")))))
    }
    res <- list()
    for (i in seq_along(term)[-1L]) res <- c(res, find_bars(term[[i]]))
    res
  }
  strip_bars <- function(term) {
    if (is.name(term) || !is.language(term)) return(term)
    if (length(term) == 2L && identical(term[[1L]], as.name("("))) {
      inner <- term[[2L]]
      if (is.call(inner) && (identical(inner[[1L]], as.name("|")) || identical(inner[[1L]], as.name("||")))) {
        return(NULL)
      }
    }
    if (is.call(term) && (identical(term[[1L]], as.name("|")) || identical(term[[1L]], as.name("||")))) {
      return(NULL)
    }
    if (is.call(term) && (identical(term[[1L]], as.name("+")) || identical(term[[1L]], as.name("-")))) {
      a <- strip_bars(term[[2L]])
      b <- strip_bars(term[[3L]])
      if (is.null(a)) return(b)
      if (is.null(b)) return(a)
      term[[2L]] <- a
      term[[3L]] <- b
      return(term)
    }
    term
  }

  rhs <- formula[[length(formula)]]
  raw_bars <- find_bars(rhs)
  # Expand nested `(lhs | a/b)` into `(lhs | a)` + `(lhs | a:b)`
  re_terms <- list()
  for (bar in raw_bars) {
    if (is.call(bar$rhs) && identical(bar$rhs[[1L]], as.name("/"))) {
      g1 <- bar$rhs[[2L]]
      g2 <- bar$rhs[[3L]]
      re_terms[[length(re_terms) + 1L]] <- list(
        lhs_formula = stats::as.formula(call("~", bar$lhs), env = environment(formula)),
        rhs_expr = g1,
        grp_name = deparse(g1),
        diag = bar$diag
      )
      nested_expr <- call(":", g1, g2)
      re_terms[[length(re_terms) + 1L]] <- list(
        lhs_formula = stats::as.formula(call("~", bar$lhs), env = environment(formula)),
        rhs_expr = nested_expr,
        grp_name = paste0(deparse(g1), ":", deparse(g2)),
        diag = bar$diag
      )
    } else {
      re_terms[[length(re_terms) + 1L]] <- list(
        lhs_formula = stats::as.formula(call("~", bar$lhs), env = environment(formula)),
        rhs_expr = bar$rhs,
        grp_name = deparse(bar$rhs),
        diag = bar$diag
      )
    }
  }
  fixed_rhs <- strip_bars(rhs)
  if (is.null(fixed_rhs)) fixed_rhs <- 1
  fixed_formula <- if (length(formula) == 3L) {
    stats::as.formula(call("~", formula[[2L]], fixed_rhs), env = environment(formula))
  } else {
    stats::as.formula(call("~", fixed_rhs), env = environment(formula))
  }
  list(fixed_formula = fixed_formula, re_terms = re_terms)
}

# Evaluate grouping factor expression (handles `g` or interaction `a:b`) against data
.eval_group_factor <- function(expr, data) {
  if (is.call(expr) && identical(expr[[1L]], as.name(":"))) {
    f1 <- .eval_group_factor(expr[[2L]], data)
    f2 <- .eval_group_factor(expr[[3L]], data)
    return(interaction(f1, f2, drop = TRUE, sep = ":"))
  }
  val <- eval(expr, envir = data, enclos = parent.frame())
  droplevels(as.factor(val))
}

#' Ultra-Fast Compiled C++17 OpenMP GLMM Engine (Zero Formula Overhead)
#'
#' Direct matrix-level GLMM solver bypassing R formula parsing completely—ideal
#' for large-scale datasets (\eqn{n = 10^4\text{--}10^6}) and high-speed
#' benchmarking against \pkg{turboglmm}, \pkg{glmmTMB}, and \pkg{lme4}.
#' Automatically dispatches across four specialized C++17 OpenMP solvers:
#' \itemize{
#'   \item \strong{1-level Gaussian random intercepts:} Exact \eqn{O(q p^2)}
#'     profiled REML/ML via Woodbury reduction (independent of \eqn{n} after one
#'     OpenMP pass!).
#'   \item \strong{1-level / random-slope GLMMs:} Embarrassingly parallel
#'     OpenMP block-diagonal Schur-complement joint Newton + Fellner--Schall
#'     REML, with optional 9-point adaptive Gauss--Hermite quadrature (\code{nAGQ}).
#'   \item \strong{Multi-way crossed GLMMs (\code{"schur"}):} Analytical
#'     \eqn{O(n)} elimination of the largest grouping factor + LAPACK
#'     \code{dpotrf} on the compressed Schur complement.
#'   \item \strong{Ultra-large crossed GLMMs (\code{"iterative"}):} Matrix-free
#'     OpenMP Block-Jacobi PCG + Rademacher Hutchinson trace estimation.
#' }
#'
#' @param X Fixed-effect design matrix (\code{n x p}, including intercept column
#'   unless \code{add_intercept = TRUE}).
#' @param y Numeric response vector of length \code{n}.
#' @param groups Either a single factor/integer vector of length \code{n} (for
#'   1-level grouping) OR a list / data frame of \eqn{K \ge 1} grouping vectors
#'   (for crossed random intercepts).
#' @param Z_re Optional \code{n x d} numeric random-effect design matrix when
#'   \code{groups} is a single grouping factor (defaults to a column of ones for
#'   random intercepts).
#' @param family Any GLM family supported by \code{\link{autoglm_fit}}.
#' @param weights,offset Optional observation weights and link-scale offsets.
#' @param add_intercept Logical; prepend an intercept column to \code{X}
#'   (default \code{FALSE}).
#' @param reml Logical; use REML (\code{TRUE}, default) or ML (\code{FALSE}).
#' @param solver Solver backend: \code{"auto"} (default), \code{"block"},
#'   \code{"schur"}, or \code{"iterative"}.
#' @param nAGQ Number of adaptive Gauss--Hermite quadrature points for 1-level
#'   random-intercept non-Gaussian models (\code{1L} = Laplace [default];
#'   \code{9L} = 9-point aGH).
#' @param disp_X Optional dispersion design matrix for covariate-dependent dispersion.
#' @param max_outer Maximum outer REML/Laplace iterations (default \code{30L}).
#' @param tol Relative variance-component convergence tolerance (default \code{1e-4}).
#' @param n_probes Number of Rademacher probes when \code{solver = "iterative"}
#'   (default \code{24L}).
#' @param ncores Number of OpenMP threads.
#' @return A list containing fixed effects \code{coefficients}, marginal
#'   \code{vcov}, \code{ranef}, \code{VarCorr}, \code{dispersion}, \code{theta},
#'   \code{eta_cond}, \code{eta_marg}, \code{fitted_cond}, \code{fitted_marg},
#'   \code{logLik}, \code{solver}, \code{converged}, and \code{elapsed}.
#' @example examples/autoglmm_fit.R
#' @export
autoglmm_fit <- function(X, y, groups, Z_re = NULL,
                         family = stats::gaussian(),
                         weights = NULL, offset = NULL,
                         add_intercept = FALSE,
                         reml = TRUE,
                         solver = c("auto", "block", "schur", "iterative"),
                         nAGQ = 1L, disp_X = NULL,
                         max_outer = 30L, tol = 1e-4, n_probes = 24L,
                         ncores = NULL) {
  t0 <- proc.time()[3L]
  solver <- match.arg(solver)
  ncores <- .check_ncores(ncores)
  fspec <- .parse_family(family)

  if (!is.matrix(X)) X <- as.matrix(X)
  if (storage.mode(X) != "double") storage.mode(X) <- "double"
  n <- nrow(X)
  y <- as.numeric(y)
  if (length(y) != n) stop("nrow(X) and length(y) must match.", call. = FALSE)

  if (isTRUE(add_intercept)) {
    X <- cbind(`(Intercept)` = 1.0, X)
  }
  p <- ncol(X)
  cnames <- colnames(X)
  if (is.null(cnames)) cnames <- paste0("x", seq_len(p))

  wt_v <- if (is.null(weights)) rep(1.0, n) else rep_len(as.numeric(weights), n)
  off_v <- if (is.null(offset)) rep(0.0, n) else rep_len(as.numeric(offset), n)

  # Normalise `groups` to a named list of factors
  if (!is.list(groups)) {
    grp_list <- list(group = droplevels(as.factor(groups)))
  } else {
    grp_list <- lapply(groups, function(g) droplevels(as.factor(g)))
    if (is.null(names(grp_list))) names(grp_list) <- paste0("group", seq_along(grp_list))
  }
  K <- length(grp_list)
  q_vec <- vapply(grp_list, nlevels, integer(1L))
  g_names <- names(grp_list)

  # Warm-start beta & initial nuisance parameters via ultra-fast autoglm_fit()
  init_glm <- autoglm_fit(X, y, family = family, weights = wt_v, offset = off_v,
                          add_intercept = FALSE, ncores = ncores, compute_vcov = FALSE)
  beta_init <- as.numeric(init_glm$coefficients)
  phi_cur <- init_glm$dispersion
  theta_cur <- if (!is.null(init_glm$theta)) init_glm$theta else fspec$theta
  phi_vec <- rep(if (fspec$id %in% c(0L, 3L, 4L, 8L, 9L, 10L, 11L)) phi_cur else 1.0, n)

  need_nuis_outer <- (!is.null(disp_X)) ||
    (fspec$id == 5L && isTRUE(fspec$auto_theta)) ||
    (fspec$id %in% c(8L, 9L, 10L) && isTRUE(fspec$auto_phi)) ||
    (fspec$id == 11L && (isTRUE(fspec$auto_theta) || isTRUE(fspec$auto_phi)))
  n_nuis <- if (need_nuis_outer) 3L else 1L
  disp_coef <- NULL

  res <- NULL
  re_info <- NULL

  for (nit in seq_len(n_nuis)) {
    if (K == 1L) {
      # Path A: 1-level random intercepts or random slopes
      Zmat <- if (is.null(Z_re)) {
        matrix(1.0, n, 1L, dimnames = list(NULL, "(Intercept)"))
      } else {
        zm <- as.matrix(Z_re); storage.mode(zm) <- "double"
        if (is.null(colnames(zm))) colnames(zm) <- paste0("z", seq_len(ncol(zm)))
        zm
      }
      gid0 <- as.integer(grp_list[[1L]]) - 1L
      res <- glmm_block_cpp(
        X = X, y = y, O = off_v, wt = wt_v, phi_vec = phi_vec,
        Z_re = Zmat, grp_id = gid0, q = q_vec[1L],
        fid = fspec$id, lid = fspec$link_id, theta = theta_cur,
        beta_init = beta_init, reml = isTRUE(reml),
        nAGQ = as.integer(nAGQ), max_outer = as.integer(max_outer),
        tol = as.numeric(tol), ncores = ncores
      )
      rownames(res$ranef) <- levels(grp_list[[1L]])
      colnames(res$ranef) <- colnames(Zmat)
      dimnames(res$Sigma) <- list(colnames(Zmat), colnames(Zmat))
      ranef_out <- stats::setNames(list(as.data.frame(res$ranef)), g_names[1L])
      vc_out <- stats::setNames(list(res$Sigma), g_names[1L])
      # Per-observation total random-effect variance z_i' Sigma z_i for exact GH marginalisation
      var_u <- as.numeric(rowSums((Zmat %*% res$Sigma) * Zmat))
      re_info <- list(K = 1L, Z_cols = colnames(Zmat), ranef = ranef_out,
                      VarCorr = vc_out, var_u = var_u, levels = lapply(grp_list, levels))
    } else {
      # Path B (Block-Schur) or Path C (Matrix-Free PCG) for K >= 2 crossed random intercepts
      ord_k <- order(q_vec) # Largest factor goes LAST for maximum Schur reduction!
      grp_ord <- grp_list[ord_k]
      q_ord <- q_vec[ord_k]
      M_small <- sum(q_ord[-K])
      use_iter <- (solver == "iterative") || (solver == "auto" && M_small > 2000L)

      Gmat <- matrix(0L, n, K)
      for (r in seq_len(K)) Gmat[, r] <- as.integer(grp_ord[[r]]) - 1L

      if (use_iter) {
        res <- glmm_crossed_pcg_cpp(
          X = X, y = y, O = off_v, wt = wt_v, phi_vec = phi_vec,
          grp_mat = Gmat, q_vec = q_ord, fid = fspec$id, lid = fspec$link_id,
          theta = theta_cur, beta_init = beta_init, reml = isTRUE(reml),
          max_outer = as.integer(max_outer), tol = as.numeric(tol),
          n_probes = as.integer(n_probes), ncores = ncores
        )
      } else {
        res <- glmm_crossed_schur_cpp(
          X = X, y = y, O = off_v, wt = wt_v, phi_vec = phi_vec,
          grp_mat = Gmat, q_vec = q_ord, fid = fspec$id, lid = fspec$link_id,
          theta = theta_cur, beta_init = beta_init, reml = isTRUE(reml),
          max_outer = as.integer(max_outer), tol = as.numeric(tol),
          ncores = ncores
        )
      }
      # Restore original factor order
      inv_ord <- order(ord_k)
      ranef_out <- vector("list", K)
      vc_out <- vector("list", K)
      names(ranef_out) <- names(vc_out) <- g_names
      for (r in seq_len(K)) {
        idx_r <- inv_ord[r]
        df_u <- data.frame(`(Intercept)` = as.numeric(res$ranef_list[[idx_r]]),
                           row.names = levels(grp_list[[r]]), check.names = FALSE)
        ranef_out[[r]] <- df_u
        sig_m <- matrix(res$sigma2_re[idx_r], 1L, 1L, dimnames = list("(Intercept)", "(Intercept)"))
        vc_out[[r]] <- sig_m
      }
      var_u <- rep(sum(res$sigma2_re), n)
      re_info <- list(K = K, ranef = ranef_out, VarCorr = vc_out,
                      var_u = var_u, levels = lapply(grp_list, levels))
    }

    beta_init <- as.numeric(res$coefficients)
    if (!need_nuis_outer) break
    if (!is.null(disp_X)) {
      dfit <- .fit_disp_submodel(y, res$fitted_cond, wt_v, disp_X, fspec, theta_cur, ncores)
      disp_coef <- dfit$coefficients
      phi_vec <- dfit$phi_vec
      phi_cur <- mean(phi_vec)
    } else {
      nuis <- .profile_family_nuisance(y, res$fitted_cond, wt_v, fspec, phi_cur, theta_cur, ncores)
      phi_cur <- nuis$phi
      theta_cur <- nuis$theta
      phi_vec <- rep(phi_cur, n)
    }
  }

  beta_hat <- stats::setNames(as.numeric(res$coefficients), cnames)
  V_hat <- res$vcov
  dimnames(V_hat) <- list(cnames, cnames)

  # Exact 9-point Gauss-Hermite population-averaged marginal predictions!
  mu_marg <- gh_marginal_pred_cpp(as.numeric(res$eta_marg), re_info$var_u,
                                  fspec$id, fspec$link_id, ncores)

  list(
    coefficients = beta_hat,
    vcov = V_hat,
    ranef = re_info$ranef,
    VarCorr = re_info$VarCorr,
    var_u = re_info$var_u,
    dispersion = if (fspec$id %in% c(0L, 3L)) res$dispersion else phi_cur,
    dispersion_vec = if (!is.null(disp_X)) phi_vec else NULL,
    disp_coefficients = disp_coef,
    theta = if (fspec$id %in% c(5L, 11L)) theta_cur else NULL,
    eta_cond = as.numeric(res$eta_cond),
    eta_marg = as.numeric(res$eta_marg),
    fitted_cond = as.numeric(res$fitted_cond),
    fitted_marg = as.numeric(mu_marg),
    logLik = as.numeric(res$logLik),
    reml = isTRUE(reml),
    nAGQ = as.integer(nAGQ),
    iter = as.integer(res$iter),
    converged = isTRUE(res$converged),
    solver = res$solver,
    family = fspec$f,
    fspec = fspec,
    group_names = g_names,
    group_levels = re_info$levels,
    elapsed = as.numeric(proc.time()[3L] - t0)
  )
}

# =============================================================================
# autoglmm() — Generalised linear mixed model with automatic feature selection
# =============================================================================

#' Generalised Linear Mixed Model with Automatic Feature Selection
#'
#' Fits a Generalised Linear Mixed Model (GLMM) with \pkg{lme4}/\pkg{turboglmm}
#' random-effect syntax (\code{(1 | grp)}, \code{(1 + x | grp)}, nested
#' \code{(1 | a/b)}, and crossed \code{(1 | a) + (1 | b)}) alongside unified
#' \eqn{L_0} fixed-effect / group selection (\code{ic = "prediction"},
#' \code{"support"}, or \code{"fdr"})—or pure high-speed GLMM estimation
#' (\code{ic = "none"} / \code{select = FALSE}). Supports both a convenient
#' formula interface and a zero-formula-overhead matrix interface, plus full
#' \pkg{emmeans}, \pkg{marginaleffects}, \pkg{DHARMa}, and exact 9-point
#' Gauss--Hermite population-averaged marginal effects via
#' \code{\link{average_effects}}.
#'
#' @param x A mixed-model \code{formula} (e.g. \code{y ~ x1 + x2 + (1 | site)})
#'   or a fixed-effect design matrix \code{X}.
#' @param ... Arguments passed to the formula or matrix method.
#' @return An object of class \code{"autoglmm"}.
#' @seealso \code{\link{autoglmm_fit}}, \code{\link{autopglmm}},
#'   \code{\link{average_effects}}, \code{\link{autoglm}}.
#' @example examples/autoglmm.R
#' @export
autoglmm <- function(x, ...) UseMethod("autoglmm")

#' @param data Data frame containing variables in \code{x}.
#' @param family Any GLM family supported by \code{\link{autoglm}}.
#' @param ic Information criterion for fixed-effect selection:
#'   \code{"prediction"} (default), \code{"support"}, \code{"fdr"},
#'   \code{"bic"}, \code{"ebic"}, \code{"gic"}, \code{"aic"}, or \code{"none"}
#'   (pure unpenalised GLMM matching \pkg{turboglmm}/\pkg{glmmTMB}/\pkg{lme4}).
#' @param select Logical convenience toggle; \code{select = FALSE} sets \code{ic = "none"}.
#' @param always Optional compulsory fixed-effect term names or one-sided formula.
#' @param dispformula Optional one-sided formula for covariate-dependent dispersion.
#' @param ziformula Optional one-sided formula for covariate-dependent zero inflation.
#' @param hierarchy Logical; enforce strong marginality hierarchy on fixed-effect
#'   interactions (default \code{TRUE}).
#' @param reml Logical; use REML (\code{TRUE}, default) or ML (\code{FALSE}).
#' @param solver Backend solver: \code{"auto"} (default), \code{"block"},
#'   \code{"schur"}, or \code{"iterative"}.
#' @param nAGQ Adaptive Gauss--Hermite points for 1-level random-intercept
#'   non-Gaussian GLMMs (\code{1L} = Laplace [default]; \code{9L} = 9-pt aGH).
#' @param weights,offset,subset,na.action Standard R model-frame arguments.
#' @param alpha Nominal FWER/FDR level when selecting features (default \code{0.05}).
#' @param ncores Number of OpenMP CPU threads.
#' @rdname autoglmm
#' @export
autoglmm.formula <- function(x, data, family = stats::gaussian(),
                             ic = c("prediction", "support", "fdr",
                                    "gic", "bic", "ebic", "aic", "custom", "none"),
                             select = TRUE, always = NULL,
                             dispformula = NULL, ziformula = NULL,
                             hierarchy = TRUE, reml = TRUE,
                             solver = c("auto", "block", "schur", "iterative"),
                             nAGQ = 1L, weights = NULL, offset = NULL,
                             subset = NULL, na.action = stats::na.omit,
                             alpha = 0.05, ncores = NULL, ...) {
  t0 <- proc.time()[3L]
  ic <- match.arg(ic)
  if (!isTRUE(select)) ic <- "none"
  solver <- match.arg(solver)

  parsed <- .parse_re_formula(x)
  if (length(parsed$re_terms) == 0L) {
    # No random effects present: delegate cleanly to autoglm.formula!
    return(autoglm.formula(
      x = x, data = data, family = family, ic = ic, select = select,
      always = always, dispformula = dispformula, ziformula = ziformula,
      hierarchy = hierarchy, weights = weights, offset = offset,
      subset = subset, na.action = na.action, alpha = alpha, ncores = ncores, ...
    ))
  }

  # Fast single-pass model frame (handles optional sparseMatrix LHS too!)
  sp_lhs <- .extract_sparse_lhs(parsed$fixed_formula, data)
  mf_fix_call <- list(formula = sp_lhs$formula, data = data, na.action = na.action)
  if (!is.null(subset)) mf_fix_call$subset <- subset
  mf_fix <- do.call(stats::model.frame, mf_fix_call)
  na_act <- attr(mf_fix, "na.action")
  if (length(na_act) > 0L || !is.null(subset)) {
    keep_idx <- seq_len(nrow(data))
    if (!is.null(subset)) keep_idx <- keep_idx[eval(substitute(subset), data, parent.frame())]
    if (length(na_act) > 0L) keep_idx <- keep_idx[-as.integer(na_act)]
    data_sub <- data[keep_idx, , drop = FALSE]
  } else {
    keep_idx <- NULL
    data_sub <- data
  }

  tt_fix <- stats::terms(mf_fix)
  if (isTRUE(sp_lhs$is_sparse_lhs)) {
    y_raw <- sp_lhs$y
    if (!is.null(keep_idx)) y_raw <- y_raw[keep_idx, , drop = FALSE]
    y <- as.numeric(y_raw[, 1L])
  } else {
    y <- stats::model.response(mf_fix)
  }
  off <- stats::model.offset(mf_fix)
  if (is.null(off) && !is.null(offset)) off <- offset
  wt <- stats::model.weights(mf_fix)
  if (is.null(wt) && !is.null(weights)) wt <- weights

  fspec_pre <- tryCatch(.parse_family(family), error = function(e) NULL)
  if (is.matrix(y) && ncol(y) == 2L && !is.null(fspec_pre) && fspec_pre$id %in% c(2L, 10L)) {
    n_tr <- y[, 1L] + y[, 2L]
    y <- ifelse(n_tr > 0, y[, 1L] / n_tr, 0)
    wt <- if (is.null(wt)) n_tr else wt * n_tr
  }

  X_full <- stats::model.matrix(tt_fix, mf_fix)
  assign_vec <- attr(X_full, "assign")
  contr <- attr(X_full, "contrasts")
  term_labels <- attr(tt_fix, "term.labels")
  has_int <- any(assign_vec == 0L)
  keep <- which(assign_vec > 0L)
  X_sel <- X_full[, keep, drop = FALSE]
  grp_sel <- term_labels[assign_vec[keep]]

  if (inherits(always, "formula")) {
    always <- attr(stats::terms(always, data = data_sub), "term.labels")
  }
  always_cols <- if (!is.null(always)) which(grp_sel %in% always) else NULL

  # Extract grouping factors directly (fast column lookup when simple variable name!)
  grp_list <- lapply(parsed$re_terms, function(rt) {
    if (is.name(rt$rhs_expr) && rt$grp_name %in% names(data_sub)) {
      v <- data_sub[[rt$grp_name]]
      if (is.factor(v)) droplevels(v) else as.factor(v)
    } else {
      .eval_group_factor(rt$rhs_expr, data_sub)
    }
  })
  names(grp_list) <- vapply(parsed$re_terms, `[[`, character(1L), "grp_name")

  Z_re <- NULL
  re_lhs_terms <- NULL
  if (length(parsed$re_terms) == 1L) {
    lhs_f <- parsed$re_terms[[1L]]$lhs_formula
    if (!identical(deparse(lhs_f), "~1")) {
      mf_re <- stats::model.frame(lhs_f, data = data_sub, na.action = stats::na.pass)
      re_lhs_terms <- stats::terms(mf_re)
      Z_re <- stats::model.matrix(re_lhs_terms, mf_re)
    }
  }

  disp_X <- NULL
  if (!is.null(dispformula)) {
    mf_d <- stats::model.frame(dispformula, data = data_sub, na.action = stats::na.pass)
    disp_X <- stats::model.matrix(stats::terms(mf_d), mf_d)
  }
  Z_zi <- NULL
  if (!is.null(ziformula)) {
    mf_z <- stats::model.frame(ziformula, data = data_sub, na.action = stats::na.pass)
    Z_zi <- stats::model.matrix(stats::terms(mf_z), mf_z)
  }

  # Strong marginality parent map for fixed effects
  parent_map <- NULL
  if (isTRUE(hierarchy) && length(term_labels) > 1L) {
    fac <- attr(tt_fix, "factors")
    ord_t <- attr(tt_fix, "order")
    if (is.matrix(fac) && any(ord_t > 1L)) {
      parent_map <- stats::setNames(vector("list", length(term_labels)), term_labels)
      for (j in which(ord_t > 1L)) {
        v_j <- which(fac[, j] > 0L)
        pars <- character(0)
        for (k in seq_along(term_labels)) {
          if (ord_t[k] < ord_t[j] && all(which(fac[, k] > 0L) %in% v_j)) pars <- c(pars, term_labels[k])
        }
        parent_map[[j]] <- pars
      }
    }
  }

  fit <- autoglmm.default(
    x = X_sel, y = y, groups = grp_list, Z_re = Z_re,
    family = family, group = if (length(grp_sel)) grp_sel else NULL,
    always = always_cols, intercept = has_int,
    ic = ic, alpha = alpha, reml = reml, solver = solver, nAGQ = nAGQ,
    weights = wt, offset = off, disp_X = disp_X, Z_zi = Z_zi,
    parent_map = parent_map, ncores = ncores, ...
  )

  fit$formula <- x
  fit$fixed_formula <- parsed$fixed_formula
  fit$terms <- stats::delete.response(tt_fix)
  fit$terms_full <- tt_fix
  fit$xlevels <- stats::.getXlevels(tt_fix, mf_fix)
  fit$contrasts <- contr
  fit$assign <- assign_vec
  fit$na.action <- na_act
  fit$model <- if (nrow(mf_fix) <= 50000L) mf_fix else NULL
  fit$re_terms <- parsed$re_terms
  fit$re_formula_rhs <- paste(vapply(parsed$re_terms, function(rt) {
    paste0("(", sub("^~\\s*", "", paste(deparse(rt$lhs_formula), collapse = " ")), " | ", rt$grp_name, ")")
  }, character(1L)), collapse = " + ")
  fit$re_lhs_terms <- re_lhs_terms
  fit$dispformula <- dispformula
  fit$ziformula <- ziformula
  fit$call <- match.call()
  fit$elapsed <- as.numeric(proc.time()[3L] - t0)
  fit
}

#' @param y Numeric response vector.
#' @param groups Single grouping factor/integer vector or named list of grouping
#'   factors (zero-formula-overhead matrix interface).
#' @param Z_re Optional random-slope matrix when \code{groups} has 1 factor.
#' @param group Optional fixed-effect predictor group labels for \eqn{L_0} group selection.
#' @param intercept Logical; include fixed intercept (default \code{TRUE}).
#' @param disp_X,Z_zi Optional dispersion / zero-inflation design matrices.
#' @param parent_map Optional hierarchy parent map (set automatically in formula mode).
#' @rdname autoglmm
#' @export
autoglmm.default <- function(x, y, groups, Z_re = NULL,
                             family = stats::gaussian(),
                             group = NULL, always = NULL, intercept = TRUE,
                             ic = c("prediction", "support", "fdr",
                                    "gic", "bic", "ebic", "aic", "custom", "none"),
                             select = TRUE, alpha = 0.05,
                             reml = TRUE,
                             solver = c("auto", "block", "schur", "iterative"),
                             nAGQ = 1L, weights = NULL, offset = NULL,
                             disp_X = NULL, Z_zi = NULL, parent_map = NULL,
                             ncores = NULL, ...) {
  t0 <- proc.time()[3L]
  ic <- match.arg(ic)
  if (!isTRUE(select)) ic <- "none"
  solver <- match.arg(solver)
  ncores <- .check_ncores(ncores)

  X <- if (is.matrix(x)) x else as.matrix(x)
  storage.mode(X) <- "double"
  n <- nrow(X); p_orig <- ncol(X)
  y <- as.numeric(y)
  x_names <- colnames(X)
  if (is.null(x_names) && p_orig > 0L) x_names <- paste0("x", seq_len(p_orig))
  colnames(X) <- x_names

  wt_v <- if (is.null(weights)) rep(1.0, n) else rep_len(as.numeric(weights), n)
  off_v <- if (is.null(offset)) rep(0.0, n) else rep_len(as.numeric(offset), n)

  # Optional zero-inflation EM wrapper when family is zip()/zinb() or Z_zi is supplied
  ext_tag <- if (!is.function(family)) attr(family, "aglm_ext") else NULL
  is_zi <- (!is.null(Z_zi)) || identical(ext_tag, "zip") || identical(ext_tag, "zinb")
  if (is_zi) {
    is_zinb <- identical(ext_tag, "zinb") || grepl("^negative binomial", tolower(family$family))
    base_fam <- if (is_zinb) nbinom2(theta = if (isTRUE(attr(family, "aglm_auto_theta"))) NULL else attr(family, "aglm_theta"), link = family$link) else stats::poisson(link = family$link)
    is_zero <- (y <= 1e-12)
    pi0 <- rep(max(0.01, min(0.85, mean(is_zero) - exp(-max(0.5, mean(y[y > 0]))))), n)
    zi_coef <- NULL
    W_em <- wt_v
    fit_cur <- NULL
    for (em_it in seq_len(8L)) {
      fit_cur <- autoglmm.default(
        x = X, y = y, groups = groups, Z_re = Z_re, family = base_fam,
        group = group, always = always, intercept = intercept,
        ic = ic, select = select, alpha = alpha, reml = reml,
        solver = solver, nAGQ = nAGQ, weights = W_em, offset = off_v,
        disp_X = disp_X, Z_zi = NULL, parent_map = parent_map, ncores = ncores, ...
      )
      mu_c <- pmax(fit_cur$fitted.values, 1e-8)
      p_c0 <- if (is_zinb) (fit_cur$theta / (fit_cur$theta + mu_c))^fit_cur$theta else exp(-mu_c)
      tau <- ifelse(is_zero, pi0 / pmax(pi0 + (1 - pi0) * p_c0, 1e-15), 0.0)
      if (!is.null(Z_zi)) {
        Zm <- as.matrix(Z_zi); storage.mode(Zm) <- "double"
        zf <- fast_glm_dense_cpp(Zm, tau, rep(0, n), wt_v, rep(1, n), 2L, 2L, 1.0,
                                 numeric(0), if (all(Zm[, 1L] == 1)) 0L else -1L, 1e-4, TRUE, 25L, 1e-7, 1L, FALSE)
        zi_coef <- stats::setNames(as.numeric(zf$coefficients), colnames(Zm))
        pi_new <- pmax(1e-4, pmin(0.99, as.numeric(zf$fitted)))
      } else {
        pi_new <- rep(max(1e-4, min(0.95, mean(tau))), n)
      }
      W_em <- wt_v * (1.0 - tau)
      if (em_it >= 2L && max(abs(pi_new - pi0)) < 1e-3) { pi0 <- pi_new; break }
      pi0 <- pi_new
    }
    fit_cur$pi0 <- mean(pi0)
    fit_cur$zi_prob <- pi0
    fit_cur$zi_coefficients <- zi_coef
    fit_cur$family <- family
    fit_cur$elapsed <- as.numeric(proc.time()[3L] - t0)
    return(fit_cur)
  }

  # Parse fixed-effect group structure
  alw_idx <- integer(0)
  if (!is.null(always)) {
    alw_idx <- if (is.character(always)) match(always, x_names) else as.integer(always)
    alw_idx <- sort(unique(alw_idx[!is.na(alw_idx) & alw_idx >= 1L & alw_idx <= p_orig]))
  }
  sel_cols_orig <- setdiff(seq_len(p_orig), alw_idx)
  if (is.null(group)) {
    grp_labels <- x_names[sel_cols_orig]
    grp_id_orig <- integer(p_orig)
    if (length(sel_cols_orig)) grp_id_orig[sel_cols_orig] <- seq_along(sel_cols_orig)
  } else {
    g_raw <- as.character(group)
    grp_labels <- unique(g_raw[sel_cols_orig])
    grp_id_orig <- integer(p_orig)
    if (length(sel_cols_orig)) grp_id_orig[sel_cols_orig] <- match(g_raw[sel_cols_orig], grp_labels)
  }
  G <- length(grp_labels)

  X_full <- if (intercept) cbind(`(Intercept)` = 1.0, X) else X
  col_names_full <- colnames(X_full)
  p_full <- ncol(X_full)
  gid_full <- if (intercept) c(0L, grp_id_orig) else grp_id_orig

  # PATH 1: Pure unpenalised GLMM (ic == "none" or G == 0) — ZERO selection overhead!
  if (ic == "none" || G == 0L) {
    gm <- autoglmm_fit(
      X = X_full, y = y, groups = groups, Z_re = Z_re,
      family = family, weights = wt_v, offset = off_v,
      add_intercept = FALSE, reml = reml, solver = solver,
      nAGQ = nAGQ, disp_X = disp_X, ncores = ncores, ...
    )
    out <- structure(list(
      coefficients = gm$coefficients,
      vcov = gm$vcov,
      ranef = gm$ranef,
      VarCorr = gm$VarCorr,
      var_u = gm$var_u,
      support = seq_len(G),
      selected = grp_labels,
      group_id = gid_full,
      group_labels = grp_labels,
      dispersion = gm$dispersion,
      dispersion_vec = gm$dispersion_vec,
      disp_coefficients = gm$disp_coefficients,
      theta = gm$theta,
      eta_cond = gm$eta_cond,
      eta_marg = gm$eta_marg,
      fitted.values = gm$fitted_cond,
      fitted_cond = gm$fitted_cond,
      fitted_marg = gm$fitted_marg,
      logLik = gm$logLik,
      reml = gm$reml,
      nAGQ = gm$nAGQ,
      ic = "none",
      alpha = alpha,
      intercept = intercept,
      family = gm$family,
      fspec = gm$fspec,
      n = n, n_obs = n, p = p_orig, G = G,
      group_names = gm$group_names,
      group_levels = gm$group_levels,
      solver = gm$solver,
      iter = gm$iter,
      converged = gm$converged,
      y = if (n <= 50000L) y else NULL,
      weights = if (n <= 50000L) wt_v else NULL,
      offset = if (n <= 50000L) off_v else NULL,
      X_design = if (n <= 50000L && p_full <= 500L) X_full else NULL,
      elapsed = as.numeric(proc.time()[3L] - t0),
      call = match.call()
    ), class = c("autoglmm", "autoreg"))
    return(out)
  }

  # PATH 2: GLMM with Unified L0 Fixed-Effect / Group Selection!
  # Alternating REML random-effect offset u_hat + compiled .autoreg_core() L0 splicing (2-3 outer rounds)
  # Start from null / mandatory-only GLMM to estimate baseline random effects cleanly
  mand_cols <- which(gid_full == 0L)
  X_base <- if (length(mand_cols)) X_full[, mand_cols, drop = FALSE] else matrix(1.0, n, 1L)
  gm_base <- autoglmm_fit(
    X = X_base, y = y, groups = groups, Z_re = Z_re,
    family = family, weights = wt_v, offset = off_v,
    add_intercept = FALSE, reml = reml, solver = solver,
    nAGQ = 1L, ncores = ncores
  )
  u_off <- gm_base$eta_cond - gm_base$eta_marg
  cur_supp <- integer(0)
  gm_act <- gm_base
  sel_fit <- NULL

  for (r_it in seq_len(3L)) {
    sel_fit <- .autoreg_core(
      X = X, y = y, family = family,
      group = if (!is.null(group)) group else NULL,
      always = if (length(alw_idx)) alw_idx else NULL,
      intercept = intercept, weights = wt_v, offset = off_v + u_off,
      ic = ic, alpha = alpha, parent_map = parent_map, ncores = ncores, ...
    )
    new_supp <- sel_fit$support
    act_cols <- which(gid_full == 0L | gid_full %in% new_supp)
    X_act <- X_full[, act_cols, drop = FALSE]
    gm_act <- autoglmm_fit(
      X = X_act, y = y, groups = groups, Z_re = Z_re,
      family = family, weights = wt_v, offset = off_v,
      add_intercept = FALSE, reml = reml, solver = solver,
      nAGQ = if (r_it == 3L || identical(new_supp, cur_supp)) nAGQ else 1L,
      disp_X = disp_X, ncores = ncores
    )
    u_off <- gm_act$eta_cond - gm_act$eta_marg
    if (identical(new_supp, cur_supp) && r_it >= 2L) break
    cur_supp <- new_supp
  }

  # Embed active fixed effects & marginal vcov into full p_full coordinates (inactive = 0)
  act_cols <- which(gid_full == 0L | gid_full %in% cur_supp)
  b_full <- stats::setNames(numeric(p_full), col_names_full)
  b_full[act_cols] <- gm_act$coefficients
  V_full <- matrix(0.0, p_full, p_full, dimnames = list(col_names_full, col_names_full))
  V_full[act_cols, act_cols] <- gm_act$vcov

  structure(list(
    coefficients = b_full,
    vcov = V_full,
    ranef = gm_act$ranef,
    VarCorr = gm_act$VarCorr,
    var_u = gm_act$var_u,
    support = cur_supp,
    selected = grp_labels[cur_supp],
    group_id = gid_full,
    group_labels = grp_labels,
    dispersion = gm_act$dispersion,
    dispersion_vec = gm_act$dispersion_vec,
    disp_coefficients = gm_act$disp_coefficients,
    theta = gm_act$theta,
    eta_cond = gm_act$eta_cond,
    eta_marg = gm_act$eta_marg,
    fitted.values = gm_act$fitted_cond,
    fitted_cond = gm_act$fitted_cond,
    fitted_marg = gm_act$fitted_marg,
    logLik = gm_act$logLik,
    reml = gm_act$reml,
    nAGQ = gm_act$nAGQ,
    ic = ic,
    alpha = alpha,
    intercept = intercept,
    family = gm_act$family,
    fspec = gm_act$fspec,
    n = n, n_obs = n, p = p_orig, G = G,
    group_names = gm_act$group_names,
    group_levels = gm_act$group_levels,
    solver = gm_act$solver,
    iter = gm_act$iter,
    converged = gm_act$converged,
    y = if (n <= 50000L) y else NULL,
    weights = if (n <= 50000L) wt_v else NULL,
    offset = if (n <= 50000L) off_v else NULL,
    X_design = if (n <= 50000L && p_full <= 500L) X_full else NULL,
    elapsed = as.numeric(proc.time()[3L] - t0),
    call = match.call()
  ), class = c("autoglmm", "autoreg"))
}

# =============================================================================
# autopglmm() — Phylogenetic GLMM with automatic feature selection
# =============================================================================

#' Phylogenetic Generalised Linear Mixed Model with Automatic Feature Selection
#'
#' Fits a univariate Phylogenetic or Pedigree Generalised Linear Mixed Model
#' (PGLMM) across Gaussian, Binomial, Poisson, NB2, NB1, Gamma, Beta,
#' Beta-Binomial, and Tweedie traits using exact spectral REML (Gaussian) or
#' compiled C++17 OpenMP Laplace-Newton + spectral-EM REML (non-Gaussian),
#' paired with unified \eqn{L_0} fixed-effect / group selection
#' (\code{ic = "prediction"}, \code{"support"}, \code{"fdr"}, or \code{"none"}).
#' Supports both formula and zero-formula-overhead matrix interfaces plus full
#' \pkg{emmeans}, \pkg{marginaleffects}, and \pkg{DHARMa} integration.
#'
#' @param x A model \code{formula} or fixed-effect design matrix \code{X}.
#' @param ... Arguments passed to the formula or matrix method.
#' @return An object of class \code{c("autopglmm", "autoglmm")}.
#' @example examples/autopglmm.R
#' @export
autopglmm <- function(x, ...) UseMethod("autopglmm")

#' @param data Data frame ordered by tip labels of \code{phylo} / rows of \code{K}.
#' @param phylo An \code{ape::phylo} phylogenetic tree (supply \code{phylo} or \code{K}).
#' @param K Optional \code{n x n} phylogenetic or pedigree additive relationship matrix.
#' @param family Any GLM family supported by \code{\link{autoglm}}.
#' @param ic Information criterion (default \code{"prediction"}; \code{"none"} for full PGLMM).
#' @param select Logical; set \code{FALSE} for full PGLMM without selection.
#' @param always Optional compulsory fixed-effect terms.
#' @param hierarchy Logical; enforce strong marginality hierarchy (default \code{TRUE}).
#' @param reml Logical; use REML (\code{TRUE}, default) or ML (\code{FALSE}).
#' @param est_resid Logical; include observation-level overdispersion random effect
#'   \eqn{\sigma_e^2 I} in non-Gaussian PGLMMs (default \code{TRUE}).
#' @param weights,offset,subset,na.action Standard R model-frame arguments.
#' @param alpha Nominal FWER/FDR level (default \code{0.05}).
#' @param ncores Number of OpenMP threads.
#' @rdname autopglmm
#' @export
autopglmm.formula <- function(x, data, phylo = NULL, K = NULL,
                              family = stats::gaussian(),
                              ic = c("prediction", "support", "fdr",
                                     "gic", "bic", "ebic", "aic", "custom", "none"),
                              select = TRUE, always = NULL, hierarchy = TRUE,
                              reml = TRUE, est_resid = TRUE,
                              weights = NULL, offset = NULL,
                              subset = NULL, na.action = stats::na.omit,
                              alpha = 0.05, ncores = NULL, ...) {
  t0 <- proc.time()[3L]
  ic <- match.arg(ic)
  if (!isTRUE(select)) ic <- "none"

  parsed <- .parse_re_formula(x)
  mf_call <- list(formula = parsed$fixed_formula, data = data, na.action = na.action)
  if (!is.null(subset)) mf_call$subset <- subset
  mf <- do.call(stats::model.frame, mf_call)
  tt <- stats::terms(mf)
  y <- stats::model.response(mf)
  off <- stats::model.offset(mf)
  if (is.null(off) && !is.null(offset)) off <- offset
  wt <- stats::model.weights(mf)
  if (is.null(wt) && !is.null(weights)) wt <- weights

  X_full <- stats::model.matrix(tt, mf)
  assign_vec <- attr(X_full, "assign")
  contr <- attr(X_full, "contrasts")
  term_labels <- attr(tt, "term.labels")
  has_int <- any(assign_vec == 0L)
  keep <- which(assign_vec > 0L)
  X_sel <- X_full[, keep, drop = FALSE]
  grp_sel <- term_labels[assign_vec[keep]]

  if (inherits(always, "formula")) {
    always <- attr(stats::terms(always, data = data), "term.labels")
  }
  always_cols <- if (!is.null(always)) which(grp_sel %in% always) else NULL

  parent_map <- NULL
  if (isTRUE(hierarchy) && length(term_labels) > 1L) {
    fac <- attr(tt, "factors"); ord_t <- attr(tt, "order")
    if (is.matrix(fac) && any(ord_t > 1L)) {
      parent_map <- stats::setNames(vector("list", length(term_labels)), term_labels)
      for (j in which(ord_t > 1L)) {
        v_j <- which(fac[, j] > 0L)
        pars <- character(0)
        for (k in seq_along(term_labels)) {
          if (ord_t[k] < ord_t[j] && all(which(fac[, k] > 0L) %in% v_j)) pars <- c(pars, term_labels[k])
        }
        parent_map[[j]] <- pars
      }
    }
  }

  fit <- autopglmm.default(
    x = X_sel, y = y, phylo = phylo, K = K, family = family,
    group = if (length(grp_sel)) grp_sel else NULL, always = always_cols,
    intercept = has_int, ic = ic, select = select, alpha = alpha,
    reml = reml, est_resid = est_resid, weights = wt, offset = off,
    parent_map = parent_map, ncores = ncores, ...
  )
  fit$formula <- x
  fit$fixed_formula <- parsed$fixed_formula
  fit$terms <- stats::delete.response(tt)
  fit$terms_full <- tt
  fit$xlevels <- stats::.getXlevels(tt, mf)
  fit$contrasts <- contr
  fit$assign <- assign_vec
  fit$na.action <- attr(mf, "na.action")
  fit$model <- mf
  fit$call <- match.call()
  fit$elapsed <- as.numeric(proc.time()[3L] - t0)
  fit
}

#' @param y Numeric response vector.
#' @param group Optional fixed-effect group vector.
#' @param intercept Logical; include fixed intercept (default \code{TRUE}).
#' @param parent_map Optional hierarchy parent map.
#' @rdname autopglmm
#' @export
autopglmm.default <- function(x, y, phylo = NULL, K = NULL,
                              family = stats::gaussian(),
                              group = NULL, always = NULL, intercept = TRUE,
                              ic = c("prediction", "support", "fdr",
                                     "gic", "bic", "ebic", "aic", "custom", "none"),
                              select = TRUE, alpha = 0.05,
                              reml = TRUE, est_resid = TRUE,
                              weights = NULL, offset = NULL, parent_map = NULL,
                              ncores = NULL, ...) {
  t0 <- proc.time()[3L]
  ic <- match.arg(ic)
  if (!isTRUE(select)) ic <- "none"
  ncores <- .check_ncores(ncores)
  fspec <- .parse_family(family)

  if (is.null(K)) {
    if (is.null(phylo)) stop("Supply either `phylo` (ape::phylo) or covariance matrix `K`.", call. = FALSE)
    K <- phylo_cov(phylo, model = "brownian")
  }
  K <- as.matrix(K); storage.mode(K) <- "double"
  K <- 0.5 * (K + t(K))
  X <- if (is.matrix(x)) x else as.matrix(x)
  storage.mode(X) <- "double"
  n <- nrow(X); p_orig <- ncol(X)
  y <- as.numeric(y)
  if (nrow(K) != n || ncol(K) != n) stop("K must be n x n matching nrow(X).", call. = FALSE)
  x_names <- colnames(X)
  if (is.null(x_names) && p_orig > 0L) x_names <- paste0("x", seq_len(p_orig))
  colnames(X) <- x_names

  wt_v <- if (is.null(weights)) rep(1.0, n) else rep_len(as.numeric(weights), n)
  off_v <- if (is.null(offset)) rep(0.0, n) else rep_len(as.numeric(offset), n)

  eig <- eigen(K, symmetric = TRUE)
  Q_eig <- eig$vectors
  lam_eig <- pmax(0, eig$values)

  alw_idx <- integer(0)
  if (!is.null(always)) {
    alw_idx <- if (is.character(always)) match(always, x_names) else as.integer(always)
    alw_idx <- sort(unique(alw_idx[!is.na(alw_idx) & alw_idx >= 1L & alw_idx <= p_orig]))
  }
  sel_cols_orig <- setdiff(seq_len(p_orig), alw_idx)
  if (is.null(group)) {
    grp_labels <- x_names[sel_cols_orig]
    grp_id_orig <- integer(p_orig)
    if (length(sel_cols_orig)) grp_id_orig[sel_cols_orig] <- seq_along(sel_cols_orig)
  } else {
    g_raw <- as.character(group)
    grp_labels <- unique(g_raw[sel_cols_orig])
    grp_id_orig <- integer(p_orig)
    if (length(sel_cols_orig)) grp_id_orig[sel_cols_orig] <- match(g_raw[sel_cols_orig], grp_labels)
  }
  G <- length(grp_labels)

  X_full <- if (intercept) cbind(`(Intercept)` = 1.0, X) else X
  col_names_full <- colnames(X_full)
  p_full <- ncol(X_full)
  gid_full <- if (intercept) c(0L, grp_id_orig) else grp_id_orig

  fit_spectral_sub <- function(X_sub) {
    ig <- autoglm_fit(X_sub, y, family = family, weights = wt_v, offset = off_v,
                      add_intercept = FALSE, ncores = ncores, compute_vcov = FALSE)
    phi_v <- rep(if (fspec$id %in% c(0L, 3L, 4L, 8L, 9L, 10L, 11L)) ig$dispersion else 1.0, n)
    th <- if (!is.null(ig$theta)) ig$theta else fspec$theta
    res <- glmm_spectral_cpp(
      X = X_sub, y = y, O = off_v, wt = wt_v, phi_vec = phi_v,
      Q_eig = Q_eig, lam_eig = lam_eig, fid = fspec$id, lid = fspec$link_id,
      theta = th, beta_init = as.numeric(ig$coefficients),
      reml = isTRUE(reml), est_resid = isTRUE(est_resid),
      max_outer = 30L, tol = 1e-4, ncores = ncores
    )
    res$theta_used <- if (fspec$id %in% c(5L, 11L)) th else NULL
    res
  }

  if (ic == "none" || G == 0L) {
    sp <- fit_spectral_sub(X_full)
    cur_supp <- seq_len(G)
    act_cols <- seq_len(p_full)
  } else {
    mand_cols <- which(gid_full == 0L)
    X_base <- if (length(mand_cols)) X_full[, mand_cols, drop = FALSE] else matrix(1.0, n, 1L)
    sp <- fit_spectral_sub(X_base)
    # Extract strictly the phylogenetic component u_phylo (never observation-level noise e_i!)
    get_u_phylo <- function(sp_obj) {
      if (sp_obj$sigma2_g <= 1e-7) return(rep(0.0, n))
      v_r <- crossprod(Q_eig, as.numeric(sp_obj$ranef))
      w_ph <- (sp_obj$sigma2_g * lam_eig) / pmax(1e-8, sp_obj$sigma2_g * lam_eig + max(1e-6, sp_obj$sigma2_e))
      as.numeric(Q_eig %*% (w_ph * v_r))
    }
    u_off <- rep(0.0, n) # Round 1 screens without absorbing covariate signal into random effects!
    cur_supp <- integer(0)
    for (r_it in seq_len(3L)) {
      if (fspec$id == 0L && fspec$link_id == 0L) {
        V_cur <- sp$sigma2_g * K + max(1e-6, sp$sigma2_e) * diag(n)
        sel_fit <- .autoreg_core(X = X, y = y, family = stats::gaussian(),
                           group = if (!is.null(group)) group else NULL,
                           always = if (length(alw_idx)) alw_idx else NULL,
                           intercept = intercept, weights = wt_v, offset = off_v,
                           cov = V_cur, ic = ic, alpha = alpha,
                           parent_map = parent_map, ncores = ncores, ...)
      } else {
        sel_fit <- .autoreg_core(X = X, y = y, family = family,
                           group = if (!is.null(group)) group else NULL,
                           always = if (length(alw_idx)) alw_idx else NULL,
                           intercept = intercept, weights = wt_v, offset = off_v + u_off,
                           ic = ic, alpha = alpha, parent_map = parent_map, ncores = ncores, ...)
      }
      new_supp <- sel_fit$support
      act_cols <- which(gid_full == 0L | gid_full %in% new_supp)
      sp <- fit_spectral_sub(X_full[, act_cols, drop = FALSE])
      u_off <- get_u_phylo(sp)
      if (identical(new_supp, cur_supp) && r_it >= 2L) break
      cur_supp <- new_supp
    }
    act_cols <- which(gid_full == 0L | gid_full %in% cur_supp)
  }

  b_full <- stats::setNames(numeric(p_full), col_names_full)
  b_full[act_cols] <- as.numeric(sp$coefficients)
  V_full <- matrix(0.0, p_full, p_full, dimnames = list(col_names_full, col_names_full))
  V_full[act_cols, act_cols] <- sp$vcov

  var_u <- as.numeric(sp$sigma2_g * diag(K) + (if (fspec$id != 0L && est_resid) sp$sigma2_e else 0))
  mu_marg <- gh_marginal_pred_cpp(as.numeric(sp$eta_marg), var_u, fspec$id, fspec$link_id, ncores)
  tip_names <- if (!is.null(rownames(K))) rownames(K) else paste0("obs", seq_len(n))
  ranef_out <- list(phylo = data.frame(`(Intercept)` = as.numeric(sp$ranef),
                                       row.names = tip_names, check.names = FALSE))
  vc_out <- list(phylo = matrix(sp$sigma2_g, 1L, 1L, dimnames = list("(Intercept)", "(Intercept)")))

  structure(list(
    coefficients = b_full,
    vcov = V_full,
    ranef = ranef_out,
    VarCorr = vc_out,
    var_u = var_u,
    sigma2_g = sp$sigma2_g,
    sigma2_e = sp$sigma2_e,
    h2 = sp$h2,
    support = cur_supp,
    selected = grp_labels[cur_supp],
    group_id = gid_full,
    group_labels = grp_labels,
    dispersion = sp$dispersion,
    theta = sp$theta_used,
    eta_cond = as.numeric(sp$eta_cond),
    eta_marg = as.numeric(sp$eta_marg),
    fitted.values = as.numeric(sp$fitted_cond),
    fitted_cond = as.numeric(sp$fitted_cond),
    fitted_marg = as.numeric(mu_marg),
    logLik = as.numeric(sp$logLik),
    reml = isTRUE(reml),
    nAGQ = 1L,
    ic = ic,
    alpha = alpha,
    intercept = intercept,
    family = fspec$f,
    fspec = fspec,
    n = n, n_obs = n, p = p_orig, G = G,
    group_names = "phylo",
    group_levels = list(phylo = tip_names),
    solver = sp$solver,
    iter = as.integer(sp$iter),
    converged = isTRUE(sp$converged),
    y = y, weights = wt_v, offset = off_v, X_design = X_full,
    elapsed = as.numeric(proc.time()[3L] - t0),
    call = match.call()
  ), class = c("autopglmm", "autoglmm", "autoreg"))
}

# =============================================================================
# autoglmm_many() — High-Throughput Multi-Outcome GLMM Screening
# =============================================================================

#' High-Throughput Multi-Outcome GLMM Screening
#'
#' Fits the same mixed model across many response columns in \code{Y} (dense
#' \code{matrix} or sparse \code{Matrix::dgCMatrix}, sliced one column at a time
#' with zero full-matrix densification) using our compiled C++17 OpenMP GLMM
#' engine, returning a tidy inference table with multiplicity-adjusted
#' \eqn{p}-values. Accepts either a one-sided mixed-model formula
#' (\code{~ x1 + x2 + (1 | site)}) with \code{data} (parsed once outside the
#' outcome loop) or a direct matrix \code{X} with \code{groups}.
#'
#' @param formula One-sided mixed-model formula (e.g. \code{~ x1 + x2 + (1 | site)})
#'   or a numeric fixed-effect design matrix \code{X}.
#' @param Y Outcome matrix (\code{n x M}), dense \code{matrix} or sparse
#'   \code{Matrix::sparseMatrix} (sliced column-by-column without densifying).
#' @param data Data frame containing predictors and grouping factors (when
#'   \code{formula} is a formula).
#' @param groups Optional grouping factor or list of factors (when \code{formula}
#'   is a matrix \code{X}).
#' @param Z_re Optional random-slope design matrix (when \code{formula} is a matrix).
#' @param family GLM family (default \code{gaussian()}).
#' @param ic Fixed-effect selection criterion (default \code{"none"}).
#' @param focal Optional focal predictor name(s) to extract.
#' @param p_adjust Multiplicity adjustment method (default \code{"BH"}).
#' @param reml Logical; use REML (\code{TRUE}, default) or ML (\code{FALSE}).
#' @param weights,offset Optional observation weights and offsets (vector or
#'   \code{n x M} matrix).
#' @param intercept Logical; prepend intercept when \code{formula} is a matrix
#'   without an intercept column (default \code{TRUE}).
#' @param ncores Number of OpenMP threads.
#' @param ... Additional arguments passed to \code{\link{autoglmm_fit}} or
#'   \code{\link{autoglmm}}.
#' @return A list with \code{results} (tidy data frame), \code{coefficients}
#'   (\code{p x M} matrix), and \code{elapsed}.
#' @example examples/autoglmm_many.R
#' @export
autoglmm_many <- function(formula, Y, data = NULL, groups = NULL, Z_re = NULL,
                          family = stats::gaussian(),
                          ic = "none", focal = NULL, p_adjust = "BH",
                          reml = TRUE, weights = NULL, offset = NULL,
                          intercept = TRUE, ncores = NULL, ...) {
  t0 <- proc.time()[3L]
  Y_is_sp <- inherits(Y, "sparseMatrix")
  if (Y_is_sp) {
    if (!inherits(Y, "dgCMatrix")) Y <- methods::as(Y, "dgCMatrix")
    Y_mat <- Y
  } else {
    Y_mat <- as.matrix(Y); storage.mode(Y_mat) <- "double"
  }
  n <- nrow(Y_mat); M <- ncol(Y_mat)
  y_names <- colnames(Y_mat)
  if (is.null(y_names)) y_names <- paste0("y", seq_len(M))
  ncores <- .check_ncores(ncores)

  # Parse formula ONCE outside the M-outcome loop for zero repeated overhead!
  off_base <- offset
  wt_base <- weights
  if (inherits(formula, "formula")) {
    if (is.null(data)) stop("Supply `data` when `formula` is a formula.", call. = FALSE)
    parsed <- .parse_re_formula(formula)
    if (length(parsed$re_terms) == 0L) {
      return(autoglm_many(X = formula, Y = Y_mat, data = data, family = family,
                          ic = ic, focal = focal, p_adjust = p_adjust,
                          weights = weights, offset = offset, ncores = ncores, ...))
    }
    mf_fix <- stats::model.frame(parsed$fixed_formula, data = data, na.action = stats::na.pass)
    tt_fix <- stats::terms(mf_fix)
    X_full <- stats::model.matrix(tt_fix, mf_fix)
    off_mf <- stats::model.offset(mf_fix)
    if (is.null(off_base) && !is.null(off_mf)) off_base <- off_mf
    wt_mf <- stats::model.weights(mf_fix)
    if (is.null(wt_base) && !is.null(wt_mf)) wt_base <- wt_mf
    grp_list <- lapply(parsed$re_terms, function(rt) {
      if (is.name(rt$rhs_expr) && rt$grp_name %in% names(data)) {
        v <- data[[rt$grp_name]]
        if (is.factor(v)) droplevels(v) else as.factor(v)
      } else {
        .eval_group_factor(rt$rhs_expr, data)
      }
    })
    names(grp_list) <- vapply(parsed$re_terms, `[[`, character(1L), "grp_name")
    Z_use <- NULL
    if (length(parsed$re_terms) == 1L) {
      lhs_f <- parsed$re_terms[[1L]]$lhs_formula
      if (!identical(deparse(lhs_f), "~1")) {
        mf_re <- stats::model.frame(lhs_f, data = data, na.action = stats::na.pass)
        Z_use <- stats::model.matrix(stats::terms(mf_re), mf_re)
      }
    }
    has_int <- any(attr(X_full, "assign") == 0L)
    X_sel <- X_full[, which(attr(X_full, "assign") > 0L), drop = FALSE]
  } else {
    if (is.null(groups)) stop("Supply `groups` when passing a matrix `X` to autoglmm_many().", call. = FALSE)
    X_in <- as.matrix(formula); storage.mode(X_in) <- "double"
    has_int_col <- ncol(X_in) > 0L && (identical(colnames(X_in)[1L], "(Intercept)") || all(X_in[, 1L] == 1.0))
    if (isTRUE(intercept) && !has_int_col) {
      X_full <- cbind(`(Intercept)` = 1.0, X_in)
      X_sel <- X_in
      has_int <- TRUE
    } else {
      X_full <- X_in
      X_sel <- if (has_int_col) X_in[, -1L, drop = FALSE] else X_in
      has_int <- has_int_col
    }
    grp_list <- if (is.list(groups)) groups else list(grp = groups)
    Z_use <- Z_re
  }

  rows_list <- vector("list", M)
  coef_list <- vector("list", M)
  for (k in seq_len(M)) {
    yk <- as.numeric(Y_mat[, k])
    ok <- is.finite(yk)
    all_ok <- all(ok)
    Xk_full <- if (all_ok) X_full else X_full[ok, , drop = FALSE]
    gk <- if (all_ok) grp_list else lapply(grp_list, function(g) droplevels(as.factor(g[ok])))
    Zk <- if (is.null(Z_use) || all_ok) Z_use else Z_use[ok, , drop = FALSE]
    wk <- if (is.null(wt_base)) NULL else if (is.matrix(wt_base)) wt_base[ok, min(k, ncol(wt_base))] else wt_base[ok]
    ok_off <- if (is.null(off_base)) NULL else if (is.matrix(off_base)) off_base[ok, min(k, ncol(off_base))] else off_base[ok]

    if (identical(ic, "none")) {
      fk <- autoglmm_fit(Xk_full, yk[ok], groups = if (length(gk) == 1L) gk[[1L]] else gk,
                         Z_re = Zk, family = family, reml = reml,
                         weights = wk, offset = ok_off, ncores = ncores, ...)
      b <- fk$coefficients
      se <- sqrt(pmax(0, diag(fk$vcov)))
    } else {
      Xk_sel <- if (all_ok) X_sel else X_sel[ok, , drop = FALSE]
      fk <- autoglmm(Xk_sel, yk[ok], groups = if (length(gk) == 1L) gk[[1L]] else gk,
                     Z_re = Zk, family = family, intercept = has_int,
                     ic = ic, reml = reml, weights = wk, offset = ok_off,
                     ncores = ncores, ...)
      b <- coef(fk)
      se <- sqrt(pmax(0, diag(vcov(fk))))
    }
    stat <- ifelse(se > 0, b / se, 0)
    pv <- 2 * stats::pnorm(-abs(stat))
    coef_list[[k]] <- b
    keep_t <- if (is.null(focal)) which(names(b) != "(Intercept)") else which(names(b) %in% focal)
    if (length(keep_t)) {
      rows_list[[k]] <- data.frame(
        outcome = y_names[k],
        term = names(b)[keep_t],
        estimate = unname(b[keep_t]),
        std_error = unname(se[keep_t]),
        statistic = unname(stat[keep_t]),
        p_value = unname(pv[keep_t]),
        selected = unname(b[keep_t] != 0),
        stringsAsFactors = FALSE
      )
    }
  }
  res_df <- do.call(rbind, rows_list)
  if (!is.null(res_df) && nrow(res_df) > 0L) {
    res_df$p_adjusted <- NA_real_
    for (tm in unique(res_df$term)) {
      idx <- which(res_df$term == tm)
      res_df$p_adjusted[idx] <- stats::p.adjust(res_df$p_value[idx], method = p_adjust)
    }
    rownames(res_df) <- NULL
  } else res_df <- data.frame()
  B_mat <- do.call(cbind, coef_list); colnames(B_mat) <- y_names
  list(results = res_df, coefficients = B_mat, elapsed = as.numeric(proc.time()[3L] - t0))
}

# =============================================================================
# Population-Averaged Marginal Effects via Exact 9-Point Gauss-Hermite Quadrature
# =============================================================================

#' Population-Averaged Marginal Effects via Exact 9-Point Gauss--Hermite Quadrature
#'
#' Computes population-averaged marginal effects (average risk/mean differences,
#' ratios, or continuous slopes) for a fitted \code{"autoglmm"} or
#' \code{"autopglmm"} model by integrating over the fitted random-effect
#' distribution with 9-point Gauss--Hermite quadrature (zero Monte Carlo noise)
#' and propagating fixed-effect uncertainty via the exact numerical delta method.
#'
#' @param object A fitted formula-based \code{"autoglmm"} or \code{"autopglmm"} object.
#' @param variable Name of the predictor variable (factor, binary, or continuous)
#'   to evaluate.
#' @param newdata Optional data frame over which to average (defaults to the
#'   fitted model frame).
#' @param contrast For categorical/binary predictors: \code{"difference"}
#'   (default) or \code{"ratio"}.
#' @param level Confidence interval level (default \code{0.95}).
#' @return A data frame with \code{variable}, \code{contrast}, \code{estimate},
#'   \code{std_error}, \code{lower}, \code{upper}, and \code{p_value}.
#' @example examples/average_effects.R
#' @export
average_effects <- function(object, variable, newdata = NULL,
                            contrast = c("difference", "ratio"), level = 0.95) {
  stopifnot(inherits(object, "autoglmm"))
  contrast <- match.arg(contrast)
  df <- if (is.null(newdata)) object$model else newdata
  if (is.null(df) || !(variable %in% names(df))) {
    stop("Supply `newdata` containing `", variable, "` (or fit via formula interface).", call. = FALSE)
  }
  b_hat <- coef(object)
  V_hat <- vcov(object)
  p <- length(b_hat)
  z_crit <- stats::qnorm(1 - (1 - level) / 2)

  # Helper: evaluate average population-averaged mean E[g^{-1}(X b + u)] at parameter vector b
  eval_avg <- function(dat, b_vec) {
    mf <- stats::model.frame(object$terms, data = dat, na.action = stats::na.pass, xlev = object$xlevels)
    Xm <- stats::model.matrix(object$terms, mf, contrasts.arg = object$contrasts)
    off_m <- stats::model.offset(mf)
    if (is.null(off_m)) off_m <- rep(0.0, nrow(Xm))
    eta <- as.numeric(off_m + Xm %*% b_vec)
    vu <- rep_len(mean(object$var_u), length(eta))
    mean(gh_marginal_pred_cpp(eta, vu, object$fspec$id, object$fspec$link_id, 1L))
  }

  delta_ci <- function(fn_b) {
    est <- fn_b(b_hat)
    grad <- numeric(p)
    for (j in seq_len(p)) {
      if (V_hat[j, j] <= 0) next
      eps <- 1e-6 * max(1, abs(b_hat[j]))
      bp <- b_hat; bp[j] <- bp[j] + eps
      bm <- b_hat; bm[j] <- bm[j] - eps
      grad[j] <- (fn_b(bp) - fn_b(bm)) / (2 * eps)
    }
    se <- sqrt(max(0, as.numeric(crossprod(grad, V_hat %*% grad))))
    pv <- if (se > 0) 2 * stats::pnorm(-abs((est - (if (contrast == "ratio") 1 else 0)) / se)) else NA_real_
    c(est = est, se = se, lo = est - z_crit * se, hi = est + z_crit * se, p = pv)
  }

  v <- df[[variable]]
  rows <- list()
  if (is.factor(v) || is.character(v) || is.logical(v) || length(unique(v)) == 2L) {
    lvls <- if (is.factor(v)) levels(v) else sort(unique(v))
    ref_l <- lvls[1L]
    for (lv in lvls[-1L]) {
      d1 <- df; d0 <- df
      if (is.factor(v)) { d1[[variable]] <- factor(lv, levels = lvls); d0[[variable]] <- factor(ref_l, levels = lvls) }
      else { d1[[variable]] <- lv; d0[[variable]] <- ref_l }
      fn_c <- if (contrast == "difference") {
        function(b) eval_avg(d1, b) - eval_avg(d0, b)
      } else {
        function(b) eval_avg(d1, b) / max(1e-12, eval_avg(d0, b))
      }
      st <- delta_ci(fn_c)
      rows[[length(rows) + 1L]] <- data.frame(
        variable = variable,
        contrast = paste0(lv, if (contrast == "difference") " - " else " / ", ref_l),
        estimate = st["est"], std_error = st["se"],
        lower = st["lo"], upper = st["hi"], p_value = st["p"],
        stringsAsFactors = FALSE, row.names = NULL
      )
    }
  } else {
    h_x <- 1e-5 * max(1, stats::sd(v, na.rm = TRUE))
    d1 <- df; d0 <- df
    d1[[variable]] <- v + h_x; d0[[variable]] <- v - h_x
    fn_s <- function(b) (eval_avg(d1, b) - eval_avg(d0, b)) / (2 * h_x)
    st <- delta_ci(fn_s)
    rows[[1L]] <- data.frame(
      variable = variable, contrast = "dY/dX (marginal slope)",
      estimate = st["est"], std_error = st["se"],
      lower = st["lo"], upper = st["hi"], p_value = st["p"],
      stringsAsFactors = FALSE, row.names = NULL
    )
  }
  do.call(rbind, rows)
}

# =============================================================================
# S3 Methods & Ecosystem Adapters (emmeans, marginaleffects, DHARMa, broom)
# for autoglmm / autopglmm
# =============================================================================

#' Extract Random Effects and Variance Components from autoglmm / autopglmm Fits
#'
#' @param object A fitted \code{"autoglmm"} or \code{"autopglmm"} object.
#' @param ... Unused.
#' @return \code{ranef()} returns a named list of data frames of conditional
#'   modes (BLUPs); \code{VarCorr()} returns the named list of variance-covariance
#'   matrices with residual dispersion attribute.
#' @example examples/ranef.R
#' @export
ranef <- function(object, ...) UseMethod("ranef")

#' @rdname ranef
#' @export
ranef.autoglmm <- function(object, ...) object$ranef

#' @rdname ranef
#' @export
VarCorr <- function(object, ...) UseMethod("VarCorr")

#' @rdname ranef
#' @export
VarCorr.autoglmm <- function(object, ...) {
  out <- object$VarCorr
  attr(out, "sc") <- sqrt(as.numeric(object$dispersion))
  out
}

#' @export
print.autoglmm <- function(x, ...) {
  lbl <- if (inherits(x, "autopglmm")) "autopglmm" else "autoglmm"
  cat(lbl, " fit (", x$fspec$name, " / ", x$fspec$link, ", ",
      if (isTRUE(x$reml)) "REML" else "ML", ", solver = ", x$solver, ")\n", sep = "")
  cat(sprintf("  Dimensions : n = %d, p = %d, groups G = %d | logLik = %.2f | time = %.3fs\n",
              x$n, x$p, x$G, x$logLik, x$elapsed))
  vc_txt <- vapply(names(x$VarCorr), function(nm) {
    sdv <- sqrt(diag(x$VarCorr[[nm]]))
    sprintf("%s(sd=%s)", nm, paste(sprintf("%.3f", sdv), collapse = ","))
  }, character(1L))
  cat("  Random eff.:", paste(vc_txt, collapse = " + "),
      if (inherits(x, "autopglmm")) sprintf(" | h2 = %.3f", x$h2) else "", "\n", sep = "")
  if (x$ic != "none") {
    cat(sprintf("  Selection  : ic = '%s' | selected %d / %d groups: %s\n",
                x$ic, length(x$support), x$G,
                if (length(x$selected)) paste(utils::head(x$selected, 10L), collapse = ", ") else "(none)"))
  }
  invisible(x)
}

#' @export
summary.autoglmm <- function(object, ...) {
  print.autoglmm(object, ...)
  cf <- object$coefficients
  se <- sqrt(pmax(0, diag(object$vcov)))
  z <- ifelse(se > 0, cf / se, NA_real_)
  pv <- ifelse(is.finite(z), 2 * stats::pnorm(-abs(z)), NA_real_)
  tab <- cbind(Estimate = cf, `Std. Error` = se, `z value` = z, `Pr(>|z|)` = pv)
  cat("\nFixed effects:\n")
  print(round(tab, 5))
  invisible(list(coefficients = tab, VarCorr = object$VarCorr, logLik = object$logLik))
}

#' @export
coef.autoglmm <- function(object, ...) object$coefficients

#' @export
vcov.autoglmm <- function(object, ...) object$vcov

#' @export
confint.autoglmm <- function(object, parm, level = 0.95, ...) {
  cf <- object$coefficients
  se <- sqrt(pmax(0, diag(object$vcov)))
  pnames <- names(cf)
  if (missing(parm)) parm <- pnames
  else if (is.numeric(parm)) parm <- pnames[parm]
  a <- (1 - level) / 2
  z <- stats::qnorm(1 - a)
  ci <- cbind(cf[parm] - z * se[parm], cf[parm] + z * se[parm])
  colnames(ci) <- paste(format(100 * c(a, 1 - a), trim = TRUE, digits = 3), "%")
  rownames(ci) <- parm
  ci
}

#' @export
fitted.autoglmm <- function(object, marginal = FALSE, ...) {
  if (isTRUE(marginal)) object$fitted_marg else object$fitted_cond
}

#' @export
residuals.autoglmm <- function(object, type = c("response", "pearson"), ...) {
  type <- match.arg(type)
  if (is.null(object$y)) stop("Response not stored (n > 50,000).", call. = FALSE)
  r <- object$y - object$fitted_cond
  if (type == "response") return(r)
  vm <- pmax(1e-12, object$fspec$f$variance(object$fitted_cond))
  r / sqrt(vm)
}

#' @export
predict.autoglmm <- function(object, newdata = NULL,
                             type = c("response", "link"),
                             marginal = FALSE, re.form = NULL,
                             offset = NULL, ...) {
  type <- match.arg(type)
  if (is.null(newdata)) {
    if (type == "link") return(if (isTRUE(marginal) || identical(re.form, NA)) object$eta_marg else object$eta_cond)
    return(if (isTRUE(marginal)) object$fitted_marg else if (identical(re.form, NA)) object$fspec$f$linkinv(object$eta_marg) else object$fitted_cond)
  }
  off_mf <- NULL
  if (!is.null(object$terms) && is.data.frame(newdata)) {
    mf <- stats::model.frame(object$terms, data = newdata, na.action = stats::na.pass, xlev = object$xlevels)
    off_mf <- stats::model.offset(mf)
    Xm <- stats::model.matrix(object$terms, mf, contrasts.arg = object$contrasts)
  } else {
    Xm <- as.matrix(newdata)
    if (object$intercept && ncol(Xm) == length(object$coefficients) - 1L) Xm <- cbind(1.0, Xm)
  }
  eff_off <- if (!is.null(offset)) offset else if (!is.null(off_mf)) off_mf else rep(0.0, nrow(Xm))
  eta <- as.numeric(eff_off + Xm %*% object$coefficients)

  # Add conditional random effects when re.form is NULL (not NA) and grouping columns exist in newdata
  if (!isTRUE(marginal) && !identical(re.form, NA) && is.data.frame(newdata) && !is.null(object$re_terms)) {
    for (r in seq_along(object$re_terms)) {
      rt <- object$re_terms[[r]]
      gname <- names(object$ranef)[r]
      u_df <- object$ranef[[r]]
      g_new <- tryCatch(as.character(.eval_group_factor(rt$rhs_expr, newdata)), error = function(e) NULL)
      if (!is.null(g_new)) {
        idx <- match(g_new, rownames(u_df))
        ok <- !is.na(idx)
        if (any(ok)) {
          if (ncol(u_df) == 1L) {
            eta[ok] <- eta[ok] + u_df[idx[ok], 1L]
          } else if (!is.null(object$re_lhs_terms)) {
            mf_z <- stats::model.frame(object$re_lhs_terms, data = newdata[ok, , drop = FALSE], na.action = stats::na.pass)
            Z_new <- stats::model.matrix(object$re_lhs_terms, mf_z)
            eta[ok] <- eta[ok] + rowSums(Z_new * as.matrix(u_df[idx[ok], , drop = FALSE]))
          }
        }
      }
    }
  }
  if (type == "link") return(eta)
  if (isTRUE(marginal)) {
    vu <- rep_len(mean(object$var_u), length(eta))
    return(gh_marginal_pred_cpp(eta, vu, object$fspec$id, object$fspec$link_id, 1L))
  }
  object$fspec$f$linkinv(eta)
}

#' @export
nobs.autoglmm <- function(object, ...) as.integer(object$n_obs)

#' @export
df.residual.autoglmm <- function(object, ...) {
  p_act <- sum(object$coefficients != 0)
  max(0L, as.integer(object$n_obs) - as.integer(p_act) - length(object$VarCorr))
}

#' @export
sigma.autoglmm <- function(object, ...) sqrt(as.numeric(object$dispersion))

#' @export
family.autoglmm <- function(object, ...) object$family

#' @export
formula.autoglmm <- function(x, fixed.only = FALSE, ...) {
  if (isTRUE(fixed.only) && !is.null(x$fixed_formula)) return(x$fixed_formula)
  if (!is.null(x$formula)) return(x$formula)
  stop("Formula is available only for formula-fitted models.", call. = FALSE)
}

#' @export
terms.autoglmm <- function(x, ...) {
  if (!is.null(x$terms_full)) return(x$terms_full)
  if (!is.null(x$terms)) return(x$terms)
  stop("Terms are available only for formula-fitted models.", call. = FALSE)
}

#' @export
model.frame.autoglmm <- function(formula, ...) {
  if (!is.null(formula$model)) return(formula$model)
  stop("Model frame not stored.", call. = FALSE)
}

#' @export
logLik.autoglmm <- function(object, ...) {
  p_act <- sum(object$coefficients != 0)
  n_vc <- sum(vapply(object$VarCorr, function(M) { d <- nrow(M); as.integer(d * (d + 1L) / 2L) }, integer(1L)))
  extra <- if (object$fspec$id %in% c(0L, 3L, 4L, 5L, 8L, 9L, 10L)) 1L else if (object$fspec$id == 11L) 2L else 0L
  structure(as.numeric(object$logLik), nobs = as.integer(object$n_obs),
            df = as.integer(p_act + n_vc + extra), class = "logLik")
}

#' @export
simulate.autoglmm <- function(object, nsim = 1, seed = NULL, ...) {
  if (!is.null(seed)) {
    old_seed <- if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv) else NULL
    on.exit({
      if (is.null(old_seed)) rm(".Random.seed", envir = .GlobalEnv)
      else assign(".Random.seed", old_seed, envir = .GlobalEnv)
    }, add = TRUE)
    set.seed(seed)
  }
  mu <- as.numeric(object$fitted_cond)
  n <- length(mu)
  fid <- object$fspec$id
  phi <- object$dispersion
  wt <- if (!is.null(object$weights)) object$weights else rep(1.0, n)
  draw_one <- function() {
    if (fid == 0L) stats::rnorm(n, mu, sqrt(max(1e-12, phi) / pmax(1e-12, wt)))
    else if (fid == 1L) stats::rpois(n, pmax(1e-12, mu))
    else if (fid == 2L) stats::rbinom(n, pmax(1L, round(wt)), pmin(1 - 1e-12, pmax(1e-12, mu))) / pmax(1L, round(wt))
    else if (fid == 3L) { sh <- wt / max(1e-8, phi); stats::rgamma(n, sh, scale = pmax(1e-12, mu) / sh) }
    else if (fid == 5L) stats::rnbinom(n, mu = pmax(1e-12, mu), size = object$theta)
    else if (fid == 8L) stats::rnbinom(n, mu = pmax(1e-12, mu), size = pmax(1e-6, mu / max(1e-6, phi)))
    else if (fid == 9L) stats::rbeta(n, pmax(1e-4, mu * phi), pmax(1e-4, (1 - mu) * phi))
    else if (fid == 10L) {
      mt <- pmax(1L, round(wt))
      stats::rbinom(n, mt, stats::rbeta(n, pmax(1e-4, mu * phi), pmax(1e-4, (1 - mu) * phi))) / mt
    } else stats::rnorm(n, mu, sqrt(max(1e-12, phi)))
  }
  out <- as.data.frame(replicate(as.integer(nsim), draw_one(), simplify = FALSE))
  names(out) <- paste0("sim_", seq_len(as.integer(nsim)))
  out
}

#' @rawNamespace S3method(emmeans::recover_data, autoglmm)
recover_data.autoglmm <- function(object, ...) {
  if (is.null(object$terms)) stop("emmeans requires a formula-fitted autoglmm/autopglmm model.", call. = FALSE)
  fcall <- object$call
  if (!is.null(object$fixed_formula)) fcall$formula <- object$fixed_formula
  trms <- stats::delete.response(terms.autoglmm(object))
  emmeans::recover_data(fcall, trms, object$na.action, frame = object$model, ...)
}

#' @rawNamespace S3method(emmeans::emm_basis, autoglmm)
emm_basis.autoglmm <- function(object, trms, xlev, grid, vcov. = NULL, ...) {
  mf <- stats::model.frame(trms, grid, na.action = stats::na.pass, xlev = xlev)
  X <- stats::model.matrix(trms, mf, contrasts.arg = object$contrasts)
  bhat <- object$coefficients
  if (!identical(colnames(X), names(bhat))) {
    b_al <- stats::setNames(numeric(ncol(X)), colnames(X))
    cm <- intersect(colnames(X), names(bhat))
    b_al[cm] <- bhat[cm]
    bhat <- b_al
  }
  V <- if (is.null(vcov.)) object$vcov else if (is.function(vcov.)) vcov.(object) else as.matrix(vcov.)
  if (!identical(colnames(V), names(bhat))) {
    V_al <- matrix(0.0, length(bhat), length(bhat), dimnames = list(names(bhat), names(bhat)))
    cm <- intersect(names(bhat), colnames(V))
    V_al[cm, cm] <- V[cm, cm]
    V <- V_al
  }
  nbasis <- matrix(NA_real_, 1L, 1L)
  dfargs <- list(df = Inf)
  dffun <- function(k, dfargs) dfargs$df
  misc <- emmeans::.std.link.labels(object$family, list())
  list(X = X, bhat = bhat, nbasis = nbasis, V = V, dffun = dffun, dfargs = dfargs, misc = misc)
}

#' @rawNamespace S3method(marginaleffects::get_coef, autoglmm)
get_coef.autoglmm <- function(model, ...) model$coefficients

#' @rawNamespace S3method(marginaleffects::set_coef, autoglmm)
set_coef.autoglmm <- function(model, coefs, ...) {
  out <- model
  cm <- intersect(names(out$coefficients), names(coefs))
  out$coefficients[cm] <- coefs[cm]
  out
}

#' @rawNamespace S3method(marginaleffects::get_vcov, autoglmm)
get_vcov.autoglmm <- function(model, vcov = NULL, ...) {
  if (is.matrix(vcov)) return(vcov)
  if (is.function(vcov)) return(vcov(model))
  model$vcov
}

#' @rawNamespace S3method(marginaleffects::get_predict, autoglmm)
get_predict.autoglmm <- function(model, newdata, type = "response",
                                 marginal = TRUE, re.form = NA, ...) {
  if (is.null(type) || identical(type, "invlink(link)")) type <- "response"
  p_val <- stats::predict(model, newdata = newdata, type = type,
                          marginal = marginal, re.form = re.form, ...)
  data.frame(rowid = seq_len(nrow(newdata)), estimate = as.numeric(p_val), stringsAsFactors = FALSE)
}

#' @rawNamespace S3method(insight::get_data, autoglmm)
get_data.autoglmm <- function(x, ...) {
  if (!is.null(x$model)) return(x$model)
  NULL
}

#' @rawNamespace S3method(generics::tidy, autoglmm)
tidy.autoglmm <- function(x, conf.int = FALSE, conf.level = 0.95, ...) {
  cf <- x$coefficients
  se <- sqrt(pmax(0, diag(x$vcov)))
  stat <- ifelse(se > 0, cf / se, NA_real_)
  pv <- ifelse(is.finite(stat), 2 * stats::pnorm(-abs(stat)), NA_real_)
  out <- data.frame(term = names(cf), estimate = unname(cf), std.error = unname(se),
                    statistic = unname(stat), p.value = unname(pv),
                    selected = (cf != 0), stringsAsFactors = FALSE)
  if (isTRUE(conf.int)) {
    ci <- confint.autoglmm(x, level = conf.level)
    out$conf.low <- ci[, 1L]; out$conf.high <- ci[, 2L]
  }
  out
}

#' @rawNamespace S3method(generics::glance, autoglmm)
glance.autoglmm <- function(x, ...) {
  ll <- logLik.autoglmm(x)
  data.frame(nobs = nobs.autoglmm(x), df = attr(ll, "df"),
             logLik = as.numeric(ll), AIC = stats::AIC(ll), BIC = stats::BIC(ll),
             solver = x$solver, converged = x$converged, stringsAsFactors = FALSE)
}
