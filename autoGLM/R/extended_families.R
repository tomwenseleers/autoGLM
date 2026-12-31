#' Zero-Inflated, Compositional, Robust, and Censored Families for autoGLM
#'
#' Harmonised extended outcome families for \code{\link{autoglm}},
#' \code{\link{autoglmm}}, and \code{\link{autoreg}}:
#' \itemize{
#'   \item \code{zip()}: Zero-Inflated Poisson best subset & group selection
#'     via exact structural-zero EM (supports scalar or covariate-dependent
#'     \code{ziformula}).
#'   \item \code{zinb()}: Zero-Inflated Negative Binomial (NB2) selection with
#'     fixed or profiled \eqn{\theta} (ideal for scRNA-seq and microbiome counts).
#'   \item \code{dirichlet_multinomial()} (alias \code{dm()}): Overdispersed
#'     Dirichlet-Multinomial multichannel compositional regression via exact
#'     Chinese-Restaurant-Table (CRT) Poisson Majorisation--Minimisation without
#'     pseudocounts.
#'   \item \code{student_t()}: Outlier-robust Student-\eqn{t} regression via
#'     exact scale-mixture EM.
#'   \item \code{tobit()}: Left-censored Gaussian (limit of detection)
#'     regression via exact inverse-Mills-ratio EM.
#' }
#'
#' @param theta Positive NB2 size parameter for \code{zinb()}, or \code{NULL}
#'   to estimate automatically.
#' @param link Link function (default \code{"log"}).
#' @param df Student-\eqn{t} degrees of freedom \eqn{\nu > 1.5} (default \code{4}).
#' @param lod Left-censoring limit of detection for \code{tobit()} (\code{NULL}
#'   uses the minimum observed response).
#' @return A tagged \code{"family"} object accepted by \code{\link{autoglm}}
#'   and \code{\link{autoreg}}.
#' @examples
#' set.seed(1)
#' n <- 160; p <- 15
#' X <- matrix(rnorm(n * p), n, p); colnames(X) <- paste0("x", seq_len(p))
#' eta <- 1.2 + 0.85 * X[, 2] - 0.75 * X[, 6]
#'
#' y_zip <- ifelse(rbinom(n, 1, 0.35) == 1, 0, rpois(n, exp(eta)))
#' autoglm(X, y_zip, family = zip(), ic = "support", ncores = 1)$selected
#'
#' y_zinb <- ifelse(rbinom(n, 1, 0.35) == 1, 0, rnbinom(n, mu = exp(eta), size = 3))
#' fit_z <- autoglm(X, y_zinb, family = zinb(), ic = "support", ncores = 1)
#' list(selected = fit_z$selected, pi0 = round(fit_z$pi0, 2))
#'
#' y_out <- 1.0 + 1.5 * X[, 3] - 1.3 * X[, 8] + rnorm(n, sd = 0.5)
#' oi <- sample.int(n, 12); y_out[oi] <- y_out[oi] + sample(c(-1, 1), 12, TRUE) * 24
#' autoglm(X, y_out, family = student_t(df = 4), ic = "support", ncores = 1)$selected
#'
#' y_tob <- pmax(1.0 + 1.5 * X[, 3] - 1.3 * X[, 8] + rnorm(n, sd = 0.5), 0)
#' autoglm(X, y_tob, family = tobit(lod = 0), ic = "support", ncores = 1)$selected
#' @name extended_families
#' @export
zip <- function(link = "log") {
  f <- stats::poisson(link = link)
  attr(f, "aglm_ext") <- "zip"
  f
}

#' @rdname extended_families
#' @export
zinb <- function(theta = NULL, link = "log") {
  if (!is.null(theta)) stopifnot(is.numeric(theta), length(theta) == 1L, is.finite(theta), theta > 0)
  f <- nbinom2(theta = theta, link = link)
  attr(f, "aglm_ext") <- "zinb"
  attr(f, "aglm_auto_theta") <- is.null(theta)
  attr(f, "aglm_theta") <- if (is.null(theta)) 2 else as.numeric(theta)
  f
}

#' @rdname extended_families
#' @export
dirichlet_multinomial <- function() {
  f <- stats::poisson(link = "log")
  attr(f, "aglm_ext") <- "dm"
  f
}

#' @rdname extended_families
#' @export
dm <- dirichlet_multinomial

#' @rdname extended_families
#' @export
student_t <- function(df = 4) {
  stopifnot(is.numeric(df), length(df) == 1L, is.finite(df), df > 1.5)
  f <- stats::gaussian(link = "identity")
  attr(f, "aglm_ext") <- "student_t"
  attr(f, "as_df") <- as.numeric(df)
  f
}

#' @rdname extended_families
#' @export
tobit <- function(lod = NULL) {
  if (!is.null(lod)) stopifnot(is.numeric(lod), length(lod) == 1L, is.finite(lod))
  f <- stats::gaussian(link = "identity")
  attr(f, "aglm_ext") <- "tobit"
  attr(f, "aglm_lod") <- lod
  f
}

.sel_inv_mills <- function(z) {
  out <- numeric(length(z))
  deep <- z <= -6
  if (any(!deep)) { zd <- z[!deep]; out[!deep] <- stats::dnorm(zd) / pmax(1e-300, stats::pnorm(zd)) }
  if (any(deep))  { zd <- z[deep]; iz <- 1 / zd; out[deep] <- -zd - iz + 2 * iz^3 }
  out
}

# Exact EM / MM outer wrapper around .autoreg_core() for ZIP, ZINB, DM, Student-t, and Tobit
# Now also supports covariate-dependent zero-inflation design matrix Z_zi!
.autoreg_extended <- function(X, y, family, weights = NULL, offset = NULL,
                              dispersion = NULL, Z_zi = NULL, max_em = 10L, ...) {
  ext <- attr(family, "aglm_ext")
  Y <- if (is.matrix(y) || inherits(y, "Matrix")) as.matrix(y) else matrix(as.numeric(y), nrow(X), 1L)
  storage.mode(Y) <- "double"
  n <- nrow(Y); m <- ncol(Y)
  obs <- is.finite(Y)
  W_base <- if (is.null(weights)) matrix(1.0, n, m) else
    if (is.matrix(weights)) weights else matrix(rep_len(as.numeric(weights), n), n, m)
  W_base[!obs] <- 0.0
  O_base <- if (is.null(offset)) matrix(0.0, n, m) else
    if (is.matrix(offset)) offset else matrix(rep_len(as.numeric(offset), n), n, m)

  # 1. Zero-Inflated Poisson / Zero-Inflated NB2 via exact structural-zero EM
  if (ext %in% c("zip", "zinb")) {
    is_zinb <- (ext == "zinb")
    Y0 <- ifelse(obs, pmax(Y, 0.0), 0.0)
    is_zero <- obs & (Y0 <= 1e-12)
    base_fam <- if (is_zinb) {
      nbinom2(theta = if (isTRUE(attr(family, "aglm_auto_theta"))) NULL else attr(family, "aglm_theta"),
              link = family$link)
    } else stats::poisson(link = family$link)

    col_pos <- apply(Y0, 2L, function(v) { vp <- v[v > 0]; if (length(vp)) mean(vp) else 1.0 })
    pi0 <- pmax(pmin(colMeans(is_zero) - exp(-col_pos), 0.85), 0.01)
    p0_m <- matrix(pi0, n, m, byrow = TRUE)
    zi_coef <- NULL
    W_em <- W_base
    fit <- NULL
    for (it in seq_len(max_em)) {
      fit <- .autoreg_core(X, Y0, family = base_fam, weights = W_em, offset = O_base, ...)
      mu_c <- pmax(fit$fitted.values, 1e-8)
      if (!is.matrix(mu_c)) mu_c <- matrix(mu_c, n, m)
      th_v <- if (is_zinb) fit$theta else rep(Inf, m)
      p_c0 <- if (is_zinb) {
        th_m <- matrix(th_v, n, m, byrow = TRUE)
        (th_m / (th_m + mu_c))^th_m
      } else exp(-mu_c)
      tau <- ifelse(is_zero, p0_m / pmax(p0_m + (1 - p0_m) * p_c0, 1e-15), 0.0)
      if (!is.null(Z_zi) && m == 1L) {
        # Covariate-dependent logistic zero-inflation submodel: logit(pi_i) = Z_zi %*% gamma_zi
        Z_mat <- as.matrix(Z_zi)
        storage.mode(Z_mat) <- "double"
        zi_fit <- fast_glm_dense_cpp(
          X = Z_mat, y = as.numeric(tau[, 1L]), O = rep(0.0, n),
          wt = as.numeric(W_base[, 1L]), phi_vec = rep(1.0, n),
          fid = 2L, lid = 2L, theta = 1.0, start_beta = numeric(0),
          intercept_col = if (ncol(Z_mat) >= 1L && all(Z_mat[, 1L] == 1.0)) 0L else -1L,
          ridge = 1e-4, firth_guard = TRUE, max_iter = 25L, tol = 1e-7,
          ncores = 1L, compute_vcov = FALSE
        )
        zi_coef <- stats::setNames(as.numeric(zi_fit$coefficients), colnames(Z_mat))
        p0_new <- matrix(pmax(pmin(as.numeric(zi_fit$fitted), 0.99), 1e-4), n, 1L)
        pi0_new <- mean(p0_new)
      } else {
        pi0_new <- pmax(pmin(colSums(tau) / pmax(colSums(obs), 1L), 0.95), 1e-4)
        p0_new <- matrix(pi0_new, n, m, byrow = TRUE)
      }
      W_em <- W_base * (1.0 - tau)
      if (it > 1L && max(abs(p0_new - p0_m)) < 1e-3) { p0_m <- p0_new; pi0 <- pi0_new; break }
      p0_m <- p0_new
      pi0 <- pi0_new
    }
    fit$pi0 <- pi0
    fit$zi_prob <- if (m == 1L) as.numeric(p0_m) else p0_m
    if (!is.null(zi_coef)) fit$zi_coefficients <- zi_coef
    fit$family <- family
    fit$fspec$name <- ext
    return(fit)
  }

  # 2. Overdispersed Dirichlet-Multinomial via exact CRT-Poisson MM
  if (ext == "dm") {
    if (m < 2L) stop("dirichlet_multinomial() requires a multichannel count matrix Y (ncol(Y) >= 2).", call. = FALSE)
    Y0 <- ifelse(obs, pmax(Y, 0.0), 0.0)
    N_row <- rowSums(Y0)
    p_bar <- pmax(colSums(Y0) / max(1, sum(Y0)), 1e-4)
    init_A <- min(40, max(2, m * 0.4))
    eta_cur <- matrix(log(init_A * p_bar), n, m, byrow = TRUE) + O_base
    fit <- NULL
    for (it in seq_len(max_em)) {
      A_c <- exp(pmax(pmin(eta_cur, 12), -12))
      A_r <- pmax(rowSums(A_c * obs), 1e-8)
      y_crt <- ifelse(obs & Y0 > 0, A_c * (digamma(Y0 + A_c) - digamma(A_c)), 0.0)
      e_crt <- pmax(digamma(N_row + A_r) - digamma(A_r), 1e-8)
      off_mm <- matrix(log(e_crt), n, m)
      fit <- .autoreg_core(X, y_crt, family = stats::poisson("log"), weights = W_base, offset = off_mm + O_base, ...)
      eta_new <- fit$eta - off_mm
      if (it > 1L && max(abs(eta_new - eta_cur)) < 1e-3) { eta_cur <- eta_new; break }
      eta_cur <- eta_new
    }
    A_fin <- exp(pmax(pmin(eta_cur, 12), -12))
    fit$eta <- eta_cur
    fit$alpha_dm <- A_fin
    fit$fitted.values <- sweep(A_fin, 1L, pmax(rowSums(A_fin), 1e-12), "/")
    fit$family <- family
    fit$fspec$name <- "dirichlet_multinomial"
    return(fit)
  }

  # 3. Outlier-Robust Student-t & Left-Censored Tobit Gaussian via exact EM
  is_t <- (ext == "student_t")
  nu <- if (is_t) attr(family, "as_df") else Inf
  lod <- if (!is_t) {
    lv <- attr(family, "aglm_lod")
    if (is.null(lv)) apply(Y, 2L, min, na.rm = TRUE) else rep_len(as.numeric(lv), m)
  } else rep(-Inf, m)
  lod_m <- matrix(lod, n, m, byrow = TRUE)
  is_cens <- (!is_t) & obs & (Y <= lod_m + 1e-12)

  phi_cur <- if (!is.null(dispersion)) rep_len(as.numeric(dispersion), m) else {
    apply(Y, 2L, function(v) max(1e-4, stats::mad(v[is.finite(v)], constant = 1.4826)^2))
  }
  Y_em <- ifelse(obs, Y, 0.0)
  W_em <- W_base
  fit <- NULL
  for (it in seq_len(max_em)) {
    fit <- .autoreg_core(X, Y_em, family = stats::gaussian(), weights = W_em,
                   offset = O_base, dispersion = if (is_t) phi_cur else dispersion, ...)
    eta_c <- fit$eta
    if (!is.matrix(eta_c)) eta_c <- matrix(eta_c, n, m)
    if (is_t) {
      r <- ifelse(obs, Y - eta_c, 0.0)
      phi_m <- matrix(phi_cur, n, m, byrow = TRUE)
      W_em <- W_base * (nu + 1.0) / (nu + (r * r) / phi_m)
      if (is.null(dispersion)) {
        phi_cur <- pmax(1e-4, colSums(W_em * r * r) / pmax(1L, colSums(obs) - length(fit$support) - 1L))
      }
    } else {
      sd_m <- matrix(sqrt(pmax(1e-4, fit$dispersion)), n, m, byrow = TRUE)
      z <- (lod_m - eta_c) / sd_m
      Y_em <- ifelse(is_cens, eta_c - sd_m * .sel_inv_mills(z), ifelse(obs, Y, 0.0))
    }
  }
  fit$family <- family
  fit$fspec$name <- ext
  if (!is_t) fit$lod <- lod
  fit
}
