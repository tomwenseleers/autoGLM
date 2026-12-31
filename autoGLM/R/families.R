#' Extended Exponential-Dispersion and Survival Families for autoGLM
#'
#' Clean, \pkg{glmmTMB}/\pkg{turboglmm}-compatible distribution family
#' constructors supported natively across \code{\link{autoglm}},
#' \code{\link{autoglmm}}, \code{\link{autopglmm}}, \code{\link{autogee}},
#' \code{\link{autopgee}}, and \code{\link{autoreg}}:
#' \itemize{
#'   \item \code{nbinom2()} (alias \code{nb()}): Negative Binomial NB2 with
#'     quadratic variance \eqn{\mathrm{Var}(Y) = \mu + \mu^2 / \theta}.
#'   \item \code{nbinom1()}: Negative Binomial NB1 with linear overdispersion
#'     \eqn{\mathrm{Var}(Y) = \mu (1 + \phi)} (exact C++17 digamma/trigamma MLE).
#'   \item \code{beta_family()}: Beta regression for continuous proportions
#'     \eqn{Y \in (0, 1)} with precision \eqn{\phi > 0}.
#'   \item \code{betabinomial()}: Beta-Binomial regression for overdispersed
#'     clustered proportions (pass trial counts via \code{weights} or
#'     \code{cbind(success, failure)} in formula mode).
#'   \item \code{tweedie()}: Compound Poisson--Gamma family (\eqn{1 < p < 2})
#'     for nonnegative continuous responses with exact zeros, with exact
#'     Dunn--Smyth profile-ML estimation of power \eqn{p} and dispersion \eqn{\phi}.
#'   \item \code{multinomial()}: Joint centred log-ratio (CLR) softmax
#'     multi-class logistic regression with optional separation guard.
#'   \item \code{cox()}: Right-censored Cox proportional hazards regression
#'     (Breslow partial likelihood; supply \code{survival::Surv(time, status)}
#'     or a 2-column matrix \code{cbind(time, status)}).
#' }
#'
#' Standard base-R families (\code{gaussian()}, \code{binomial()},
#' \code{poisson()}, \code{Gamma()}, \code{inverse.gaussian()},
#' \code{quasipoisson()}, \code{quasibinomial()}) are also supported natively.
#'
#' @param theta Positive NB2 size parameter, or \code{NULL} to profile automatically.
#' @param phi Positive dispersion/precision parameter (for \code{nbinom1},
#'   \code{beta_family}, \code{tweedie}), or \code{NULL} to estimate automatically.
#' @param rho Optional Beta-Binomial intraclass correlation in \eqn{(0, 1)}
#'   (precision \eqn{\phi = (1 - \rho) / \rho}), or \code{NULL} to estimate.
#' @param p Tweedie variance power in \eqn{(1, 2)}, or \code{NULL} to profile
#'   by exact Dunn--Smyth maximum likelihood.
#' @param link Link function (e.g. \code{"log"}, \code{"logit"},
#'   \code{"probit"}, \code{"cloglog"}, \code{"identity"}).
#' @param ridge Nonnegative separation-guard \eqn{L_2} penalty on the deviance
#'   scale for \code{multinomial()} (default \code{0.5}; set \code{0} for
#'   unpenalised MLE).
#' @return A tagged \code{"family"} object accepted by all \pkg{autoGLM}
#'   modelling functions.
#' @example examples/autoGLM_families.R
#' @name autoGLM_families
#' @export
nbinom2 <- function(theta = NULL, link = "log") {
  if (!is.null(theta)) {
    if (!is.numeric(theta) || length(theta) != 1L || !is.finite(theta) || theta <= 0) {
      stop("theta must be a single positive finite number or NULL.", call. = FALSE)
    }
  }
  f <- MASS::negative.binomial(if (is.null(theta)) 2 else theta, link = link)
  attr(f, "aglm_auto_theta") <- is.null(theta)
  attr(f, "aglm_theta") <- if (is.null(theta)) 2 else as.numeric(theta)
  f
}

#' @rdname autoGLM_families
#' @export
nb <- nbinom2

#' @rdname autoGLM_families
#' @export
nbinom1 <- function(phi = NULL, link = "log") {
  if (!is.null(phi)) {
    if (!is.numeric(phi) || length(phi) != 1L || !is.finite(phi) || phi <= 0) {
      stop("phi must be a single positive finite number or NULL.", call. = FALSE)
    }
  }
  lf <- stats::make.link(link)
  phi_val <- if (is.null(phi)) 1.0 else as.numeric(phi)
  f <- structure(
    list(
      family = "nbinom1",
      link = link,
      linkfun = lf$linkfun,
      linkinv = lf$linkinv,
      variance = function(mu) mu * (1 + phi_val),
      mu.eta = lf$mu.eta,
      valideta = lf$valideta,
      dev.resids = function(y, mu, wt) {
        m <- pmax(1e-10, mu)
        r <- m / phi_val
        ll <- lgamma(y + r) - lgamma(r) - lgamma(y + 1) + r * (-log1p(phi_val)) + y * (log(phi_val) - log1p(phi_val))
        rs <- pmax(1e-10, y) / phi_val
        lls <- ifelse(y > 0, lgamma(y + rs) - lgamma(rs) - lgamma(y + 1) + rs * (-log1p(phi_val)) + y * (log(phi_val) - log1p(phi_val)), 0)
        2 * wt * pmax(0, lls - ll)
      }
    ),
    class = c("nbinom1", "family")
  )
  attr(f, "aglm_auto_phi") <- is.null(phi)
  attr(f, "aglm_phi") <- phi_val
  f
}

#' @rdname autoGLM_families
#' @export
beta_family <- function(phi = NULL, link = "logit") {
  if (!is.null(phi)) {
    if (!is.numeric(phi) || length(phi) != 1L || !is.finite(phi) || phi <= 0) {
      stop("phi must be a single positive finite number or NULL.", call. = FALSE)
    }
  }
  lf <- stats::make.link(link)
  phi_val <- if (is.null(phi)) 10.0 else as.numeric(phi)
  f <- structure(
    list(
      family = "beta",
      link = link,
      linkfun = lf$linkfun,
      linkinv = lf$linkinv,
      variance = function(mu) mu * (1 - mu) / (1 + phi_val),
      mu.eta = lf$mu.eta,
      valideta = lf$valideta,
      dev.resids = function(y, mu, wt) {
        yy <- pmin(1 - 1e-10, pmax(1e-10, y))
        mm <- pmin(1 - 1e-10, pmax(1e-10, mu))
        ll <- lgamma(phi_val) - lgamma(mm * phi_val) - lgamma((1 - mm) * phi_val) +
          (mm * phi_val - 1) * log(yy) + ((1 - mm) * phi_val - 1) * log1p(-yy)
        lls <- lgamma(phi_val) - lgamma(yy * phi_val) - lgamma((1 - yy) * phi_val) +
          (yy * phi_val - 1) * log(yy) + ((1 - yy) * phi_val - 1) * log1p(-yy)
        2 * wt * pmax(0, lls - ll)
      }
    ),
    class = c("beta_family", "family")
  )
  attr(f, "aglm_auto_phi") <- is.null(phi)
  attr(f, "aglm_phi") <- phi_val
  f
}

#' @rdname autoGLM_families
#' @export
betabinomial <- function(rho = NULL, link = "logit") {
  if (!is.null(rho)) {
    if (!is.numeric(rho) || length(rho) != 1L || !is.finite(rho) || rho <= 0 || rho >= 1) {
      stop("rho must be a single number strictly in (0, 1) or NULL.", call. = FALSE)
    }
  }
  lf <- stats::make.link(link)
  phi_val <- if (is.null(rho)) 10.0 else (1.0 - as.numeric(rho)) / as.numeric(rho)
  f <- structure(
    list(
      family = "betabinomial",
      link = link,
      linkfun = lf$linkfun,
      linkinv = lf$linkinv,
      variance = function(mu) mu * (1 - mu),
      mu.eta = lf$mu.eta,
      valideta = lf$valideta,
      dev.resids = function(y, mu, wt) {
        mt <- pmax(1, wt)
        k <- pmin(mt, pmax(0, y * mt))
        mm <- pmin(1 - 1e-10, pmax(1e-10, mu))
        a <- mm * phi_val; b <- (1 - mm) * phi_val
        lB_num <- lgamma(k + a) + lgamma(mt - k + b) - lgamma(mt + phi_val)
        lB_den <- lgamma(a) + lgamma(b) - lgamma(phi_val)
        -2 * (lB_num - lB_den)
      }
    ),
    class = c("betabinomial", "family")
  )
  attr(f, "aglm_auto_phi") <- is.null(rho)
  attr(f, "aglm_phi") <- phi_val
  f
}

#' @rdname autoGLM_families
#' @export
tweedie <- function(p = NULL, phi = NULL, link = "log") {
  if (!is.null(p)) {
    if (!is.numeric(p) || length(p) != 1L || !is.finite(p) || p <= 1 || p >= 2) {
      stop("Tweedie power p must be strictly in (1, 2) or NULL.", call. = FALSE)
    }
  }
  if (!is.null(phi)) {
    if (!is.numeric(phi) || length(phi) != 1L || !is.finite(phi) || phi <= 0) {
      stop("phi must be positive or NULL.", call. = FALSE)
    }
  }
  lf <- stats::make.link(link)
  p_val <- if (is.null(p)) 1.5 else as.numeric(p)
  f <- structure(
    list(
      family = "tweedie",
      link = link,
      linkfun = lf$linkfun,
      linkinv = lf$linkinv,
      variance = function(mu) pmax(1e-12, mu)^p_val,
      mu.eta = lf$mu.eta,
      valideta = lf$valideta,
      dev.resids = function(y, mu, wt) {
        m <- pmax(1e-12, mu)
        yp <- pmax(0, y)
        t1 <- ifelse(yp > 0, yp^(2 - p_val) / ((1 - p_val) * (2 - p_val)), 0)
        t2 <- ifelse(yp > 0, yp * m^(1 - p_val) / (1 - p_val), 0)
        t3 <- m^(2 - p_val) / (2 - p_val)
        2 * wt * pmax(0, t1 - t2 + t3)
      }
    ),
    class = c("tweedie", "family")
  )
  attr(f, "as_auto_p") <- is.null(p)
  attr(f, "as_p") <- p_val
  attr(f, "aglm_auto_phi") <- is.null(phi)
  attr(f, "aglm_phi") <- if (is.null(phi)) 1.0 else as.numeric(phi)
  f
}

#' @rdname autoGLM_families
#' @export
multinomial <- function(ridge = 0.5) {
  if (!is.numeric(ridge) || length(ridge) != 1L || !is.finite(ridge) || ridge < 0) {
    stop("ridge must be a single finite nonnegative number.", call. = FALSE)
  }
  f <- structure(
    list(
      family = "multinomial",
      link = "softmax",
      linkfun = function(mu) log(pmax(mu, 1e-12)),
      linkinv = function(eta) {
        if (is.matrix(eta)) {
          mx <- apply(eta, 1L, max)
          e <- exp(eta - mx)
          e / rowSums(e)
        } else {
          e <- exp(eta - max(eta))
          e / sum(e)
        }
      },
      variance = function(mu) mu * (1 - mu),
      dev.resids = function(y, mu, wt) -2 * wt * ifelse(y > 0, y * log(pmax(mu, 1e-15)), 0)
    ),
    class = c("multinomial", "family")
  )
  attr(f, "as_ridge") <- as.numeric(ridge)
  f
}

#' @rdname autoGLM_families
#' @export
cox <- function() {
  structure(
    list(
      family = "cox",
      link = "log",
      linkfun = log,
      linkinv = exp,
      variance = function(mu) mu,
      dev.resids = function(y, mu, wt) numeric(length(mu))
    ),
    class = c("cox", "family")
  )
}

# Internal family parser mapping any R family / special family to integer codes
# C++ family ids:
#  0 = gaussian, 1 = poisson/quasipoisson, 2 = binomial/quasibinomial,
#  3 = Gamma, 4 = inverse.gaussian, 5 = NB2, 6 = multinomial, 7 = cox,
#  8 = NB1, 9 = beta, 10 = betabinomial, 11 = tweedie
# C++ link ids:
#  0 = identity, 1 = log, 2 = logit, 3 = probit, 4 = cloglog,
#  5 = sqrt, 6 = inverse, 7 = 1/mu^2, 8 = softmax
.parse_family <- function(family) {
  if (is.character(family) && length(family) == 1L) {
    family <- switch(tolower(family),
      gaussian = stats::gaussian(),
      poisson = stats::poisson(),
      binomial = stats::binomial(),
      gamma = stats::Gamma(link = "log"),
      inverse.gaussian = stats::inverse.gaussian(),
      quasipoisson = stats::quasipoisson(),
      quasibinomial = stats::quasibinomial(),
      nb = nbinom2(),
      nbinom2 = nbinom2(),
      nbinom1 = nbinom1(),
      beta = beta_family(),
      beta_family = beta_family(),
      betabinomial = betabinomial(),
      tweedie = tweedie(),
      zip = zip(),
      zinb = zinb(),
      dm = dirichlet_multinomial(),
      dirichlet_multinomial = dirichlet_multinomial(),
      multinomial = multinomial(),
      cox = cox(),
      student_t = student_t(),
      tobit = tobit(),
      stop("Unknown family name: ", family, call. = FALSE)
    )
  }
  if (is.function(family)) family <- family()
  if (!inherits(family, "family")) {
    stop("Supply a GLM family object (e.g. gaussian(), binomial(), nbinom2(), nbinom1(), beta_family(), betabinomial(), tweedie(), multinomial(), cox()).",
         call. = FALSE)
  }
  fname <- family$family
  lname <- family$link
  auto_theta <- FALSE
  theta <- 1.0
  quasi <- FALSE
  auto_phi <- FALSE
  phi_init <- 1.0

  if (inherits(family, "multinomial") || identical(fname, "multinomial")) {
    rdg <- attr(family, "as_ridge")
    if (is.null(rdg)) rdg <- 0.5
    return(list(f = family, name = "multinomial", id = 6L, link = "softmax",
                link_id = 8L, quasi = FALSE, known_phi = TRUE,
                auto_theta = FALSE, theta = as.numeric(rdg),
                auto_phi = FALSE, phi_init = 1.0))
  }
  if (inherits(family, "cox") || identical(fname, "cox")) {
    return(list(f = family, name = "cox", id = 7L, link = "log",
                link_id = 1L, quasi = FALSE, known_phi = TRUE,
                auto_theta = FALSE, theta = 1.0,
                auto_phi = FALSE, phi_init = 1.0))
  }
  if (inherits(family, "nbinom1") || identical(fname, "nbinom1")) {
    id <- 8L
    known_phi <- FALSE
    auto_phi <- isTRUE(attr(family, "aglm_auto_phi"))
    phi_init <- if (!is.null(attr(family, "aglm_phi"))) as.numeric(attr(family, "aglm_phi")) else 1.0
    theta <- phi_init
  } else if (inherits(family, "beta_family") || identical(fname, "beta")) {
    id <- 9L
    known_phi <- FALSE
    auto_phi <- isTRUE(attr(family, "aglm_auto_phi"))
    phi_init <- if (!is.null(attr(family, "aglm_phi"))) as.numeric(attr(family, "aglm_phi")) else 10.0
    theta <- phi_init
  } else if (inherits(family, "betabinomial") || identical(fname, "betabinomial")) {
    id <- 10L
    known_phi <- FALSE
    auto_phi <- isTRUE(attr(family, "aglm_auto_phi"))
    phi_init <- if (!is.null(attr(family, "aglm_phi"))) as.numeric(attr(family, "aglm_phi")) else 10.0
    theta <- phi_init
  } else if (inherits(family, "tweedie") || identical(fname, "tweedie")) {
    id <- 11L
    known_phi <- FALSE
    auto_theta <- isTRUE(attr(family, "as_auto_p"))
    theta <- if (!is.null(attr(family, "as_p"))) as.numeric(attr(family, "as_p")) else 1.5
    auto_phi <- isTRUE(attr(family, "aglm_auto_phi"))
    phi_init <- if (!is.null(attr(family, "aglm_phi"))) as.numeric(attr(family, "aglm_phi")) else 1.0
  } else if (grepl("^negative binomial", tolower(fname))) {
    auto_theta <- isTRUE(attr(family, "aglm_auto_theta"))
    if (!is.null(attr(family, "aglm_theta"))) {
      theta <- as.numeric(attr(family, "aglm_theta"))
    } else if (is.function(family$getTheta)) {
      auto_theta <- isTRUE(family$n.theta > 0)
      theta <- as.numeric(family$getTheta(TRUE))
    } else if (exists(".Theta", envir = environment(family$variance), inherits = FALSE)) {
      theta <- as.numeric(get(".Theta", envir = environment(family$variance), inherits = FALSE))
    }
    id <- 5L
    known_phi <- TRUE
  } else {
    quasi <- startsWith(fname, "quasi")
    id <- match(fname, c("gaussian", "poisson", "binomial", "Gamma", "inverse.gaussian"), 0L) - 1L
    if (fname == "quasipoisson") id <- 1L
    if (fname == "quasibinomial") id <- 2L
    if (id < 0L) stop("Unsupported family: ", fname, call. = FALSE)
    known_phi <- (!quasi) && (id %in% c(1L, 2L, 5L))
  }
  link_id <- match(lname, c("identity", "log", "logit", "probit", "cloglog",
                            "sqrt", "inverse", "1/mu^2", "softmax"), 0L) - 1L
  if (link_id < 0L) stop("Unsupported link function: ", lname, call. = FALSE)
  list(f = family, name = fname, id = id, link = lname, link_id = link_id,
       quasi = quasi, known_phi = known_phi, auto_theta = auto_theta, theta = theta,
       auto_phi = auto_phi, phi_init = phi_init)
}
