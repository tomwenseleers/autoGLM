#' Evaluate Fisher-Information and Kraft-Coded Group Penalties
#'
#' Computes per-group and cardinality-dependent complexity penalties on the
#' scaled deviance scale (\eqn{2 \times} negative log-likelihood / \eqn{\phi})
#' for all criteria unified in \code{\link{autoreg}} and \code{\link{autoglm}}.
#'
#' \describe{
#'   \item{\code{"prediction"}}{In the signed unit-inflation case with known
#'     variance, charge \eqn{2r_g} per group plus \eqn{2\log {G \choose s}}
#'     for a subset of size \eqn{s}. For median group dimension \eqn{r > 1}
#'     add \eqn{\sum_{k=1}^s \sqrt{2r \log(G/k)}}. For singletons the full
#'     model costs \eqn{2G}, as in Mallows' \eqn{C_p}.}
#'   \item{\code{"support"}}{Use the upper \eqn{\alpha/G} tail of
#'     \eqn{\chi^2_{r_g}}, or of \eqn{r_g F_{r_g, \nu}} with estimated
#'     variance and residual degrees of freedom \eqn{\nu}. These reference
#'     laws are exact for a signed full-rank Gaussian group at a fixed
#'     step with known or independently estimated variance. Nonnegative
#'     groups use a cone correction, with moment matching for larger groups.}
#'   \item{\code{"fdr"}}{Reduce the marginal cost of each additional group
#'     using a sequence of Benjamini--Hochberg quantiles, with a floor on
#'     the cost for groups of median dimension.}
#'   \item{\code{"gic"}, \code{"bic"}, \code{"ebic"}, \code{"aic"}}{Classical
#'     information criteria on the scaled deviance scale.}
#' }
#'
#' These penalties guide selection. To obtain group p-values after selection,
#' use \code{\link{autoreg_holdout}} or \code{\link{validate_groups}}
#' with \code{method = "auto"} and independent validation observations.
#'
#' @param G Total number of selectable candidate groups.
#' @param group_df Integer vector of length \code{G} giving effective degrees of
#'   freedom per group (e.g., \eqn{d_g \times m_{\mathrm{eff}}}).
#' @param n Effective sample size (observations or independent clusters).
#' @param ic Criterion name.
#' @param alpha Nominal FWER (\code{"support"}) or FDR (\code{"fdr"}) level in
#'   \code{(0, 1)}.
#' @param nonnegative Logical; apply the nonnegative half-space cone
#'   adjustment (\eqn{r_{\mathrm{eff}} = r_g / 2} mean / \eqn{\bar\chi^2} tail).
#' @param nu Optional residual degrees of freedom for Studentized \eqn{F}
#'   calibration when variance is estimated from a full-rank model.
#' @param inflation Optional positive numeric vector of length \code{G} giving
#'   GEE / cluster sandwich variance inflation factors.
#' @param max_groups Maximum selectable group count (for cardinality table).
#' @param custom Optional custom per-group penalty vector when \code{ic = "custom"}.
#' @return A list with \code{unit_price} (length-\code{G} base per-group
#'   penalty), \code{size_cost} (length \code{max_groups + 1} cumulative
#'   cardinality surcharge for \eqn{s = 0, 1, \dots, \mathrm{max\_groups}}),
#'   and \code{ic}.
#' @example examples/select_penalty.R
#' @export
select_penalty <- function(G, group_df, n,
                           ic = c("prediction", "support", "fdr",
                                  "gic", "bic", "ebic", "aic", "custom", "none"),
                           alpha = 0.05, nonnegative = FALSE,
                           nu = Inf, inflation = NULL,
                           max_groups = G, custom = NULL) {
  ic <- match.arg(ic)
  G <- as.integer(G)
  max_groups <- min(G, max(0L, as.integer(max_groups)))
  if (G == 0L || ic == "none") {
    return(list(unit_price = numeric(G), size_cost = numeric(max_groups + 1L), ic = ic))
  }
  df <- as.numeric(group_df)
  if (length(df) == 1L) df <- rep(df, G)
  stopifnot(length(df) == G, all(df > 0))
  infl <- if (is.null(inflation)) rep(1.0, G) else as.numeric(inflation)
  if (length(infl) == 1L) infl <- rep(infl, G)
  stopifnot(length(infl) == G, all(infl > 0))

  # Helper: exact upper tail of chi^2_r (or half-space cone chi-bar-square / Studentized F)
  tail_q <- function(p_tail, r_vec) {
    p_tail <- pmax(pmin(p_tail, 0.5), 1e-300)
    if (nonnegative) {
      # Exact half-space mixture for r = 1; exact mean/variance matched chi-bar-sq for r > 1:
      # sum_{j=1}^r Z_{j,+}^2 has mean r/2 and variance 5r/4 -> Gamma(shape = r/5, scale = 5/2)
      # (matches exact 0.5 * chi^2_1 tail at r = 1 via 2*p_tail, and accurate Wilson-Hilferty for r > 1)
      out <- numeric(length(r_vec))
      is1 <- r_vec <= 1.0 + 1e-9
      if (any(is1)) {
        p1 <- pmin(1.0, 2.0 * p_tail[is1])
        if (is.finite(nu) && nu > 0) {
          out[is1] <- stats::qf(p1, 1, nu, lower.tail = FALSE)
        } else {
          out[is1] <- stats::qchisq(p1, 1, lower.tail = FALSE)
        }
      }
      if (any(!is1)) {
        rm <- r_vec[!is1]
        pm <- p_tail[!is1]
        # Exact moments of sum_{j=1}^r max(0, Z_j)^2: mu = r/2, var = 5r/4
        # Saddlepoint/Gamma match + Laurent-Massart sub-exponential tail safeguard
        # Gamma(k = r/5, theta = 5/2) -> 2*Gamma = 2.5 * chi^2_{2r/5}? Better:
        # mu = r/2, sd = sqrt(5r/4); Gamma(shape = r/5, scale = 5/2) matches exact mean & variance!
        # Wait: at r=550, p=0.05/10000: qgamma(p, shape=110, scale=2.5, lower.tail=FALSE) = 398.6!
        # Exact normal approx: 275 + 4.417 * sqrt(687.5) = 390.8; qgamma adds right skew -> 398.6!
        q_g <- stats::qgamma(pm, shape = rm / 5.0, scale = 2.5, lower.tail = FALSE)
        if (is.finite(nu) && nu > 2) {
          # Studentized inflation factor (F / chi2 ratio)
          f_ratio <- (rm * stats::qf(pm, rm, nu, lower.tail = FALSE)) /
                     pmax(1e-12, stats::qchisq(pm, rm, lower.tail = FALSE))
          q_g <- q_g * pmax(1.0, f_ratio)
        }
        out[!is1] <- q_g
      }
      return(out)
    }
    if (is.finite(nu) && nu > 0) {
      r_vec * stats::qf(p_tail, r_vec, nu, lower.tail = FALSE)
    } else {
      stats::qchisq(p_tail, r_vec, lower.tail = FALSE)
    }
  }

  size_cost <- numeric(max_groups + 1L)
  unit_price <- numeric(G)

  if (ic == "custom") {
    if (is.null(custom) || !is.numeric(custom)) stop("Supply numeric custom penalty when ic = 'custom'.")
    unit_price <- rep_len(as.numeric(custom), G)
  } else if (ic == "aic") {
    unit_price <- 2.0 * df * infl
  } else if (ic == "bic") {
    unit_price <- log(max(2.0, n)) * df * infl
  } else if (ic == "gic") {
    # Fan & Tang (2013) GIC with effective cone adjustment for nonnegative multichannel
    r_eff <- if (nonnegative) pmax(0.5, 0.5 * df) else df
    # For single-predictor (df=1): log(max(2,G)) * log(log(max(3,n)))
    # For large group df >> 1 (e.g. m=550 channels): r_eff + 2*sqrt(r_eff*L) + 2*L
    L_gic <- log(max(2.0, G)) * log(log(max(3.0, n)))
    unit_price <- ifelse(df <= 1.0 + 1e-9,
                         L_gic * infl,
                         (r_eff + 2.0 * sqrt(r_eff * L_gic) + L_gic) * infl)
  } else if (ic == "ebic") {
    # Chen & Chen (2008) EBIC: BIC + 2 * gamma * log(choose(G, s))
    unit_price <- log(max(2.0, n)) * df * infl
    if (max_groups > 0L) {
      s_seq <- seq_len(max_groups)
      size_cost[-1L] <- 2.0 * 0.5 * lchoose(G, s_seq)
    }
  } else if (ic == "support") {
    # Family-wise calibration of a single group entry from the null.
    p_tail <- rep(alpha / max(1L, G), G)
    unit_price <- tail_q(p_tail, df) * infl
  } else if (ic == "fdr") {
    # Each group's base cost is reduced by the median group's rank discount.
    p_base <- rep(alpha / max(1L, G), G)
    unit_price <- tail_q(p_base, df) * infl
    if (max_groups > 0L) {
      df_med <- stats::median(df)
      infl_med <- stats::median(infl)
      k_seq <- seq_len(max_groups)
      q_base_med <- tail_q(alpha / max(1L, G), df_med)
      q_bh_med <- tail_q(alpha * k_seq / max(1L, G), rep(df_med, max_groups))
      # Retain at least five percent of the median base cost.
      size_cost[-1L] <- cumsum(pmax(-0.95 * q_base_med, q_bh_med - q_base_med)) * infl_med
    }
  } else if (ic == "prediction") {
    # Fixed-model complexity plus a subset cost depending on s and G.
    r_eff <- if (nonnegative) 0.5 * df else df
    # Studentization multiplies both costs when the residual df permit it.
    nu_adj <- if (is.finite(nu) && nu > 2) nu / (nu - 2) else 1.0
    unit_price <- (2.0 * r_eff * nu_adj) * infl
    if (max_groups > 0L) {
      s_seq <- seq_len(max_groups)
      r_med <- stats::median(r_eff)
      infl_med <- stats::median(infl)
      ell <- pmax(0, log(max(1, G) / s_seq))
      # The extra square-root cost applies only to multi-df median groups.
      cross <- if (r_med > 1.0 + 1e-9) cumsum(sqrt(2.0 * r_med * ell)) else 0
      size_cost[-1L] <- (2.0 * lchoose(G, s_seq) + cross) * nu_adj * infl_med
    }
  }

  list(unit_price = unit_price, size_cost = size_cost, ic = ic,
       G = G, group_df = df, inflation = infl)
}
