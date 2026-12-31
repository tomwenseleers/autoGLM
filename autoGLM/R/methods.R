#' Extract Coefficients, Fitted Values, Residuals, and Summaries for autoGLM Fits
#'
#' Standard S3 extractor and display methods for fitted \code{"autoreg"}
#' objects returned by \code{\link{autoreg}}, \code{\link{autoglm}}, or their
#' specialised wrappers (\code{\link{autogls}}, \code{\link{autopgls}},
#' \code{\link{autogee}}, \code{\link{autopgee}}).
#'
#' @param x,object A fitted \code{"autoreg"} object.
#' @param shrink Logical; if \code{TRUE}, apply optional empirical-Bayes /
#'   James--Stein shrinkage to selected Gaussian slopes.
#' @param drop Logical; for \code{coef.autoglm()}, drop single-column matrix
#'   coefficients to a named numeric vector (default \code{TRUE}).
#' @param type Residual type for \code{residuals.autoreg()}:
#'   \code{"response"} (default), \code{"pearson"}, \code{"deviance"}, or
#'   \code{"working"}.
#' @param ... Additional arguments passed to or from other methods.
#' @return \code{coef()} returns the fitted coefficient matrix (sparse or
#'   dense); \code{fitted()} returns fitted values on the response scale;
#'   \code{residuals()} returns response residuals (requires
#'   \code{keep_data = TRUE}); \code{print()} and \code{summary()} return
#'   \code{x}/\code{object} invisibly.
#' @example examples/coef.autoreg.R
#' @rdname coef.autoreg
#' @export
print.autoreg <- function(x, ...) {
  lbl <- if (!is.null(x$model_type)) x$model_type else "autoreg"
  cat(lbl, " fit (", x$fspec$name, " / ", x$fspec$link, ")\n", sep = "")
  cat(sprintf("  Dimensions : n = %d, p = %d, m = %d, groups G = %d\n", x$n, x$p, x$m, x$G))
  extra <- character(0)
  if (isTRUE(x$nonnegative)) extra <- c(extra, "nonnegative")
  if (isTRUE(x$is_gls)) extra <- c(extra, if (is.finite(x$phylo_lambda)) sprintf("Phylo-GLS (lambda=%.3f)", x$phylo_lambda) else "GLS")
  if (isTRUE(x$is_gee)) extra <- c(extra, sprintf("GEE (%s, rho=%.3f)", x$corstr, x$rho))
  if (isTRUE(x$separation)) extra <- c(extra, "separation-guard")
  if (!is.null(x$disp_coefficients)) extra <- c(extra, "dispformula")
  if (!is.null(x$zi_coefficients)) extra <- c(extra, "ziformula")
  cat(sprintf("  Criterion  : ic = '%s' (alpha = %.3g) | engine = %s%s\n",
              x$ic, x$alpha, x$engine,
              if (length(extra)) paste0(" | ", paste(extra, collapse = ", ")) else ""))
  cat(sprintf("  Selected   : %d / %d groups | deviance = %.2f | penalty = %.2f | time = %.3fs\n",
              length(x$support), x$G, x$deviance, x$penalty, x$elapsed))
  if (length(x$selected) > 0L) {
    show <- utils::head(x$selected, 12L)
    cat("  Active     :", paste(show, collapse = ", "),
        if (length(x$selected) > 12L) sprintf(" ... (+%d more)", length(x$selected) - 12L) else "", "\n")
  }
  invisible(x)
}

#' @rdname coef.autoreg
#' @export
summary.autoreg <- function(object, ...) {
  print(object, ...)
  if (length(object$support) > 0L && object$m <= 4L && length(object$support) <= 25L) {
    cat("\nNonzero coefficients:\n")
    nz <- which(Matrix::rowSums(abs(object$coefficients)) > 0)
    print(round(as.matrix(object$coefficients[nz, , drop = FALSE]), 4))
  }
  invisible(object)
}

#' @rdname coef.autoreg
#' @export
coef.autoreg <- function(object, shrink = FALSE, ...) {
  B <- object$coefficients
  if (isTRUE(shrink) && !is.null(object$shrink_factor)) {
    sel_rows <- which(object$group_id > 0L)
    if (length(sel_rows) > 0L) {
      for (c in seq_len(object$m)) {
        B[sel_rows, c] <- B[sel_rows, c] * object$shrink_factor[c]
      }
    }
  }
  B
}

#' @rdname coef.autoreg
#' @export
fitted.autoreg <- function(object, ...) object$fitted.values

#' @rdname coef.autoreg
#' @export
residuals.autoreg <- function(object, type = c("response", "pearson", "deviance", "working"), ...) {
  type <- match.arg(type)
  if (is.null(object$data)) {
    stop("Refit with keep_data = TRUE or pass y to compute residuals.", call. = FALSE)
  }
  y <- object$data$Y_fit
  mu <- object$fitted.values
  if (is.matrix(y) && ncol(y) == 1L) y <- as.numeric(y[, 1L])
  if (is.matrix(mu) && ncol(mu) == 1L) mu <- as.numeric(mu[, 1L])
  if (length(mu) != length(y) && length(object$na_rows)) mu <- mu[-object$na_rows]
  if (type == "response") return(y - mu)
  if (type == "pearson") {
    vm <- pmax(1e-12, object$fspec$f$variance(mu))
    wt <- as.numeric(object$data$wt[, 1L])
    return((y - mu) * sqrt(wt / vm))
  }
  if (type == "working") {
    ec <- as.numeric(object$eta)
    if (length(ec) != length(y) && length(object$na_rows)) ec <- ec[-object$na_rows]
    dm <- object$fspec$f$mu.eta(ec)
    return((y - mu) / pmax(1e-12, abs(dm)) * sign(dm))
  }
  # Deviance residuals
  wt <- as.numeric(object$data$wt[, 1L])
  d_r <- pmax(0, as.numeric(object$fspec$f$dev.resids(y, mu, wt)))
  sign(y - mu) * sqrt(d_r)
}

#' Predict from a Fitted autoGLM Model
#'
#' @param object A fitted \code{"autoreg"} object.
#' @param newdata Optional new design matrix (or data frame if fitted via
#'   \code{\link{autoglm}} or \code{\link{autoreg}} via a formula). If omitted, returns training predictions.
#' @param offset Optional offset on the link scale for \code{newdata}.
#' @param type \code{"response"} (default: conditional mean, class probabilities,
#'   or Cox relative risk), \code{"link"} (linear predictor), or \code{"class"}
#'   (predicted class labels for multinomial models).
#' @param shrink Logical; apply post-selection empirical-Bayes / James--Stein
#'   shrinkage to selected Gaussian slopes to further reduce prediction MSE.
#' @param ... Unused.
#' @example examples/predict.autoreg.R
#' @export
predict.autoreg <- function(object, newdata = NULL, offset = NULL,
                               type = c("response", "link", "class"),
                               shrink = FALSE, ...) {
  type <- match.arg(type)
  B <- coef.autoreg(object, shrink = shrink)
  if (is.null(newdata)) {
    eta <- if (isTRUE(shrink) && !is.null(object$data)) {
      object$data$O_fit + as.matrix(object$data$X_work %*% B)
    } else object$eta
  } else {
    off_mf <- NULL
    if (!is.null(object$terms) && is.data.frame(newdata)) {
      mf <- stats::model.frame(object$terms, data = newdata,
                               na.action = stats::na.pass, xlev = object$xlevels)
      off_mf <- stats::model.offset(mf)
      X_full <- if (isTRUE(object$sparse_design)) {
        Matrix::sparse.model.matrix(object$terms, mf, contrasts.arg = object$contrasts)
      } else {
        stats::model.matrix(object$terms, mf, contrasts.arg = object$contrasts)
      }
      assign_v <- attr(X_full, "assign")
      X_new <- X_full[, which(assign_v > 0L), drop = FALSE]
    } else {
      X_new <- newdata
    }
    n_new <- nrow(X_new)
    is_sp <- inherits(X_new, "sparseMatrix")
    Xw <- if (object$intercept) {
      if (is_sp) cbind(Matrix::Matrix(1.0, n_new, 1L, sparse = TRUE), X_new) else cbind(1.0, X_new)
    } else X_new
    eff_off <- if (!is.null(offset)) offset else off_mf
    O_new <- if (is.null(eff_off)) {
      matrix(0, n_new, object$m)
    } else if (is.matrix(eff_off)) eff_off else matrix(rep_len(as.numeric(eff_off), n_new), n_new, object$m)
    eta <- O_new + as.matrix(Xw %*% B)
  }
  if (type == "link") {
    if (ncol(eta) == 1L) return(as.numeric(eta))
    return(eta)
  }
  if (object$fspec$id == 6L) {
    P <- object$fspec$f$linkinv(eta)
    colnames(P) <- colnames(B)
    if (type == "class") {
      return(colnames(B)[max.col(P, ties.method = "first")])
    }
    return(P)
  }
  if (object$fspec$id == 7L) {
    return(exp(eta))
  }
  mu <- matrix(object$fspec$f$linkinv(as.numeric(eta)), nrow(eta), ncol(eta),
               dimnames = dimnames(eta))
  if (ncol(mu) == 1L) mu <- as.numeric(mu)
  mu
}

#' Publication-Ready Visualisation for autoGLM Fits
#'
#' Produces clean \pkg{ggplot2} visualisations of selected effects:
#' \code{"coefficients"} (sorted lollipop/bar plot of selected slopes or group
#' L2 norms) or \code{"heatmap"} (multichannel coefficient profile across
#' selected groups and outcomes).
#'
#' @param x A fitted \code{"autoreg"} object.
#' @param type Plot type: \code{"coefficients"} (default) or \code{"heatmap"}.
#' @param top Maximum number of selected groups to display (default \code{25L}).
#' @param ... Unused.
#' @example examples/plot.autoreg.R
#' @export
plot.autoreg <- function(x, type = c("coefficients", "heatmap"), top = 25L, ...) {
  type <- match.arg(type)
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plot.autoreg().")
  }
  if (!length(x$support)) {
    message("No selectable groups entered the model (empty support).")
    return(invisible(NULL))
  }
  B <- as.matrix(x$coefficients)
  gid <- x$group_id
  .data <- ggplot2::.data
  if (type == "coefficients" || x$m == 1L) {
    vals <- vapply(x$support, function(g) {
      sub <- B[gid == g, , drop = FALSE]
      if (length(sub) == 1L) as.numeric(sub) else sqrt(sum(sub^2))
    }, 0.0)
    df <- data.frame(
      group = x$selected,
      value = vals,
      magnitude = abs(vals),
      sign = ifelse(vals >= 0, "Positive / Norm", "Negative"),
      stringsAsFactors = FALSE
    )
    df <- df[order(df$magnitude, decreasing = TRUE), , drop = FALSE]
    df <- utils::head(df, as.integer(top))
    df$group <- factor(df$group, levels = rev(df$group))
    ylab_txt <- if (x$m == 1L && all(x$group_sizes[x$support] == 1L)) "Estimated coefficient" else "Group L2 norm"
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$group, y = .data$value, fill = .data$sign)) +
      ggplot2::geom_col(width = 0.68, show.legend = FALSE) +
      ggplot2::geom_hline(yintercept = 0, colour = "#334155", linewidth = 0.4) +
      ggplot2::coord_flip() +
      ggplot2::scale_fill_manual(values = c("Positive / Norm" = "#00798c", "Negative" = "#d1495b")) +
      ggplot2::labs(
        title = sprintf("autoGLM (%s, ic = '%s'): %d selected groups", x$fspec$name, x$ic, length(x$support)),
        x = NULL, y = ylab_txt
      ) +
      ggplot2::theme_minimal(base_size = 11) +
      ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
    return(p)
  }
  # Multichannel heatmap of top selected rows
  sel_rows <- which(gid %in% x$support)
  row_norm <- sqrt(rowSums(B[sel_rows, , drop = FALSE]^2))
  keep_r <- sel_rows[utils::head(order(row_norm, decreasing = TRUE), as.integer(top))]
  Bs <- B[keep_r, , drop = FALSE]
  df <- expand.grid(predictor = factor(rownames(Bs), levels = rev(rownames(Bs))),
                    outcome = factor(colnames(Bs), levels = colnames(Bs)))
  df$value <- as.numeric(Bs)
  ggplot2::ggplot(df, ggplot2::aes(x = .data$outcome, y = .data$predictor, fill = .data$value)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2(low = "#d1495b", mid = "#f8fafc", high = "#00798c", midpoint = 0) +
    ggplot2::labs(title = sprintf("autoGLM Multichannel Coefficients (%d active)", length(x$support)),
                  x = "Outcome / Channel", y = NULL, fill = "Coef") +
    ggplot2::theme_minimal(base_size = 11)
}
