#' @keywords internal
#' @example examples/autoGLM-package.R
#' @useDynLib autoGLM, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom Matrix Matrix sparseMatrix crossprod tcrossprod colSums rowSums
#' @importFrom stats gaussian poisson binomial Gamma inverse.gaussian
#'   quasipoisson quasibinomial model.matrix model.response model.offset
#'   model.weights terms delete.response qchisq pchisq qf pf pbeta pnorm
#'   qnorm qt p.adjust rbinom rnorm optimize dnbinom var sd coef fitted
#'   predict residuals
"_PACKAGE"

.default_ncores <- function() {
  .hpc_available_cores()
}

.check_ncores <- function(ncores) {
  if (is.null(ncores)) return(.default_ncores())
  if (!is.numeric(ncores) || length(ncores) != 1L || !is.finite(ncores) ||
      ncores < 1 || ncores != floor(ncores)) {
    stop("ncores must be a positive integer.")
  }
  as.integer(ncores)
}
