# Prespecify the row split independently of the observed outcomes. The
# default one-shot analysis reserves one third of the rows for validation.
.holdout_splits <- function(n, validation, folds, seed) {
  if (!is.null(validation) && !is.null(folds))
    stop("Supply validation or folds, not both.")
  if (n < 4L) stop("Need at least four rows for a discovery/validation split.")
  if (!is.null(validation)) {
    if (is.logical(validation)) {
      if (length(validation) != n || anyNA(validation))
        stop("Logical validation must have one nonmissing entry per row.")
      validation <- which(validation)
    }
    if (!is.numeric(validation) || any(!is.finite(validation)) ||
        any(validation < 1 | validation > n | validation != floor(validation)) ||
        !length(validation) || anyDuplicated(validation))
      stop("Use distinct validation row indices between 1 and n.")
    id <- integer(n)
    id[validation] <- 1L
  } else if (is.null(folds) || length(folds) == 1L) {
    K <- if (is.null(folds)) 1L else .holdout_integer(folds, "folds", 2L)
    if (K > n) stop("More folds than rows.")
    id <- holdout_folds_cpp(n, K, seed)
  } else {
    if (length(folds) != n || anyNA(folds) || !is.null(dim(folds)))
      stop("Supply one nonmissing fold label per row.")
    id <- as.integer(factor(folds))
    if (max(id) < 2L) stop("At least two distinct fold labels are required.")
  }
  if (n - max(tabulate(id)) < 3L) stop("Each discovery set needs at least three rows.")
  id
}

# X and mandatory covariates are kept separate until discovery has selected
# a small set. A PLINK validation never reads an unselected genotype column.
.holdout_rows <- function(X, rows, covariates, spec, n) {
  nc <- if (is.null(covariates)) 0L else ncol(covariates)
  j <- spec$cols[spec$cols > nc] - nc
  if (is.character(X)) {
    path <- paste0(sub("\\.bed$", "", X, ignore.case = TRUE), ".bed")
    z <- extract_plink_cols_cpp(path, n, spec$p - nc, j, rows - 1L, TRUE)
  } else z <- as.matrix(X[rows, j, drop = FALSE])
  if (nc) z <- cbind(covariates[rows, , drop = FALSE], z)
  z
}

# For correlated Gaussian rows work with validation innovations conditional
# on the discovery rows. The intercept too must be transformed by I - A.
.holdout_gls <- function(fit, X, covariates, spec, data, val, train, V, opt) {
  Z <- .holdout_rows(X, seq_len(nrow(V)), covariates, spec, nrow(V))
  group <- spec$group
  if (fit$intercept) {
    Z <- cbind(1, Z)
    group <- c(0L, group)
  }
  C <- V[train, val, drop = FALSE]
  A <- t(solve(V[train, train, drop = FALSE], C))
  residual <- function(x) x[val, , drop = FALSE] - A %*% x[train, , drop = FALSE]
  S <- V[val, val, drop = FALSE] - A %*% C
  d <- list(y = residual(data$y), off = residual(data$off), w = data$w[val, , drop = FALSE])
  .holdout_refit(fit, residual(Z), group, d, opt, (S + t(S)) / 2, intercept = FALSE)
}

.holdout_combine <- function(tests, K, alpha) {
  groups <- unique(tests$group)
  by_group <- split(seq_len(nrow(tests)), factor(tests$group, levels = groups))
  combine <- function(p) {
    unname(vapply(by_group, function(i) {
      x <- p[i]
      if (all(is.na(x))) NA_real_ else min(1, K * min(x, na.rm = TRUE))
    }, numeric(1)))
  }
  adjusted <- combine(tests$adjusted)
  data.frame(group = groups, times_selected = unname(lengths(by_group)),
             times_tested = unname(vapply(by_group, function(i)
               sum(!is.na(tests$p_value[i])), integer(1))),
             p_value = combine(tests$p_value), adjusted = adjusted,
             confirmed = !is.na(adjusted) & adjusted <= alpha,
             stringsAsFactors = FALSE, row.names = NULL)
}

#' Select and test groups on disjoint rows
#'
#' Run \code{\link{autoglm}} / \code{\link{autoreg}} on discovery rows, then test each selected group
#' with the remaining rows. All the screening and selection steps are repeated
#' within each discovery sample. To validate an existing fit on a separate
#' data set, use \code{\link{validate_groups}} with \code{method = "auto"}.
#'
#' @param X Numeric design, sparse matrix or 10x input accepted by
#'   \code{\link{autoglm}}. A PLINK prefix or SNP-major \code{.bed} path streams
#'   single-response GLMs and Cox models with one group per SNP. For other
#'   PLINK models supply a matrix, for example from \code{\link{read_plink}}.
#' @param y Response in the same row order as \code{X} or the PLINK
#'   \code{.fam} file. Supply binary outcomes as 0/1, multinomial outcomes
#'   as a factor or count matrix, and right-censored survival outcomes as
#'   \code{cbind(time, status)} with status 1 for an event and 0 for censoring.
#' @param family Any outcome family supported by \code{\link{autoglm}}.
#' @param ... Other named selection arguments, e.g. \code{group}, \code{always},
#'   \code{ic}, \code{nonnegative} or \code{max_groups}. Discovery can
#'   constrain coefficient signs. The held-out tests are two-sided and
#'   refit the selected terms without sign or shrinkage penalties.
#' @param validation Optional integer indices or logical mask for a single
#'   validation set. By default a random third of the rows is held out.
#' @param folds Alternatively, an integer \eqn{K} of at least two for
#'   balanced random folds, or one fold label per row. Supply labels to
#'   keep related observations together. Choose the partition independently
#'   of outcomes. Fold membership alone does not model within-fold dependence.
#' @param covariates Optional matrix of mandatory predictors, such as genotype
#'   principal components. Include one row per observation.
#' @param weights Known relative precisions for Gaussian, Gamma, inverse
#'   Gaussian, Student and Tobit outcomes, or trial counts for binomial
#'   proportions. Other families accept unit weights and zero masks.
#' @param offset Optional predictor offset. Use log exposure for log counts.
#'   Both offsets and weights accept a scalar, a vector of length \eqn{n}
#'   or a matrix with one column or one column per outcome.
#' @param cov,prec Optional fixed row covariance or precision, up to scale,
#'   for complete Gaussian identity outcomes with unit weights.
#' @param phylo,phylo_model,phylo_param Alternatively supply a tree, covariance
#'   model and fixed parameter for \code{\link{phylo_cov}}. Order rows by tip.
#' @param method \code{"auto"} uses the analytic partial F test for Gaussian
#'   linear models and the fitted-null bootstrap otherwise. \code{"bootstrap"}
#'   simulates the F pivot for Gaussian linear models. \code{"partial_F"}
#'   requests a gain per restriction for other outcomes, calibrated by
#'   bootstrap. See Details.
#' @param control \code{"FWER"} uses Holm adjustment and \code{"FDR"} uses
#'   Benjamini--Yekutieli adjustment within each split.
#' @param alpha Overall validation error level for this analysis.
#' @param selection_alpha Error target passed as \code{alpha} to \code{\link{autoglm}}.
#' @param B Number of null draws per bootstrap test. The minimum possible
#'   simulated p-value is \eqn{1/(B+1)} before multiplicity adjustment.
#' @param seed Nonnegative integer seed for the split and native null draws.
#'   On a given build, changing the thread count leaves the draws unchanged.
#' @param ncores Positive number of OpenMP threads. The default uses the
#'   package's physical core setting. A serial build uses one worker.
#' @param keep_fits Return the discovery fits. The default discards them
#'   after each fold to save memory on wide designs.
#'
#' @details
#' For each selected group compare the model containing all selected and
#' mandatory terms to the same model without that group. The null states
#' that the reduced model describes the validation outcome. A proxy for
#' an omitted predictor can have a real conditional effect.
#'
#' For Gaussian identity models with independent normal errors of common
#' variance after whitening, let \eqn{r_0,r_1} be the two design ranks,
#' \eqn{d=r_1-r_0} and \eqn{S_0,S_1} the residual sums of squares.
#' Then \eqn{F=((S_0-S_1)/d)/(S_1/(n-r_1))} has the exact
#' \eqn{F_{d,n-r_1}} null distribution. With a fixed row covariance
#' the validation response, offset and all columns including the intercept
#' are first residualised against the discovery rows. The conditional
#' covariance is the corresponding Schur complement.
#'
#' Other families use the gain in twice the log likelihood, partial log
#' likelihood or unit deviance. The bootstrap draws fresh outcomes under
#' each fitted deletion model and refits both models. It is approximate
#' when nuisance quantities are estimated. For \code{method = "partial_F"}
#' these models report the gain per tested coefficient, divided by the
#' fitted null dispersion where applicable. This rescaling leaves the
#' simulated p-value unchanged. Only Gaussian linear models use F tables.
#'
#' \describe{
#'   \item{Counts and binary outcomes}{Poisson, binomial, NB2, ZIP and ZINB
#'     draws use their respective laws. The NB size comes from discovery.
#'     Both mixture fits re-estimate the probability of a structural zero.}
#'   \item{Quasi-likelihood}{These models require a working distribution.
#'     Quasi-Poisson uses \eqn{\phi\,\mathrm{Poisson}(\mu/\phi)}.
#'     Quasi-binomial uses Bernoulli draws for binary data, a beta-binomial
#'     law for grouped trials and beta draws for fractional unit-weight
#'     data. The within-row correlation or dispersion is estimated under deletion.}
#'   \item{Continuous outcomes}{The Gaussian with a nonidentity link, Gamma
#'     and inverse Gaussian use a null Pearson dispersion. Student and Tobit
#'     fits re-estimate scale with fixed degrees of freedom or censoring limit.}
#'   \item{Compositions}{Multinomial and Dirichlet-multinomial fits condition
#'     on each observed row total and test the categories jointly.}
#'   \item{Survival}{The Cox statistic uses the Breslow partial likelihood.
#'     Simulations use a piecewise exponential baseline from Breslow increments
#'     and independent censoring estimated by reverse Kaplan--Meier, with
#'     follow-up capped at the last observed time.}
#' }
#' Each test requires independent rows after any Gaussian whitening. A GEE
#' working correlation alone does not specify a joint sampling distribution.
#' See \code{\link{sandwich_inference}} for cluster-robust inference.
#'
#' Ordinary multichannel responses test the union of selected groups on
#' each outcome and combine by Bonferroni across outcomes. Rows with missing
#' responses or zero weights are omitted per outcome. Joint outcomes use
#' complete rows. Untestable groups count towards multiplicity.
#' Across \eqn{K} folds return the minimum within-fold adjusted p-value
#' multiplied by \eqn{K} and capped at one. Empty folds still count.
#' This controls the chosen error rate for the union of discoveries for groups null in
#' every tested model, provided the individual p-values are valid conditional
#' on discovery. No independence between folds is required. The fitted-null
#' bootstrap uses an approximate reference distribution.
#'
#' @return An \code{autoreg_holdout} list. \code{groups} has one row per
#'   group selected in any discovery split, with selection and test counts,
#'   across-fold \code{p_value}, \code{adjusted} and \code{confirmed}.
#'   The \code{tests} table gives the within-fold results (decisions use
#'   \code{alpha / K}). \code{by_response} gives ordinary multichannel
#'   details. \code{fold_id} gives the validation fold of each row, with
#'   zero for training-only rows. \code{fits} is populated if requested.
#' @seealso \code{\link{validate_groups}}, \code{\link{autoglm}}, \code{\link{autoreg}}
#' @examples
#' set.seed(8)
#' X <- matrix(rnorm(300 * 6), 300, 6)
#' y <- 2 * X[, 2] - X[, 4] + rnorm(300)
#' z <- autoreg_holdout(X, y, folds = 3, ic = "support", seed = 41, ncores = 2)
#' z$groups
#'
#' counts <- rpois(300, exp(0.5 + 0.6 * X[, 2]))
#' b <- autoreg_holdout(X, counts, poisson(), validation = 201:300,
#'                      ic = "support", B = 199, seed = 29, ncores = 2)
#' b$tests
#' @export
autoreg_holdout <- function(X, y, family = stats::gaussian(), ...,
                            validation = NULL, folds = NULL, covariates = NULL,
                            weights = NULL, offset = NULL, cov = NULL, prec = NULL,
                            phylo = NULL, phylo_model = c("lambda", "brownian", "ou"),
                            phylo_param = NULL,
                            method = c("auto", "partial_F", "bootstrap"),
                            control = c("FWER", "FDR"), alpha = 0.05,
                            selection_alpha = 0.05, B = 9999L, seed = 1L,
                            ncores = NULL, keep_fits = FALSE) {
  args <- list(...)
  if (length(args) && (is.null(names(args)) || any(!nzchar(names(args))) ||
                       anyDuplicated(names(args)) ||
                       !all(names(args) %in% names(formals(.autoreg_core)))))
    stop("Pass named autoreg/autoglm arguments in ...")
  if (!is.null(args$cluster))
    stop("A GEE working correlation alone is insufficient to simulate a clustered null.")
  if (!is.logical(keep_fits) || length(keep_fits) != 1L || is.na(keep_fits))
    stop("keep_fits must be TRUE or FALSE.")
  if (is.function(family)) family <- family()
  fs <- .holdout_spec(family)
  opt <- .holdout_options(fs, match.arg(method), match.arg(control), alpha, B, seed, ncores)
  y <- .holdout_response(y, opt)
  n <- nrow(y)
  m <- if (opt$fid == 7L) 1L else ncol(y)
  data <- .holdout_data(y, n, m, offset, weights, opt)
  # Also mask the discovery pilots (e.g. the minimum for a Tobit limit).
  if (!is.null(weights)) {
    if (opt$fid == 7L) data$y[data$w[, 1L] == 0, ] <- NA_real_
    else data$y[data$w == 0] <- NA_real_
  }
  id <- .holdout_splits(n, validation, folds, opt$seed)
  K <- max(id)
  if (!is.null(covariates)) {
    covariates <- as.matrix(covariates)
    if (nrow(covariates) != n || !is.numeric(covariates) || any(!is.finite(covariates)))
      stop("Supply one complete numeric covariate row per observation.")
  }
  if (sum(c(!is.null(cov), !is.null(prec), !is.null(phylo))) > 1L)
    stop("Choose only one of cov, prec and phylo.")
  if (!is.null(phylo)) {
    phylo_model <- match.arg(phylo_model)
    if (is.null(phylo_param) && phylo_model != "brownian")
      stop("Choose a fixed phylo_param before testing.")
    cov <- phylo_cov(phylo, model = phylo_model, param = phylo_param)
  }
  if (!is.null(prec)) {
    if (is.null(dim(prec)) || !isSymmetric(unname(as.matrix(prec)))) stop("prec must be symmetric.")
    cov <- chol2inv(chol(as.matrix(prec)))
  }
  if (!is.null(cov)) {
    cov <- as.matrix(cov)
    if (!opt$exact || anyNA(y) || any(data$w != 1) || nrow(cov) != n ||
        !isSymmetric(unname(cov)))
      stop("Row covariance requires complete Gaussian identity outcomes, ",
           "unit weights and a matching symmetric matrix.")
    chol(cov)
  }
  if (is.character(X) && length(X) == 1L &&
      (dir.exists(X) || grepl("\\.(mtx|mtx\\.gz|h5|h5ad)$", X, ignore.case = TRUE)))
    X <- read_10x(X)
  packed <- is.character(X) && length(X) == 1L
  if (packed) {
    if (m != 1L || !opt$fid %in% c(0:5, 7L) || !is.null(args[["group"]]) || !is.null(cov))
      stop("This model needs a matrix input. For small panels use read_plink().")
    fam <- paste0(sub("\\.bed$", "", X, ignore.case = TRUE), ".fam")
    if (nrow(utils::read.table(fam, comment.char = "")) != n)
      stop("Phenotypes must follow .fam order, with exactly one row per individual.")
  } else if (is.null(dim(X)) || nrow(X) != n) {
    stop("X and y must contain the same observations.")
  }

  tests <- by_response <- vector("list", K)
  fits <- if (keep_fits) vector("list", K) else NULL
  for (h in seq_len(K)) {
    val <- which(id == h)
    train <- which(id != h)
    idx <- if (packed) seq_len(n) else train
    if (!packed && (opt$joint || opt$fid == 7L)) {
      ok <- stats::complete.cases(data$y) & data$w[, 1L] > 0
      if (opt$joint) ok <- ok & rowSums(data$y) > 0
      idx <- idx[ok[idx]]
      if (length(idx) < 3L) stop("Insufficient complete discovery rows in split ", h, ".")
    }
    subset_rows <- function(z) if (is.null(z)) NULL else z[idx, , drop = FALSE]
    Y <- subset_rows(data$y)
    if (packed) Y[val, ] <- NA_real_
    # Do not let a preceding fold's design matrix or fit accumulate in memory.
    fit <- .autoreg_core(X = if (packed) X else subset_rows(X), y = Y,
                   family = family, alpha = selection_alpha,
                   covariates = subset_rows(covariates),
                   offset = if (is.null(offset)) NULL else subset_rows(data$off),
                   weights = if (is.null(weights)) NULL else subset_rows(data$w),
                   cov = if (is.null(cov)) NULL else cov[train, train, drop = FALSE],
                   ncores = opt$ncores, ...)
    if (anyNA(fit$selected) || anyDuplicated(fit$selected)) stop("Use unique group or SNP identifiers.")
    spec <- .holdout_columns(fit)
    this <- opt
    this$seed <- .holdout_seed(opt$seed, 1 + (h - 1) * m)
    if (is.null(cov)) {
      z <- .holdout_rows(X, val, covariates, spec, n)
      d <- lapply(data, function(x) x[val, , drop = FALSE])
      ans <- .holdout_refit(fit, z, spec$group, d, this)
    } else {
      ans <- .holdout_gls(fit, X, covariates, spec, data, val, train, cov, this)
    }
    channel <- attr(ans, "by_response")
    if (!is.null(channel)) {
      channel$fold <- rep.int(h, nrow(channel))
      by_response[[h]] <- channel
      attr(ans, "by_response") <- NULL
    }
    ans$fold <- rep.int(h, nrow(ans))
    ans$confirmed <- !is.na(ans$adjusted) & ans$adjusted <= alpha / K
    tests[[h]] <- ans
    if (keep_fits) fits[[h]] <- fit
    fit <- NULL
  }
  tests <- do.call(rbind, tests)
  rownames(tests) <- NULL
  structure(list(groups = .holdout_combine(tests, K, alpha), tests = tests,
                 by_response = do.call(rbind, by_response), fold_id = id, fits = fits,
                 control = opt$control, alpha = alpha, method = opt$method),
            class = "autoreg_holdout")
}

#' @export
print.autoreg_holdout <- function(x, ...) {
  cat("Held-out group tests,", max(x$fold_id), "split(s),", x$control, "at", x$alpha, "\n")
  print(x$groups, row.names = FALSE, ...)
  invisible(x)
}
