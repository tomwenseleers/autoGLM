# A pilot on the channel total. Only the provisional offset uses quiet scans.
# Positive excesses are identified by their one-sided Poisson deviance / dispersion.
.deconv_background <- function(B, Y, O, phi, raw = NULL, mandatory = NULL) {
  if (nrow(B) <= ncol(B) || any(B < 0)) return(NULL)
  n <- nrow(B)
  # Scale one-sided Poisson deviances by the effective dispersion.
  cutoff <- log(n)
  total <- rowSums(Y)
  off <- rowSums(O)
  quiet <- rep(TRUE, n)
  # Initialise the quiet set with all scans, then remove positive outliers.
  for (iter in seq_len(50L)) {
    qr_B <- qr(B[quiet, , drop = FALSE])
    if (qr_B$rank < ncol(B)) return(NULL)
    coef <- pmax(qr.coef(qr_B, (total - off)[quiet]), 0)
    mu <- pmax(1e-10, off + drop(B %*% coef))
    keep <- total <= mu | stats::poisson()$dev.resids(total, mu, 1) <= phi * cutoff
    if (all(keep == quiet)) break
    if (sum(keep) < ncol(B) || iter == 50L) return(NULL)
    quiet <- keep
  }
  qr_B <- qr(B[quiet, , drop = FALSE])
  if (qr_B$rank < ncol(B)) return(NULL)
  if (!is.null(raw)) {
    ind <- match(raw$nz_i, mandatory)
    a <- matrix(0, ncol(B), ncol(Y))
    sel <- which(!is.na(ind))
    if (length(sel)) a[cbind(ind[sel], raw$nz_j[sel])] <- raw$nz_x[sel]
    base <- pmax(1e-10, off + drop(B %*% rowSums(a)))
    D <- stats::poisson()$dev.resids(total, base, 1) / phi
    D[total <= base] <- 0
    if (stats::median(D[quiet]) <= cutoff) return(NULL)
  }
  pmax(qr.coef(qr_B, (Y - O)[quiet, , drop = FALSE]), 0)
}
