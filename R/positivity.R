# Multivariate positivity (training-envelope overlap). Zero DAG syntax; O(N * p^2) BLAS speed.

.cast_positivity_params <- function(reference, shrinkage = 0.01) {
  if (is.null(reference) || !is.data.frame(reference) && !is.matrix(reference)) {
    return(list(active = FALSE))
  }
  df <- as.data.frame(reference)
  num <- vapply(df, is.numeric, logical(1))
  cols <- names(df)[num]
  if (!length(cols) || nrow(df) < 3L) return(list(active = FALSE))
  M <- as.matrix(df[, cols, drop = FALSE])
  storage.mode(M) <- "numeric"
  med <- vapply(seq_len(ncol(M)), function(j) stats::median(M[, j], na.rm = TRUE), numeric(1))
  for (j in seq_len(ncol(M))) {
    bad <- !is.finite(M[, j])
    if (any(bad)) M[bad, j] <- if (is.finite(med[j])) med[j] else 0
  }
  cm <- colMeans(M)
  cs <- vapply(seq_len(ncol(M)), function(j) stats::sd(M[, j]), numeric(1))
  keep <- is.finite(cs) & cs > 0
  if (!any(keep)) return(list(active = FALSE))
  cols <- cols[keep]; cm <- cm[keep]; cs <- cs[keep]
  Z <- sweep(sweep(M[, keep, drop = FALSE], 2L, cm, "-"), 2L, cs, "/")
  p <- ncol(Z)
  S <- if (p == 1L) matrix(1, 1L, 1L) else stats::cov(Z)
  S[!is.finite(S)] <- 0
  S_reg <- (1 - shrinkage) * S + shrinkage * diag(p)
  R <- tryCatch(chol(S_reg), error = function(e) chol(diag(p)))
  R_inv <- backsolve(R, diag(p))
  d_tr <- sqrt(rowSums((Z %*% R_inv)^2))
  q75 <- unname(stats::quantile(d_tr, 0.75, names = FALSE))
  iqr <- stats::IQR(d_tr)
  mx <- max(d_tr)
  thr <- if (length(d_tr) >= 4L && is.finite(iqr) && iqr > 0) min(mx, q75 + 1.5 * iqr) else mx
  list(active = TRUE, cols = cols, cm = cm, cs = cs, R_inv = R_inv,
       threshold = thr, train_inside_share = mean(d_tr <= thr))
}

.cast_positivity_inside <- function(params, X) {
  n <- nrow(X)
  if (!n) return(logical(0))
  if (is.null(params) || !isTRUE(params$active)) return(rep(TRUE, n))
  if (!all(params$cols %in% names(X))) return(rep(FALSE, n))
  M <- as.matrix(X[, params$cols, drop = FALSE])
  storage.mode(M) <- "numeric"
  ok <- rowSums(!is.finite(M)) == 0L
  out <- rep(FALSE, n)
  if (!any(ok)) return(out)
  Z <- sweep(sweep(M[ok, , drop = FALSE], 2L, params$cm, "-"), 2L, params$cs, "/")
  d <- sqrt(rowSums((Z %*% params$R_inv)^2))
  out[ok] <- is.finite(d) & d <= params$threshold
  out
}
