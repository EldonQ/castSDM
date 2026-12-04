# Multivariate positivity (training-envelope overlap) and 3-tier credible
# counterfactual effect classification. Zero DAG syntax; O(N * p^2) BLAS speed.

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

# 3-tier credible counterfactual effect code:
# -1 = Positivity / extrapolation caution (outside multivariate training support)
#  0 = Uncertain / model-sensitive (inside support, but models conflict or |delta| <= SD)
#  1 = High-confidence decrease (inside support, models agree, |delta| > SD, delta < 0)
#  2 = High-confidence increase (inside support, models agree, |delta| > SD, delta > 0)
.cast_effect_tier <- function(change, sd, positivity, sign_agreement, sign_conflict,
                              eps = 1e-12) {
  n <- length(change)
  tier <- rep(NA_real_, n)
  ok <- is.finite(change)
  if (!any(ok)) return(tier)
  pos <- !is.na(positivity) & as.logical(positivity)
  tier[ok & !pos] <- -1
  in_pos <- ok & pos
  if (!any(in_pos)) return(tier)
  agree <- (!is.finite(sign_conflict) | sign_conflict == 0) &
    (!is.finite(sign_agreement) | sign_agreement >= 1 - 1e-12)
  above_noise <- abs(change) > eps & (!is.finite(sd) | abs(change) > sd)
  confident <- in_pos & agree & above_noise
  tier[in_pos & !confident] <- 0
  tier[confident & change < 0] <- 1
  tier[confident & change > 0] <- 2
  tier
}

.cast_credibility_accumulator <- function() {
  e <- new.env(parent = emptyenv())
  e$counts <- c(n_valid = 0, n_positivity_caution = 0, n_uncertain = 0,
                n_confident_decrease = 0, n_confident_increase = 0)
  e
}

.cast_credibility_accumulate <- function(e, tier) {
  ok <- is.finite(tier)
  if (!any(ok)) return(invisible(e))
  t <- tier[ok]
  e$counts <- e$counts + c(
    length(t), sum(t == -1), sum(t == 0), sum(t == 1), sum(t == 2)
  )
  invisible(e)
}

.cast_credibility_summary <- function(e) {
  c <- e$counts
  n <- c[["n_valid"]]
  div <- function(x) if (n > 0) x / n else NA_real_
  data.frame(
    n_valid = n,
    n_positivity_caution = c[["n_positivity_caution"]],
    n_uncertain = c[["n_uncertain"]],
    n_confident_decrease = c[["n_confident_decrease"]],
    n_confident_increase = c[["n_confident_increase"]],
    share_positivity_caution = div(c[["n_positivity_caution"]]),
    share_uncertain = div(c[["n_uncertain"]]),
    share_confident_decrease = div(c[["n_confident_decrease"]]),
    share_confident_increase = div(c[["n_confident_increase"]]),
    share_confident_total = div(c[["n_confident_decrease"]] + c[["n_confident_increase"]]),
    row.names = NULL
  )
}
