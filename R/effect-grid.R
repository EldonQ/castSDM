# A central quantile box flags marginal tails, not necessarily extrapolation.

.cast_check_fit <- function(fit) {
  if (!inherits(fit, "cast_fit")) {
    cli::cli_abort("{.arg fit} must be a {.cls cast_fit} object.")
  }
  if (!length(fit$models)) {
    cli::cli_abort("{.arg fit} carries no fitted models.")
  }
  invisible(fit)
}

# Only the full observed range distinguishes marginal range extrapolation;
# neither a range box nor a central quantile box diagnoses joint support.
.cast_check_support_probs <- function(probs) {
  if (!is.numeric(probs) || length(probs) != 2L || any(!is.finite(probs)) ||
      probs[1] < 0 || probs[2] > 1 || probs[1] >= probs[2]) {
    cli::cli_abort("{.arg support_probs} must be two increasing probabilities in [0, 1].")
  }
  invisible(probs)
}

.cast_support_bounds <- function(ref, probs) {
  .cast_check_support_probs(probs)
  lapply(ref, function(v) {
    v <- v[is.finite(v)]
    if (!length(v)) return(c(NA_real_, NA_real_))
    unname(stats::quantile(v, probs = probs, names = FALSE))
  })
}

.cast_support_rows <- function(X, driver, steps, bounds) {
  baseline <- rep(TRUE, nrow(X))
  for (v in names(bounds)) {
    b <- bounds[[v]]
    if (any(!is.finite(b))) return(matrix(NA, nrow(X), length(steps)))
    baseline <- baseline & is.finite(X[[v]]) & X[[v]] >= b[1] & X[[v]] <= b[2]
  }
  b <- bounds[[driver]]
  out <- vapply(steps, function(s) {
    z <- X[[driver]] + s
    baseline & is.finite(z) & z >= b[1] & z <= b[2]
  }, logical(nrow(X)))
  matrix(out, nrow = nrow(X), ncol = length(steps))
}

.cast_reference <- function(fit, env_vars) {
  ref <- fit$scaling$reference
  if (is.null(ref)) {
    cli::cli_abort(c(
      "{.arg fit} carries no training predictor reference.",
      "i" = "Refit with {.fn cast_fit}; support cannot be judged without it."))
  }
  ref <- as.data.frame(ref)
  miss <- setdiff(env_vars, names(ref))
  if (length(miss)) {
    cli::cli_abort("{.arg fit} reference lacks predictor{?s}: {.val {miss}}.")
  }
  ref[, env_vars, drop = FALSE]
}

# ---- end of effect-grid helpers --------------------------------------------
