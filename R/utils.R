# Internal Utility Functions ---------------------------------------------------

#' Validate Species Data Input
#'
#' Checks that input data has required columns and correct types.
#'
#' @param data A `data.frame` to validate.
#' @param required_cols Character vector of required column names.
#' @param response Response column name; when present in `data` its values are
#'   checked to be binary (0/1 or logical). Rows with `NA` trigger a warning.
#'   Default `"presence"`.
#' @param call Caller environment for error reporting.
#'
#' @return `data` (invisibly), or aborts with informative error.
#'
#' @keywords internal
#' @noRd
validate_species_data <- function(data,
                                  required_cols = c("lon", "lat", "presence"),
                                  response = "presence",
                                  call = parent.frame()) {
  if (!is.data.frame(data)) {
    cli::cli_abort(
      "{.arg data} must be a data.frame, not {.obj_type_friendly {data}}.",
      call = call
    )
  }
  missing <- setdiff(required_cols, names(data))
  if (length(missing) > 0) {
    cli::cli_abort(
      "{.arg data} is missing required column{?s}: {.val {missing}}.",
      call = call
    )
  }
  if (length(response) && response %in% names(data)) {
    .cast_check_response(data[[response]], response, call = call)
  }
  invisible(data)
}


#' Validate a Binary Response Vector
#'
#' Aborts unless every non-missing value is 0/1 (logical is accepted: it
#' coerces cleanly to 0/1). Missing rows only warn - dropping them is the
#' caller's decision.
#'
#' @param y Response vector.
#' @param response Column name used in messages.
#' @param call Caller environment for error reporting.
#' @keywords internal
#' @noRd
.cast_check_response <- function(y, response = "presence",
                                 call = parent.frame()) {
  n_na <- sum(is.na(y))
  if (n_na > 0L) {
    cli::cli_warn(
      "Response {.val {response}} has {n_na} missing row{?s}; model fitting will fail or drop them downstream.",
      call = call
    )
  }
  if (is.logical(y)) return(invisible(y))
  vals <- unique(y[!is.na(y)])
  if (!is.numeric(y) || !all(vals %in% c(0, 1))) {
    cli::cli_abort(c(
      "Response {.val {response}} must be binary 0/1; found value{?s}: {.val {utils::head(vals, 5)}}.",
      i = "Recode presence/background as 1/0 before modelling."
    ), call = call)
  }
  invisible(y)
}


#' Reject Non-Numeric Predictor Columns
#'
#' Shared guard for the fit / evaluate / CV / predict pathways: silently
#' coercing a factor with `as.numeric()` would model its level codes, not its
#' values, so non-numeric predictors are rejected everywhere.
#'
#' @param x A `data.frame` of predictor columns.
#' @param arg Argument name used in messages.
#' @param call Caller environment for error reporting.
#' @keywords internal
#' @noRd
.cast_check_numeric_predictors <- function(x, arg = "data",
                                           call = parent.frame()) {
  bad <- names(x)[!vapply(x, function(v) is.numeric(v) || is.logical(v), logical(1))]
  if (length(bad)) {
    cli::cli_abort(c(
      "Non-numeric predictor{?s}: {.val {bad}}.",
      i = "{.arg {arg}} requires semantically valid numeric predictors; do not convert factor level codes to numeric. Supply a documented encoding or exclude the variable."
    ), call = call)
  }
  invisible(x)
}


#' Extract Environmental Variable Names
#'
#' Returns column names excluding coordinates, response, metadata, and
#' non-numeric columns. Useful for identifying which columns in your
#' data are environmental predictors.
#'
#' @param data A `data.frame`.
#' @param response Character. Response column name. Default `"presence"`.
#' @param coords Character vector. Coordinate column names. Default
#'   `c("lon", "lat")`.
#' @param meta Optional character vector of additional metadata column
#'   names to exclude.
#'
#' @details
#' Columns named `HID`, `species`, `sid`, `family`, `category`, `fraction`,
#' `id`, `ID`, `site`, `cell_id`, `grid_id`, `group`, `spid`, `siteid`,
#' `occ`, or `fold` are treated as metadata and excluded from the returned
#' predictor set, together with any names in `meta`. If one of your real
#' predictors carries one of these names, rename the column or pass an
#' explicit predictor vector to the modelling functions instead of relying
#' on auto-detection.
#'
#' @return Character vector of environmental variable names.
#'
#' @export
get_env_vars <- function(data, response = "presence",
                         coords = c("lon", "lat"),
                         meta = NULL) {
  # Default metadata columns commonly found in species data
  default_meta <- c(
    "HID", "species", "sid", "family", "category", "fraction",
    "id", "ID", "site", "cell_id", "grid_id",
    # disdat-specific metadata columns
    "group", "spid", "siteid", "occ", "fold"
  )
  exclude <- unique(c(response, coords, default_meta, meta))
  nms <- setdiff(names(data), exclude)
  nms <- nms[vapply(data[nms], function(v) is.numeric(v) || is.logical(v), logical(1))]

  # Exact non-constancy is invariant to legitimate changes of measurement unit.
  nms[vapply(nms, function(v) .cast_is_varying(data[[v]]), logical(1))]

}


#' Compute AUC via Wilcoxon-Mann-Whitney Estimator
#'
#' A lightweight AUC computation that does not require pROC. Used internally
#' where a Wilcoxon-Mann-Whitney AUC estimate is needed without the pROC
#' dependency, and exported for tests validating the direction convention.
#'
#' @details
#' `evaluate_model_full()` reports AUC through \pkg{pROC}. This function is
#' the same statistic (the Wilcoxon-Mann-Whitney / rank formulation of the
#' Mann-Whitney AUC with `direction = "<"`), verified to agree with
#' `pROC::auc()` to within 1e-8 over randomised cases. It is kept separate
#' because building a full ROC object is unnecessary for the lightweight
#' internal checks. The two paths are deliberately NOT merged: collapsing
#' them would either make the internal checks depend on pROC or make
#' evaluation stop honouring its documented `direction = "<"` fix (which
#' keeps worse-than-random AUC below 0.5).
#'
#' @param y Binary integer vector (0/1).
#' @param pred Numeric vector of predicted probabilities.
#' @return Scalar AUC in \[0, 1\].
#' @keywords internal
#' @noRd
compute_auc <- function(y, pred) {
  ok <- !is.na(y) & !is.na(pred)
  y <- y[ok]; pred <- pred[ok]
  n1 <- sum(y == 1L); n0 <- sum(y == 0L)
  if (n1 == 0L || n0 == 0L) return(NA_real_)
  r <- rank(pred)
  (sum(r[y == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}


#' Cohen's Kappa at a Fixed Threshold
#'
#' Chance-corrected agreement between observed classes and the binary
#' prediction at `threshold`. Reported alongside TSS/SEDI, which use the
#' same threshold, so the three describe one operating point.
#'
#' @param obs Binary 0/1 observed outcomes.
#' @param pred Numeric predicted probabilities.
#' @param threshold Numeric cut; `NA` returns `NA`.
#' @return Scalar kappa in [-1, 1]; `NA` when no class pair is available or
#'   the expected agreement is degenerate.
#' @keywords internal
#' @noRd
compute_kappa <- function(obs, pred, threshold) {
  ok <- is.finite(pred) & !is.na(obs) & obs %in% c(0L, 1L)
  obs <- obs[ok]; pred <- pred[ok]
  if (!length(obs) || length(unique(obs)) < 2L ||
      is.na(threshold) || !is.finite(threshold)) return(NA_real_)
  hit <- pred >= threshold
  tp <- sum(hit & obs == 1L); fn <- sum(!hit & obs == 1L)
  fp <- sum(hit & obs == 0L); tn <- sum(!hit & obs == 0L)
  n <- tp + fn + fp + tn
  if (n == 0L) return(NA_real_)
  po <- (tp + tn) / n
  pe <- ((tp + fp) * (tp + fn) + (fn + tn) * (fp + tn)) / n^2
  if (pe >= 1) return(NA_real_)
  (po - pe) / (1 - pe)
}


#' All-NA Full-Metric Vector
#'
#' The named NA vector [evaluate_model_full()] returns on degenerate input,
#' shared so callers always receive the identical metric schema.
#'
#' @return Named numeric vector of length 13.
#' @keywords internal
#' @noRd
.cast_na_full_metrics <- function() {
  stats::setNames(
    rep(NA_real_, 13L),
    c("auc", "pr_auc", "tss", "sedi", "brier", "logloss", "boyce", "cbi",
      "kappa", "omission_5", "omission_10", "mpa", "tss_threshold")
  )
}


#' Evaluate an Expression Under a Local Random Seed
#'
#' Sets the seed for `expr` and restores the previous RNG state afterwards,
#' so package functions never leak a global `set.seed()` side effect into
#' the caller's session. Uses \pkg{withr} when available; otherwise saves
#' and restores `.Random.seed` manually.
#'
#' @param seed Integer seed, or `NULL` (evaluates `expr` untouched).
#' @param expr Expression (lazily evaluated).
#' @return The value of `expr`.
#' @keywords internal
#' @noRd
.cast_with_seed <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  if (requireNamespace("withr", quietly = TRUE)) {
    return(withr::with_seed(seed, expr))
  }
  has_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (has_seed) get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (has_seed) {
      assign(".Random.seed", old, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }, add = TRUE)
  set.seed(seed)
  expr
}


#' Logit- and Probability-Scale Calibration Helpers
#'
#' Presence-background engines produce scores on different implicit scales
#' (probability forest, maxnet logistic, binomial GAM). When a
#' prevalence target is requested, every engine is shifted on the logit scale
#' by a single constant `b` chosen so that the weighted mean prediction on the
#' training sample equals the target -- the same estimand for every engine,
#' including maxnet, which accepts no row weights at fit time. Fitted
#' offsets are stored on the fit and applied inside
#' `predict_single_model()`, so every consumer (CV folds, evaluation,
#' prediction, effects, permutation importance) sees the calibrated scores.
#'
#' @param p Numeric probability-scale predictions.
#' @param offset Logit-scale shift; `0`/`NULL` is the identity.
#' @keywords internal
#' @noRd
.cast_logit <- function(p) {
  stats::qlogis(pmin(pmax(as.numeric(p), 1e-7), 1 - 1e-7))
}

#' @keywords internal
#' @noRd
.cast_apply_offset <- function(p, offset) {
  if (is.null(offset) || !length(offset) || !is.finite(offset) || offset == 0) {
    return(as.numeric(p))
  }
  stats::plogis(.cast_logit(p) + offset)
}

#' @keywords internal
#' @noRd
.cast_prevalence_offset <- function(p, w, target) {
  ok <- is.finite(p) & is.finite(w) & w > 0
  if (sum(ok) < 10L) return(0)
  p <- p[ok]
  w <- w[ok]
  f <- function(b) sum(w * stats::plogis(.cast_logit(p) + b)) / sum(w) - target
  lo <- -50
  hi <- 50
  flo <- f(lo)
  fhi <- f(hi)
  if (!is.finite(flo) || !is.finite(fhi) || flo > 0 || fhi < 0) return(0)
  stats::uniroot(f, c(lo, hi), tol = 1e-6)$root
}


#' Omission Rate at a Fixed Predicted-Positive Area
#'
#' Threshold-free evaluation in the style of the "omission at E% predicted
#' area" diagnostics (Pearson et al. 2007; biomod2-style internal metric
#' sets): the cut `t` is the inverse empirical quantile of ALL evaluation
#' predictions at `1 - e`, so a fraction `e` of the evaluation surface is
#' predicted present; the metric is the fraction of presences falling below
#' `t`. Low values mean the model ranks most presences inside a small
#' predicted area.
#'
#' @param pred Numeric predicted probabilities.
#' @param obs Binary 0/1 observed outcomes.
#' @param e Predicted-positive area fraction in (0, 1).
#' @return Scalar omission rate in [0, 1]; `NA` when no presence is available.
#' @keywords internal
#' @noRd
compute_omission_at <- function(pred, obs, e = 0.05) {
  ok <- is.finite(pred) & !is.na(obs) & obs %in% c(0L, 1L)
  pred <- pred[ok]; obs <- obs[ok]
  pres <- pred[obs == 1L]
  if (!length(pres) || e <= 0 || e >= 1) return(NA_real_)
  t <- stats::quantile(pred, probs = 1 - e, names = FALSE, type = 1)
  mean(pres < t)
}


#' Minimum Predicted Area Covering a Fraction of Presences
#'
#' Complement of the omission-at-E diagnostic: the cut `t` is the
#' `1 - keep` quantile of the presence predictions, and the metric is the
#' fraction of ALL evaluation predictions at or above `t` — the smallest
#' predicted area that retains `keep` of the presences (Pearson et al.
#' 2007-style MPA). Compact models score low.
#'
#' @param pred Numeric predicted probabilities.
#' @param obs Binary 0/1 observed outcomes.
#' @param keep Presence fraction the area must retain; default `0.9`.
#' @return Scalar area fraction in (0, 1]; `NA` with fewer than 5 presences.
#' @keywords internal
#' @noRd
compute_mpa <- function(pred, obs, keep = 0.9) {
  ok <- is.finite(pred) & !is.na(obs) & obs %in% c(0L, 1L)
  pred <- pred[ok]; obs <- obs[ok]
  pres <- pred[obs == 1L]
  if (length(pres) < 5L || keep <= 0 || keep >= 1) return(NA_real_)
  t <- stats::quantile(pres, probs = 1 - keep, names = FALSE, type = 1)
  mean(pred >= t)
}


#' Full Model Evaluation: discrimination, threshold, and probability-scale scores
#'
#' @param pred Numeric vector of predicted probabilities [0,1].
#' @param obs  Integer/numeric binary observed outcomes (0/1).
#' @param threshold Optional numeric threshold selected on calibration/training
#'   data. When `NULL`, `evaluate_model_full()` selects max-TSS on the supplied
#'   data; predictive workflows should pass a training-fold threshold instead.
#' @return Named numeric vector with ROC-AUC, PR-AUC, TSS, SEDI, Brier score,
#'   log loss, moving-window Boyce, legacy fixed-bin CBI, threshold-based
#'   Cohen's kappa, threshold-free omission@5%/10% predicted area and MPA, and
#'   the threshold used.
#' @details The AUC fixes `pROC::roc(direction = "<")` so a predictor that
#'   ranks absences above presences correctly reports AUC < 0.5 instead of
#'   being silently flipped by `direction = "auto"`. The TSS threshold is the
#'   max-Youden threshold. If no `threshold` is supplied this is optimized on
#'   the supplied labels and is descriptive, not a held-out TSS estimate.
#' @keywords internal
#' @noRd
evaluate_model_full <- function(pred, obs, threshold = NULL,
                                threshold_method = "max_tss") {
  pred <- as.numeric(pred)
  obs <- as.integer(obs)
  ok <- is.finite(pred) & !is.na(obs) & obs %in% c(0L, 1L)
  pred <- pred[ok]
  obs <- obs[ok]
  if (!length(pred)) return(.cast_na_full_metrics())
  pred <- pmin(pmax(pred, 1e-7), 1 - 1e-7)
  if (!all(c(0L, 1L) %in% unique(obs))) {
    # A single-class test fold can still be predicted and scored by proper
    # losses. Discrimination metrics require both classes; no substitute AUC
    # or threshold is manufactured for this fold.
    out <- .cast_na_full_metrics()
    out["brier"] <- mean((pred - obs)^2)
    out["logloss"] <- -mean(obs * log(pred) + (1 - obs) * log1p(-pred))
    if (length(threshold) == 1L && is.finite(threshold))
      out["tss_threshold"] <- threshold
    return(out)
  }

  # Fixed direction keeps worse-than-random AUC below 0.5.
  roc_obj <- tryCatch(
    pROC::roc(obs, pred, quiet = TRUE, direction = "<"),
    error = function(e) NULL)
  auc_val <- tryCatch({
    as.numeric(pROC::auc(roc_obj))
  }, error = function(e) NA_real_)

  if (is.null(threshold)) {
    threshold <- tryCatch(cast_threshold(pred, obs, method = threshold_method),
                          error = function(e) NA_real_)
  }
  threshold <- if (length(threshold) == 1L && is.finite(threshold)) threshold else NA_real_
  tss_val <- .cast_tss(pred, obs, threshold)

  # -- CBI (Continuous Boyce Index) -------------------------------------------
  cbi_val <- tryCatch({
    compute_cbi(pred, obs)
  }, error = function(e) NA_real_)

  boyce_val <- tryCatch(compute_boyce(pred, obs), error = function(e) NA_real_)
  pr_auc_val <- compute_pr_auc(obs, pred)
  sedi_val <- compute_sedi(obs, pred, threshold)
  brier_val <- mean((pred - obs)^2)
  logloss_val <- -mean(obs * log(pred) + (1 - obs) * log1p(-pred))

  c(auc = auc_val,
    pr_auc = pr_auc_val,
    tss = tss_val,
    sedi = sedi_val,
    brier = brier_val,
    logloss = logloss_val,
    boyce = boyce_val,
    cbi = cbi_val,
    kappa = compute_kappa(obs, pred, threshold),
    # Threshold-free omission/area metrics: defined by the score
    # distributions alone, so they stay defined even when no threshold
    # could be selected on the training fold.
    omission_5 = compute_omission_at(pred, obs, e = 0.05),
    omission_10 = compute_omission_at(pred, obs, e = 0.10),
    mpa = compute_mpa(pred, obs, keep = 0.9),
    tss_threshold = threshold)
}


#' True Skill Statistic at a Given Threshold
#'
#' Single implementation of `TSS = sensitivity + specificity - 1`. Three
#' separate copies existed (here, `.tss_score()`, and the GAM tuning loop) and
#' they had already drifted in their NA handling, so changing one silently
#' left the others reporting different numbers.
#'
#' @param pred Numeric predicted scores.
#' @param obs Binary observed outcomes (0/1).
#' @param threshold Numeric cut. `NA`/non-finite yields `NA_real_`.
#' @return Scalar TSS in \[-1, 1\]; `NA_real_` when either class is absent.
#' @keywords internal
#' @noRd
.cast_tss <- function(pred, obs, threshold) {
  if (!length(threshold) || !is.finite(threshold)) return(NA_real_)
  ok <- is.finite(pred) & !is.na(obs)
  pred <- as.numeric(pred[ok])
  obs <- as.integer(obs[ok])
  if (!length(pred) || !all(c(0L, 1L) %in% unique(obs))) return(NA_real_)
  hit <- pred >= threshold
  sum(hit & obs == 1L) / sum(obs == 1L) +
    sum(!hit & obs == 0L) / sum(obs == 0L) - 1
}


#' Continuous Boyce Index (CBI)
#'
#' Fixed equal-width binning (101 bins): Spearman correlation between the
#' bin centres of predicted suitability and observed presence frequency.
#' This is a fixed-bin implementation and deliberately does NOT reproduce
#' the moving-window variant of Hirzel et al. (2006); results are therefore
#' comparable across implementations only approximately.
#'
#' Note the 101-bin equal-width grid is itself a non-standard variant: the
#' reference implementations (ecospat.boyce and friends) use a moving
#' window over the prediction support. Treat this CBI strictly as an
#' internal diagnostic for cross-validation scoring and model comparison
#' *within* cast; do not quote it alongside ecospat-derived Boyce values.
#'
#' @param pred Numeric predicted probabilities.
#' @param obs  Binary 0/1 observed.
#' @param n_bins Integer. Number of fixed equal-width bins. Default 101.
#' @return Scalar CBI in [-1, 1].
#' @keywords internal
#' @noRd
compute_cbi <- function(pred, obs, n_bins = 101L) {
  pres_pred <- pred[obs == 1L]
  if (length(pres_pred) < 5) return(NA_real_)

  bins  <- seq(0, 1, length.out = n_bins + 1L)
  mids  <- (bins[-1] + bins[-(n_bins + 1L)]) / 2

  # Expected: fraction of all predictions in bin (random expectation)
  exp_f <- vapply(seq_len(n_bins), function(i) {
    mean(pred >= bins[i] & pred < bins[i + 1L])
  }, numeric(1))

  # Predicted: fraction of presence predictions in bin
  pred_f <- vapply(seq_len(n_bins), function(i) {
    mean(pres_pred >= bins[i] & pres_pred < bins[i + 1L])
  }, numeric(1))

  # Remove zero-expectation bins
  keep <- exp_f > 0
  if (sum(keep) < 5) return(NA_real_)

  ratio <- pred_f[keep] / exp_f[keep]
  as.numeric(stats::cor(mids[keep], ratio, method = "spearman"))
}


#' Out-of-Fold Fold-Coverage Check
#'
#' `cast_cv()` records `pred_folds`, the number of folds in which each model
#' actually produced predictions. The total count of finite out-of-fold values
#' cannot detect a surface that is complete *within the folds that worked* but
#' missing every fold where the model failed, so both the CV threshold guard
#' and the ensemble threshold guard consult this helper.
#'
#' A `cv` object without `pred_folds` (older objects, or a hand-built one) is
#' treated as fully covered: the guard must not fire on information the object
#' simply does not carry.
#'
#' @param cv A `cast_cv` object.
#' @param mdl_names Character vector of contributing model names.
#' @return List with `ok` (logical per model) and `n_folds` (integer per model).
#' @keywords internal
#' @noRd
.cast_oof_fold_coverage <- function(cv, mdl_names) {
  if (identical(cv$complete, FALSE)) return(list(
    ok = stats::setNames(rep(FALSE, length(mdl_names)), mdl_names),
    n_folds = cv$pred_folds[mdl_names]))
  n_folds <- cv$pred_folds
  if (is.null(n_folds) || !length(n_folds)) {
    return(list(ok = stats::setNames(rep(TRUE, length(mdl_names)), mdl_names),
                n_folds = stats::setNames(rep(NA_integer_, length(mdl_names)), mdl_names)))
  }
  # `fold_status` is a length-k vector of per-fold states (evaluated /
  # single_class / selection_error / ...): its LENGTH is the fold count.
  # `length(unique(fold_status))` counts distinct STATES -- three states over
  # five folds reads as k = 3, which silently lowers the coverage floor to 3
  # of 5 and lets an incomplete out-of-fold surface set the ensemble
  # threshold. The same guard in cast_cv() uses the real k.
  k <- length(cv$fold_status)
  if (!is.finite(k) || k < 1L) k <- max(as.integer(n_folds), na.rm = TRUE)
  n <- stats::setNames(as.integer(n_folds[mdl_names]), mdl_names)
  list(ok = stats::setNames(!is.na(n) & n == k, mdl_names), n_folds = n)
}


#' Validate a Scalar Numeric Argument
#'
#' One shared guard for the numeric arguments that the package documents with
#' a range but did not enforce at runtime. A missing check is not cosmetic:
#' `train_fraction = 0` yields an empty training set and the whole pipeline
#' then runs on it, and `train_fraction = 1` makes `cast_evaluate()` return
#' all-`NA` metrics instead of failing.
#'
#' @param x Value to check.
#' @param arg Argument name for messages.
#' @param lower,upper Inclusive bounds; use `-Inf`/`Inf` for unbounded.
#' @param integer Logical. Require a whole number.
#' @param min_inclusive,max_inclusive Logical. Bound inclusivity.
#' @keywords internal
#' @noRd
.cast_check_scalar <- function(x, arg, lower = -Inf, upper = Inf,
                               integer = FALSE,
                               min_inclusive = TRUE, max_inclusive = TRUE) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x)) {
    cli::cli_abort("{.arg {arg}} must be a single finite number.")
  }
  if (integer && x != round(x)) {
    cli::cli_abort("{.arg {arg}} must be a whole number.")
  }
  lo_ok <- if (min_inclusive) x >= lower else x > lower
  hi_ok <- if (max_inclusive) x <= upper else x < upper
  if (!lo_ok || !hi_ok) {
    brk <- function(op) if (op) "[" else "("
    cli::cli_abort("{.arg {arg}} must be in {brk(min_inclusive)}{format(lower)}, {format(upper)}{brk(max_inclusive)}.")
  }
  if (integer) as.integer(x) else as.numeric(x)
}

.cast_safe_name <- function(x, arg = "name") {
  if (!is.character(x) || length(x) != 1L || is.na(x)) {
    cli::cli_abort("{.arg {arg}} must be a single character string.")
  }
  out <- gsub("[/\\\\]", "_", x)
  out <- gsub("^[.]+", "", out)
  out <- gsub("[^A-Za-z0-9._-]", "_", out)
  out <- gsub("_{2,}", "_", out)
  if (!nzchar(out)) {
    cli::cli_abort(c(
      "{.arg {arg}} {.val {x}} contains no usable filename character{?s}.",
      i = "Use letters, digits, dot, dash or underscore."
    ))
  }
  out
}


#' Null-Coalescing Operator
#'
#' Returns `b` if `a` is `NULL` or zero-length, else `a`. Defined locally to
#' support R < 4.4. Zero-length counts as absent because callers pass empty
#' selections and empty character vectors where a default is wanted.
#'
#' @param a,b Values to compare.
#' @keywords internal
#' @noRd
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a


#' Check and Require a Suggested Package
#'
#' @param pkg Package name.
#' @param reason Why the package is needed.
#' @param call Caller environment.
#' @keywords internal
#' @noRd
check_suggested <- function(pkg, reason = NULL, call = parent.frame()) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    msg <- sprintf("Package {.pkg %s} is required", pkg)
    if (!is.null(reason)) msg <- paste0(msg, " ", reason)
    cli::cli_abort(
      c(paste0(msg, "."), i = "Install it with {.code install.packages(\"{pkg}\")}"),
      call = call
    )
  }
}


#' Content Digest for Cache Keys
#'
#' Returns a stable hash of an arbitrary R object, used to parameterise
#' step- and tile-level checkpoints so that stale caches are never replayed
#' after a configuration or data change. Uses \pkg{digest} when available
#' using SHA-256 over canonical serialization. R source-file bookkeeping is
#' excluded; scientific values and executable expressions remain included.
#'
#' @param x Any R object.
#' @param len Number of hash characters to return (default all).
#' @return Character scalar.
#' @keywords internal
#' @noRd
.cast_digest <- function(x, len = NULL) {
  # R_KEEP_PKG_SOURCE retains srcref -> srcfilealias environments in model
  # calls. Their in-memory bookkeeping changes on an RDS roundtrip. Actual
  # calls, model values, attributes and executable code remain in the hash;
  # only R's source-file metadata is represented by a stable token.
  source_reference <- function(value) {
    if (is.environment(value) && inherits(value, "srcfile"))
      "castSDM:source_file_metadata/v1" else NULL
  }
  # Version 2 omits the session-native encoding header present in version 3.
  # Cache identities must not change between C and UTF-8 for the same inputs.
  raw <- serialize(x, NULL, version = 2L, refhook = source_reference)
  out <- digest::digest(raw, algo = "sha256", serialize = FALSE)
  if (!is.null(len)) out <- substr(out, 1L, len)
  out
}


#' Configure Plot Fonts
#'
#' Sets the font family used by castSDM figures. The package default is the
#' portable \code{"sans"} family (available in every R graphics device); on
#' Windows a user can switch to \code{"Arial"}, which is registered with
#' [grDevices::windowsFont()] when available. The choice is stored in the
#' session option `castSDM.font_family` and read by every plot method; the
#' global ggplot2 theme is never modified. Use [cast_safe_ggsave()] for
#' export so PNG/PDF devices handle fonts consistently.
#'
#' @param family Character. Font family passed to ggplot2. Default
#'   \code{"sans"}.
#'
#' @return Invisibly returns \code{family}.
#' @export
cast_set_plot_defaults <- function(family = "sans") {
  if (.Platform$OS.type == "windows" && identical(tolower(family), "arial")) {
    tryCatch(
      grDevices::windowsFonts(Arial = grDevices::windowsFont("Arial")),
      error = function(e) NULL
    )
  }
  options(castSDM.font_family = family)
  invisible(family)
}


#' Safely Save a ggplot Object
#'
#' Wrapper around [ggplot2::ggsave()] that applies castSDM's configured
#' plotting font and chooses conservative graphics devices. PNG output uses
#' \pkg{ragg} when available and otherwise falls back to base PNG. PDF output
#' uses Cairo when available and otherwise base PDF with an explicit family.
#'
#' @param filename Output filename.
#' @param plot Plot object.
#' @param ... Additional arguments passed to [ggplot2::ggsave()]. When not
#'   supplied, \code{dpi} defaults to \code{600} and \code{bg} defaults to
#'   \code{"transparent"}.
#'
#' @return Invisibly returns \code{filename}.
#' @export
cast_safe_ggsave <- function(filename, plot = ggplot2::last_plot(), ...) {
  check_suggested("ggplot2", "for plot export")
  family <- getOption("castSDM.font_family", "sans")
  if (.Platform$OS.type == "windows" && identical(tolower(family), "arial")) {
    tryCatch(
      grDevices::windowsFonts(Arial = grDevices::windowsFont("Arial")),
      error = function(e) NULL
    )
  }
  if (inherits(plot, c("gg", "ggplot"))) {
    plot <- plot + ggplot2::theme(text = ggplot2::element_text(family = family))
  } else if (inherits(plot, "patchwork")) {
    plot <- plot & ggplot2::theme(text = ggplot2::element_text(family = family))
  }

  ext <- tolower(tools::file_ext(filename))
  device <- NULL
  extra <- list(...)
  if (is.null(extra$dpi)) extra$dpi <- 600L
  if (is.null(extra$bg)) extra$bg <- "transparent"
  if (identical(ext, "png")) {
    device <- if (requireNamespace("ragg", quietly = TRUE)) {
      ragg::agg_png
    } else {
      "png"
    }
  } else if (identical(ext, "pdf")) {
    device <- if (isTRUE(capabilities("cairo"))) {
      grDevices::cairo_pdf
    } else {
      grDevices::pdf
    }
    if (is.null(extra$family)) {
      extra$family <- family
    }
  }

  args <- c(
    list(filename = filename, plot = plot),
    if (!is.null(device)) list(device = device) else list(),
    extra
  )
  do.call(ggplot2::ggsave, args)
  invisible(filename)
}

# ---- Spatial thinning of occurrence coordinates ---------------------------
#' Greedy minimum-distance thinning (spThin style)
#'
#' Keeps a point only when it lies more than `min_dist_km` from every
#' already-kept point, scanning in the requested order. Grid-cell
#' deduplication (one record per covariate cell) is NOT distance thinning:
#' two records in adjacent cells can still sit metres apart, so spatial
#' autocorrelation survives the cell filter. This is the standard remedy
#' (Aiello-Lammens et al. 2015).
#'
#' @param lon,lat Numeric coordinate vectors in METRES (Albers or any
#'   projected CRS; degrees would need a different distance).
#' @param min_dist_km Positive minimum separation in kilometres.
#' @param order `"random"` (seeded; the spThin default) or `"year_desc"`
#'   (known years newest first, unknown years last; recency does not certify
#'   coordinate precision -- deterministic, no seed needed).
#' @param year Optional numeric year vector, required for `"year_desc"`.
#' @param seed Seed for the `"random"` order.
#' @return A logical vector marking the kept points.
#' @keywords internal
#' @noRd
.cast_thin_points <- function(lon, lat, min_dist_km,
                              order = c("random", "year_desc"),
                              year = NULL, seed = NULL) {
  order <- match.arg(order)
  stopifnot(is.numeric(lon), is.numeric(lat), length(lon) == length(lat),
            is.numeric(min_dist_km), length(min_dist_km) == 1L,
            is.finite(min_dist_km), min_dist_km > 0)
  n <- length(lon)
  ok <- is.finite(lon) & is.finite(lat)
  if (order == "year_desc") {
    if (!is.numeric(year) || length(year) != n) {
      stop("order = 'year_desc' requires a year vector of the same length.")
    }
    ord <- order(ifelse(is.finite(year), -year, Inf), method = "radix")
  } else {
    ord <- .cast_with_seed(seed, sample.int(n))
  }
  min_dist_m <- min_dist_km * 1000
  keep <- rep(FALSE, n)
  kx <- numeric(0); ky <- numeric(0)
  for (i in ord) {
    if (!ok[i]) next
    if (length(kx)) {
      d2 <- (lon[i] - kx)^2 + (lat[i] - ky)^2
      if (min(d2) < min_dist_m^2) next
    }
    keep[i] <- TRUE
    kx <- c(kx, lon[i]); ky <- c(ky, lat[i])
  }
  keep
}

.cast_align_future_env <- function(current_env, fut_env, scen) {
  if (!is.data.frame(fut_env)) {
    cli::cli_abort("Scenario {.val {scen}}: future grid must be a data.frame.")
  }
  if (nrow(fut_env) != nrow(current_env)) {
    cli::cli_abort(c(
      "Scenario {.val {scen}}: future grid must have one row per current-grid row.",
      "x" = "Got {nrow(fut_env)} future rows vs {nrow(current_env)} current rows."
    ))
  }
  has_ll <- all(c("lon", "lat") %in% names(current_env)) &&
    all(c("lon", "lat") %in% names(fut_env))
  if (has_ll && (!identical(fut_env$lon, current_env$lon) ||
                 !identical(fut_env$lat, current_env$lat))) {
    key_cur <- paste(current_env$lon, current_env$lat)
    key_fut <- paste(fut_env$lon, fut_env$lat)
    if (anyDuplicated(key_cur) || anyDuplicated(key_fut)) {
      cli::cli_abort(c(
        "Scenario {.val {scen}}: {.val lon}/{.val lat} pairs are not unique.",
        i = "Coordinate matching is ambiguous on duplicated cells; supply unique grid coordinates."
      ))
    }
    idx <- match(key_cur, key_fut)
    if (any(is.na(idx))) {
      cli::cli_abort(
        "Scenario {.val {scen}}: future {.val lon}/{.val lat} rows cannot be matched to the current grid."
      )
    }
    fut_env <- fut_env[idx, , drop = FALSE]
    rownames(fut_env) <- NULL
  }
  fut_env
}

.haversine_km <- function(lat1, lon1, lat2, lon2) {
  R <- 6371
  to_rad <- pi / 180
  dlat <- (lat2 - lat1) * to_rad
  dlon <- (lon2 - lon1) * to_rad
  a <- sin(dlat / 2)^2 +
    cos(lat1 * to_rad) * cos(lat2 * to_rad) * sin(dlon / 2)^2
  a <- pmax(0, pmin(1, a))
  R * 2 * atan2(sqrt(a), sqrt(1 - a))
}

.cast_worker_env <- new.env(parent = emptyenv())

.cast_worker_identity <- function() {
  ns <- asNamespace("castSDM")
  list(
    version = as.character(getNamespaceVersion(ns)),
    path = normalizePath(getNamespaceInfo(ns, "path"), winslash = "/", mustWork = TRUE),
    R = as.character(getRversion()),
    code = .cast_code_dependencies(c(".cast_cv_worker_fold"))
  )
}

.cast_check_worker <- function(expected, actual, worker) {
  fields <- c("version", "path", "R", "code")
  changed <- fields[!vapply(fields, function(field)
    identical(expected[[field]], actual[[field]]), logical(1))]
  if (!length(changed)) return(invisible(TRUE))
  labels <- c(version = "package version", path = "package path", R = "R version", code = "worker code")
  label <- paste(unname(labels[changed]), collapse = ", ")
  cli::cli_abort(c(
    "Worker {worker} differs in {label}.",
    i = "Caller: castSDM {expected$version}, R {expected$R}, {.path {expected$path}}.",
    i = "Worker: castSDM {actual$version}, R {actual$R}, {.path {actual$path}}.",
    i = "Reload the calling session from the intended installed package."
  ))
}

.cast_start_worker_cluster <- function(workers) {
  expected <- .cast_worker_identity()
  libraries <- .libPaths()
  cl <- parallel::makePSOCKcluster(workers, rscript_args = "--vanilla")
  ready <- FALSE
  on.exit(if (!ready) parallel::stopCluster(cl), add = TRUE)
  initialize <- function(libs, package_path) {
    preloaded <- "castSDM" %in% loadedNamespaces()
    is_installed <- file.exists(file.path(package_path, "Meta", "package.rds"))
    if (is_installed) {
      library <- dirname(package_path)
      .libPaths(unique(c(library, libs)))
      ns <- loadNamespace("castSDM", lib.loc = library)
    } else {
      .libPaths(libs)
      if (!requireNamespace("pkgload", quietly = TRUE)) {
        stop("pkgload is required for development-mode parallel workers.")
      }
      pkgload::load_all(package_path, quiet = TRUE, export_all = FALSE)
      ns <- asNamespace("castSDM")
    }
    functions <- c(".cast_code_dependencies", ".cast_cv_worker_fold")
    available <- all(vapply(functions, exists, logical(1), envir = ns, inherits = FALSE))
    code <- if (available) get(functions[1L], envir = ns)(functions[-1L]) else NULL
    list(
      version = as.character(getNamespaceVersion(ns)),
      path = normalizePath(getNamespaceInfo(ns, "path"), winslash = "/", mustWork = TRUE),
      R = as.character(getRversion()),
      code = code,
      preloaded = preloaded
    )
  }
  initialize <- utils::removeSource(initialize)
  environment(initialize) <- baseenv()
  actual <- parallel::clusterCall(cl, initialize, libraries, expected$path)
  for (i in seq_along(actual)) .cast_check_worker(expected, actual[[i]], i)
  ready <- TRUE
  cl
}

.cast_code_identity <- function(fun) {
  paste(deparse(fun, width.cutoff = 500L), collapse = "\n")
}

.cast_lock <- function(path, timeout = 0) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  lock <- filelock::lock(path, timeout = timeout)
  if (is.null(lock)) cli::cli_abort("An active process holds {.path {path}}. Wait for that run before writing here.")
  lock
}

.cast_atomic_rds <- function(value, path, compress = TRUE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temp <- tempfile(".cast-stage-", tmpdir = dirname(path), fileext = ".rds")
  on.exit(if (file.exists(temp)) unlink(temp), add = TRUE)
  saveRDS(value, temp, version = 3, compress = compress)
  .cast_publish_raster(temp, path, overwrite = TRUE)
  invisible(path)
}

.cast_cache_read <- function(path, key) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  x <- tryCatch(readRDS(path), error = function(e) NULL)
  if (!is.list(x) || !identical(x$schema, "cast_cache/3") || !identical(x$key, key) ||
      !is.raw(x$payload) || !identical(x$digest,
        digest::digest(x$payload, algo = "sha256", serialize = FALSE))) return(NULL)
  if (length(x$files)) {
    files <- file.path(dirname(path), names(x$files))
    if (any(!file.exists(files)) || !identical(unname(tools::md5sum(files)), unname(x$files))) return(NULL)
  }
  tryCatch(unserialize(x$payload), error = function(e) NULL)
}

.cast_cache_write <- function(value, path, key, files = character(), compress = TRUE) {
  if (is.null(path)) return(invisible(value))
  if (length(files) && any(dirname(normalizePath(files, winslash = "/")) !=
      normalizePath(dirname(path), winslash = "/", mustWork = FALSE)))
    cli::cli_abort("Cached artifacts must share their receipt directory.")
  hashes <- if (length(files)) stats::setNames(unname(tools::md5sum(files)), basename(files)) else character()
  payload <- serialize(value, NULL, version = 3L)
  .cast_atomic_rds(list(schema = "cast_cache/3", key = key, payload = payload,
    digest = digest::digest(payload, algo = "sha256", serialize = FALSE), files = hashes), path,
    compress = compress)
  invisible(value)
}

.cast_gam_identity <- function(x, variables) {
  if (inherits(x, "formula") || inherits(x, "terms")) {
    allowed <- c(variables, "presence", "~", "+", "s")
    if (all(all.names(x, functions = TRUE) %in% allowed))
      attr(x, ".Environment") <- asNamespace("mgcv")
  } else if (is.list(x)) {
    for (i in seq_along(x)) x[i] <- list(.cast_gam_identity(x[[i]], variables))
  }
  x
}

.cast_fit_identity <- function(fit) {
  memo <- getOption("castSDM.fit_identity_cache")
  if (is.environment(memo) && identical(memo$fit, fit)) return(memo$key)
  models <- lapply(fit$models, function(m) {
    m$fit_elapsed_s <- NULL
    m$warnings <- NULL
    if (is.function(m$predict_function)) m$predict_function <- .cast_callback_identity(m$predict_function)
    if (identical(m$type, "traditional") && identical(m$name, "gam"))
      m$model <- .cast_gam_identity(m$model, fit$env_vars)
    m
  })
  engines <- unique(vapply(names(models), function(m) .cast_engine_package(m) %||% "", character(1)))
  versions <- vapply(engines[nzchar(engines)], function(p) {
    if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else "missing"
  }, character(1))
  key <- .cast_digest(list(
    models = models, env_vars = fit$env_vars, scaling = fit$scaling,
    calibration = fit$calibration, engines = versions,
    formula_identity = .cast_code_identity(.cast_gam_identity),
    code = .cast_code_dependencies(c("predict_single_model", ".cast_selected_gam_terms")),
    schema = "cast_fit/3"
  ))
  if (is.environment(memo)) { memo$fit <- fit; memo$key <- key }
  key
}

.cast_gam_terms <- function(info) {
  if (!identical(info$name, "gam") || identical(info$type, "external")) return(NULL)
  if (!requireNamespace("mgcv", quietly = TRUE)) return(NULL)
  model <- info$model
  if (!inherits(model, "gam") || !identical(model$family$link, "logit") ||
      length(attr(model$terms, "offset")) ||
      !is.null(model$call$offset) || !length(model$smooth)) return(NULL)
  good <- vapply(model$smooth, function(s) length(s$term) == 1L &&
    identical(s$by, "NA") && !inherits(s, "tensor.smooth"), logical(1))
  if (!all(good)) return(NULL)
  vars <- vapply(model$smooth, function(s) s$term, character(1))
  labels <- vapply(model$smooth, function(s) s$label, character(1))
  linear <- attr(model$pterms, "term.labels")
  if (length(linear)) {
    parsed <- lapply(linear, function(x) tryCatch(str2lang(x), error = function(e) NULL))
    if (any(!vapply(parsed, is.symbol, logical(1)))) return(NULL)
    linear_vars <- vapply(parsed, as.character, character(1))
    if (any(!vapply(model$model[linear_vars], is.numeric, logical(1)))) return(NULL)
    vars <- c(vars, linear_vars); labels <- c(labels, linear)
  }
  if (anyDuplicated(vars)) return(NULL)
  stats::setNames(labels, vars)
}

.cast_selected_gam_terms <- function(model, newdata, terms = NULL) {
  requested <- terms
  smooths <- model$smooth
  labels <- vapply(smooths, `[[`, character(1), "label")
  linear <- attr(model$pterms, "term.labels") %||% character()
  coefficients <- model$coefficients
  terms <- terms %||% c(linear, labels)
  numeric_column <- function(x) is.numeric(x) && is.null(dim(x))
  if (!all(terms %in% c(linear, labels)) || !is.null(model$Xcentre) ||
      length(attr(model$nsdf, "drop.ind")) || length(model$nsdf) != 1L ||
      !identical(names(coefficients)[seq_len(model$nsdf)], c("(Intercept)", linear)) ||
      !all(linear %in% names(newdata)) || !all(vapply(newdata[linear], numeric_column, logical(1))))
    return(.cast_predict_gam(model, newdata, type = "terms", terms = requested))
  out <- matrix(NA_real_, nrow(newdata), length(terms), dimnames = list(NULL, terms))
  for (v in intersect(terms, linear)) out[, v] <- newdata[[v]] * coefficients[[v]]
  for (v in intersect(terms, labels)) {
    term <- smooths[[match(v, labels)]]
    variable <- term$term
    x <- if (length(variable) == 1L && identical(term$by, "NA")) newdata[[variable]]
    values <- if (numeric_column(x)) unique(x)
    data <- if (is.null(values)) newdata else stats::setNames(data.frame(values), variable)
    term_coef <- coefficients[seq.int(term$first.para, term$last.para)]
    score <- numeric(nrow(data))
    block_size <- max(1000L, min(50000L, as.integer(floor(500000L / max(1L, length(term_coef))))))
    for (block in seq_len(ceiling(nrow(data) / block_size))) {
      first <- (block - 1L) * block_size + 1L
      rows <- seq.int(first, min(first + block_size - 1L, nrow(data)))
      basis <- mgcv::PredictMat(term, data[rows, , drop = FALSE])
      score[rows] <- drop(basis %*% term_coef) + (attr(basis, "offset") %||% 0)
    }
    out[, v] <- if (!is.null(values) && length(values) < length(x)) score[match(x, values)] else score
  }
  attr(out, "constant") <- coefficients[1L]
  out
}
