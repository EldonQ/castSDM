#' Evaluate Fitted Models
#'
#' Computes discrimination, threshold-dependent, calibration, and suitability
#' metrics for fitted models on test data. Threshold-dependent metrics (TSS,
#' SEDI, kappa) are evaluated at thresholds supplied by the caller -- by
#' convention the pooled out-of-fold thresholds from [cast_cv()], the same
#' operating point used by [cast_ensemble()] and downstream products. Without
#' supplied thresholds the function falls back to selecting them on this
#' fit's in-sample training predictions, which is optimistic for flexible
#' learners; the fallback is recorded in the result.
#'
#' @param fit A [cast_fit] object.
#' @param test_data A `data.frame` with `presence` column and the same
#'   predictor variables used in fitting.
#' @param response Character. Response column name. Default `"presence"`.
#' @param threshold_method Binary threshold rule when `thresholds` is not
#'   supplied (or lacks an entry for a model). See [cast_threshold()].
#'   Default `"max_tss"`.
#' @param thresholds Optional named numeric vector of per-model binary
#'   thresholds, applied to the held-out predictions. Pass
#'   `cv$thresholds` from [cast_cv()]: those are selected on pooled
#'   out-of-fold predictions, so the held-out labels never influence the
#'   operating point. `NA`/missing entries per model fall back to the
#'   in-sample selection for that model.
#' @param clamp Clamp predictors to this fit's training range before every
#'   engine prediction. Default `FALSE`; [cast_run()] supplies its protocol.
#'
#' @return A `cast_eval` object (S3 class) whose `threshold_source` records
#'   whether thresholds were caller-supplied (`"out_of_fold_cv"`) or selected
#'   on in-sample training predictions (`"in_sample_training"`). Without
#'   training or supplied thresholds, binary metrics are unassessed and
#'   `threshold_source` is `"unavailable"`; test labels never select a threshold.
#'
#' @details
#' - **AUC**: Area Under the Receiver Operating Characteristic curve,
#'   measuring discrimination ability. Computed via [pROC::roc()] with
#'   `direction = "<"` fixed, so a worse-than-random model correctly reports
#'   AUC < 0.5 instead of being mirrored by `direction = "auto"`.
#' - **TSS**: evaluated at the supplied (out-of-fold) threshold, never tuned
#'   on the held-out labels.
#' - **PR-AUC/SEDI**: complementary rare-event discrimination metrics; PR-AUC's
#'   baseline depends on the sampled prevalence.
#' - **Boyce**: moving-window background-based estimate; `cbi_mean` is retained
#'   as a legacy fixed-bin diagnostic.
#'
#' @seealso [cast_fit()], [cast_predict()], [cast_cv()]
#'
#' @export
cast_evaluate <- function(fit, test_data, response = "presence",
                          threshold_method = "max_tss", thresholds = NULL,
                          clamp = FALSE) {
  check_suggested("pROC", "for AUC computation")
  if (!is.logical(clamp) || length(clamp) != 1L || is.na(clamp))
    cli::cli_abort("clamp must be TRUE or FALSE.")

  # `NULL[["presence"]]` is NULL, `sum(is.na(NULL))` is 0 and
  # `all(logical(0) %in% c(0, 1))` is TRUE, so the response check below
  # silently PASSED for a NULL test set and the function returned all-NA
  # metrics as if the evaluation had merely been inconclusive.
  if (!is.data.frame(test_data)) {
    cli::cli_abort(
      "{.arg test_data} must be a data.frame, not {.obj_type_friendly {test_data}}."
    )
  }
  if (!response %in% names(test_data)) {
    cli::cli_abort("{.arg test_data} is missing the response column {.val {response}}.")
  }
  if (!is.null(thresholds) &&
      (!is.numeric(thresholds) || is.null(names(thresholds)))) {
    cli::cli_abort("{.arg thresholds} must be NULL or a named numeric vector.")
  }
  .cast_check_response(test_data[[response]], response)
  Y_test <- test_data[[response]]
  env_vars <- fit$env_vars

  X_test_raw <- as.data.frame(test_data[, env_vars, drop = FALSE], check.names = FALSE)
  # Same guard as the fit path: reject non-numeric predictors instead of
  # silently coercing factor level codes with as.numeric().
  .cast_check_numeric_predictors(X_test_raw, arg = "test_data")
  for (col in names(X_test_raw)) {
    X_test_raw[[col]] <- as.numeric(X_test_raw[[col]])
  }
  X_test_raw <- .cast_impute(X_test_raw, fit$scaling$impute)
  if (clamp && !is.null(fit$scaling$reference))
    X_test_raw <- .cast_clamp(X_test_raw, fit$scaling$reference)

  test_coords <- if (all(c("lon", "lat") %in% names(test_data))) {
    test_data[, c("lon", "lat"), drop = FALSE]
  } else {
    NULL
  }

  results <- list()
  predictions <- data.frame(obs = Y_test)
  native_predictions <- data.frame(obs = Y_test)
  fallback_used <- FALSE
  used_thresholds <- stats::setNames(rep(NA_real_, length(fit$models)),
                                     names(fit$models))

  for (mdl_name in names(fit$models)) {
    mdl_info <- fit$models[[mdl_name]]

    pair <- tryCatch(
      predict_single_model(mdl_info, X_test_raw, output = "both", coords = test_coords),
      error = function(e) list(score = rep(NA_real_, nrow(test_data)),
                              native = rep(NA_real_, nrow(test_data)))
    )
    preds <- pair$score
    predictions[[paste0("HSS_", mdl_name)]] <- preds
    native_predictions[[paste0("HSS_", mdl_name)]] <- pair$native

    thr_info <- .cast_resolve_eval_threshold(
      mdl_info = mdl_info, mdl_name = mdl_name, fit = fit,
      thresholds = thresholds, threshold_method = threshold_method
    )
    threshold <- thr_info$threshold
    if (isTRUE(thr_info$fallback_used)) fallback_used <- TRUE
    used_thresholds[[mdl_name]] <- if (is.finite(threshold)) threshold else NA_real_
    has_threshold <- is.finite(threshold)
    ev <- evaluate_model_full(preds, Y_test, threshold = if (has_threshold) threshold else .5,
                              threshold_method = threshold_method)
    if (!has_threshold) ev[c("tss", "sedi", "kappa", "tss_threshold")] <- NA_real_
    results[[mdl_name]] <- data.frame(
      model       = mdl_name,
      auc_mean    = ev["auc"],
      pr_auc_mean = ev["pr_auc"],
      tss_mean    = ev["tss"],
      sedi_mean   = ev["sedi"],
      brier_mean  = ev["brier"],
      logloss_mean = ev["logloss"],
      boyce_mean  = ev["boyce"],
      cbi_mean    = ev["cbi"],
      kappa_mean  = ev["kappa"],
      omission_5_mean  = ev["omission_5"],
      omission_10_mean = ev["omission_10"],
      mpa_mean    = ev["mpa"],
      tss_threshold = ev["tss_threshold"],
      omission_at_threshold_mean = if (has_threshold && any(Y_test == 1 & is.finite(preds)))
        mean(preds[Y_test == 1 & is.finite(preds)] < threshold) else NA_real_,
      stringsAsFactors = FALSE,
      row.names = NULL
    )
  }

  metrics_df <- do.call(rbind, results)
  rownames(metrics_df) <- NULL

  threshold_source <- if (!any(is.finite(used_thresholds))) {
    "unavailable"
  } else if (is.null(thresholds)) {
    "in_sample_training"
  } else if (fallback_used) {
    "mixed"
  } else {
    "out_of_fold_cv"
  }
  result <- new_cast_eval(metrics = metrics_df, cv_source = FALSE,
                thresholds = used_thresholds,
                threshold_source = threshold_source,
                predictions = predictions, native_predictions = native_predictions)
  result$clamp <- clamp
  result
}

.cast_resolve_eval_threshold <- function(mdl_info, mdl_name, fit,
                                         thresholds, threshold_method) {
  threshold <- if (!is.null(thresholds)) unname(thresholds[mdl_name]) %||% NA_real_ else NA_real_
  if (is.finite(threshold)) {
    return(list(threshold = threshold, fallback_used = FALSE))
  }
  y_train <- fit$scaling$response
  train_ref <- fit$scaling$reference
  if (!is.null(y_train) && !is.null(train_ref) && length(y_train) == nrow(train_ref)) {
    p_train <- tryCatch(
      predict_single_model(mdl_info, train_ref, coords = fit$scaling$coords),
      error = function(e) rep(NA_real_, length(y_train))
    )
    threshold <- tryCatch(
      cast_threshold(p_train, y_train, method = threshold_method),
      error = function(e) NA_real_
    )
  } else {
    cli::cli_warn("Fit lacks stored training responses; binary metrics are unassessed without a supplied threshold.")
  }
  list(threshold = threshold, fallback_used = TRUE)
}


#' Predict with a Single Model (Internal)
#'
#' @param mdl_info Model info list from cast_fit.
#' @param X_raw Raw (unscaled) test data.
#' @param clamp Apply the common raw-input training-range clamp. Requires
#'   `reference` when TRUE; native engine feature clamping remains disabled.
#' @param reference Fitted training predictors used by the common clamp.
#' @return Numeric vector of predictions.
#' @keywords internal
#' @noRd
predict_single_model <- function(mdl_info, X_raw, clamp = FALSE,
                                 output = c("score", "native", "both"), reference = NULL,
                                 coords = NULL) {
  output <- match.arg(output)
  # Every engine receives the same raw-input policy. Native maxnet clamping
  # also clips feature values and is deliberately disabled below.
  if (isTRUE(clamp)) {
    if (is.null(reference)) cli::cli_abort("Clamping requires the fitted training reference.")
    X_raw <- .cast_clamp(X_raw, reference)
  }
  offset <- mdl_info$offset %||% 0
  if (identical(mdl_info$type, "external")) {
    p <- mdl_info$predict_function(mdl_info$model, X_raw)
    if (!is.numeric(p) || !is.null(dim(p)) || length(p) != nrow(X_raw) ||
        any(is.infinite(p)) || any(p[is.finite(p)] < 0 | p[is.finite(p)] > 1)) {
      cli::cli_abort("External model {.val {mdl_info$name}} must return one suitability in [0, 1] per row.")
    }
    return(.cast_prediction_output(as.numeric(p), offset, output))
  }
  if (is.null(mdl_info$model))
    return(.cast_prediction_output(rep(NA_real_, nrow(X_raw)), offset, output))

  nm <- mdl_info$name
  # Engine namespaces are Suggests: fitting loads them, but a fit object
  # reloaded in a fresh session (e.g. readRDS) predicts into bare
  # stats::predict() with no S3 method registered. Loading the namespace
  # here registers the methods; without the package there is nothing to
  # predict with, so NA preserves the per-model robustness contract.
  engine_pkg <- .cast_engine_package(nm)
  if (!is.null(engine_pkg) && !requireNamespace(engine_pkg, quietly = TRUE)) {
    return(.cast_prediction_output(rep(NA_real_, nrow(X_raw)), offset, output))
  }
  p <- if (nm == "rf") {
    .cast_predict_rf(mdl_info$model, X_raw)
  } else if (nm == "maxent") {
    .cast_predict_maxent(mdl_info$model, X_raw)
  } else if (nm == "gam") {
    as.numeric(.cast_predict_gam(mdl_info$model, X_raw))
  } else if (nm == "glm") {
    .cast_predict_glm(mdl_info$model, X_raw)
  } else if (nm == "gbm") {
    .cast_predict_gbm(mdl_info$model, X_raw, n_trees = mdl_info$n_trees %||% 300L)
  } else {
    rep(NA_real_, nrow(X_raw))
  }
  .cast_prediction_output(p, offset, output)
}

.cast_predict_glm <- function(model, newdata) {
  p <- tryCatch(
    suppressWarnings(as.numeric(stats::predict(model, newdata = newdata, type = "response"))),
    error = function(e) rep(NA_real_, nrow(newdata))
  )
  p[!is.finite(p)] <- NA_real_
  pmin(pmax(p, 0), 1)
}

.cast_predict_gbm <- function(model, newdata, n_trees = 300L) {
  nt <- model$n.trees %||% n_trees
  p <- tryCatch(
    as.numeric(gbm::predict.gbm(model, newdata = newdata, n.trees = nt, type = "response")),
    error = function(e) rep(NA_real_, nrow(newdata))
  )
  p[!is.finite(p)] <- NA_real_
  pmin(pmax(p, 0), 1)
}

.cast_predict_maxent <- function(model, newdata, chunk_size = 200000L) {
  n <- nrow(newdata)
  if (n <= chunk_size) {
    return(as.numeric(stats::predict(model, newdata, type = "logistic", clamp = FALSE)))
  }
  result <- numeric(n)
  for (first in seq.int(1L, n, by = chunk_size)) {
    rows <- seq.int(first, min(first + chunk_size - 1L, n))
    result[rows] <- as.numeric(stats::predict(model, newdata[rows, , drop = FALSE],
      type = "logistic", clamp = FALSE))
  }
  result
}

.cast_predict_rf <- function(model, newdata) {
  # Supply a seed so predict.ranger does not advance the caller's RNG.
  predict <- function(data) stats::predict(model, data = data, seed = 42L,
    num.threads = getOption("castSDM.predict_threads"))$predictions[, "1"]

  # Ranger stores one terminal-node index per tree and row. Bound that
  # workspace and input copies without dropping rows or changing the forest.
  bytes_per_row <- 8 * (model$num.trees + 2L * ncol(newdata))
  chunk_mb <- getOption("castSDM.rf_chunk_mb", 128)
  rows_per_call <- max(1L, floor(chunk_mb * 1024^2 / bytes_per_row))
  n <- nrow(newdata)
  if (n <= rows_per_call) return(predict(newdata))

  result <- numeric(n)
  for (first in seq.int(1L, n, by = rows_per_call)) {
    rows <- seq.int(first, min(first + rows_per_call - 1L, n))
    result[rows] <- predict(newdata[rows, , drop = FALSE])
  }
  result
}

# Discrete BAM fitting is retained; regular prediction evaluates the saved
# smooths on a fixed basis, independent of batch size or worker allocation.
.cast_predict_gam <- function(model, newdata, type = "response", terms = NULL) {
  args <- list(object = model, newdata = newdata, type = type)
  if (!is.null(terms)) args$terms <- terms
  if (inherits(model, "bam")) args$discrete <- FALSE
  do.call(stats::predict, args)
}

.cast_prediction_output <- function(p, offset, output) {
  if (output == "native") return(p)
  score <- .cast_apply_offset(p, offset)
  if (output == "both") list(native = p, score = score) else score
}
