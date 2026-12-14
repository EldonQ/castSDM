# cast_run(): the single production pipeline ---------------------------------
#
# One orchestration driven by a cast_protocol(): prepare -> select -> fit ->
# spatial CV with fold-local screening -> hold-out evaluation -> full-data refit ->
# prediction/ensemble -> report. When output_dir is supplied, every stage
# lands on disk with content digests (receipts) in manifest.rds.
#
# Protocol guarantees (the four evaluation rules):
#   1. selection, cross-validation, thresholds and ensemble weights are
#      estimated on the TRAINING split only;
#   2. the hold-out split is evaluated exactly once, with the pooled
#      out-of-fold thresholds -- never for choosing anything;
#   3. spatial predictions and ensemble maps use the full-data refit;
#   4. threshold and projection surface share one source: the ensemble
#      threshold is optimised on the out-of-fold ensemble surface and
#      applied unchanged to the refit surface.

#' Run the castSDM Pipeline
#'
#' The single production workflow: spatial hold-out split, variable
#' selection, model fitting, spatial cross-validation with fold-local screening, a one-shot
#' hold-out evaluation, full-data refit, spatial prediction/ensemble (and
#' optional raster projection), and an ODMAP-aligned report -- all driven by
#' one [cast_protocol()]. Every scientific setting is declared once in the
#' protocol; the effective values are echoed into the returned object and,
#' when `output_dir` is supplied, recorded stage by stage with content
#' digests in `manifest.rds`.
#'
#' @section Evaluation protocol:
#' - Variable selection is re-run inside every outer spatial CV fold; the
#'   hold-out split never influences selection, tuning, thresholds or
#'   ensemble weights.
#' - Per-engine binary thresholds and the ensemble threshold are computed
#'   from pooled out-of-fold predictions ([cast_cv()]); the hold-out split
#'   is then evaluated once with those thresholds ([cast_evaluate()]).
#' - The published predictions and ensemble maps use the full-data refit,
#'   carrying the training split's tuned configuration
#'   (`castSDM:::.cast_tuned_args()`).
#' - All stage seeds are applied locally; the caller's RNG state is
#'   restored afterwards.
#'
#' @param species_data A `data.frame` with `lon`, `lat`, `presence` (0/1)
#'   and the environmental predictors.
#' @param env_data Optional `data.frame` of environmental values (same
#'   predictors) for per-site prediction and the ensemble table.
#' @param env_raster,future_rasters Deprecated legacy arguments; raster scenario
#'   projection is now handled by [cast_compare()] after `cast_run()`. Passing
#'   `env_raster` aborts with a clear pointer to [cast_compare()].
#' @param protocol A [cast_protocol()] object.
#' @param select_var_id,select_category Data-aligned selection metadata
#'   passed to [cast_select()] (e.g. variable-level identities and
#'   categories); must have one entry per predictor seen by the screen.
#' @param select_roles Named semantic predictor roles passed to [cast_select()].
#' @param output_dir Optional directory for stage artifacts, tables, the
#'   ODMAP report and the run manifest. Created (recursively) when missing.
#' @param report_meta Optional named list of report metadata passed to
#'   [cast_report_odmap()] (`taxon`, `authors`, `title`, `purpose`, ...).
#' @param verbose Print progress. Default `TRUE`.
#' @param prepared Optional split from [cast_prepare()] applied to exactly
#'   `species_data`. Its row indices and values are verified before use.
#' @param cache_dir Optional shared training-stage cache. With an output
#'   directory, the default is `.cast-cache` in its parent directory, so a new
#'   output location does not invalidate fitted models. No future data or
#'   plotting settings enter a training-stage key.
#' @param resume Reuse verified matching training-stage cache entries.
#'
#' @return A `cast_result` object carrying `screen`, `fit` (training split),
#'   `cv`, `eval` (one-shot hold-out), `fit_full` (full-data refit),
#'   `predict`/`ensemble` (when `env_data` is supplied), `projection` (`NULL`),
#'   the effective `protocol` and the receipt log. Stage files live under `output_dir` when supplied.
#' @param response_data Optional fixed hold-out scenario data as in [cast_cv()].
#'   Its current predictors must exactly match the prepared hold-out in row
#'   order. Future values must cover every eligible candidate, not just the
#'   final selection, so fold-specific climate predictors are changed correctly.
#' @seealso [cast_protocol()], [cast_select()], [cast_cv()],
#'   [cast_evaluate()], [cast_explain()], [cast_explain_raster()],
#'   [cast_compare()], [cast_report_odmap()]
#' @export
cast_run <- function(species_data,
                     env_data = NULL,
                     env_raster = NULL,
                     future_rasters = NULL,
                     protocol = cast_protocol(),
                     select_var_id = NULL,
                     select_category = NULL,
                     select_roles = NULL,
                     output_dir = NULL,
                     report_meta = list(),
                     verbose = TRUE, prepared = NULL, cache_dir = NULL,
                     resume = TRUE, response_data = NULL) {
  protocol <- .cast_validate_protocol(protocol)
  cl <- match.call()
  if (!is.data.frame(species_data)) {
    cli::cli_abort(
      "{.arg species_data} must be a data.frame, not {.obj_type_friendly {species_data}}."
    )
  }
  if (!is.null(env_raster) || !is.null(future_rasters)) {
    cli::cli_abort("Raster scenario projection is handled by cast_compare(); run cast_run() for training/validation and pass the result to cast_compare().")
  }
  if (is.null(env_data)) {
    cli::cli_inform("{.arg env_data} not supplied: this cast_run stage returns training/validation results; a separate cast_compare call can project scenarios.")
  }
  out <- .cast_run_dirs(output_dir)
  if (!is.null(output_dir)) {
    run_lock <- .cast_lock(file.path(output_dir, ".training.lock"))
    on.exit(filelock::unlock(run_lock), add = TRUE)
  }
  receipts <- list()
  if (is.null(cache_dir) && !is.null(output_dir)) cache_dir <- file.path(dirname(output_dir), ".cast-cache")
  if (!is.null(cache_dir)) dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  cache_hits <- list()
  stage <- function(name, inputs, expr) {
    code <- .cast_run_stage_identity(name, protocol$models)
    key <- .cast_digest(list(schema = "cast_run/2", inputs = inputs, code = code))
    path <- if (!is.null(cache_dir)) file.path(cache_dir, paste0(name, "-", key, ".rds"))
    value <- if (resume) .cast_cache_read(path, key) else NULL
    cache_hits[[name]] <<- !is.null(value)
    if (is.null(value)) {
      lock <- if (!is.null(path)) .cast_lock(paste0(path, ".lock"), timeout = Inf)
      on.exit(if (!is.null(lock)) filelock::unlock(lock), add = TRUE)
      # A concurrent run may have completed this stage while we waited.
      value <- if (resume) .cast_cache_read(path, key) else NULL
      cache_hits[[name]] <<- !is.null(value)
      if (is.null(value)) {
        value <- force(expr)
        if (name != "04_cv" || isTRUE(value$complete))
          .cast_cache_write(value, path, key)
      }
    } else if (verbose) cli::cli_inform("{name}: verified training cache")
    value
  }

  add_receipt <- function(stage, inputs, value, tables = list(),
                          extra_files = character(0)) {
    elapsed <- Sys.time() - stage_started
    outputs <- data.frame(file = character(0), md5 = character(0),
                          stringsAsFactors = FALSE)
    if (!is.null(out)) {
      files <- character(0)
      stage_file <- file.path(out$stages, paste0(stage, ".rds"))
      saveRDS(value, stage_file)
      files <- c(files, stage_file)
      for (nm in names(tables)) {
        f <- file.path(out$tables, paste0(nm, ".csv"))
        utils::write.csv(tables[[nm]], f, row.names = FALSE)
        files <- c(files, f)
      }
      extra_files <- extra_files[file.exists(extra_files)]
      files <- c(files, extra_files)
      outputs <- data.frame(file = files,
                            md5 = unname(tools::md5sum(files)),
                            stringsAsFactors = FALSE)
    }
    receipts[[length(receipts) + 1L]] <<- list(
      stage = stage,
      cache_hit = isTRUE(cache_hits[[stage]]),
      inputs = inputs,
      outputs = outputs,
      elapsed_secs = round(as.numeric(elapsed, units = "secs"), 2),
      finished = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
    )
    invisible(value)
  }
  stage_started <- Sys.time()

  if (verbose) cli::cli_h1("castSDM run ({length(protocol$models)} engine{?s}: {.val {protocol$models}})")

  # ---- 1. Prepare: spatial hold-out split --------------------------------
  if (verbose) cli::cli_h2("Prep: spatial hold-out split")
  stage_started <- Sys.time()
  holdout_size <- protocol$holdout_block_size %||% protocol$block_size
  split <- stage("01_prepare", list(species_data, protocol$train_fraction,
    protocol$block_method, protocol$holdout_blocks, protocol$coords_crs, holdout_size, protocol$seed, prepared), if (is.null(prepared)) cast_prepare(
    species_data, train_fraction = protocol$train_fraction,
    seed = protocol$seed, split = "spatial",
    block_method = protocol$block_method, n_blocks = protocol$holdout_blocks, verbose = verbose,
    coords_crs = protocol$coords_crs, block_size = holdout_size
  ) else .cast_verify_prepared(species_data, prepared))
  if (verbose) {
    cli::cli_inform("Train: {nrow(split$train)} | Hold-out: {nrow(split$test)} | Predictors: {length(split$env_vars)}")
  }
  add_receipt("01_prepare",
    .cast_digest(list(species_data, protocol$train_fraction,
                      protocol$block_method, protocol$holdout_blocks,
                      protocol$coords_crs, holdout_size, protocol$seed)),
    split, tables = list(split_class_balance = split$fold_design$class_balance))

  # Freeze and inspect every spatial split before any model is fitted.
  stage_started <- Sys.time()
  design_inputs <- list(split$train, protocol$cv_k, protocol$block_method,
    protocol$block_size, protocol$coords_crs, protocol$buffer,
    protocol$buffer_unit, protocol$n_repeat, protocol$seed)
  cv_plan <- tryCatch(stage("01_cv_design", design_inputs, .cast_cv_plan(split$train,
    k = protocol$cv_k, block_method = protocol$block_method,
    block_size = protocol$block_size, coords_crs = protocol$coords_crs,
    buffer = protocol$buffer, buffer_unit = protocol$buffer_unit,
    n_repeat = protocol$n_repeat, seed = protocol$seed)), cast_spatial_design_error = function(e) {
      if (!is.null(out)) utils::write.csv(data.frame(block_size_m = e$block_size_m,
        size_source = e$size_source, requested_folds = e$requested_folds,
        occupied_blocks = e$occupied_blocks, error = conditionMessage(e)),
        file.path(out$tables, "cv_design_failure.csv"), row.names = FALSE)
      stop(e)
    })
  if (!is.null(out)) unlink(file.path(out$tables, "cv_design_failure.csv"))
  add_receipt("01_cv_design", .cast_digest(design_inputs), cv_plan,
    tables = list(cv_fold_design = cv_plan$balance))
  .cast_cv_check_plan(cv_plan, verbose)
  if (verbose) {
    design <- cv_plan$balance
    worst <- which.min(design$train_presence)
    usable <- sum(design$discrimination_defined)
    cli::cli_inform("Spatial design: {usable}/{nrow(design)} test folds can estimate discrimination; the smallest training presence count is {design$train_presence[worst]} (repeat {design$replicate[worst]}, fold {design$fold[worst]}).")
  }

  response_data <- .cast_response_validation_data(response_data, split$env_vars)
  if (!is.null(response_data) && !isTRUE(all.equal(
      response_data$current[, split$env_vars, drop = FALSE],
      split$test[, split$env_vars, drop = FALSE], check.attributes = FALSE)))
    cli::cli_abort("cast_run response_data$current must match the prepared hold-out predictors in row order; hold-out labels are never used for explanation fitting.")

  # ---- 2. Variable selection (training split only) ------------------------
  if (verbose) cli::cli_h2("Select: {protocol$select_method} on the training split")
  stage_started <- Sys.time()
  selection_inputs <- list(split$train, protocol$select_method, protocol$select_vif_threshold,
    protocol$select_cor_threshold, protocol$select_preference,
    select_var_id, select_category, select_roles, protocol$block_method, protocol$block_size, protocol$coords_crs, protocol$seed)
  screen <- stage("02_select", selection_inputs, cast_select(
    split$train,
    method = protocol$select_method,
    vif_threshold = protocol$select_vif_threshold,
    cor_threshold = protocol$select_cor_threshold,
    preference_order = protocol$select_preference,
    var_id = select_var_id,
    category = select_category,
    roles = select_roles,
    seed = protocol$seed, verbose = verbose
  ))
  add_receipt("02_select",
    .cast_digest(selection_inputs),
    screen, tables = list(selection_scores = screen$scores))

  if (!is.null(output_dir)) {
    for (name in "vif_log") {
      value <- screen$diagnostics[[name]]
      if (is.matrix(value)) value <- data.frame(fold = seq_len(nrow(value)), as.data.frame(value))
      if (is.data.frame(value)) utils::write.csv(value,
        file.path(output_dir, "tables", paste0("selection_", name, ".csv")), row.names = FALSE)
    }
  }
  if (!length(screen$selected)) cli::cli_abort(c(
    "Spatial selection retained no environmental predictors ({screen$diagnostics$status}).",
    i = "The selection and validation diagnostics were saved. No predictor is forced into an SDM; inspect the data/design before fitting or climate projection."))

  # ---- 3. Fit on the training split ---------------------------------------
  if (verbose) cli::cli_h2("Fit: engines on the training split")
  stage_started <- Sys.time()
  fit_inputs <- list(split$train, screen$selected, protocol$models,
    protocol$rf_ntree, protocol$rf_mtry, protocol$maxent_classes, protocol$maxent_regmult, protocol$gam_backend,
    protocol$tune, protocol$tune_folds, protocol$prevalence_target, protocol$seed)
  fit <- stage("03_fit", fit_inputs, cast_fit(
    split$train, screen = screen, models = protocol$models,
    rf_ntree = protocol$rf_ntree, rf_mtry = protocol$rf_mtry, gam_backend = protocol$gam_backend,
    maxent_classes = protocol$maxent_classes,
    maxent_regmult = protocol$maxent_regmult,
    tune = protocol$tune, tune_folds = protocol$tune_folds,
    prevalence_target = protocol$prevalence_target,
    num_threads = protocol$num_threads, seed = protocol$seed, verbose = verbose
  ))
  fit$screen <- screen
  gam_terms <- .cast_gam_response_diagnostics(list(fit = fit))
  fit$diagnostics$gam_concurvity <- gam_terms
  if (verbose && is.data.frame(gam_terms)) {
    smooths <- gam_terms[gam_terms$term != "para", , drop = FALSE]
    cli::cli_inform("GAM: {nrow(smooths)} smooth terms; {sum(smooths$estimate > .9, na.rm = TRUE)} with concurvity estimate > 0.9. VIF screens linear redundancy; these are interpretation diagnostics, not automatic removal rules.")
  }
  add_receipt("03_fit",
    .cast_digest(list(split$train, screen$selected, protocol$models,
                      protocol$rf_ntree, protocol$rf_mtry,
                      protocol$maxent_classes,
                      protocol$maxent_regmult, protocol$gam_backend, protocol$tune,
                      protocol$tune_folds, protocol$prevalence_target,
                      protocol$seed)),
    fit, tables = list(engine_fits = .cast_fit_table(fit),
      gam_concurvity = gam_terms))

  # ---- 4. Spatial cross-validation (training-fold screening) --------------
  if (verbose) cli::cli_h2("CV: spatial cross-validation with fold-local screening (k = {protocol$cv_k})")
  stage_started <- Sys.time()
  select_args <- list(
    vif_threshold = protocol$select_vif_threshold,
    cor_threshold = protocol$select_cor_threshold,
    preference_order = protocol$select_preference,
    roles = select_roles,
    var_id = select_var_id, category = select_category)
  cv_inputs <- list(cv_plan$folds, response_data, split$train, protocol$select_method, select_args, protocol$models, protocol$cv_k,
    protocol$n_repeat, protocol$block_method, protocol$block_size, protocol$coords_crs, protocol$buffer,
    protocol$buffer_unit, protocol$threshold_method, protocol$aoa,
    protocol$rf_ntree, protocol$rf_mtry, protocol$maxent_classes, protocol$maxent_regmult, protocol$gam_backend,
    protocol$tune, protocol$tune_folds, protocol$prevalence_target, protocol$seed,
    protocol$clamp)
  cv <- stage("04_cv", cv_inputs, cast_cv(
    split$train, screen = screen,
    select_method = protocol$select_method, select_args = select_args,
    k = protocol$cv_k, models = protocol$models,
    block_method = protocol$block_method, block_size = protocol$block_size, coords_crs = protocol$coords_crs,
    buffer = protocol$buffer, buffer_unit = protocol$buffer_unit,
    n_repeat = protocol$n_repeat, tune = protocol$tune,
    tune_folds = protocol$tune_folds,
    threshold_method = protocol$threshold_method,
    aoa = protocol$aoa, prevalence_target = protocol$prevalence_target,
    rf_ntree = protocol$rf_ntree, rf_mtry = protocol$rf_mtry, gam_backend = protocol$gam_backend,
    maxent_classes = protocol$maxent_classes,
    maxent_regmult = protocol$maxent_regmult,
    num_threads = protocol$num_threads, seed = protocol$seed, verbose = verbose,
    clamp = protocol$clamp, response_data = response_data,
    fold_ids = cv_plan$folds, cache_dir = if (!is.null(cache_dir)) file.path(cache_dir, "cv_folds"),
    resume = resume
  ))
  cv_tables <- list(
    cv_metrics = cv$metrics, cv_fold_timings = cv$timings, cv_engine_fits = cv$engine_fits,
    cv_fold_metrics = cv$fold_metrics, cv_fold_design = cv$fold_balance,
    cv_selection_frequency = cv$selection_freq,
    cv_oof_predictions = cv$oof,
    cv_native_oof_predictions = cv$native_oof,
    cv_fold_info = cv$fold_info,
    cv_score_offsets = cv$offsets,
    cv_fold_status = cv$repeat_status %||% data.frame(
      fold = seq_along(cv$fold_status), status = cv$fold_status,
      selected = vapply((cv$selections %||% vector("list", length(cv$fold_status)))[seq_along(cv$fold_status)],
                        paste, character(1), collapse = ";"),
      stringsAsFactors = FALSE)
  )
  add_receipt("04_cv", .cast_digest(cv_inputs), cv, tables = cv_tables)
  # Labels describe evidence coverage only, after every fold has fitted and
  # predicted. They never enter the environmental response calculations.
  if (!is.null(cv$response_validation)) {
    cv$response_validation$observations <- split$test$presence
    if (all(c("lon", "lat") %in% names(split$test)))
      cv$response_validation$coordinates <- split$test[, c("lon", "lat"), drop = FALSE]
  }

  if (!isTRUE(cv$complete) || any(cv$repeat_status$status != "evaluated") ||
      any(!is.finite(as.matrix(cv$oof[, paste0("HSS_", protocol$models), drop = FALSE]))))
    cli::cli_abort("Spatial CV is incomplete. Fold diagnostics were saved; repair the declared design/model failures before hold-out evaluation or projection. No synthetic threshold or replacement fold is used.")

  # ---- 5. One-shot hold-out evaluation (out-of-fold thresholds) -----------
  if (verbose) cli::cli_h2("Evaluate: hold-out split, out-of-fold thresholds")
  stage_started <- Sys.time()
  eval_result <- stage("05_evaluate", list(.cast_fit_identity(fit), split$test,
    cv$thresholds, protocol$threshold_method, protocol$clamp), cast_evaluate(
    fit, split$test,
    threshold_method = protocol$threshold_method,
    thresholds = cv$thresholds, clamp = protocol$clamp
  ))
  if (verbose) print(eval_result)
  add_receipt("05_evaluate",
    .cast_digest(list(fit, split$test, cv$thresholds,
                      protocol$threshold_method, protocol$clamp)),
    eval_result, tables = list(holdout_metrics = eval_result$metrics))

  # ---- 6. Full-data refit (tuned configuration frozen) --------------------
  if (verbose) cli::cli_h2("Refit: full-data models for publication")
  stage_started <- Sys.time()
  tuned <- .cast_tuned_args(fit)
  fit_full <- stage("06_refit", list(species_data, screen$selected, tuned, protocol$models,
    protocol$rf_ntree, protocol$rf_mtry, protocol$maxent_classes, protocol$maxent_regmult, protocol$gam_backend,
    protocol$prevalence_target, protocol$seed), cast_fit(
    species_data, screen = screen, models = protocol$models,
    rf_ntree = protocol$rf_ntree, gam_backend = protocol$gam_backend,
    rf_mtry = tuned$rf_mtry %||% protocol$rf_mtry,
    maxent_classes = tuned$maxent_classes %||% protocol$maxent_classes,
    maxent_regmult = tuned$maxent_regmult %||% protocol$maxent_regmult,
    prevalence_target = protocol$prevalence_target,
    num_threads = protocol$num_threads, seed = protocol$seed, verbose = verbose
  ))
  fit_full$screen <- screen
  add_receipt("06_refit",
    .cast_digest(list(species_data, screen$selected, tuned, protocol$models,
                      protocol$prevalence_target, protocol$gam_backend, protocol$seed)),
    fit_full)

  # ---- 7. Prediction and ensemble (df) / projection (raster) --------------
  predict_result <- NULL
  ensemble_result <- NULL
  projection <- NULL
  if (!is.null(env_data)) {
    if (verbose) cli::cli_h2("Predict: per-site suitability and ensemble")
    stage_started <- Sys.time()
    predict_result <- cast_predict(
      fit_full, env_data, clamp = protocol$clamp,
      cv = cv, aoa = protocol$aoa
    )
    ensemble_result <- cast_ensemble(
      fit_full, cv, env_data,
      method = protocol$ensemble_method,
      min_score = protocol$ensemble_min_score,
      decay = protocol$ensemble_decay,
      fallback = protocol$ensemble_fallback,
      min_metric_folds = protocol$ensemble_min_metric_folds
    )
    ens_summary <- data.frame(
      method = ensemble_result$method,
      threshold = ensemble_result$threshold,
      weights = paste(names(ensemble_result$weights),
                      format(ensemble_result$weights, digits = 4),
                      sep = "=", collapse = "; "),
      weights_fallback = ensemble_result$weights_fallback,
      n = nrow(ensemble_result$predictions),
      mean_hss = mean(ensemble_result$predictions$hss_ensemble, na.rm = TRUE),
      binary_share = mean(ensemble_result$predictions$binary_ensemble, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
    add_receipt("07_predict",
      .cast_digest(list(fit_full, env_data, protocol$clamp, protocol$aoa)),
      predict_result)
    add_receipt("08_ensemble",
      .cast_digest(list(fit_full, cv$metrics, env_data,
                        protocol$ensemble_method,
                        protocol$ensemble_min_score, protocol$ensemble_decay,
                        protocol$ensemble_fallback,
                        protocol$ensemble_min_metric_folds)),
      ensemble_result, tables = list(ensemble_summary = ens_summary))
  }
  projection <- NULL

  # ---- Result, report and manifest ----------------------------------------
  result <- new_cast_result(
    screen = screen, fit = fit, eval = eval_result, cv = cv,
    predict = predict_result, ensemble = ensemble_result,
    fit_full = fit_full, call = cl, protocol = protocol,
    projection = projection, output_dir = output_dir, receipts = receipts
  )
  keep_cols <- intersect(c("lon", "lat", "presence", screen$selected), names(species_data))
  result$data <- species_data[, keep_cols, drop = FALSE]
  result["spatial_baseline"] <- list(.cast_spatial_baseline(split, protocol$coords_crs))
  result$diagnostics <- cast_diagnose(result,
    output_dir = if (!is.null(out)) file.path(output_dir, "diagnostics"))
  if (verbose && !is.null(result$spatial_baseline)) {
    baseline_auc <- formatC(result$spatial_baseline$auc, format = "f", digits = 4L)
    cli::cli_inform("Hold-out AUC using only distance to the nearest training presence: {baseline_auc}.")
  }
  if (!is.null(out)) {
    result$report_path <- .cast_write_run_report(
      result = result, output_dir = output_dir, tables_dir = out$tables,
      protocol = protocol, receipts = receipts, report_meta = report_meta,
      verbose = verbose
    )
  }
  if (verbose) cli::cli_h1("cast_run training/validation complete")
  if (!is.null(output_dir)) .cast_atomic_rds(result, file.path(output_dir, "result.rds"))
  result
}

#' Initialise the cast_run Output Directories
#'
#' @param output_dir Optional directory.
#' @return `NULL`, or a list of subdirectory paths.
#' @keywords internal
#' @noRd
.cast_run_dirs <- function(output_dir) {
  if (is.null(output_dir)) return(NULL)
  if (!is.character(output_dir) || length(output_dir) != 1L ||
      is.na(output_dir) || !nzchar(output_dir)) {
    cli::cli_abort("{.arg output_dir} must be a single directory path.")
  }
  dirs <- list(
    root = output_dir,
    stages = file.path(output_dir, "stages"),
    tables = file.path(output_dir, "tables")
  )
  for (d in dirs) {
    if (!dir.exists(d) && !dir.create(d, recursive = TRUE)) {
      cli::cli_abort("Cannot create output directory {.path {d}}.")
    }
  }
  dirs
}

.cast_write_run_report <- function(result, output_dir, tables_dir, protocol,
                                   receipts, report_meta, verbose = TRUE) {
  stage_started <- Sys.time()
  report_path <- file.path(output_dir, "odmap_report.md")
  cast_report_odmap(result, path = report_path, meta = report_meta, verbose = FALSE)
  manifest <- list(
    cast_version = as.character(utils::packageVersion("castSDM")),
    protocol = protocol,
    output_dir = normalizePath(output_dir, winslash = "/", mustWork = FALSE),
    receipts = receipts,
    finished = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    session = utils::capture.output(utils::sessionInfo())
  )
  saveRDS(manifest, file.path(output_dir, "manifest.rds"))
  receipt_rows <- do.call(rbind, lapply(receipts, function(r) {
    data.frame(stage = r$stage, inputs = r$inputs,
               cache_hit = r$cache_hit,
               outputs = nrow(r$outputs), elapsed_secs = r$elapsed_secs,
               finished = r$finished, stringsAsFactors = FALSE)
  }))
  receipt_rows <- rbind(receipt_rows, data.frame(
    stage = "09_report", inputs = .cast_digest(report_meta), outputs = 1L,
    cache_hit = FALSE,
    elapsed_secs = round(as.numeric(Sys.time() - stage_started, units = "secs"), 2),
    finished = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    stringsAsFactors = FALSE
  ))
  utils::write.csv(receipt_rows, file.path(tables_dir, "stage_receipts.csv"), row.names = FALSE)
  if (verbose) cli::cli_inform("Artifacts and manifest under {.path {output_dir}}.")
  report_path
}

# ---- Merged from run-stages.R ----

# Training dependencies are tracked independently of projection and plotting.
.cast_run_stage_identity <- function(stage, models = character()) {
  roots <- switch(stage,
    `01_prepare` = c("cast_prepare", ".cast_verify_prepared"), `01_cv_design` = ".cast_cv_plan", `02_select` = "cast_select",
    `03_fit` = "cast_fit", `04_cv` = "cast_cv",
    `05_evaluate` = "cast_evaluate", `06_refit` = "cast_fit",
    cli::cli_abort("Unknown training stage {.val {stage}}."))
  code <- .cast_code_dependencies(roots)
  packages <- switch(stage,
    `01_prepare` = c("blockCV", "sf"), `01_cv_design` = c("blockCV", "sf"), `02_select` = character(),
    `04_cv` = c("blockCV", "sf", "FNN", "pROC"),
    `05_evaluate` = "pROC", character())
  if (stage %in% c("03_fit", "04_cv", "06_refit"))
    packages <- c(packages, vapply(models, .cast_engine_package, character(1)))
  if (stage %in% c("03_fit", "04_cv", "06_refit") && "maxent" %in% models)
    packages <- c(packages, "glmnet")
  versions <- vapply(unique(packages), function(p) {
    if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else "not_installed"
  }, character(1))
  list(code = code, versions = versions, R = as.character(getRversion()))
}

# Reuse the same dependency walk for preparation and prediction identities.
# Presentation-only releases do not invalidate numerical work.
.cast_code_dependencies <- function(roots) {
  ns <- asNamespace("castSDM")
  seen <- character(); code <- list()
  visit <- function(name) {
    if (name %in% seen || !exists(name, ns, inherits = FALSE)) return(invisible(NULL))
    fun <- get(name, ns, inherits = FALSE)
    if (!is.function(fun) || !identical(environment(fun), ns)) return(invisible(NULL))
    seen <<- c(seen, name)
    code[[name]] <<- .cast_code_identity(fun)
    for (dep in codetools::findGlobals(fun, merge = TRUE)) visit(dep)
    invisible(NULL)
  }
  for (root in roots) visit(root)
  code[sort(names(code))]
}

.cast_verify_prepared <- function(data, prepared) {
  required <- c("train", "test", "train_index", "test_index", "env_vars", "split")
  if (!is.list(prepared) || !all(required %in% names(prepared)))
    cli::cli_abort("prepared must be a current cast_prepare() split with row indices.")
  a <- prepared$train_index; b <- prepared$test_index
  indices <- c(a, b)
  if (!is.numeric(indices) || anyNA(indices) || anyDuplicated(indices) ||
      !setequal(indices, seq_len(nrow(data))) || !length(a) || !length(b))
    cli::cli_abort("prepared row indices must partition species_data exactly once.")
  for (part in c("train", "test")) {
    frame <- prepared[[part]]
    idx <- prepared[[paste0(part, "_index")]]
    if (!is.data.frame(frame) || !all(names(frame) %in% names(data)) ||
        !identical(frame, data[idx, names(frame), drop = FALSE]))
      cli::cli_abort("prepared {part} values do not match species_data at the recorded indices.")
  }
  prepared
}
