# Paired environmental scenarios share one fitted model and frozen weights.

.cast_attribution_weights <- function(fit, cv, models, weights, method,
                                      min_score, decay, fallback,
                                      min_metric_folds) {
  models <- if (is.null(models)) names(fit$models) else models
  if (!length(models) || anyDuplicated(models) ||
      !all(models %in% names(fit$models))) {
    cli::cli_abort("{.arg models} must name unique fitted models.")
  }
  if (!is.null(weights)) {
    if (!is.numeric(weights) || is.null(names(weights)) ||
        anyDuplicated(names(weights)) || !all(models %in% names(weights)) ||
        any(!is.finite(weights)) || any(weights < 0)) {
      cli::cli_abort("{.arg weights} must be finite non-negative named model weights.")
    }
    w <- weights[models]
  } else if (is.null(cv)) {
    if (method != "equal") {
      cli::cli_abort("Supply {.arg cv} or {.arg weights} for a weighted/best attribution.")
    }
    w <- stats::setNames(rep(1, length(models)), models)
  } else {
    if (!all(models %in% cv$metrics$model)) {
      cli::cli_abort("{.arg cv} lacks evaluation metrics for the requested models.")
    }
    scores <- .cast_ensemble_scores(cv$metrics, models, min_metric_folds)
    pw <- .cast_power_scores(scores, decay, method, min_score)
    w <- .cast_ensemble_weights(pw$scores, method, pw$min_score, fallback)
  }
  if (sum(w) <= 0) cli::cli_abort("At least one model must have positive weight.")
  w <- w[w > 0]
  w / sum(w)
}

.cast_attribution_inside <- function(X, bounds) {
  inside <- rep(TRUE, nrow(X))
  for (v in names(bounds)) {
    b <- bounds[[v]]
    inside <- inside & is.finite(X[[v]]) & X[[v]] >= b[1] & X[[v]] <= b[2]
  }
  inside
}

.cast_attribution_worker_block <- function(state, row, count, active) {
  saved <- .cast_compare_current_block(state$blocks, row, count)
  use <- active[saved$indices]
  positions <- saved$indices[use]
  a <- saved$values[use, , drop = FALSE]; b <- a
  if (length(state$future_read) && length(positions)) {
    if (is.null(state$future_r)) {
      r <- do.call(c, lapply(state$future_spec, function(s) terra::rast(s$path)[[s$band]]))
      names(r) <- state$future_read
      state$future_r <- r
    }
    b[state$future_read] <- .cast_raster_cells(state$future_r, row, count, positions)
  }
  for (v in names(state$shifts)) b[[v]] <- b[[v]] + state$shifts[[v]]
  keep <- .cast_finite_rows(a) & .cast_finite_rows(b)
  if (!any(keep)) {
    return(list(indices = integer(), values = matrix(numeric(), 0L, length(state$layer_names),
      dimnames = list(NULL, state$layer_names)), model_sums = NULL, model_sums_common = NULL))
  }
  seed <- if (is.null(state$shifts))
    .cast_reuse_predictions(state$prepared, row, count, positions[keep], state$weights)
  gam <- if (is.null(state$shifts))
    .cast_gam_current_read(state$prepared$gam_current, row, count, positions[keep])
  value <- .cast_attribution_block(state$fit, a[keep, , drop = FALSE],
    b[keep, , drop = FALSE], state$drivers, state$weights, state$bounds,
    reference = state$reference, clamp = state$clamp, diagnostics = state$diagnostics,
    base = seed$current, fut = seed$future, gam_current = gam,
    contrasts = state$contrasts %||% c("only", "retained"))
  list(indices = positions[keep], values = value,
    model_sums = attr(value, "model_sums"),
    model_sums_common = attr(value, "model_sums_common"))
}

.cast_attribution_block <- function(fit, current, future, drivers, weights,
                                    bounds, reference = NULL, clamp = FALSE,
                                    diagnostics = FALSE, base = NULL, fut = NULL, gam_current = NULL,
                                    contrasts = c("only", "retained")) {
  has_only <- "only" %in% contrasts
  has_ret <- "retained" %in% contrasts
  context <- .cast_prediction_context(fit, weights, current, future, clamp, gam_current)
  predict <- context$predict
  # Requiring the same finite active models preserves a paired comparison.
  average <- function(p) {
    z <- as.numeric(p %*% weights)
    z[rowSums(!is.finite(p)) > 0] <- NA_real_
    z
  }
  spread <- function(p) {
    z <- .ensemble_rowsd(p)
    z[rowSums(!is.finite(p)) > 0] <- NA_real_
    z
  }
  base <- predict(base = base, changed_rows = if (!is.null(base)) !.cast_finite_rows(base))
  fut <- predict(names(future), base = fut,
    changed_rows = if (!is.null(fut)) !.cast_finite_rows(fut))
  total <- fut - base
  bc <- .cast_attribution_inside(current, bounds)
  fc <- .cast_attribution_inside(future, bounds)
  shared <- bc & fc
  common_sum <- function(p, driver, contrast) .cast_model_response_sums(
    p[shared, , drop = FALSE], rep(TRUE, sum(shared)), weights, driver, contrast)
  common_models <- common_sum(total, NA_character_, "total")
  model_sums <- .cast_model_response_sums(total, bc & fc, weights, NA_character_, "total")
  only_sum <- matrix(0, nrow(current), length(weights))
  out <- cbind(current = average(base), future = average(fut),
               total_change = average(total),
               support_total = as.numeric(bc & fc),
               total_sd = spread(total))
  effects <- if (has_only) matrix(NA_real_, nrow(current), length(drivers)) else NULL
  changed <- names(current)[!vapply(names(current), function(v)
    identical(current[[v]], future[[v]]), logical(1))]
  for (j in seq_along(drivers)) {
    v <- drivers[j]
    # All other predictors already pass the respective background check.
    only_supported <- bc & .cast_attribution_inside(future, bounds[v])
    retained_supported <- fc & .cast_attribution_inside(current, bounds[v])
    # Unchanged drivers avoid two redundant model evaluations.
    if (identical(current[[v]], future[[v]])) {
      po <- base; ph <- fut
    } else if (identical(changed, v)) {
      po <- fut; ph <- base
    } else {
      changed_rows <- current[[v]] != future[[v]]
      po <- if (has_only) predict(v, base = base, changed_rows = changed_rows)
      ph <- if (has_ret) predict(setdiff(names(future), v), base = fut, changed_rows = changed_rows)
    }
    if (has_only) {
      effect <- po - base
      only_sum <- only_sum + effect
      model_sums <- rbind(model_sums,
        .cast_model_response_sums(effect, only_supported, weights, v, "only"))
      common_models <- rbind(common_models, common_sum(effect, v, "only"))
      effects[, j] <- average(effect)
      oe <- effects[, j]
      z <- cbind(oe, as.numeric(only_supported), spread(effect))
      colnames(z) <- paste0(c("effect_", "support_effect_", "effect_sd_"), v)
      out <- cbind(out, z)
    }
    if (has_ret) {
      retained <- fut - ph
      model_sums <- rbind(model_sums,
        .cast_model_response_sums(retained, retained_supported, weights, v, "retained"))
      common_models <- rbind(common_models, common_sum(retained, v, "retained"))
      re <- average(retained)
      zr <- cbind(re, as.numeric(retained_supported), spread(retained))
      colnames(zr) <- paste0(c("retained_", "support_retained_", "retained_sd_"), v)
      out <- cbind(out, zr)
    }
    if (diagnostics) {
      # Existing per-model predictions suffice: no extra fitted-model calls.
      agree <- function(p, mean) {
        value <- rowMeans(.cast_response_sign(p) == .cast_response_sign(mean))
        value[rowSums(!is.finite(p)) > 0L] <- NA_real_
        value
      }
      detail <- NULL
      if (has_only) {
        d1 <- cbind(agree(effect, oe))
        colnames(d1) <- paste0("effect_agreement_", v)
        detail <- cbind(detail, d1)
      }
      if (has_ret) {
        d2 <- cbind(agree(retained, re))
        colnames(d2) <- paste0("retained_agreement_", v)
        detail <- cbind(detail, d2)
      }
      if (has_only && has_ret) {
        direction <- .cast_response_direction(oe, re)
        d3 <- cbind(direction, re - oe)
        colnames(d3) <- paste0(c("context_direction_", "context_gap_"), v)
        detail <- cbind(detail, d3)
      }
      if (!is.null(detail)) out <- cbind(out, detail)
    }
  }
  if (has_only) {
    out <- cbind(out, remainder = out[, "total_change"] - rowSums(effects))
    common_models <- rbind(common_models,
      common_sum(total - only_sum, NA_character_, "remainder"))
    model_sums <- rbind(model_sums,
      .cast_model_response_sums(total - only_sum, bc & fc, weights, NA_character_, "remainder"))
  }
  attr(out, "model_sums_common") <- common_models
  attr(out, "model_sums") <- model_sums
  out
}

#' Attribute Habitat Change to Environmental Scenarios
#'
#' Compares aligned current and future environments with one fitted SDM and
#' frozen ensemble weights. For each driver, computes its future-value effect
#' on the current environment and its contribution relative to holding that
#' driver at its current values in the otherwise future environment.
#'
#' @param fit A [cast_fit] object from [cast_fit()] or [cast_run()].
#' @param current,future Aligned predictor data frames or `terra::SpatRaster`
#'   stacks. Tables with `lon`/`lat` are matched by coordinates; otherwise rows
#'   must already be paired. Rasters must have identical geometry and CRS.
#' @param drivers Unique fitted predictor names to compare. Default all.
#'   Use `character()` for only the paired total response, without additional
#'   driver-only and retained-driver predictions.
#' @param shifts Optional named numeric vector of finite raw-unit changes,
#'   added to the corresponding future predictors inside processing blocks.
#'   With `future = current` this computes finite-change responses without
#'   materialising another environmental raster stack. These are explicitly
#'   hypothetical predictor changes, not observed data or causal effects.
#' @param diagnostics Also retain per-driver model sign agreement, background
#'   direction classes and background response gaps. Default `FALSE`. Uses
#'   predictions already calculated, without further fitted-model calls.
#' @param cv Optional [cast_cv] object for ensemble weights.
#' @param weights Optional named non-negative model weights, overriding `cv`.
#' @param models Optional subset of fitted model names.
#' @param method Ensemble strategy: `"equal"`, `"weighted"` or `"best"`.
#' @param min_score,decay,fallback,min_metric_folds Weight configuration as in
#'   [cast_ensemble()]. Defaults: `0.5`, `1`, `"best"`, `2`.
#' @param support_probs Training quantiles used for range flags. Default
#'   `c(0.01, 0.99)`. Raw contrasts are retained and supported summaries are
#'   reported separately; range flags do not establish ecological causality.
#' @param clamp Logical. Clamp current and future predictors to the training
#'   range before prediction, matching [cast_compare()]. Default
#'   `FALSE` (raw scenario values). Use `TRUE` when attribution maps must share
#'   the same extrapolation rule as projected HSS maps.
#' @param block_size Maximum prediction rows per block. Default `50000`.
#' @param filename GeoTIFF output path for raster inputs. When omitted a
#'   temporary file is used. Ignored for tables.
#' @param mask Optional raster mask; non-finite or zero mask cells are excluded.
#' @param overwrite Permit replacement of an existing raster when its receipt
#'   does not match. A verified receipt is reused when `resume = TRUE`.
#' @param verbose Whether to report progress.
#' @param resources Optional global resource budget; `cores` controls RF
#'   prediction threads in this single-process operation. See [cast_compare()].
#' @param resume Reuse a verified result receipt for an existing filename,
#'   including when `overwrite = TRUE`. Set `FALSE` to force recomputation.
#'
#' @return A `cast_attribution` list with `summary`, `common_summary`,
#'   `model_summary`, `model_summary_common` on the same paired-support cells
#'   across drivers and engines, frozen `weights`,
#'   optional `consistency` counts/fractions on both-background supported cells,
#'   `drivers`, `data` (tables) or `raster_file` (rasters), and `layers`.
#'   `effect_<driver>` is driver-only future minus current; `retained_<driver>`
#'   is full future minus future with that driver held current. `remainder`
#'   is total change minus the sum of driver-only effects: it includes joint
#'   response and changes in any omitted drivers. `*_sd` layers describe
#'   cross-model disagreement, not sampling uncertainty or confidence intervals.
#'   With `diagnostics = TRUE`, `*_agreement_<driver>` is the fraction of
#'   active models whose response sign equals the frozen ensemble's sign;
#'   models count equally for this diagnostic. `context_direction_<driver>`
#'   is -1 (both negative), 0 (both zero), 1 (both positive), 2 (opposite
#'   signs), or 3 (zero in one background). `context_gap_<driver>` is retained
#'   minus driver-only response. These diagnostics do not apply a minimum
#'   ecological effect threshold and do not identify ecological causal effects.
#'
#' @details Comparisons are on the fitted suitability scale, using raw scenario
#'   values without clamping or independent rescaling. Single-driver contrasts
#'   need not add to total change. Missing predictor pairs remain missing.
#'   Active models are fixed; a non-finite active-model prediction makes that
#'   comparison missing rather than switching weights. Scenario attribution is
#'   a predictive explanation, not identification of ecological causal effects,
#'   realized occupancy, colonisation, or dispersal. Presence/background scores
#'   remain relative suitability. `model_summary` gives unweighted member responses
#'   on the paired domain, supported-domain means and frozen ensemble weights.
#'   `common_summary` uses the same all-predictor paired marginal support and
#'   finite responses across all drivers, within this scenario (not across futures).
#'   All summary means weight rows/cells equally;
#'   use an equal-area grid when interpreting raster summaries spatially.
#'   Built-in GAM/BAM predictions are independent of processing batch size.
#'   Supported additive models reuse unchanged terms with regular prediction;
#'   this is a computational identity, not a new effect estimator.
#' @seealso [cast_compare()], [cast_explain()], [cast_explore()]
#' @export
cast_attribution <- function(fit, current, future, drivers = NULL, cv = NULL,
                             weights = NULL, models = NULL,
                             method = c("equal", "weighted", "best"),
                             min_score = 0.5, decay = 1, fallback = "best",
                             min_metric_folds = 2L,
                             support_probs = c(0.01, 0.99), clamp = FALSE,
                             block_size = 50000L,
                             filename = NULL, mask = NULL, overwrite = FALSE,
                             verbose = TRUE, resources = list(), resume = TRUE,
                             shifts = NULL, diagnostics = FALSE) {
  .cast_attribution(fit = fit, current = current, future = future, drivers = drivers,
    cv = cv, weights = weights, models = models, method = match.arg(method), min_score = min_score,
    decay = decay, fallback = fallback, min_metric_folds = min_metric_folds,
    support_probs = support_probs, clamp = clamp, block_size = block_size,
    filename = filename, mask = mask, overwrite = overwrite, verbose = verbose,
    resources = resources, resume = resume, shifts = shifts, diagnostics = diagnostics)
}

.cast_attribution <- function(fit, current, future, drivers = NULL, cv = NULL,
                             weights = NULL, models = NULL,
                             method = c("equal", "weighted", "best"),
                             min_score = 0.5, decay = 1, fallback = "best",
                             min_metric_folds = 2L,
                             support_probs = c(0.01, 0.99), clamp = FALSE,
                             block_size = 50000L,
                             filename = NULL, mask = NULL, overwrite = FALSE,
                             verbose = TRUE, resources = list(), resume = TRUE,
                             shifts = NULL, diagnostics = FALSE, prepared = NULL,
                             contrasts = c("only", "retained")) {
  contrasts <- match.arg(contrasts, c("only", "retained"), several.ok = TRUE)
  has_only <- "only" %in% contrasts
  has_ret <- "retained" %in% contrasts
  if (!is.environment(getOption("castSDM.fit_identity_cache"))) {
    identity_options <- options(castSDM.fit_identity_cache = new.env(parent = emptyenv()))
    on.exit(options(identity_options), add = TRUE)
  }
  .cast_check_fit(fit)
  budget <- .cast_resources(resources)
  old_options <- options(castSDM.predict_threads = budget$cores)
  on.exit(options(old_options), add = TRUE)
  method <- match.arg(method)
  decay <- .cast_check_decay(decay)
  use_cached_layout <- missing(block_size)
  .cast_check_scalar(block_size, "block_size", lower = 1, integer = TRUE)
  vars <- fit$env_vars
  if (!is.logical(diagnostics) || length(diagnostics) != 1L || is.na(diagnostics))
    cli::cli_abort("{.arg diagnostics} must be TRUE or FALSE.")
  if (is.null(drivers)) drivers <- vars
  if (!is.character(drivers) || anyNA(drivers) ||
      anyDuplicated(drivers) || !all(drivers %in% vars)) {
    cli::cli_abort("{.arg drivers} must name unique fitted predictors.")
  }
  if (!is.null(shifts) && (!is.numeric(shifts) || !length(shifts) ||
      is.null(names(shifts)) || anyNA(names(shifts)) || anyDuplicated(names(shifts)) ||
      !all(names(shifts) %in% vars) || any(!is.finite(shifts))))
    cli::cli_abort("{.arg shifts} must be a finite numeric vector named by fitted predictors.")
  weights <- .cast_attribution_weights(fit, cv, models, weights, method,
    min_score, decay, fallback, min_metric_folds)
  reference <- .cast_reference(fit, vars)
  bounds <- .cast_support_bounds(reference, support_probs)
  if (any(!vapply(bounds, function(b) all(is.finite(b)), logical(1)))) {
    cli::cli_abort("Training reference contains no finite values for a predictor.")
  }
  per_drv <- c(
    if (has_only) "effect_",
    if (has_ret) "retained_",
    if (has_only) "support_effect_",
    if (has_ret) "support_retained_",
    if (has_only) "effect_sd_",
    if (has_ret) "retained_sd_",
    if (diagnostics) c(
      if (has_only) "effect_agreement_",
      if (has_ret) "retained_agreement_",
      if (has_only && has_ret) c("context_direction_", "context_gap_")
    )
  )
  layer_names <- c("current", "future", "total_change", "support_total", "total_sd",
    unlist(lapply(drivers, function(v) paste0(per_drv, v))),
    if (has_only) "remainder")
  # The memory budget bounds block buffers; fitted learner objects are resident.
  cells_budget <- max(1, floor(budget$memory_mb * 1e6 /
    (8 * (3 * length(vars) + 2 * length(weights) * (length(drivers) + 1) + length(layer_names)) * 4)))
  block_size <- min(block_size, cells_budget)
  raster <- inherits(current, "SpatRaster")
  if (raster != inherits(future, "SpatRaster")) {
    cli::cli_abort("{.arg current} and {.arg future} must have the same input type.")
  }
  checkpoint_dir <- NULL
  if (raster) {
    check_suggested("terra", "for raster attribution")
    old_temp <- terra::terraOptions(print = FALSE)$tempdir
    terra::terraOptions(tempdir = budget$scratch_dir)
    on.exit(terra::terraOptions(tempdir = old_temp), add = TRUE)
    if (!all(vars %in% names(current)) || !all(vars %in% names(future))) {
      cli::cli_abort("Both scenario rasters must contain every fitted predictor.")
    }
    terra::compareGeom(current, future, lyrs = FALSE, stopOnError = TRUE)
    current <- current[[vars]]; future <- future[[vars]]
    shared <- vars[vapply(vars, function(v)
      .cast_shared_raster_layers(current, future, v), logical(1))]
    future_read <- setdiff(vars, shared)
    if (verbose && length(shared)) cli::cli_inform("Environmental raster inputs: reuse {length(shared)} unchanged file/band layers; read {length(future_read)} future layers per active batch.")
    mask <- .cast_raster_mask(mask, current)
    if (is.null(filename)) filename <- tempfile("cast_attribution_", fileext = ".tif")
    lock <- .cast_lock(paste0(filename, ".lock"))
    on.exit(filelock::unlock(lock), add = TRUE)
    memo <- new.env(parent = emptyenv())
    mask_key <- if (!is.null(mask)) .cast_data_identity(mask, memo)
    signature <- list(schema = "cast_attribution/3", fit = .cast_fit_identity(fit), weights = weights,
      current = prepared$current_key %||% .cast_data_identity(current, memo),
      future = prepared$future_key %||% .cast_data_identity(future, memo),
      mask = mask_key, drivers = drivers, contrasts = contrasts,
      support_probs = support_probs, clamp = clamp,
      core = .cast_code_identity(.cast_attribution_block),
      execution = .cast_code_identity(.cast_attribution),
      raster_reader = .cast_code_identity(.cast_shared_raster_layers))
    if (!is.null(shifts)) signature$shifts <- shifts
    if (diagnostics) {
      signature$diagnostics <- TRUE
      signature$sign_tolerance <- 1e-12
      signature$direction <- .cast_code_identity(.cast_response_direction)
    }
    key <- .cast_digest(signature)
    receipt <- paste0(filename, ".receipt.rds")
    cached <- if (resume) .cast_cache_read(receipt, key) else NULL
    if (!is.null(cached)) {
      cached$raster_file <- normalizePath(filename, winslash = "/")
      if (verbose) cli::cli_inform("Environmental response maps: verified result cache; no numerical recomputation.")
      return(cached)
    }
    if (file.exists(filename) && !overwrite) cli::cli_abort("{.arg filename} already exists.")
    checkpoint_dir <- file.path(dirname(filename), paste0(".", basename(filename), ".blocks_", substr(key, 1L, 12L)))
    dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
    writer <- .cast_raster_writer(current, filename, layer_names,
      datatype = getOption("castSDM.raster_datatype", "FLT4S"), overwrite = overwrite)
    on.exit(.cast_writer_abort(writer), add = TRUE)
    n <- terra::ncell(current)
    blocks <- prepared$blocks
    # A masked cache can omit cells needed by a different requested mask.
    # Private callers without an explicit block size can adopt the verified layout.
    compatible_mask <- is.null(prepared$mask_key) || identical(mask_key, prepared$mask_key) ||
      isTRUE(prepared$blocks_subset_ok)
    cache_limit <- if (use_cached_layout) cells_budget else block_size
    if (!is.null(blocks) && (!compatible_mask || blocks$rows*terra::ncol(current) > cache_limit)) blocks <- NULL
    rows <- if (!is.null(blocks)) blocks$rows else max(1L, as.integer(block_size / terra::ncol(current)))
    if (verbose && !is.null(blocks)) cli::cli_inform("Environmental response maps: reusing verified current predictor blocks ({rows} raster rows per block).")
    starts <- seq.int(1L, terra::nrow(current), by = rows)
  } else {
    if (!is.data.frame(current) || !is.data.frame(future) || !nrow(current) ||
        !all(vars %in% names(current)) || !all(vars %in% names(future))) {
      cli::cli_abort("Scenario tables must be non-empty and contain every fitted predictor.")
    }
    if (all(c("lon", "lat") %in% names(current)) &&
        all(c("lon", "lat") %in% names(future))) {
      future <- .cast_align_future_env(current, future, "attribution")
    } else if (nrow(current) != nrow(future)) {
      cli::cli_abort("Scenario tables must have equal row counts.")
    }
    .cast_check_numeric_predictors(current[, vars, drop = FALSE])
    .cast_check_numeric_predictors(future[, vars, drop = FALSE])
    if (!is.null(mask) || !is.null(filename)) cli::cli_abort("{.arg mask}/{.arg filename} require raster inputs.")
    n <- nrow(current)
    starts <- seq.int(1L, n, by = block_size)
    out <- matrix(NA_real_, n, length(layer_names), dimnames = list(NULL, layer_names))
  }
  # Online moments avoid retaining national effect surfaces in RAM.
  summary_cols <- c("total_change",
    if (length(drivers) && has_only) paste0("effect_", drivers),
    if (length(drivers) && has_ret) paste0("retained_", drivers),
    if (has_only) "remainder")
  sums <- matrix(0, length(summary_cols), 8,
    dimnames = list(NULL, c("n", "ns", "sum", "abs", "sums", "abss", "sd", "nsd")))
  common_sums <- sums
  consistency <- matrix(0, length(drivers), 7L, dimnames = list(drivers,
    c("n_finite", "n_supported", "negative", "zero", "positive", "reversal", "one_zero")))
  model_sums <- common_models <- NULL
  accumulate <- function(z) {
    cols <- summary_cols
    common <- !is.na(z[, "support_total"]) & z[, "support_total"] == 1 &
      .cast_finite_rows(z[, cols, drop = FALSE])
    for (j in seq_along(cols)) {
      col <- cols[j]; d <- z[, col]
      sc <- if (col %in% c("total_change", "remainder")) "support_total" else
        paste0("support_", col)
      dc <- if (col %in% c("total_change", "remainder")) "total_sd" else
        sub("^(effect|retained)_", "\\1_sd_", col)
      k <- is.finite(d); s <- k & !is.na(z[, sc]) & z[, sc] == 1
      ds <- z[, dc]; ks <- k & is.finite(ds)
      sums[j, ] <<- sums[j, ] + c(sum(k), sum(s), sum(d[k]), sum(abs(d[k])),
        sum(d[s]), sum(abs(d[s])), sum(ds[ks]), sum(ks))
      kc <- common & is.finite(ds)
      common_sums[j, ] <<- common_sums[j, ] + c(sum(common), sum(common), sum(d[common]),
        sum(abs(d[common])), sum(d[common]), sum(abs(d[common])), sum(ds[kc]), sum(kc))
    }
    if (diagnostics && has_only && has_ret) for (v in drivers) {
      direction <- z[, paste0("context_direction_", v)]
      finite <- is.finite(direction)
      ok <- finite & z[, paste0("support_effect_", v)] == 1 &
        z[, paste0("support_retained_", v)] == 1
      ok[is.na(ok)] <- FALSE
      consistency[v, ] <<- consistency[v, ] + c(sum(finite), sum(ok),
        vapply(c(-1, 0, 1, 2, 3), function(value) sum(direction[ok] == value), numeric(1)))
    }
  }
  started <- proc.time()[["elapsed"]]
  cluster <- NULL
  future_spec <- if (raster && length(future_read)) {
    lapply(future_read, function(v) {
      s <- terra::sources(future[[v]], bands = TRUE)
      list(var = v, path = s$source[1L] %||% "", band = s$bands[1L] %||% 1L)
    })
  } else list()
  can_parallel <- raster && budget$workers >= 2L && !is.null(blocks) && length(starts) >= 2L &&
    all(vapply(future_spec, function(s) nzchar(s$path) && file.exists(s$path), logical(1)))
  if (can_parallel) {
    width <- min(budget$workers, length(starts))
    cluster <- tryCatch(.cast_start_compare_cluster(width), error = function(e) NULL)
    if (!is.null(cluster)) {
      on.exit(parallel::stopCluster(cluster), add = TRUE)
      worker_fit <- fit
      worker_fit$models <- lapply(worker_fit$models, function(m) {
        if (is.function(m$predict_function)) m$predict_function <- .cast_seal_callback(m$predict_function)
        m
      })
      worker_state <- list(fit = worker_fit, blocks = blocks, future_read = future_read,
        future_spec = future_spec, drivers = drivers, weights = weights, bounds = bounds,
        reference = reference, clamp = clamp, diagnostics = diagnostics, shifts = shifts,
        prepared = prepared, layer_names = layer_names, threads = budget$threads,
        contrasts = contrasts)
      initialize <- function(s) {
        e <- list2env(s, parent = emptyenv())
        e$future_r <- NULL
        env <- utils::getFromNamespace(".cast_worker_env", "castSDM")
        env$attr_state <- e
        NULL
      }
      initialize <- utils::removeSource(initialize); environment(initialize) <- baseenv()
      parallel::clusterCall(cluster, initialize, worker_state)
      cleanup <- function() {
        env <- utils::getFromNamespace(".cast_worker_env", "castSDM")
        if (exists("attr_state", envir = env, inherits = FALSE)) rm(list = "attr_state", envir = env)
        NULL
      }
      cleanup <- utils::removeSource(cleanup); environment(cleanup) <- baseenv()
      on.exit(try(parallel::clusterCall(cluster, cleanup), silent = TRUE), add = TRUE)
      worker_task <- function(job) {
        st <- utils::getFromNamespace(".cast_worker_env", "castSDM")$attr_state
        options(castSDM.predict_threads = st$threads)
        utils::getFromNamespace(".cast_attribution_worker_block", "castSDM")(
          st, job$row, job$count, job$active)
      }
      worker_task <- utils::removeSource(worker_task); environment(worker_task) <- baseenv()
    }
  }
  width <- if (is.null(cluster)) 1L else length(cluster)
  if (verbose) cli::cli_inform("Environmental response maps: {length(drivers)} predictors, up to {2L + 2L*length(drivers)} environmental combinations ({width} worker{?s}); completed raster batches can resume.")
  if (raster && !is.null(cluster)) {
    for (batch_start in seq.int(1L, length(starts), by = width)) {
      batch_ids <- seq.int(batch_start, min(length(starts), batch_start + width - 1L))
      metas <- lapply(batch_ids, function(i) {
        first <- starts[i]
        count <- min(rows, terra::nrow(current) - first + 1L)
        active <- .cast_mask_rows(mask, first, count, count * terra::ncol(current))
        checkpoint <- file.path(checkpoint_dir, paste0("block_", first, "_", count, ".rds"))
        checkpoint_key <- .cast_digest(list(key, first, count, layer_names))
        saved <- if (any(active) && resume) .cast_cache_read(checkpoint, checkpoint_key) else NULL
        list(i = i, first = first, count = count, active = active,
          checkpoint = checkpoint, checkpoint_key = checkpoint_key, saved = saved)
      })
      need <- which(vapply(metas, function(m) any(m$active) && is.null(m$saved), logical(1)))
      computed <- if (length(need)) {
        jobs <- lapply(need, function(k) list(row = metas[[k]]$first, count = metas[[k]]$count, active = metas[[k]]$active))
        parallel::parLapply(cluster, jobs, worker_task)
      } else list()
      c_idx <- 0L
      for (k in seq_along(metas)) {
        m <- metas[[k]]
        if (!any(m$active)) {
          .cast_writer_block(writer, matrix(NA_real_, length(m$active), length(layer_names)), m$first, m$count)
          next
        }
        if (!is.null(m$saved)) {
          ans <- m$saved; reused <- TRUE
        } else {
          c_idx <- c_idx + 1L
          ans <- computed[[c_idx]]; reused <- FALSE
          .cast_cache_write(ans, m$checkpoint, m$checkpoint_key, compress = FALSE)
        }
        z <- matrix(NA_real_, length(m$active), length(layer_names), dimnames = list(NULL, layer_names))
        if (length(ans$indices)) z[ans$indices, ] <- ans$values
        model_sums <- .cast_model_response_add(model_sums, ans$model_sums)
        common_models <- .cast_model_response_add(common_models, ans$model_sums_common)
        accumulate(z); .cast_writer_block(writer, z, m$first, m$count)
        if (verbose) {
          if (reused) cli::cli_inform("Environmental response maps: raster batch {m$i}/{length(starts)} reused ({length(ans$indices)} finite cells).")
          else cli::cli_inform("Environmental response maps: raster batch {m$i}/{length(starts)}; {length(ans$indices)} finite cells; elapsed {round(proc.time()[['elapsed']] - started)} s.")
        }
      }
    }
  } else for (i in seq_along(starts)) {
    first <- starts[i]
    if (raster) {
      count <- min(rows, terra::nrow(current) - first + 1L)
      active <- .cast_mask_rows(mask, first, count, count * terra::ncol(current))
      if (!any(active)) {
        .cast_writer_block(writer, matrix(NA_real_, length(active), length(layer_names)), first, count)
        next
      }
      checkpoint <- file.path(checkpoint_dir, paste0("block_", first, "_", count, ".rds"))
      checkpoint_key <- .cast_digest(list(key, first, count, layer_names))
      saved <- if (resume) .cast_cache_read(checkpoint, checkpoint_key) else NULL
      if (!is.null(saved)) {
        z <- matrix(NA_real_, length(active), length(layer_names), dimnames = list(NULL, layer_names))
        z[saved$indices, ] <- saved$values
        model_sums <- .cast_model_response_add(model_sums, saved$model_sums)
        common_models <- .cast_model_response_add(common_models, saved$model_sums_common)
        accumulate(z); .cast_writer_block(writer, z, first, count)
        if (verbose) cli::cli_inform("Environmental response maps: raster batch {i}/{length(starts)} reused ({length(saved$indices)} finite cells).")
        next
      }
      saved <- .cast_compare_current_block(blocks, first, count, current, mask)
      use <- active[saved$indices]
      positions <- saved$indices[use]
      a <- saved$values[use, , drop = FALSE]; b <- a
      if (length(future_read) && length(positions)) b[future_read] <-
        .cast_raster_cells(future[[future_read]], first, count, positions)
      block_n <- length(active)
    } else {
      idx <- seq.int(first, min(n, first + block_size - 1L))
      a <- current[idx, vars, drop = FALSE]; b <- future[idx, vars, drop = FALSE]
      positions <- seq_along(idx); block_n <- length(idx)
    }
    for (v in names(shifts)) b[[v]] <- b[[v]] + shifts[[v]]
    keep <- .cast_finite_rows(a) & .cast_finite_rows(b)
    z <- matrix(NA_real_, block_n, length(layer_names), dimnames = list(NULL, layer_names))
    block_sums <- block_common <- NULL
    if (any(keep)) {
      seed <- if (raster && is.null(shifts)) .cast_reuse_predictions(prepared, first, count, positions[keep], weights)
      gam <- if (raster && !is.null(blocks) && is.null(shifts))
        .cast_gam_current_read(prepared$gam_current, first, count, positions[keep])
      value <- .cast_attribution_block(fit, a[keep, , drop = FALSE],
        b[keep, , drop = FALSE], drivers, weights, bounds,
        reference = reference, clamp = clamp, diagnostics = diagnostics,
        base = seed$current, fut = seed$future, gam_current = gam,
        contrasts = contrasts)
      z[positions[keep], ] <- value
      block_sums <- attr(value, "model_sums")
      block_common <- attr(value, "model_sums_common")
      common_models <- .cast_model_response_add(common_models, block_common)
      model_sums <- .cast_model_response_add(model_sums, block_sums)
    }
    if (raster) .cast_cache_write(list(indices = positions[keep], values = z[positions[keep], , drop = FALSE], model_sums = block_sums, model_sums_common = block_common),
      checkpoint, checkpoint_key, compress = FALSE)
    accumulate(z)
    if (raster) .cast_writer_block(writer, z, first, count) else out[idx, ] <- z
    if (verbose) cli::cli_inform("Environmental response maps: raster batch {i}/{length(starts)}; {sum(keep)} finite cells; elapsed {round(proc.time()[['elapsed']] - started)} s.")
  }
  summary <- .cast_response_summary(sums, drivers, contrasts = contrasts)
  common_summary <- .cast_response_summary(common_sums, drivers, contrasts = contrasts)
  common_summary$full_domain_n <- summary$n
  common_summary$domain_share <- ifelse(summary$n > 0, common_summary$n/summary$n, NA_real_)
  data <- NULL
  if (raster) {
    .cast_writer_finish(writer)
    filename <- normalizePath(filename, winslash = "/", mustWork = TRUE)
  } else {
    xy <- intersect(c("lon", "lat"), names(current))
    data <- cbind(current[, xy, drop = FALSE], as.data.frame(out))
  }
  evidence <- if (diagnostics && has_only && has_ret && length(drivers)) data.frame(driver = drivers, consistency,
    row.names = NULL) else NULL
  if (!is.null(evidence)) for (name in c("negative", "zero", "positive", "reversal", "one_zero"))
    evidence[[paste0(name, "_fraction")]] <- ifelse(evidence$n_supported > 0,
      evidence[[name]]/evidence$n_supported, NA_real_)
  result <- structure(list(summary = summary, common_summary = common_summary,
    model_summary_common = .cast_model_response_summary(common_models, weights),
    model_summary = .cast_model_response_summary(model_sums, weights), data = data, consistency = evidence,
    raster_file = if (raster) filename else NULL, layers = layer_names,
    weights = weights, drivers = drivers, contrasts = contrasts, support_probs = support_probs,
    shifts = shifts, diagnostics = diagnostics, sign_tolerance = if (diagnostics) 1e-12 else NULL,
    interpretation = "Fitted-model environmental scenario comparisons on the suitability scale"),
    class = c("cast_attribution", "list"))
  if (raster) {
    .cast_cache_write(result, receipt, key, filename)
    # Remove only owned numerical checkpoints after successful publication.
    parent <- normalizePath(dirname(filename), winslash = "/", mustWork = TRUE)
    expected <- file.path(parent, paste0(".", basename(filename), ".blocks_", substr(key, 1L, 12L)))
    resolved <- normalizePath(checkpoint_dir, winslash = "/", mustWork = TRUE)
    if (identical(resolved, expected)) {
      unlink(list.files(resolved, pattern = "^block_[0-9]+_[0-9]+[.]rds$", full.names = TRUE))
      if (!length(list.files(resolved, all.files = TRUE, no.. = TRUE))) unlink(resolved, recursive = TRUE)
    }
  }
  result
}

#' @rdname cast_attribution
#' @param x A `cast_attribution` result for printing.
#' @param ... Ignored.
#' @export
print.cast_attribution <- function(x, ...) {
  cli::cli_h2("Environmental attribution of habitat change")
  print(x$summary, row.names = FALSE)
  cli::cli_text("Driver-only and retained-driver contrasts are non-additive scenario comparisons.")
  invisible(x)
}

# ---- Merged from effect-grid.R ----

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

# ---- Merged from factorial-attribution.R ----

# Shared four-corner arithmetic and online reductions.
.cast_factorial_names <- function() c("climate_main", "lulc_main", "joint_change", "interaction",
  "climate_conditional", "lulc_conditional", "climate_average", "lulc_average")

.cast_factorial_values <- function(x) {
  a <- x[, 3L] - x[, 1L]; b <- x[, 4L] - x[, 1L]; j <- x[, 2L] - x[, 1L]
  i <- j - a - b
  z <- cbind(a, b, j, i, x[, 2L] - x[, 4L], x[, 2L] - x[, 3L], a + i/2, b + i/2)
  colnames(z) <- .cast_factorial_names()
  z
}

.cast_factorial_accumulator <- function(components = .cast_factorial_names(), n_faces = 4L) {
  e <- new.env(parent = emptyenv())
  e$moments <- matrix(0, length(components), 10L, dimnames = list(components,
    c("n", "ns", "sum", "abs", "sums", "abss", "sd", "nsd", "surface", "nsurface")))
  e$binary <- e$binary_supported <- numeric(n_faces)
  e$n_binary <- e$n_binary_supported <- 0
  e
}

.cast_factorial_accumulate <- function(e, faces, effects, supported, binary = NULL,
                                        model_sd = NULL, surface_sd = NULL) {
  for (k in seq_len(ncol(effects))) {
    d <- effects[, k]; ok <- is.finite(d); s <- ok & !is.na(supported) & supported
    sd <- if (is.null(model_sd)) rep(NA_real_, length(d)) else model_sd[, k]
    su <- if (is.null(surface_sd)) rep(NA_real_, length(d)) else surface_sd[, k]
    ks <- ok & is.finite(sd); ku <- ok & is.finite(su)
    e$moments[k, ] <- e$moments[k, ] + c(sum(ok), sum(s), sum(d[ok]), sum(abs(d[ok])),
      sum(d[s]), sum(abs(d[s])), sum(sd[ks]), sum(ks), sum(su[ku]), sum(ku))
  }
  if (!is.null(binary)) {
    if (any(is.finite(binary) & binary != 0 & binary != 1) || any(is.infinite(binary)))
      cli::cli_abort("Binary inputs must contain only 0, 1 or NA.")
    valid <- rowSums(!is.finite(faces)) == 0L & rowSums(!is.finite(binary)) == 0L
    s <- valid & !is.na(supported) & supported
    e$binary <- e$binary + colSums(binary[valid, , drop = FALSE])
    e$binary_supported <- e$binary_supported + colSums(binary[s, , drop = FALSE])
    e$n_binary <- e$n_binary + sum(valid); e$n_binary_supported <- e$n_binary_supported + sum(s)
  }
  invisible(e)
}

.cast_factorial_summary <- function(e, has_support) {
  m <- e$moments; div <- function(x, n) ifelse(n > 0, x/n, NA_real_)
  data.frame(component = rownames(m), scale = "continuous", n_valid = m[, "n"],
    n_supported = if (has_support) m[, "ns"] else NA_real_,
    support_share = if (has_support) div(m[, "ns"], m[, "n"]) else NA_real_,
    mean = div(m[, "sum"], m[, "n"]), mean_abs = div(m[, "abs"], m[, "n"]),
    mean_supported = if (has_support) div(m[, "sums"], m[, "ns"]) else NA_real_,
    mean_abs_supported = if (has_support) div(m[, "abss"], m[, "ns"]) else NA_real_,
    mean_model_sd = div(m[, "sd"], m[, "nsd"]),
    mean_surface_sd = div(m[, "surface"], m[, "nsurface"]), row.names = NULL)
}

.cast_factorial_binary <- function(counts, n) {
  if (length(counts) == 2L) return(data.frame(component = "joint_change", n_valid = n,
    n_current_range = counts[1L], n_future_range = counts[2L], estimate = counts[2L]-counts[1L],
    pct_of_current = if (counts[1L] > 0) 100*(counts[2L]-counts[1L])/counts[1L] else NA_real_))
  estimate <- as.numeric(.cast_factorial_values(matrix(counts, nrow = 1L)))
  data.frame(component = .cast_factorial_names(), n_valid = n, n_current_range = counts[1L],
    n_future_range = c(counts[3L], counts[4L], counts[2L], NA_real_, counts[2L], counts[2L], NA_real_, NA_real_),
    estimate = estimate, pct_of_current = if (counts[1L] > 0) 100*estimate/counts[1L] else NA_real_, row.names = NULL)
}

.cast_paired_contract <- function(support_probs = c(0, 1)) data.frame(
  key = c("claim_level", "design", "joint", "joint_change", "static", "support",
    "model_robustness", "training_robustness", "selection_dependence", "model_sd",
    "climate_ensemble", "not_identified"),
  value = c(
    "model_conditional_scenario_projection", "paired: current and future; one changing group",
    "Future suitability (joint is the saved layer alias shared with factorial comparisons)",
    "future - current within each model, then frozen-weight average",
    "All predictors outside the declared changing group retain their current values",
    if (is.null(support_probs)) "Support not assessed" else
      if (identical(support_probs, c(0, 1))) "Observed training marginal range; common supported subset across scenarios separately recorded" else
        "Central training marginal-quantile envelope; common supported subset across scenarios separately recorded",
    "Paired sign agreement and cross-model SD show where algorithms respond consistently; they are not sampling confidence intervals",
    "Existing spatial training refits evaluate the same scenario at fixed external locations and compare their signs with the published map; no extra learner or hold-out labels are used",
    "Contrasts are conditional on the selected predictor set; a different generic screen can change effect direction or magnitude",
    "SD across active algorithms after paired changes; not GCM spread or a confidence interval",
    "When climate inputs are a GCM mean, outputs are predictions at mean climate, not mean member predictions",
    "Not identified: ecological causal effects, absolute occurrence probability, dispersal or realised occupancy"),
  stringsAsFactors = FALSE)

.cast_factorial_contract <- function() {
  data.frame(key = c("claim_level", "design", .cast_factorial_names(), "support", "model_sd", "surface_sd", "not_identified"),
    value = c("model_conditional_scenario_contrasts", "2x2: current, joint, first-group-only, second-group-only",
      "climate - current (baseline simple effect; legacy column name)",
      "lulc - current (baseline simple effect; legacy column name)", "joint - current",
      "joint - climate - lulc + current", "joint - lulc", "joint - climate",
      "[(climate - current) + (joint - lulc)] / 2", "[(lulc - current) + (joint - climate)] / 2",
      "Common finite domain; supported subset separately, not a confidence interval",
      "Across models after paired contrasts; not sampling uncertainty; NA for one model",
      "Optional independent-surface sqrt-sum diagnostic, not contrast SD or a confidence interval",
      "Not identified: real-world causal effects, occupancy, absolute occurrence probability or realised distribution"),
    stringsAsFactors = FALSE)
}
