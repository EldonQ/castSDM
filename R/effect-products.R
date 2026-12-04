# Fitted response contrasts require additional assumptions for causal interpretation.

# Single-shift contrast: one raw-unit shift per driver, signed delta, paired
# model averaging BEFORE any absolute value (per-engine abs would measure
# disagreement, not the ensemble effect).
.effect_predictions_detail <- function(fit, X, driver, step, base = NULL, weights = NULL, clamp = FALSE) {
  models <- if (is.null(weights)) names(fit$models) else names(weights)
  if (!length(models)) cli::cli_abort("No fitted models available.")
  if (length(step) != 1L || !is.finite(step) || step == 0) {
    cli::cli_abort("{.arg step} must be one non-zero finite raw-unit shift.")
  }
  shifted <- X
  shifted[[driver]] <- shifted[[driver]] + step
  if (is.null(weights)) weights <- stats::setNames(rep(1/length(models), length(models)), models)
  context <- .cast_prediction_context(fit, weights, X, shifted, clamp)
  if (is.null(base)) base <- context$predict()
  cf <- context$predict(driver)
  delta <- cf - base
  bad <- rowSums(!is.finite(delta)) > 0L
  value <- as.numeric(delta %*% weights)
  value[bad] <- NA_real_
  sd <- .ensemble_rowsd(delta)
  sd[bad] <- NA_real_
  signs <- .cast_sign_values(lapply(seq_len(ncol(delta)), function(j) matrix(delta[, j], ncol = 1L)))
  agree <- signs$agreement[, 1L]
  conflict <- signs$conflict[, 1L]
  agree[bad] <- NA_real_
  conflict[bad] <- NA_real_
  list(mean = value, sd = sd, sign_agreement = agree, sign_conflict = conflict)
}

.effect_predictions <- function(fit, X, driver, step, base = NULL, weights = NULL, clamp = FALSE) {
  .effect_predictions_detail(fit, X, driver, step, base = base, weights = weights, clamp = clamp)$mean
}

# Resolve one raw-unit shift per driver. Accepts a single unnamed numeric
# (applied to every driver; only sensible when drivers share units), a named
# numeric vector, or a named list of length-1 numerics. SD units are converted
# through the fit's stored training SDs.
.shift_from_fit <- function(fit, drivers, shift, shift_type) {
  shift_type <- match.arg(shift_type, c("raw", "sd"))
  if (is.null(shift)) cli::cli_abort(c(
    "Supply an explicit {.arg shift} in declared units; no environmental change is assumed.",
    "i" = "Use cast_attribution() to compare actual current and future inputs directly."))
  if (is.list(shift)) {
    miss <- setdiff(drivers, names(shift))
    if (length(miss)) cli::cli_abort("{.arg shift} lacks entries for: {.val {miss}}.")
    out <- lapply(drivers, function(v) {
      s <- shift[[v]]
      if (!is.numeric(s) || length(s) != 1L || !is.finite(s) || s == 0) {
        cli::cli_abort("{.arg shift} entries must be one non-zero finite number per driver: {.val {v}}.")
      }
      as.numeric(s)
    })
    names(out) <- drivers
  } else {
    nm <- names(shift)
    shift <- as.numeric(shift)
    if (!length(shift) || any(!is.finite(shift)) || any(shift == 0)) {
      cli::cli_abort("{.arg shift} must be non-zero finite numbers.")
    }
    if (!is.null(nm)) {
      miss <- setdiff(drivers, nm)
      if (length(miss)) cli::cli_abort("{.arg shift} lacks entries for: {.val {miss}}.")
      out <- lapply(drivers, function(v) shift[match(v, nm)])
      names(out) <- drivers
    } else {
      if (length(drivers) > 1L) cli::cli_abort("Supply named shifts for multiple drivers; their units may differ.")
      if (length(shift) != 1L) {
        cli::cli_abort(c(
          "Unnamed {.arg shift} must be length 1 (applied to every driver).",
          "i" = "Use a named vector or list to give each driver its own raw-unit shift."))
      }
      out <- stats::setNames(rep(list(as.numeric(shift)), length(drivers)), drivers)
    }
  }
  if (identical(shift_type, "sd")) {
    sds <- fit$scaling$sds
    if (is.null(sds)) {
      cli::cli_abort(c(
        "The fit does not store predictor SDs, so SD-based shifts cannot be derived.",
        "i" = "Provide {.arg shift} in raw units instead."))
    }
    miss <- setdiff(drivers, names(sds))
    if (length(miss)) cli::cli_abort("No stored SD for: {.val {miss}}.")
    out <- lapply(drivers, function(v) as.numeric(sds[[v]]) * out[[v]])
    names(out) <- drivers
  }
  out
}

# Masked mean over supported rows only. Returns NA estimates when nothing is
# supported or the driver is masked by the coverage rule.
.effect_masked_mean <- function(delta, supported) {
  d <- delta[is.finite(delta) & supported]
  if (!length(d)) {
    return(list(mean_signed = NA_real_, mean_abs = NA_real_, n_supported = 0L))
  }
  list(mean_signed = mean(d), mean_abs = mean(abs(d)), n_supported = length(d))
}

#' Shift Effect Table for Species Distribution Models
#'
#' Changes each driver in turn by a single raw-unit shift, holding every other
#' fitted predictor fixed, and summarises the
#' resulting change in predicted suitability on `newdata`: the model-based
#' shift effect (shift estimand) of the ensemble for each driver.
#'
#' Rows outside the training quantile box - at baseline or after shifting -
#' are masked: estimates average over supported rows only, and drivers whose
#' box coverage falls below `min_support` report `NA` estimates instead of an
#' extrapolated ranking. A zero shift is not an intervention and is refused,
#' as is a shift that leaves the training range everywhere.
#'
#' @section Interpretation (read before citing):
#' The table is a *model-based* shift contrast (g-computation /
#' standardization), reported on the relative suitability scale with
#' presence/background data. A causal reading additionally needs consistency
#' of the stated shift, a justified adjustment set, no uncontrolled
#' confounding, joint support and adequate response and observation models.
#' Quantile-box masking only diagnoses range extrapolation; it does not
#' establish joint positivity or causal identification.
#'
#' @param fit A `cast_fit` object (from [cast_fit()] or [cast_run()]).
#' @param newdata Data frame with the fitted predictors; rows with missing
#'   predictors are dropped. Coordinates are not required.
#' @param drivers Character vector of drivers to intervene on. Default:
#'   every fitted predictor.
#' @param shift Single raw-unit shift per driver (e.g. `list(bio01 = 2)` for
#'   +2C). A single driver accepts one numeric value; multiple drivers require
#'   a named vector or list with one value per driver. Required; no default
#'   environmental change is assumed.
#' @param shift_type `"raw"` (default, predictor units) or `"sd"` (training
#'   standard deviations, converted through the fit).
#' @param support_probs Length-2 numeric. Increasing training quantiles in
#'   `[0, 1]` defining a box across all predictors. Default `c(0.01, 0.99)`.
#'   This diagnostic cannot detect holes inside the box and does not establish
#'   joint positivity.
#' @param min_support Numeric in `[0, 1]`. Drivers with box coverage below
#'   this threshold are masked (`NA` estimates). Default `0.5`. When drivers
#'   are strongly correlated their coverages fall together, so the default
#'   can mask several drivers at once; the print method reports the masking
#'   rate and the lowest observed support so the effect is visible.
#' @param verbose Print progress. Default `TRUE`.
#' @param weights Optional named model weights, frozen across both predictions.
#'   Default `NULL` retains the equally weighted comparison.
#' @param clamp Clamp raw predictors to the fitted training ranges for every
#'   engine. Default `FALSE`. Support is always checked on the unclamped inputs.
#'
#' @return A `cast_effect_table` data.frame, one row per driver:
#'   `shift_raw` (applied raw-unit shift), `mean_abs_dHSS` (magnitude: mean
#'   absolute delta over supported rows), `mean_signed_dHSS` (direction:
#'   mean signed delta), `n` (complete rows), `n_supported` (rows inside the
#'   box before and after shifting), `support` (`n_supported / n`), and
#'   `masked` (box coverage below `min_support`). Rank supported drivers by
#'   `mean_abs_dHSS`; read `mean_signed_dHSS` for the sign.
#' @export
cast_effect_table <- function(fit, newdata, drivers = NULL,
                              shift = NULL, shift_type = "raw",
                              support_probs = c(0.01, 0.99),
                              min_support = 0.5,
                              verbose = TRUE, weights = NULL, clamp = FALSE) {
  if (!inherits(fit, "cast_fit")) {
    cli::cli_abort("{.arg fit} must be a {.cls cast_fit} object.")
  }
  env_vars <- fit$env_vars
  if (!is.null(weights)) weights <- .cast_attribution_weights(fit, NULL,
    names(weights), weights, "equal", 0.5, 1, "best", 2L)
  if (is.null(drivers)) drivers <- env_vars
  if (!length(drivers) || anyDuplicated(drivers)) {
    cli::cli_abort("{.arg drivers} must be non-empty and unique.")
  }
  if (!all(drivers %in% env_vars)) {
    cli::cli_abort("Unknown drivers: {.val {setdiff(drivers, env_vars)}}.")
  }
  if (!is.numeric(min_support) || length(min_support) != 1L ||
      !is.finite(min_support) || min_support < 0 || min_support > 1) {
    cli::cli_abort("{.arg min_support} must be one finite number in [0, 1].")
  }
  .cast_check_support_probs(support_probs)
  steps <- .shift_from_fit(fit, drivers, shift, shift_type)
  missing_vars <- setdiff(env_vars, names(newdata))
  if (length(missing_vars)) cli::cli_abort("Missing fitted predictors: {.val {missing_vars}}.")
  X <- as.data.frame(newdata[, env_vars, drop = FALSE])
  .cast_check_numeric_predictors(X, arg = "newdata")
  ok <- rowSums(!is.finite(as.matrix(X))) == 0L
  X <- X[ok, , drop = FALSE]
  if (!nrow(X)) cli::cli_abort("No complete finite predictor rows in {.arg newdata}.")
  base <- .cast_predict_matrix(fit, X, if (is.null(weights)) names(fit$models) else names(weights), clamp = clamp)
  ref <- tryCatch(.cast_reference(fit, env_vars), error = function(e) NULL)
  bounds <- if (!is.null(ref)) .cast_support_bounds(ref, support_probs) else NULL
  out <- vector("list", length(drivers))
  for (k in seq_along(drivers)) {
    v <- drivers[k]
    st <- steps[[v]]
    .cast_check_shift_reachable(ref, v, st)
    if (verbose) cli::cli_inform("Intervening on {.val {v}} ({.val {st}} raw units)...")
    delta <- .effect_predictions(fit, X, v, st, base, weights, clamp)
    covered <- if (!is.null(bounds)) {
      as.logical(.cast_support_rows(X, v, st, bounds)[, 1L])
    } else {
      rep(NA, nrow(X))
    }
    covered[!is.finite(delta)] <- FALSE
    est <- .effect_masked_mean(delta, is.finite(covered) & covered)
    support <- if (all(is.na(covered))) NA_real_ else mean(covered, na.rm = TRUE)
    masked <- is.na(support) || support < min_support
    out[[k]] <- data.frame(
      driver = v, shift_raw = st,
      mean_abs_dHSS = if (masked) NA_real_ else est$mean_abs,
      mean_signed_dHSS = if (masked) NA_real_ else est$mean_signed,
      n = nrow(X), n_supported = est$n_supported,
      support = support, masked = masked,
      stringsAsFactors = FALSE)
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  attr(res, "shift_type") <- shift_type
  attr(res, "steps") <- steps
  attr(res, "min_support") <- min_support
  attr(res, "support_probs") <- support_probs
  attr(res, "rows_input") <- nrow(newdata)
  attr(res, "rows_complete") <- nrow(X)
  attr(res, "intervention") <- "driver += shift_raw in raw units; other fitted predictors fixed"
  attr(res, "assumptions") <- .cast_effect_assumptions()
  class(res) <- c("cast_effect_table", "data.frame")
  res
}

#' @export
print.cast_effect_table <- function(x, ...) {
  cli::cli_text("{.strong Shift effect table} (single raw-unit shift, others fixed)")
  iv <- attr(x, "intervention")
  if (!is.null(iv)) cli::cli_text("{.emph {iv}}")
  print(as.data.frame(x))
  # S4: report the masking rate so the min_support default's effect is
  # visible instead of silently hiding correlated drivers behind NA rows.
  minsup <- attr(x, "min_support") %||% 0.5
  n_masked <- sum(is.finite(x$support) & x$masked)
  if (n_masked > 0) {
    lo <- suppressWarnings(min(x$support[x$masked], na.rm = TRUE))
    extra <- if (is.finite(lo)) {
      sprintf(" (lowest observed support %.3f)", lo)
    } else {
      ""
    }
    cli::cli_text(paste0(
      "Masked {n_masked}/{nrow(x)} driver{?s} at min_support = {.val {minsup}}{extra}",
      ": strongly correlated drivers can push box coverage below the ",
      "threshold together; lower {.arg min_support} to rank them at the ",
      "cost of extrapolation exposure."
    ))
  }
  cli::cli_text("Rank supported drivers by {.field mean_abs_dHSS}; read {.field mean_signed_dHSS} for direction. Masked drivers ({.field masked}) carry {.code NA} estimates: the shift is not answerable inside the training box.")
  invisible(x)
}

#' Shift Effect Maps for Species Distribution Models
#'
#' Changes each driver by a single raw-unit shift across every valid
#' cell of `current_stack` (all other drivers held fixed) and returns the
#' spatially explicit equally weighted ensemble-mean change in suitability.
#' Spatial counterpart of [cast_effect_table()] with the same hard
#' range-masking: cells outside the training quantile box - at baseline or
#' after shifting - carry `NA` effects.
#'
#' @param fit A `cast_fit` object whose predictors are all layers of
#'   `current_stack`.
#' @param current_stack A `SpatRaster` containing every fitted predictor.
#' @param drivers Drivers to map. Default: every fitted predictor.
#' @param shift Explicit raw-unit shift, as in [cast_effect_table()]. Required;
#'   multiple drivers require a named vector or list. No default change is assumed.
#' @param shift_type `"raw"` (default) or `"sd"`.
#' @param block_rows Integer rows per processing block. Default 512.
#' @param filename Optional GeoTIFF path for the effect and coverage stack (LZW).
#'   If omitted, a temporary file backs the returned raster. Outputs stream in
#'   row blocks; an existing filename requires `overwrite = TRUE`.
#' @param weights Optional named model weights, as in [cast_effect_table()].
#' @param overwrite Logical. Overwrite `filename`. Default `FALSE`.
#' @param verbose Print block progress. Default `TRUE`.
#' @param support_probs Length-2 numeric. Increasing training quantiles in
#'   `[0, 1]` defining a box across all predictors. Default `c(0.01, 0.99)`.
#' @param min_support Numeric in `[0, 1]`. Drivers with grid coverage below
#'   this threshold report `NA` in the attached table. Default `0.5`.
#' @param clamp Clamp raw predictors to fitted training ranges, as in
#'   [cast_effect_table()]. Default `FALSE`.
#'
#' @return A `SpatRaster` with six layers per driver (NA where any fitted
#'   predictor is missing or non-finite):
#'   `dHSS_<driver>` (signed change, masked outside `support`),
#'   `absdHSS_<driver>` (magnitude, masked outside `support`),
#'   `support_<driver>` (1 where baseline and shifted vectors both lie inside
#'   the marginal training quantile box, 0 otherwise),
#'   `sd_<driver>` (paired cross-model SD across active engines),
#'   `positivity_<driver>` (1 where baseline and shifted vectors both satisfy
#'   multivariate Mahalanobis positivity and marginal support, 0 otherwise), and
#'   `effect_tier_<driver>` (3-tier credible counterfactual effect: `-1`
#'   positivity caution, `0` uncertain/noise-dominated, `1` high-confidence
#'   decrease, `2` high-confidence increase).
#'
#'   The per-driver summary table is attached as attribute `effect_table`
#'   (same columns as [cast_effect_table()]) and tier shares as attribute
#'   `credibility`. Masking is hard: masked cells never contribute to the
#'   table means.
#' @export
cast_effect_map <- function(fit, current_stack, drivers = NULL,
                            shift = NULL, shift_type = "raw",
                            block_rows = 512L, filename = NULL,
                            overwrite = FALSE, verbose = TRUE,
                            support_probs = c(0.01, 0.99),
                            min_support = 0.5, weights = NULL, clamp = FALSE) {
  if (!inherits(fit, "cast_fit")) {
    cli::cli_abort("{.arg fit} must be a {.cls cast_fit} object.")
  }
  if (!requireNamespace("terra", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg terra} is required for effect maps.")
  }
  env_vars <- fit$env_vars
  if (!is.null(weights)) weights <- .cast_attribution_weights(fit, NULL,
    names(weights), weights, "equal", 0.5, 1, "best", 2L)
  if (!all(env_vars %in% names(current_stack))) {
    cli::cli_abort("{.arg current_stack} lacks fitted predictors: {.val {setdiff(env_vars, names(current_stack))}}.")
  }
  if (is.null(drivers)) drivers <- env_vars
  if (!length(drivers) || anyDuplicated(drivers)) {
    cli::cli_abort("{.arg drivers} must be non-empty and unique.")
  }
  if (length(block_rows) != 1L || !is.finite(block_rows) ||
      block_rows < 1 || block_rows != as.integer(block_rows)) {
    cli::cli_abort("{.arg block_rows} must be a positive integer.")
  }
  if (!all(drivers %in% env_vars)) {
    cli::cli_abort("Unknown drivers: {.val {setdiff(drivers, env_vars)}}.")
  }
  if (!is.numeric(min_support) || length(min_support) != 1L ||
      !is.finite(min_support) || min_support < 0 || min_support > 1) {
    cli::cli_abort("{.arg min_support} must be one finite number in [0, 1].")
  }
  .cast_check_support_probs(support_probs)
  steps <- .shift_from_fit(fit, drivers, shift, shift_type)

  ref <- tryCatch(.cast_reference(fit, env_vars), error = function(e) NULL)
  bounds <- if (!is.null(ref)) .cast_support_bounds(ref, support_probs) else NULL
  pos_params <- .cast_positivity_params(ref)
  # Degenerate bounds (no finite training values) leave coverage unknown:
  # nothing is counted as supported and every driver masks.
  bounds_ok <- !is.null(bounds) &&
    all(vapply(bounds, function(b) all(is.finite(b)), logical(1)))
  for (v in drivers) {
    if (!is.null(ref)) .cast_check_shift_reachable(ref, v, steps[[v]])
  }
  nr <- terra::nrow(current_stack)
  ncl <- terra::ncol(current_stack)
  layer_names <- c(sprintf("dHSS_%s", drivers), sprintf("absdHSS_%s", drivers),
                   sprintf("support_%s", drivers), sprintf("sd_%s", drivers),
                   sprintf("positivity_%s", drivers), sprintf("effect_tier_%s", drivers))
  if (is.null(filename)) filename <- tempfile("cast_effect_", fileext = ".tif")
  if (!overwrite && file.exists(filename)) cli::cli_abort("Effect-map output already exists; choose a new filename or overwrite = TRUE.")
  writer <- .cast_raster_writer(current_stack, filename, layer_names,
    datatype = getOption("castSDM.raster_datatype", "FLT4S"), overwrite = overwrite)
  on.exit(.cast_writer_abort(writer), add = TRUE)
  sum_signed <- sum_abs <- stats::setNames(rep(0, length(drivers)), drivers)
  n_supported <- stats::setNames(rep(0, length(drivers)), drivers)
  cred_accs <- stats::setNames(lapply(drivers, function(...) .cast_credibility_accumulator()), drivers)
  n_complete <- 0
  starts <- seq(1L, nr, by = block_rows)
  for (b in seq_along(starts)) {
    r0 <- starts[b]; r1 <- min(nr, r0 + block_rows - 1L)
    block <- matrix(NA_real_, (r1 - r0 + 1L) * ncl, length(layer_names), dimnames = list(NULL, layer_names))
    # Read only this block: reading the whole stack per block turned an
    # O(n) pass into O(n * n_blocks) on national grids.
    X <- .cast_raster_block(current_stack[[env_vars]], r0, r1 - r0 + 1L)
    ok <- .cast_finite_rows(X)
    if (!any(ok)) {
      .cast_writer_block(writer, block, r0, r1 - r0 + 1L)
      next
    }
    # Every engine prediction goes through the shared per-engine path
    # (engines take raw predictor frames). Shifting one column by
    # name also avoids copying the whole block on each intervention step.
    Xi <- as.data.frame(X[ok, , drop = FALSE], check.names = FALSE)
    n_complete <- n_complete + nrow(Xi)
    pos_base <- .cast_positivity_inside(pos_params, Xi)
    coverage <- lapply(drivers, function(v) {
      if (bounds_ok) {
        as.logical(.cast_support_rows(Xi, v, steps[[v]], bounds)[, 1L])
      } else {
        # Unknown coverage: never counted as supported.
        rep(NA, nrow(Xi))
      }
    })
    names(coverage) <- drivers
    needed <- Reduce(`|`, lapply(coverage, function(x) !is.na(x) & x))
    models <- if (is.null(weights)) names(fit$models) else names(weights)
    base <- matrix(NA_real_, nrow(Xi), length(models))
    if (any(needed)) base[needed, ] <- .cast_predict_matrix(fit,
      Xi[needed, , drop = FALSE], models, clamp = clamp)
    for (v in drivers) {
      covered <- coverage[[v]]
      k <- !is.na(covered) & covered
      delta <- sd_v <- agree_v <- conflict_v <- rep(NA_real_, nrow(Xi))
      if (any(k)) {
        det <- .effect_predictions_detail(fit, Xi[k, , drop = FALSE], v,
          steps[[v]], base[k, , drop = FALSE], weights, clamp)
        delta[k] <- det$mean
        sd_v[k] <- det$sd
        agree_v[k] <- det$sign_agreement
        conflict_v[k] <- det$sign_conflict
      }
      covered[!is.finite(delta) & !is.na(covered)] <- FALSE
      Xi_shift <- Xi
      Xi_shift[[v]] <- Xi_shift[[v]] + steps[[v]]
      pos_ok <- pos_base & .cast_positivity_inside(pos_params, Xi_shift) & (!is.na(covered) & covered)
      # Cells outside marginal support/positivity still receive tier = -1
      tier_v <- rep(-1, nrow(Xi))
      if (any(pos_ok)) {
        tier_v[pos_ok] <- .cast_effect_tier(delta[pos_ok], sd_v[pos_ok],
          rep(TRUE, sum(pos_ok)), agree_v[pos_ok], conflict_v[pos_ok])
      }
      .cast_credibility_accumulate(cred_accs[[v]], tier_v)
      s <- a <- cvg <- sd_col <- pos_col <- tier_col <- rep(NA_real_, nrow(block))
      s[ok] <- ifelse(covered, delta, NA_real_)
      a[ok] <- ifelse(covered, abs(delta), NA_real_)
      cvg[ok] <- as.numeric(covered)
      sd_col[ok] <- ifelse(covered, sd_v, NA_real_)
      pos_col[ok] <- as.numeric(pos_ok)
      tier_col[ok] <- tier_v
      block[, paste0("dHSS_", v)] <- s
      block[, paste0("absdHSS_", v)] <- a
      block[, paste0("support_", v)] <- cvg
      block[, paste0("sd_", v)] <- sd_col
      block[, paste0("positivity_", v)] <- pos_col
      block[, paste0("effect_tier_", v)] <- tier_col
      sum_signed[[v]] <- sum_signed[[v]] + sum(s[is.finite(s)])
      sum_abs[[v]] <- sum_abs[[v]] + sum(a[is.finite(a)])
      n_supported[[v]] <- n_supported[[v]] + sum(covered, na.rm = TRUE)
    }
    .cast_writer_block(writer, block, r0, r1 - r0 + 1L)
    if (verbose) cli::cli_inform("block {b}/{length(starts)} done")
  }
  .cast_writer_finish(writer)
  res <- terra::rast(filename)
  tab <- do.call(rbind, lapply(drivers, function(v) {
    support <- if (!bounds_ok || n_complete <= 0) {
      NA_real_
    } else {
      n_supported[[v]] / n_complete
    }
    masked <- is.na(support) || support < min_support
    data.frame(
      driver = v, shift_raw = steps[[v]],
      mean_abs_dHSS = if (masked || n_supported[[v]] == 0) NA_real_ else sum_abs[[v]] / n_supported[[v]],
      mean_signed_dHSS = if (masked || n_supported[[v]] == 0) NA_real_ else sum_signed[[v]] / n_supported[[v]],
      n = n_complete, n_supported = n_supported[[v]],
      support = support, masked = masked,
      stringsAsFactors = FALSE)
  }))
  rownames(tab) <- NULL
  cred_tab <- do.call(rbind, lapply(drivers, function(v) {
    d <- .cast_credibility_summary(cred_accs[[v]])
    d$driver <- v
    d[, c("driver", setdiff(names(d), "driver")), drop = FALSE]
  }))
  rownames(cred_tab) <- NULL
  attr(res, "effect_table") <- tab
  attr(res, "credibility") <- cred_tab
  attr(res, "steps") <- steps
  attr(res, "support_probs") <- support_probs
  attr(res, "min_support") <- min_support
  attr(res, "intervention") <- "driver += shift_raw in raw units; other fitted predictors fixed; masked cells carry NA"
  attr(res, "assumptions") <- .cast_effect_assumptions()
  res
}
