# Reuse each spatial training fit while it is live. No additional learner or
# fitted model is introduced; evaluation locations and scenario values are fixed.
.cast_response_validation_data <- function(x, candidates) {
  if (is.null(x)) return(NULL)
  if (!is.list(x) || !all(c("current", "future", "drivers", "scenario") %in% names(x)))
    cli::cli_abort("response_data needs current, future, drivers and scenario.")
  if (!is.data.frame(x$current) || !is.data.frame(x$future) ||
      !nrow(x$current) || nrow(x$current) != nrow(x$future) ||
      !all(candidates %in% names(x$current)) || !all(candidates %in% names(x$future)))
    cli::cli_abort("response_data must pair the same locations and include every candidate predictor, including predictors selected only inside a fold.")
  .cast_check_numeric_predictors(x$current[, candidates, drop = FALSE], "response_data$current")
  .cast_check_numeric_predictors(x$future[, candidates, drop = FALSE], "response_data$future")
  if (!is.character(x$drivers) || anyNA(x$drivers) || anyDuplicated(x$drivers) ||
      !all(x$drivers %in% candidates) || !is.character(x$scenario) ||
      length(x$scenario) != 1L || is.na(x$scenario) || !nzchar(x$scenario))
    cli::cli_abort("response_data needs unique candidate driver names and one scenario identifier.")
  x$support_probs <- x$support_probs %||% c(.01, .99)
  if (!is.numeric(x$support_probs) || length(x$support_probs) != 2L ||
      any(!is.finite(x$support_probs)) || any(x$support_probs < 0 | x$support_probs > 1) ||
      x$support_probs[1L] >= x$support_probs[2L])
    cli::cli_abort("response_data$support_probs must be two increasing probabilities.")
  x$current <- x$current[, candidates, drop = FALSE]
  x$future <- x$future[, candidates, drop = FALSE]
  x
}

.cast_response_validation_fold <- function(fit, x, models, clamp) {
  a <- x$current[, fit$env_vars, drop = FALSE]
  b <- x$future[, fit$env_vars, drop = FALSE]
  ok <- .cast_finite_rows(a) & .cast_finite_rows(b)
  contrasts <- c("total", if (length(x$drivers)) paste0("only:", x$drivers),
    if (length(x$drivers)) paste0("retained:", x$drivers))
  values <- array(NA_real_, c(nrow(a), length(models), length(contrasts)),
    dimnames = list(NULL, models, contrasts))
  support <- rep(FALSE, nrow(a))
  observed_range <- support
  if (any(ok)) {
    a <- a[ok, , drop = FALSE]; b <- b[ok, , drop = FALSE]
    bounds <- .cast_support_bounds(fit$scaling$reference, x$support_probs)
    support[ok] <- .cast_attribution_inside(a, bounds) & .cast_attribution_inside(b, bounds)
    range_bounds <- .cast_support_bounds(fit$scaling$reference, c(0, 1))
    observed_range[ok] <- .cast_attribution_inside(a, range_bounds) & .cast_attribution_inside(b, range_bounds)
    # Missing engines are errors here, never silently reweighted.
    context <- .cast_prediction_context(fit, stats::setNames(rep(1, length(models)), models), a, b, clamp)
    base <- context$predict(); future <- context$predict(names(b))
    values[ok, , "total"] <- future-base
    for (v in x$drivers) {
      selected <- v %in% fit$env_vars
      values[ok, , paste0("only:", v)] <- if (selected) context$predict(v)-base else 0
      values[ok, , paste0("retained:", v)] <- if (selected)
        future-context$predict(setdiff(names(b), v)) else 0
    }
  }
  list(values = values, supported = support, observed_range = observed_range,
    selected = x$drivers %in% fit$env_vars)
}

.cast_response_refit_locations <- function(cv, comparison, coords_crs = NULL) {
  validation <- cv$response_validation
  if (is.null(validation) || is.null(validation$coordinates) || is.null(comparison)) return(NULL)
  runs <- validation$runs %||% list()
  if (length(runs) != cv$k * cv$n_repeat || any(vapply(runs, is.null, logical(1))) ||
      !identical(isTRUE(cv$clamp), isTRUE(comparison$clamp))) return(NULL)
  weights <- comparison$weights
  models <- names(weights)
  if (!length(models) || !all(models %in% dimnames(runs[[1L]]$values)[[2L]])) return(NULL)
  scenario <- validation$scenario
  result <- comparison$results[[scenario]]
  if (is.null(result$raster_file) || !file.exists(result$raster_file) ||
      !requireNamespace("sf", quietly = TRUE)) return(NULL)
  coordinates <- validation$coordinates
  if (!is.data.frame(coordinates) || !all(c("lon", "lat") %in% names(coordinates)) ||
      nrow(coordinates) != dim(runs[[1L]]$values)[1L]) return(NULL)
  raster <- terra::rast(result$raster_file)[["joint_change"]]
  xy <- as.matrix(coordinates[, c("lon", "lat")])
  if (!is.numeric(xy) || any(!is.finite(xy))) return(NULL)
  if (is.null(coords_crs) && any(abs(xy[, 1L]) > 180 | abs(xy[, 2L]) > 90)) return(NULL)
  source <- sf::st_crs(coords_crs %||% 4326)
  target <- sf::st_crs(terra::crs(raster))
  if (is.na(source) || is.na(target)) return(NULL)
  if (source != target) xy <- sf::sf_project(source$wkt, target$wkt, xy, warn = FALSE)
  reference <- terra::extract(raster, xy)[["joint_change"]]
  fold <- do.call(cbind, lapply(runs, function(run) {
    values <- run$values[, , "total", drop = FALSE]
    values <- matrix(values, nrow = dim(run$values)[1L],
      ncol = length(dimnames(run$values)[[2L]]),
      dimnames = list(NULL, dimnames(run$values)[[2L]]))
    as.numeric(values[, models, drop = FALSE] %*% weights)
  }))
  observed <- if (all(vapply(runs, function(run) !is.null(run$observed_range), logical(1))))
    Reduce(`&`, lapply(runs, `[[`, "observed_range")) else
    Reduce(`&`, lapply(runs, `[[`, "supported"))
  direction <- .cast_response_sign(fold)
  published <- .cast_response_sign(reference)
  agreement <- rowMeans(direction == published)
  opposite <- rowMeans(direction * published < 0)
  data.frame(scenario = scenario, lon = coordinates$lon, lat = coordinates$lat,
    presence = if (length(validation$observations) == nrow(coordinates)) validation$observations else NA_integer_,
    full_change = reference, refit_mean = rowMeans(fold), refit_sd = apply(fold, 1L, stats::sd),
    refit_agreement = agreement, refit_all_agree = agreement == 1,
    refit_majority_oppose = opposite > .5, observed_support = observed,
    in_common = observed & is.finite(reference) & .cast_finite_rows(fold),
    stringsAsFactors = FALSE)
}

.cast_response_validation_summary <- function(cv, weights, reference = NULL) {
  validation <- cv$response_validation
  if (is.null(validation)) return(NULL)
  runs <- validation$runs
  expected <- cv$k * cv$n_repeat
  if (length(runs) != expected || any(vapply(runs, is.null, logical(1))))
    return(data.frame(scenario = validation$scenario, status = "incomplete_spatial_fits",
      n_scheduled = expected, n_available = sum(!vapply(runs, is.null, logical(1)))))
  models <- names(weights)
  if (!length(models) || !all(models %in% dimnames(runs[[1L]]$values)[[2L]])) return(NULL)
  common <- Reduce(`&`, lapply(runs, `[[`, "supported"))
  criterion <- if (identical(as.numeric(validation$support_probs), c(0, 1))) "observed_training_range" else
    "marginal_training_quantiles"
  scopes <- stats::setNames(list(common), criterion)
  if (all(vapply(runs, function(r) !is.null(r$observed_range), logical(1))))
    scopes$observed_training_range <- Reduce(`&`, lapply(runs, `[[`, "observed_range"))
  contrasts <- dimnames(runs[[1L]]$values)[[3L]]
  rows <- list()
  for (criterion in names(scopes)) for (contrast in contrasts) {
    driver <- if (contrast == "total") NA_character_ else sub("^(only|retained):", "", contrast)
    selected <- if (is.na(driver)) rep(TRUE, length(runs)) else
      vapply(runs, function(r) isTRUE(r$selected[match(driver, validation$drivers)]), logical(1))
    matrices <- lapply(runs, function(run) {
      p <- matrix(run$values[, models, contrast, drop = FALSE], ncol = length(models))
      cbind(p, ensemble = as.numeric(p %*% weights))
    })
    for (j in seq_len(length(models)+1L)) {
      z <- do.call(cbind, lapply(matrices, function(p) p[, j]))
      keep <- scopes[[criterion]] & .cast_finite_rows(z)
      y <- z[keep, , drop = FALSE]
      means <- if (nrow(y)) colMeans(y) else rep(NA_real_, expected)
      signs <- .cast_response_sign(y)
      unanimous <- if (nrow(y)) apply(signs, 1L, function(s) length(unique(s)) == 1L) else logical()
      selected_agree <- if (!is.na(driver) && sum(selected) >= 2L && nrow(y)) {
        selected_signs <- signs[, selected, drop = FALSE]
        sum(rowSums(selected_signs > 0) == sum(selected) |
          rowSums(selected_signs < 0) == sum(selected))
      } else NA_integer_
      reference_n <- NA_integer_
      reference_agreement <- reference_all <- reference_oppose <- NA_real_
      if (contrast == "total" && j == length(models)+1L &&
          is.data.frame(reference) && nrow(reference) == length(keep)) {
        valid <- keep & is.finite(reference$refit_agreement)
        reference_n <- sum(valid)
        if (reference_n) {
          reference_agreement <- mean(reference$refit_agreement[valid])
          reference_all <- mean(reference$refit_all_agree[valid])
          reference_oppose <- mean(reference$refit_majority_oppose[valid])
        }
      }
      rows[[length(rows)+1L]] <- data.frame(scenario = validation$scenario,
        status = if (any(keep)) "descriptive_sensitivity" else "no_common_supported_locations",
        criterion = criterion,
        lower_probability = if (criterion == "observed_training_range") 0 else validation$support_probs[1L],
        upper_probability = if (criterion == "observed_training_range") 1 else validation$support_probs[2L],
        contrast = sub(":.*", "", contrast), driver = if (contrast == "total") NA_character_ else driver,
        model = c(models, "ensemble")[j], n_scheduled = expected, n_available = length(runs),
        n_locations = length(keep), n_common = sum(keep), common_fraction = mean(keep),
        n_common_presence = if (length(validation$observations) == length(keep))
          sum(keep & validation$observations == 1L) else NA_integer_,
        n_common_background = if (length(validation$observations) == length(keep))
          sum(keep & validation$observations == 0L) else NA_integer_,
        n_driver_selected = if (!is.na(driver)) sum(selected) else NA_integer_,
        n_direction_agree_when_selected = selected_agree,
        direction_agree_when_selected = if (!is.na(selected_agree)) selected_agree/nrow(y) else NA_real_,
        mean_response_min = if (nrow(y)) min(means) else NA_real_,
        mean_response_max = if (nrow(y)) max(means) else NA_real_,
        mean_response_sd = if (nrow(y)) stats::sd(means) else NA_real_,
        direction_unanimous_fraction = if (nrow(y)) mean(unanimous) else NA_real_,
        reference_n_common = reference_n,
        reference_agreement_mean = reference_agreement,
        reference_all_agree_fraction = reference_all,
        reference_majority_oppose_fraction = reference_oppose,
        all_zero_fraction = if (nrow(y)) mean(rowSums(signs != 0) == 0) else NA_real_,
        interpretation = "Common locations across all spatial fits. Reference agreement compares each spatial refit sign with the published full-data map. Selected-fit agreement counts a shared sign in at least two fits retaining the driver. Range boxes describe marginal coverage; small or background-only intersections limit inference.")
    }
  }
  do.call(rbind, rows)
}

# ---- Merged from response-diagnostics.R ----

# Descriptive identifiability diagnostics for the saved GAM; no refitting.
.cast_gam_response_diagnostics <- function(object) {
  fit <- object$fit_full %||% object$fit
  model <- fit$models$gam$model
  if (is.null(model) || !inherits(model, "gam") || !length(model$smooth) ||
      !requireNamespace("mgcv", quietly = TRUE)) return(NULL)
  key <- .cast_digest(list(model$coefficients, model$sp, model$R, model$smooth, model$model,
    as.character(utils::packageVersion("mgcv"))))
  old <- object$diagnostics$gam_concurvity %||% fit$diagnostics$gam_concurvity
  if (is.data.frame(old) && identical(attr(old, "fit_identity"), key)) return(old)
  value <- tryCatch({
    concurvity <- mgcv::concurvity(model, full = TRUE)
    labels <- vapply(model$smooth, `[[`, character(1), "label")
    variables <- vapply(model$smooth, function(x) paste(x$term, collapse = ":"), character(1))
    edf <- summary(model)$s.table[, "edf"]
    data.frame(term = colnames(concurvity), variable = variables[match(colnames(concurvity), labels)],
      estimate = unname(concurvity["estimate", ]), observed = unname(concurvity["observed", ]),
      worst = unname(concurvity["worst", ]), edf = unname(edf[match(colnames(concurvity), labels)]),
      interpretation = "Smooth-term substitutability; not causal identification", stringsAsFactors = FALSE)
  }, error = function(e) {
    cli::cli_warn("Saved GAM response diagnostics unavailable: {conditionMessage(e)}")
    NULL
  })
  if (!is.null(value)) attr(value, "fit_identity") <- key
  value
}

# ---- Merged from response-summary.R ----

# Unweighted member responses on the same paired domain as the ensemble.
.cast_response_summary <- function(sums, drivers, contrasts = c("only", "retained")) {
  divide <- function(x, n) ifelse(n > 0, x/n, NA_real_)
  has_only <- "only" %in% contrasts
  has_ret <- "retained" %in% contrasts
  drv <- c(NA_character_,
           if (has_only) drivers,
           if (has_ret) drivers,
           if (has_only) NA_character_)
  ctr <- c("total",
           if (has_only) rep("only", length(drivers)),
           if (has_ret) rep("retained", length(drivers)),
           if (has_only) "remainder")
  at <- seq_len(1L + (if (has_only) length(drivers) else 0L) + (if (has_ret) length(drivers) else 0L))
  sd_col <- if (has_only) c(divide(sums[at, "sd"], sums[at, "nsd"]), NA_real_) else
    divide(sums[at, "sd"], sums[at, "nsd"])
  data.frame(driver = drv, contrast = ctr,
    n = sums[, "n"], n_supported = sums[, "ns"], support = divide(sums[, "ns"], sums[, "n"]),
    mean_signed = divide(sums[, "sum"], sums[, "n"]), mean_abs = divide(sums[, "abs"], sums[, "n"]),
    mean_signed_supported = divide(sums[, "sums"], sums[, "ns"]), mean_abs_supported = divide(sums[, "abss"], sums[, "ns"]),
    mean_model_sd = sd_col, row.names = NULL)
}

.cast_model_response_sums <- function(value, support, weights, driver, contrast) {
  valid <- .cast_finite_rows(value)
  supported <- valid & !is.na(support) & support
  assessed <- !length(support) || any(!is.na(support))
  do.call(rbind, lapply(seq_along(weights), function(j) {
    x <- value[, j]; sign <- .cast_response_sign(x[valid])
    data.frame(model = names(weights)[j], driver = driver, contrast = contrast,
      n = sum(valid), n_supported = if (assessed) sum(supported) else NA_real_, sum = sum(x[valid]),
      sum_abs = sum(abs(x[valid])), sum_supported = if (assessed) sum(x[supported]) else NA_real_,
      sum_abs_supported = if (assessed) sum(abs(x[supported])) else NA_real_, negative = sum(sign < 0),
      zero = sum(sign == 0), positive = sum(sign > 0), row.names = NULL)
  }))
}

.cast_model_response_add <- function(total, block) {
  if (is.null(total)) return(block)
  if (is.null(block)) return(total)
  if (!identical(total[, 1:3], block[, 1:3]))
    cli::cli_abort("Per-model response summary keys differ between raster batches.")
  total[, -(1:3)] <- total[, -(1:3)] + block[, -(1:3)]
  total
}

.cast_model_response_summary <- function(sums, weights) {
  if (is.null(sums)) return(NULL)
  divide <- function(x, n) ifelse(n > 0, x/n, NA_real_)
  data.frame(sums[, c("model", "driver", "contrast", "n", "n_supported")],
    ensemble_weight = unname(weights[sums$model]),
    support = divide(sums$n_supported, sums$n),
    mean_signed = divide(sums$sum, sums$n), mean_abs = divide(sums$sum_abs, sums$n),
    mean_signed_supported = divide(sums$sum_supported, sums$n_supported),
    mean_abs_supported = divide(sums$sum_abs_supported, sums$n_supported),
    negative_fraction = divide(sums$negative, sums$n), zero_fraction = divide(sums$zero, sums$n),
    positive_fraction = divide(sums$positive, sums$n), row.names = NULL)
}

# ---- Merged from response-evidence.R ----

# Compare actual scenario responses on the same supported locations.

.cast_response_sign <- function(x) {
  out <- sign(x)
  out[is.finite(x) & abs(x) <= 1e-12] <- 0
  out
}

.cast_response_direction <- function(only, retained) {
  a <- .cast_response_sign(only); b <- .cast_response_sign(retained)
  out <- rep(NA_integer_, length(a))
  ok <- is.finite(a) & is.finite(b)
  out[ok & a == 0 & b == 0] <- 0L
  out[ok & a == b & a > 0] <- 1L
  out[ok & a == b & a < 0] <- -1L
  out[ok & a * b < 0] <- 2L
  out[ok & xor(a == 0, b == 0)] <- 3L
  out
}

.cast_response_evidence <- function(data, drivers, current, future) {
  only <- as.matrix(data[paste0("effect_", drivers)])
  retained <- as.matrix(data[paste0("retained_", drivers)])
  support <- as.matrix(data[c("support_total", paste0("support_effect_", drivers),
    paste0("support_retained_", drivers))])
  finite <- is.finite(data$total_change) & rowSums(!is.finite(only) | !is.finite(retained)) == 0L
  common <- finite & rowSums(is.na(support) | support != 1) == 0L
  changed <- as.matrix(current[drivers]) != as.matrix(future[drivers])
  common <- common & rowSums(is.na(changed)) == 0L
  n <- sum(common)
  mean_or_na <- function(x) if (length(x)) mean(x) else NA_real_
  summaries <- lapply(seq_along(drivers), function(j) {
    v <- drivers[j]; a <- only[common, j]; b <- retained[common, j]
    varied <- changed[, j]
    direction <- .cast_response_direction(a, b)
    agreement <- function(prefix, changed_only = FALSE) {
      field <- paste0(prefix, v)
      if (!field %in% names(data)) return(NA_real_)
      z <- data[[field]][common]
      if (changed_only) z <- z[varied[common]]
      if (any(!is.finite(z))) return(NA_real_)
      mean_or_na(z == 1)
    }
    data.frame(driver = v, n_common = n,
      n_changed = sum(varied, na.rm = TRUE),
      n_changed_common = sum(varied[common]),
      status = if (all(is.na(varied))) "missing_predictor_pairs" else
        if (!any(varied, na.rm = TRUE) && anyNA(varied)) "unchanged_known_pairs" else
        if (!any(varied, na.rm = TRUE)) "unchanged_scenario" else
        if (!n) "no_common_support" else if (!any(varied[common])) "unchanged_on_common_domain" else
          if (all(a == 0 & b == 0)) "zero_model_response" else "changed",
      mean_only = mean_or_na(a), mean_retained = mean_or_na(b),
      mean_abs_only = mean_or_na(abs(a)), mean_abs_retained = mean_or_na(abs(b)),
      mean_abs_context_gap = mean_or_na(abs(b - a)),
      context_reversal_fraction = mean_or_na(direction == 2L),
      one_background_zero_fraction = mean_or_na(direction == 3L),
      all_models_agree_only = agreement("effect_agreement_"),
      all_models_agree_retained = agreement("retained_agreement_"),
      all_models_agree_changed_only = agreement("effect_agreement_", TRUE),
      all_models_agree_changed_retained = agreement("retained_agreement_", TRUE))
  })
  summary <- do.call(rbind, summaries)
  summary$rank <- NA_integer_
  eligible <- summary$status == "changed" & is.finite(summary$mean_abs_only)
  summary$rank[eligible] <- as.integer(rank(-summary$mean_abs_only[eligible], ties.method = "min"))
  summary <- summary[order(summary$rank, na.last = TRUE), , drop = FALSE]
  row.names(summary) <- NULL
  winner <- function(x) {
    out <- rep(NA_integer_, nrow(x))
    if (n) {
      z <- abs(x[common, , drop = FALSE]); biggest <- apply(z, 1L, max)
      ties <- rowSums(z == biggest) > 1L
      id <- max.col(z, ties.method = "first")
      id[ties] <- -1L; id[biggest == 0] <- 0L
      out[common] <- id
    }
    out
  }
  first <- winner(only); last <- winner(retained)
  same <- rep(NA_integer_, nrow(data))
  resolved <- !is.na(first) & !is.na(last) & first > 0L & last > 0L
  same[resolved] <- as.integer(first[resolved] == last[resolved])
  reversals <- rowSums(sign(only) * sign(retained) < 0)
  reversals[!common] <- NA_integer_
  list(summary = summary,
    locations = data.frame(common_support = as.integer(common),
      largest_only = first, largest_retained = last, same_largest = same, context_reversals = reversals),
    drivers = data.frame(id = seq_along(drivers), driver = drivers),
    population = data.frame(n_input = nrow(data), n_finite = sum(finite), n_common = n,
      common_fraction = n / nrow(data)),
    interpretation = paste("Shared range-supported saved locations; rankings concern the supplied scenario changes.",
      "Changed-location agreement excludes predictors unchanged at those saved locations; unqualified agreement includes all common rows.",
      "Unchanged-scenario status refers to supplied locations, not the entire raster. Background dependence and model sign agreement are descriptive, not causal identification or confidence.",
      "Additive-link GAM and linear/quadratic Maxnet can preserve within-model direction by construction; background direction agreement is not refitting stability. Inspect spatial training-fit sensitivity separately.",
      "Largest-response IDs: -1 exact tie, 0 no response, NA outside common support."))
}
