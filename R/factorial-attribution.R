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

.cast_single_raster <- function(x, arg, reference = NULL) {
  if (is.character(x) && length(x) == 1L && !is.na(x) && file.exists(x)) x <- terra::rast(x)
  if (!inherits(x, "SpatRaster") || terra::nlyr(x) != 1L)
    cli::cli_abort("{.arg {arg}} must be a single-layer SpatRaster or readable raster path.")
  if (!is.null(reference) && !isTRUE(terra::compareGeom(reference, x,
      lyrs = FALSE, stopOnError = FALSE, messages = FALSE)))
    cli::cli_abort("{.arg {arg}} is not aligned with current.")
  x
}

.cast_factorial_surface_sd <- function(x) {
  if (is.null(x)) return(NULL)
  if (any(x < 0, na.rm = TRUE) || any(is.infinite(x)))
    cli::cli_abort("Surface SD inputs must be non-negative finite values or NA.")
  a <- x[, 1L]^2; b <- x[, 2L]^2; c <- x[, 3L]^2; d <- x[, 4L]^2
  z <- cbind(sqrt(a+c), sqrt(a+d), sqrt(a+b), sqrt(a+b+c+d), sqrt(b+d), sqrt(b+c),
    sqrt(a+b+c+d)/2, sqrt(a+b+c+d)/2)
  colnames(z) <- .cast_factorial_names()
  z
}
