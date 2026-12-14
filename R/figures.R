.cast_figure_pdf_backend <- function(prefer = getOption("castSDM.figure_pdf_device", "auto")) {
  if (identical(prefer, "pdf")) return("pdf")
  if (identical(prefer, "cairo")) return("cairo")
  if (!isTRUE(capabilities("cairo"))) return("pdf")
  path <- tempfile(fileext = ".pdf")
  device <- grDevices::dev.cur()
  on.exit({
    if (grDevices::dev.cur() != device) grDevices::dev.off()
    unlink(path)
  }, add = TRUE)
  ready <- tryCatch(suppressWarnings({
    grDevices::cairo_pdf(path, family = "Arial")
    grid::grid.text("castSDM", gp = grid::gpar(fontfamily = "Arial"))
    grDevices::dev.off()
    TRUE
  }), error = function(e) FALSE)
  if (ready) "cairo" else "pdf"
}

# Construct the layout once on the first export device. Reusing the grob
# avoids rebuilding every large raster panel for the matching PDF.
.cast_figure_export <- function(plot, path, width_mm, height_mm, dpi, grob = NULL) {
  if (endsWith(path, ".png")) {
    ragg::agg_png(path, width = width_mm, height = height_mm, units = "mm",
      res = dpi, background = "white")
  } else if (endsWith(path, ".pdf")) {
    if (identical(getOption("castSDM.figure_pdf_device", "cairo"), "pdf")) {
      grDevices::pdf(path, width = width_mm/25.4, height = height_mm/25.4,
        family = "Helvetica", bg = "white", useDingbats = FALSE)
    } else {
      grDevices::cairo_pdf(path, width = width_mm/25.4, height = height_mm/25.4,
        family = "Arial", bg = "white")
    }
  } else if (endsWith(path, ".svg")) {
    svglite::svglite(path, width = width_mm/25.4, height = height_mm/25.4,
      bg = "white", system_fonts = list(sans = "Arial"))
  } else {
    ragg::agg_tiff(path, width = width_mm, height = height_mm, units = "mm",
      res = dpi, compression = "lzw", background = "white")
  }
  device <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(device), add = TRUE)
  if (is.null(grob)) grob <- if (inherits(plot, "patchwork"))
    patchwork::patchworkGrob(plot) else ggplot2::ggplotGrob(plot)
  grid::grid.newpage()
  grid::grid.draw(grob)
  grob
}

#' Export Saved-Result Figures
#'
#' Restores the numbered validation, habitat, driver, support, factorial,
#' response, performance, range, novelty and future-scenario figures, plus
#' selection, threshold, weight, AOA and all available contrast/driver atlases.
#' Uses the package cartography, including China outlines and South China Sea
#' inset when `basemap = "china"`. Numerical diagnostic products are cached
#' separately from PNG/PDF rendering; fitted models are never refitted.
#' Scenario-changing response curves are shown in the main panels. The complete
#' fitted predictor set is retained in bounded-height `R_` response atlas pages.
#' Unchanged installed-package exports are reused after checking their data,
#' code, rendering settings and file hashes. Missing or damaged exports are
#' regenerated individually.
#'
#' @param object A `cast_result` from [cast_run()].
#' @param comparison A `cast_comparison` from [cast_compare()].
#' @param output_dir Figure directory. Defaults to a sibling `figures` directory
#'   beside the training output, or a temporary directory for in-memory runs.
#' @param scenario Reporting scenario. Defaults to the last requested future.
#' @param current,future Optional raw predictor rasters for native-grid MESS
#'   and driver maps. `future` may be a single raster or named scenario list.
#'   Omitted static predictors inherit `current`.
#' @param attribution Optional saved `cast_attribution` for the reporting
#'   scenario, avoiding repeat driver predictions. It must use the same frozen
#'   models/weights and extrapolation policy.
#' @param basemap `"world"`, `"china"` or `"none"`.
#' @param include `"core"` (default) exports four validation, scenario and
#'   environmental-response figures. `"all"`, exact figure names, or numbered prefixes
#'   such as `c("01", "02", "07")`. All available raster layers and all
#'   requested futures are included when complete supplementary atlases are requested.
#' Presets `basic`, `maps`, `responses`, `drivers`, and `novelty` compute only
#' required products. Complete atlases and fixed profiles require an explicit request.
#' @param render_only Require an existing matching numerical figure-data
#'   bundle. No fitting, diagnostic prediction or response calculation occurs.
#' @param prepare_only Prepare verified numerical products and source tables
#'   without exporting figures. Follow with `render_only = TRUE` to separate
#'   environmental response computation from visual rendering.
#' @param response_method Published ALE (default, iml) or the original PDP.
#' @param response_grid Response-curve grid size, default `50`. Partial
#'   dependence and ALE use all supplied reference rows. Core responses cover
#'   scenario-changing fitted predictors; complete atlases cover every fitted predictor.
#' @param display_resolution WGS84 display grid resolution in degrees, default
#'   `0.02`. Original scientific rasters and native-grid range counts are
#'   unchanged. Display rasters use overlapping valid-cell averages, categorical modes,
#'   explicit outside/inside/mixed support and maximum novelty flags. Supported
#'   responses are masked before aggregation; native rasters are unchanged.
#' @param explanation Optional `cast_explanation` from [cast_explain()].
#'   When supplied, registers `05a_explain_distribution` and
#'   `05b_explain_summary` in the core collection.
#' @param explanation_raster Optional `cast_explanation_raster` from
#'   [cast_explain_raster()]. When supplied, registers `05c_explain_maps`.
#' @param width_mm,dpi Export width and PNG resolution, defaults `183` and
#'   `600`; matching PDF exports retain vector boundaries/text and embed dense
#'   gridded data as rasters. Display colour clipping is reported on maps.
#'   Cairo/Arial is preferred; systems without a working Cairo text device use
#'   standard PDF/Helvetica. The selected backend/font is recorded.
#' @param resources Resource budget for diagnostic prediction; see [cast_compare()].
#' @param verbose Print diagnostic and figure progress.
#' @param formats Export formats. Defaults to `c("png", "pdf")` to preserve the
#'   established collection. Optional `"svg"` (requires `svglite`) and `"tiff"`
#'   reuse the same layout; no duplicate diagnostic calculations are needed.
#' @return A `cast_figures` list with `status`, `requested`, `tables`, `data_file`, output
#'   directory and the full figure inventory. Missing inputs are reported as
#'   `unavailable` with a reason; export failures abort after recording status.
#' @details
#' The first complete export may compute expensive driver/PDP products from
#' frozen fits. Subsequent complete exports reuse verified products. Use
#' `render_only = TRUE` for theme/format changes. Native-grid classifications
#' use the declared threshold before reprojection. Marginal support, MESS and
#' AOA remain distinct; paired model SD/sign agreement are not confidence.
#' Hold-out reliability refers to sampled presence/background responses.
#' @examples
#' # cast_figures(run, comparison, "results/figures", basemap = "china",
#' #   current = current_stack, future = future_stack)
#' # cast_figures(run, comparison, "results/figures", render_only = TRUE)
#' @export
cast_figures <- function(object, comparison, output_dir = NULL,
    scenario = utils::tail(names(comparison$results), 1L), current = NULL,
    future = NULL, attribution = NULL, basemap = c("world", "china", "none"),
    include = "core", render_only = FALSE, response_grid = 50L,
    display_resolution = .02, width_mm = 183, dpi = 600,
    resources = list(), verbose = TRUE, formats = c("png", "pdf"),
    response_method = c("ale", "pdp"), prepare_only = FALSE,
    explanation = NULL, explanation_raster = NULL) {
  if (!is.environment(getOption("castSDM.fit_identity_cache"))) {
    identity_options <- options(castSDM.fit_identity_cache = new.env(parent = emptyenv()))
    on.exit(options(identity_options), add = TRUE)
  }
  response_method <- match.arg(response_method)
  if (!is.logical(prepare_only) || length(prepare_only) != 1L || is.na(prepare_only) ||
      (prepare_only && isTRUE(render_only)))
    cli::cli_abort("prepare_only must be TRUE or FALSE and cannot be combined with render_only.")

  basemap <- match.arg(basemap)
  validated <- .cast_validate_figure_inputs(
    object = object, comparison = comparison, scenario = scenario,
    include = include, formats = formats, current = current, future = future,
    attribution = attribution, explanation = explanation,
    explanation_raster = explanation_raster, width_mm = width_mm, dpi = dpi,
    response_grid = response_grid, display_resolution = display_resolution
  )
  products <- validated$products
  formats <- validated$formats
  width_mm <- validated$width_mm
  dpi <- validated$dpi
  response_grid <- validated$response_grid
  display_resolution <- validated$display_resolution
  if (is.null(output_dir)) output_dir <- if (!is.null(object$output_dir))
    file.path(dirname(object$output_dir), "figures") else tempfile("cast-figures-")
  if (is.null(getOption("castSDM.figure_map_cache"))) {
    old_cache <- options(castSDM.figure_map_cache = new.env(parent = emptyenv()))
    on.exit(options(old_cache), add = TRUE)
  }
  if (is.null(getOption("castSDM.figure_display_cache"))) {
    old_display <- options(castSDM.figure_display_cache = new.env(parent = emptyenv()))
    on.exit(options(old_display), add = TRUE)
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)
  lock <- .cast_lock(file.path(output_dir, ".figures.lock"))
  on.exit(filelock::unlock(lock), add = TRUE)
  pdf_device <- if ("pdf" %in% formats) .cast_figure_pdf_backend() else "cairo"
  font_family <- if (pdf_device == "pdf") "Helvetica" else "Arial"
  old_options <- options(castSDM.font_family = font_family, castSDM.figure_width_mm = width_mm,
    castSDM.figure_pdf_device = pdf_device)
  on.exit(options(old_options), add = TRUE)
  data_dir <- file.path(output_dir, ".data")
  response_request <- .cast_figure_response_request(include, comparison,
    (object$fit_full %||% object$fit)$env_vars, response_method)
  if (!length(response_request$variables)) products <- setdiff(products, "responses")
  timing_path <- file.path(output_dir, "phase_timings.csv")
  earlier_times <- if (file.exists(timing_path))
    tryCatch(utils::read.csv(timing_path), error = function(e) NULL)
  phase_start <- Sys.time(); phase_clock <- proc.time()[["elapsed"]]
  data <- .cast_figure_data(object, comparison, scenario, data_dir,
    current, future, attribution, render_only, response_grid,
    display_resolution, resources, verbose, products = products, response_method = response_method,
    response_variables = response_request$variables, response_types = response_request$types,
    display_request = .cast_figure_display_request(include))
  data$explanation <- explanation
  data$explanation_raster <- explanation_raster
  phase_times <- data.frame(phase = "numerical_products",
    started = format(phase_start, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    elapsed_s = proc.time()[["elapsed"]]-phase_clock, status = "completed")
  utils::write.csv(rbind(earlier_times, phase_times), timing_path, row.names = FALSE)
  phase_start <- Sys.time(); phase_clock <- proc.time()[["elapsed"]]
  registry <- .cast_figure_registry(data, basemap)
  if (!is.character(include) || !length(include) || anyNA(include))
    cli::cli_abort("include must be 'all', figure names or numbered prefixes.")
  selected <- .cast_figure_choose(include, names(registry))
  if (!length(selected)) cli::cli_abort("No requested figure names match the inventory.")
  table_dir <- file.path(output_dir, "source_data")
  dir.create(table_dir, showWarnings = FALSE)
  tables <- list(screening = data$screen$scores, selection_frequency = data$cv$selection_freq,
    spatial_fold_metrics = data$cv$fold_metrics, spatial_fold_coordinates = data$folds,
    holdout_metrics = data$diagnostics$holdout, oof_score_views = data$diagnostics$score_views_oof,
    metric_definitions = data$diagnostics$metric_definitions, diagnostic_notes = data$diagnostics$notes,
    roc_pr_curves = data$curves, reliability = data$reliability,
    response_curves = as.data.frame(data$responses$ale %||% data$responses$pdp),
    fixed_profiles = as.data.frame(data$responses$fixed),
    factorial_summary = comparison$summary, factorial_binary = comparison$binary,
    scenario_by_model = comparison$model_summary,
    factorial_binary_supported = comparison$binary_supported,
    common_support_summary = comparison$summary_common_support,
    common_support_binary = comparison$binary_common_support,
    model_agreement = comparison$agreement, threshold_sensitivity = data$thresholds,
    environmental_driver = data$attribution$summary,
    environmental_driver_common = data$attribution$common_summary,
    environmental_driver_by_model = data$attribution$model_summary,
    response_consistency = data$attribution$consistency,
    response_spatial_sensitivity = data$diagnostics$response_spatial_sensitivity,
    response_refit_locations = data$diagnostics$response_refit_locations,
    display_coverage = data$display_coverage,
    support_scope = comparison$support_scope,
    gam_concurvity = data$diagnostics$gam_concurvity,
    explanation_summary = if (!is.null(data$explanation)) data$explanation$summary else NULL,
    model_weights = data.frame(model = names(comparison$weights), weight = as.numeric(comparison$weights)),
    figure_provenance = data.frame(key = c("training_software_version", "figure_software_version",
      "report_scenario", "native_binary_threshold", "display_resolution_degrees", "display_resampling",
      "response_grid_size", "response_reference_rows", "full_training_reference_rows", "response_method"),
      value = c(data$training_version, data$source_version, scenario,
        comparison$threshold %||% NA_real_, display_resolution,
        "native support masks before aggregation; continuous area-weighted average; categorical mode; outside/inside/mixed support; novelty maximum; native scientific rasters unchanged",
        response_grid, data$response_reference_n, data$response_reference_n, response_method)),
    unavailable_products = data$notes %||% data.frame(product = character(), reason = character()))
  if (identical(comparison$design, "paired")) {
    names(tables)[match(c("factorial_summary", "factorial_binary", "factorial_binary_supported"), names(tables))] <-
      c("scenario_summary", "range_change", "range_change_supported")
  }
  table_rows <- list()
  for (name in names(tables)) if (is.data.frame(tables[[name]]) && ncol(tables[[name]]) > 0L) {
    path <- file.path(table_dir, paste0(name, ".csv"))
    utils::write.csv(tables[[name]], path, row.names = FALSE)
    table_rows[[name]] <- data.frame(path = file.path("source_data", basename(path)),
      rows = nrow(tables[[name]]), columns = ncol(tables[[name]]), md5 = unname(tools::md5sum(path)))
  }
  if (prepare_only) {
    if (verbose) cli::cli_inform("Environmental response products and source tables ready; no figure export requested.")
    return(invisible(structure(list(prepared_only = TRUE, requested = selected,
      status = data.frame(figure = selected, path = "",
        status = vapply(selected, function(name) if (registry[[name]]$available)
          "prepared" else "unavailable", character(1)),
        reason = vapply(selected, function(name) if (registry[[name]]$available)
          "" else registry[[name]]$reason, character(1))),
      tables = if (length(table_rows)) do.call(rbind, table_rows) else data.frame(),
      data_file = file.path(data_dir, "figure_data.rds"),
      output_dir = output_dir), class = "cast_figures")))
  }
  manifest_path <- file.path(output_dir, "figure_manifest.rds")
  previous_manifest <- if (file.exists(manifest_path))
    tryCatch(readRDS(manifest_path), error = function(e) NULL) else NULL
  data_md5 <- unname(tools::md5sum(file.path(data_dir, "figure_data.rds")))
  code_file <- file.path(getNamespaceInfo(asNamespace("castSDM"), "path"), "R", "castSDM.rdb")
  # Installed code is immutable for a run. Development namespaces always draw.
  render_seed <- .cast_digest(list(data$analysis_key, basemap, width_mm, dpi, font_family, pdf_device, as.character(getRversion()),
    as.character(utils::packageVersion("castSDM")),
    if (file.exists(code_file)) unname(tools::md5sum(code_file)),
    vapply(c("ggplot2", "patchwork", "sf", "terra", "ragg", "svglite"), function(p)
      if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else "missing", character(1))))
  previous_status <- previous_manifest$status
  status <- list()
  for (name in selected) {
    spec <- registry[[name]]
    paths <- file.path(output_dir, paste0(name, ".", formats))
    if (!spec$available) {
      status[[name]] <- data.frame(figure = name, path = basename(paths), status = "unavailable",
        reason = spec$reason, warnings = "", width_mm = width_mm, height_mm = spec$height_mm,
        cache_hit = FALSE, render_key = "", md5 = NA_character_)
      if (verbose) cli::cli_inform("{name}: unavailable ({spec$reason})")
      next
    }
    keys <- vapply(paths, function(path) .cast_digest(list(render_seed, name, spec$height_mm,
      tools::file_ext(path), if (name == "03_environmental_driver" || grepl("^[DE]_", name)) .cast_digest(data$attribution),
      if (name %in% c("05a_explain_distribution", "05b_explain_summary")) .cast_digest(data$explanation$summary),
      if (name == "05c_explain_maps") .cast_digest(data$explanation_raster$summary),
      if (name == "09_extrapolation_mess") unname(tools::md5sum(data$mess_display)))), character(1))
    reusable <- rep(FALSE, length(paths))
    previous_rows <- rep(NA_integer_, length(paths))
    if (file.exists(code_file) && is.data.frame(previous_status) &&
        all(c("render_key", "md5") %in% names(previous_status))) {
      previous_rows <- match(basename(paths), previous_status$path)
      for (i in which(!is.na(previous_rows) & file.exists(paths))) {
        old <- previous_status[previous_rows[i], ]
        reusable[i] <- identical(old$status, "written_not_visually_checked") &&
          identical(old$render_key, unname(keys[i])) &&
          identical(old$md5, unname(tools::md5sum(paths[i])))
      }
    }
    if (all(reusable)) {
      rows <- previous_status[previous_rows, , drop = FALSE]; rows$cache_hit <- TRUE
      status[[name]] <- rows
      if (verbose) cli::cli_inform("{name}: verified {length(paths)} figure exports.")
      next
    }
    if (verbose) cli::cli_inform("Rendering {name} ({width_mm} mm; {dpi} dpi; {paste(toupper(formats), collapse = ' + ')}).")
    plot <- tryCatch(spec$build(), error = identity)
    if (inherits(plot, "error")) {
      status[[name]] <- data.frame(figure = name, path = basename(paths), status = "failed",
        reason = conditionMessage(plot), warnings = "", width_mm = width_mm, height_mm = spec$height_mm,
        cache_hit = FALSE, render_key = "", md5 = NA_character_)
      next
    }
    grob <- NULL
    export_rows <- vector("list", length(paths))
    for (i in seq_along(paths)) {
      if (reusable[i]) {
        export_rows[[i]] <- previous_status[previous_rows[i], , drop = FALSE]
        export_rows[[i]]$cache_hit <- TRUE
        next
      }
      notes <- character()
      outcome <- tryCatch(withCallingHandlers({
        grob <- .cast_figure_export(plot, paths[i], width_mm, spec$height_mm, dpi, grob)
        if (!file.exists(paths[i]) || file.info(paths[i])$size == 0) stop("Empty figure export.")
        NULL
      }, warning = function(w) { notes <<- c(notes, conditionMessage(w)); invokeRestart("muffleWarning") }),
      error = identity)
      export_rows[[i]] <- data.frame(figure = name, path = basename(paths[i]),
        status = if (inherits(outcome, "error")) "failed" else "written_not_visually_checked",
        reason = if (inherits(outcome, "error")) conditionMessage(outcome) else "",
        warnings = paste(unique(notes), collapse = "; "), width_mm = width_mm, height_mm = spec$height_mm,
        cache_hit = FALSE, render_key = unname(keys[i]),
        md5 = if (!inherits(outcome, "error")) unname(tools::md5sum(paths[i])) else NA_character_)
    }
    status[[name]] <- do.call(rbind, export_rows)
    rm(plot, grob); invisible(gc(FALSE))
  }
  status <- do.call(rbind, status); rownames(status) <- NULL
  # A subset re-render must not erase the export record for the other figures.
  # Restrict retained rows to the same numerical bundle and current inventory.
  if (identical(previous_manifest$analysis_key, data$analysis_key) &&
      is.data.frame(previous_manifest$status) &&
      identical(names(previous_manifest$status), names(status))) {
    retained <- previous_manifest$status[!previous_manifest$status$path %in% status$path &
      previous_manifest$status$figure %in% names(registry), , drop = FALSE]
    missing <- retained$status == "written_not_visually_checked" &
      !file.exists(file.path(output_dir, retained$path))
    retained$status[missing] <- "missing"
    retained$reason[missing] <- "Previously exported file is missing; include this figure in a re-render."
    status <- rbind(retained, status)
    status <- status[order(match(status$figure, names(registry)), status$path), , drop = FALSE]
    rownames(status) <- NULL
  }
  table_manifest <- if (length(table_rows)) do.call(rbind, table_rows) else data.frame()
  if (identical(previous_manifest$analysis_key, data$analysis_key) &&
      is.data.frame(previous_manifest$tables) && nrow(previous_manifest$tables)) {
    retained <- previous_manifest$tables[!previous_manifest$tables$path %in% table_manifest$path, , drop = FALSE]
    table_manifest <- rbind(retained, table_manifest)
  }
  utils::write.csv(status, file.path(output_dir, "figure_status.csv"), row.names = FALSE)
  utils::write.csv(table_manifest, file.path(output_dir, "table_manifest.csv"), row.names = FALSE)
  inventory <- do.call(rbind, lapply(names(registry), function(name) data.frame(
    figure = name, available = registry[[name]]$available, reason = if (registry[[name]]$available) "" else registry[[name]]$reason)))
  utils::write.csv(inventory, file.path(output_dir, "figure_inventory.csv"), row.names = FALSE)
  result <- structure(list(status = status, requested = selected, tables = table_manifest, inventory = inventory,
    output_dir = output_dir, data_file = file.path(data_dir, "figure_data.rds"),
    data_md5 = data_md5, analysis_key = data$analysis_key,
    scenario = scenario, basemap = basemap, dpi = dpi, width_mm = width_mm, formats = formats,
    font_family = font_family, pdf_device = pdf_device,
    display_resolution = display_resolution, render_only = render_only, response_method = response_method,
    interpretation = "Frozen-model diagnostics; source scientific rasters are unchanged.",
    visual_QA = "not performed automatically"), class = "cast_figures")
  .cast_atomic_rds(result, manifest_path)
  phase_times <- rbind(phase_times, data.frame(phase = "figure_exports",
    started = format(phase_start, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    elapsed_s = proc.time()[["elapsed"]]-phase_clock,
    status = if (any(status$status == "failed")) "failed" else "completed"))
  utils::write.csv(rbind(earlier_times, phase_times), timing_path, row.names = FALSE)
  if (any(status$status == "failed")) {
    failed <- status[status$status == "failed", ]
    details <- unique(paste0(failed$path, ": ", failed$reason))
    cli::cli_abort(c("Figure exports failed: {paste(utils::head(details, 3L), collapse = '; ')}",
      i = "Inspect figure_status.csv for all reasons; other successful exports are retained."))
  }
  if (verbose) cli::cli_inform("Figure collection: {sum(status$status == 'written_not_visually_checked')} exports ready ({sum(status$cache_hit & status$figure %in% selected)} requested exports reused); {sum(status$status == 'unavailable')} unavailable outputs documented.")
  result
}

#' @export
print.cast_figures <- function(x, ...) {
  cli::cli_h1("castSDM figure collection")
  cli::cli_inform("{length(unique(x$status$figure))} figure sets; {sum(x$status$status == 'written_not_visually_checked')} files written; {sum(x$status$status == 'unavailable')} unavailable outputs recorded.")
  cli::cli_inform("Figures, source tables and export status: {.path {x$output_dir}}")
  invisible(x)
}

.cast_validate_figure_inputs <- function(object, comparison, scenario, include, formats,
                                         current, future, attribution, explanation,
                                         explanation_raster, width_mm, dpi,
                                         response_grid, display_resolution) {
  products <- .cast_figure_products(include)
  if (!inherits(object, "cast_result") || !inherits(comparison, "cast_comparison"))
    cli::cli_abort("Supply a cast_result and its cast_comparison.")
  if (!is.character(scenario) || length(scenario) != 1L || !scenario %in% names(comparison$results))
    cli::cli_abort("scenario must name a saved comparison scenario.")
  for (pkg in c("ggplot2", "patchwork", "sf", "terra", "scales", "ragg"))
    check_suggested(pkg, "for the complete figure collection")
  if (!is.character(formats) || !length(formats) || anyNA(formats) ||
      any(!formats %in% c("png", "pdf", "svg", "tiff")))
    cli::cli_abort("formats must contain png, pdf, svg or tiff.")
  formats <- unique(formats)
  if ("svg" %in% formats) check_suggested("svglite", "for editable SVG figures")
  width_mm <- .cast_check_scalar(width_mm, "width_mm", lower = 40)
  dpi <- .cast_check_scalar(dpi, "dpi", lower = 72, integer = TRUE)
  response_grid <- .cast_check_scalar(response_grid, "response_grid", lower = 2, integer = TRUE)
  display_resolution <- .cast_check_scalar(display_resolution, "display_resolution", lower = .0001)
  if (!is.null(current) && !inherits(current, "SpatRaster") && !is.character(current))
    cli::cli_abort("current must be a raw predictor SpatRaster or raster file path(s).")
  if (is.list(future) && !inherits(future, "SpatRaster")) {
    if (!scenario %in% names(future)) cli::cli_abort("The future list must contain the reporting scenario.")
    value <- future[[scenario]]
  } else value <- future
  if (!is.null(value) && !inherits(value, "SpatRaster") && !is.character(value))
    cli::cli_abort("future must contain raw predictor SpatRaster objects or raster file path(s).")
  if (!is.null(attribution) && (!inherits(attribution, "cast_attribution") ||
      !identical(attribution$weights, comparison$weights)))
    cli::cli_abort("attribution must be a cast_attribution with the comparison's frozen model weights.")
  if (!is.null(explanation) && !inherits(explanation, "cast_explanation"))
    cli::cli_abort("explanation must be a cast_explanation object from cast_explain().")
  if (!is.null(explanation_raster) && !inherits(explanation_raster, "cast_explanation_raster"))
    cli::cli_abort("explanation_raster must be a cast_explanation_raster object from cast_explain_raster().")
  requested_drivers <- include[grepl("^[DE]_", include)]
  known_drivers <- as.vector(outer(c("D_", "E_"), attribution$drivers %||% unlist(comparison$groups, use.names = FALSE), paste0))
  if (length(setdiff(requested_drivers, known_drivers)))
    cli::cli_abort("Unknown driver figure: {.val {setdiff(requested_drivers, known_drivers)}}. Choose a fitted scenario driver or include = 'drivers'.")
  list(
    products = products, formats = formats, width_mm = width_mm, dpi = dpi,
    response_grid = response_grid, display_resolution = display_resolution
  )
}
