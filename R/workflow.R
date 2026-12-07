.cast_workflow_run_id <- function(manifest = TRUE) {
  parts <- strsplit(as.character(utils::packageVersion("castSDM")), ".", fixed = TRUE)[[1L]]
  # Patch releases resume the same user workspace; artifact keys check inputs.
  parts <- utils::head(parts, 2L)
  paste0("cast", paste(parts, collapse = ""), if (isTRUE(manifest)) "_scenario" else "_workflow")
}

# One selection contract for script entry points and Shiny. Configuration
# survives R restarts; a stale session override must not switch the data set.
.cast_workflow_selection <- function(path, allow_unconfigured = FALSE) {
  file <- file.path(path, "workflow_settings.rds")
  settings <- if (file.exists(file)) tryCatch(readRDS(file), error = function(e)
    cli::cli_abort("Cannot read workflow settings {.path {file}}: {conditionMessage(e)}")) else NULL
  valid <- function(x) is.character(x) && length(x) == 1L && !is.na(x) &&
    grepl("^[A-Za-z][A-Za-z0-9_-]*$", x)
  if (!is.null(settings) && (!is.list(settings) || !valid(settings$species)))
    cli::cli_abort("The saved workflow settings need one explicit species identifier. Configure the workspace with cast_workflow().")
  override <- trimws(Sys.getenv("CAST_SPECIES", ""))
  if (nzchar(override) && !valid(override)) cli::cli_abort("Invalid CAST_SPECIES identifier.")
  if (!is.null(settings) && nzchar(override) && !identical(override, settings$species))
    cli::cli_abort("CAST_SPECIES ({override}) conflicts with the saved species ({settings$species}). Unset CAST_SPECIES or reconfigure this workspace with cast_workflow(); no other species will be run.")
  species <- settings$species
  if (is.null(species) && !allow_unconfigured)
    cli::cli_abort("No species is configured. Use cast_workflow(path, data_dir, occurrence_file, species, run = FALSE) or the Shiny setup form.")
  list(species = species, settings = settings,
    source = if (!is.null(settings)) "saved project settings" else "unconfigured")
}

#' Initialise, Check or Run an Environmental Scenario Workflow
#'
#' Creates a workspace from the installed, versioned workflow. Checks the real
#' input inventory without fitting; execution is opt-in. Current nonclimate
#' predictors remain fixed in all future projections.
#' @param path Writable workflow workspace, separate from the environmental library.
#' @param data_dir Directory used to resolve relative raster paths. For the
#'   original bundled case it is the root of that case's environmental library.
#' @param occurrence_file Real occurrence CSV/PSV file supported by the data adapter.
#' @param species Explicit taxon identifier. Required; no species is inferred
#'   from a filename or a previous case. Input format and domain are separate
#'   settings and are never inferred from the taxon name.
#' @param settings Named list: `domain` (`"custom_mask"`), `domain_mask` (path
#'   to a single-layer aligned study-domain raster; positive cells are active),
#'   `input_type` (`"coordinates"` or `"gbif"`), `models`, `cv_k`, `block_method`
#'   (`"auto"`, `"blockcv"`, or `"grid"`), `block_size`, `holdout_block_size`,
#'   `background_points`, `thin_km`, `predictor_min_coverage`, `vif_threshold`,
#'   `predictor_missing`, `resources`, `predictor_file`, `target_group_file`,
#'   `projection_cores`, `validation_target` (`"within_domain"` or
#'   `"spatial_transfer"`), `layer_manifest` (CSV with `layer`, `path`,
#'   `scenario`, and optional `role`), `report_scenario`, `occurrence_crs`,
#'   `select_method`, `cor_threshold`, `select_preference`, and `basemap`
#'   (`"world"`, `"china"`, or `"none"`).
#' @param run Execute preparation, fitting, projections and figures after checks.
#'   Default `FALSE` only indexes and checks physical inputs.
#' @param design_only Prepare the real cohort and check geographic separation,
#'   sample counts and marginal candidate coverage before fitting. The design
#'   report is saved separately and contains no projections.
#' @return Workspace, entry, case/design directory and checked settings, invisibly.
#' @details Workflows use an explicit `layer_manifest` CSV and `domain_mask`
#'   raster; predictions use only observed occurrence/background locations and
#'   supplied raster layers. Source inputs are read only.
#' @export
cast_workflow <- function(path, data_dir, occurrence_file, species = NULL,
                          settings = list(), run = FALSE, design_only = FALSE) {
  if (!is.logical(design_only) || length(design_only) != 1L || is.na(design_only) ||
      (design_only && isTRUE(run))) cli::cli_abort("Set design_only = TRUE or run = TRUE for one run mode.")
  if (!is.character(species) || length(species) != 1L || is.na(species) || !grepl("^[A-Za-z][A-Za-z0-9_-]*$", species))
    cli::cli_abort("Use a taxon identifier with letters, digits, underscores or hyphens.")
  for (p in c("terra", "data.table", "sf", "blockCV", "FNN",
              if (!design_only) c("ranger", "maxnet", "mgcv", "iml", "pROC", "ggplot2", "patchwork", "scales", "ragg")))
    check_suggested(p, "for the environmental scenario workflow")
  paths <- list(path = path, data_dir = data_dir, occurrence_file = occurrence_file)
  if (any(!vapply(paths, function(x) is.character(x) && length(x) == 1L &&
      !is.na(x) && nzchar(trimws(x)), logical(1)))) cli::cli_abort("Supply workspace, data and occurrence paths.")
  path <- normalizePath(path, winslash = "/", mustWork = FALSE)
  data_dir <- normalizePath(data_dir, winslash = "/", mustWork = TRUE)
  occurrence_file <- normalizePath(occurrence_file, winslash = "/", mustWork = TRUE)
  allowed <- c("domain", "domain_mask", "validation_target", "predictor_file", "target_group_file", "projection_cores",
    "layer_manifest", "report_scenario", "occurrence_crs", "select_method", "cor_threshold", "select_preference", "basemap",
    "input_type", "models", "cv_k", "block_method",
    "block_size", "holdout_block_size", "background_points", "thin_km", "predictor_min_coverage", "vif_threshold", "predictor_missing", "resources")
  if (!is.list(settings) || (length(settings) && (is.null(names(settings)) ||
      any(!names(settings) %in% allowed) || anyDuplicated(names(settings)))))
    cli::cli_abort("Unknown or duplicated workflow settings.")
  manifest <- !is.null(settings$layer_manifest)
  if (!manifest) cli::cli_abort("Supply settings$layer_manifest (CSV with layer, path, scenario).")
  defaults <- list(domain = "custom_mask", validation_target = "spatial_transfer",
    input_type = "coordinates", models = c("rf", "maxent", "gam"),
    select_method = "collinear_bic", cor_threshold = 0.7, basemap = "world",
    cv_k = 5L, thin_km = 0, predictor_min_coverage = .95, vif_threshold = 5, predictor_missing = "complete_cases", resources = list(cores = 4L, workers = 1L, memory_mb = 4096))
  settings <- utils::modifyList(defaults, settings)
  for (n in c("domain", "input_type", "block_method", "validation_target")) {
    if (n == "block_method" && is.null(settings[[n]])) next
    choices <- switch(n, domain = "custom_mask",
      input_type = c("gbif", "coordinates"),
      block_method = c("auto", "blockcv", "grid"), validation_target = c("within_domain", "spatial_transfer"))
    if (length(settings[[n]]) != 1L || !settings[[n]] %in% choices) cli::cli_abort("Invalid workflow {.val {n}} setting.")
  }
  for (n in c("predictor_file", "target_group_file", "layer_manifest")) {
    file <- settings[[n]]
    if (is.null(file)) next
    if (!is.character(file) || length(file) != 1L || is.na(file) ||
        !file.exists(file) || dir.exists(file)) cli::cli_abort("{.val {n}} must be an existing input file.")
    settings[[n]] <- normalizePath(file, winslash = "/", mustWork = TRUE)
  }
  .cast_check_coords_crs(settings$occurrence_crs)
  if (!is.character(settings$domain_mask) || length(settings$domain_mask) != 1L ||
      is.na(settings$domain_mask) || !file.exists(settings$domain_mask))
    cli::cli_abort("custom_mask requires an existing domain_mask raster.")
  settings$domain_mask <- normalizePath(settings$domain_mask, winslash = "/", mustWork = TRUE)
  mask <- terra::rast(settings$domain_mask)
  if (terra::nlyr(mask) != 1L)
    cli::cli_abort("domain_mask must be a single-layer aligned raster.")
  # Reuse package validation rather than maintain a second numerical contract.
  cast_protocol(models = settings$models, cv_k = settings$cv_k, select_method = settings$select_method %||% "collinear_bic",
    select_cor_threshold = settings$cor_threshold %||% 0.7,
    select_preference = settings$select_preference,
    block_method = settings$block_method %||% "auto", block_size = settings$block_size,
    holdout_block_size = settings$holdout_block_size,
    num_threads = settings$resources$cores, select_vif_threshold = settings$vif_threshold)
  if (length(settings$predictor_missing) != 1L || is.na(settings$predictor_missing) || !settings$predictor_missing %in% c("drop_predictors", "complete_cases")) cli::cli_abort("Invalid predictor_missing policy.")
  if (!is.null(settings$background_points)) settings$background_points <- .cast_check_scalar(settings$background_points, "background_points", lower = 1, integer = TRUE)
  settings$thin_km <- .cast_check_scalar(settings$thin_km, "thin_km", lower = 0)
  settings$predictor_min_coverage <- .cast_check_scalar(settings$predictor_min_coverage, "predictor_min_coverage", lower = 0, upper = 1, min_inclusive = FALSE)
  .cast_resources(settings$resources)
  if (!is.null(settings$projection_cores)) {
    settings$projection_cores <- .cast_check_scalar(settings$projection_cores, "projection_cores",
      lower = settings$resources$workers %||% 1L, integer = TRUE)
  }
  settings <- c(list(species = species, data_dir = data_dir, occurrence_file = occurrence_file), settings)
  template <- system.file("workflows", "single_species", package = "castSDM", mustWork = TRUE)
  scripts <- list.files(template, full.names = TRUE)
  scripts <- scripts[!file.info(scripts)$isdir]
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  lock <- .cast_lock(file.path(path, ".workflow.lock"))
  on.exit(filelock::unlock(lock), add = TRUE)
  existing <- file.path(path, basename(scripts)); found <- file.exists(existing)
  if (any(found) && !identical(unname(tools::md5sum(existing[found])), unname(tools::md5sum(scripts[found]))))
    cli::cli_abort("Workspace helper scripts differ from this package. Use a new workspace or update its scripts from the installed workflow; keep settings and outputs.")
  if (any(!file.copy(scripts[!found], path))) cli::cli_abort("Cannot initialise the workflow workspace.")
  settings_file <- file.path(path, "workflow_settings.rds")
  previous <- if (file.exists(settings_file)) readRDS(settings_file) else NULL
  saved <- FALSE
  on.exit(if (!saved) {
    if (is.null(previous)) unlink(settings_file) else .cast_atomic_rds(previous, settings_file)
  }, add = TRUE, after = FALSE)
  .cast_atomic_rds(settings, settings_file)
  variables <- c("CAST_EXAMPLE_ROOT", "CAST_DATA_ROOT", "CAST_SPECIES", "CAST_RUN_ID",
    "CAST_OUTPUT_ROOT", "CAST_DRY_RUN", "CAST_DESIGN_ONLY")
  old <- Sys.getenv(variables, unset = NA_character_)
  on.exit({ Sys.unsetenv(variables); present <- !is.na(old)
    if (any(present)) do.call(Sys.setenv, as.list(stats::setNames(old[present], variables[present]))) }, add = TRUE)
  run_id <- Sys.getenv("CAST_RUN_ID", .cast_workflow_run_id(manifest))
  Sys.setenv(CAST_EXAMPLE_ROOT = path, CAST_DATA_ROOT = data_dir, CAST_SPECIES = species,
    CAST_RUN_ID = run_id, CAST_OUTPUT_ROOT = file.path(path, "output"),
    CAST_DRY_RUN = if (isTRUE(run) || design_only) "0" else "1",
    CAST_DESIGN_ONLY = if (design_only) "1" else "0")
  entry <- file.path(path, "00_RUN_ALL.R")
  if (isTRUE(run)) {
    Sys.setenv(CAST_DRY_RUN = "1")
    source(entry, local = new.env(parent = globalenv()), encoding = "UTF-8", keep.source = FALSE)
    saved <- TRUE
    Sys.setenv(CAST_DRY_RUN = "0")
  }
  value <- source(entry, local = new.env(parent = globalenv()), encoding = "UTF-8", keep.source = FALSE)$value
  saved <- TRUE
  invisible(list(path = path, entry = entry, case_dir = file.path(path, "output", run_id, species),
    design_dir = if (design_only) value, checked = TRUE, run = isTRUE(run), settings = settings))
}
