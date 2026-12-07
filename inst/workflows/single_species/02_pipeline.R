# AI-assisted maintenance (2026-11-07); scope and verification: inst/AI_ASSISTANCE.md.
# One package pipeline, followed by one paired scenario comparison.
case_training_year <- function(preparation, split) {
  qc <- data.table::fread(file.path(preparation, "occurrence_qc.csv"), data.table = FALSE)
  if (!all(c("x_albers", "y_albers", "sampling_year_verified", "used_in_model") %in% names(qc))) return(NULL)
  qc <- qc[qc$used_in_model %in% TRUE, , drop = FALSE]
  key <- function(x, y) paste(round(x, 3), round(y, 3), sep = "|")
  pres <- split$train[split$train$presence == 1L, ]
  idx <- match(key(pres$lon, pres$lat), key(qc$x_albers, qc$y_albers))
  year <- suppressWarnings(as.numeric(qc$sampling_year_verified[idx]))
  year <- year[is.finite(year) & year > 0]
  if (!length(year)) return(NULL)
  list(year = stats::median(year), source = "reported_sampling_dates_in_training_presences")
}

case_match_training_layers <- function(data, split, meta, reference_year, mode) {
  if (!is.null(reference_year)) {
    if (!is.numeric(reference_year) || length(reference_year) != 1L || !is.finite(reference_year))
      stop("reference_year must be NULL or one finite numeric year.")
    reference_year <- as.numeric(reference_year)
  }
  keep <- rep(TRUE, nrow(meta)); rule <- rep("no_single_year_in_inventory", nrow(meta))
  if (!is.null(reference_year) && mode %in% c("npts", "nts")) {
    for (id in unique(meta$construct_id)) {
      ix <- which(meta$construct_id == id & is.finite(meta$year))
      if (!length(ix)) next
      years <- meta$year[ix]
      earlier <- years[years <= reference_year]
      if (mode == "npts" && !length(earlier)) {
        keep[ix] <- FALSE
        rule[ix] <- "no_past_slice_available"
        next
      }
      chosen <- if (mode == "npts") max(earlier) else years[which.min(abs(years-reference_year))]
      keep[ix[years != chosen]] <- FALSE
      rule[ix] <- ifelse(years != chosen, "other_time_slice", mode)
    }
  } else rule[is.finite(meta$year)] <- "no_reference_year_or_matching_disabled"
  matching <- data.frame(layer = meta$layer, construct = meta$construct_id,
    source_year = meta$year, reference_year = rep(reference_year %||% NA_real_, nrow(meta)),
    retained = keep, rule = rule, stringsAsFactors = FALSE)
  before <- nrow(meta); meta <- meta[keep, , drop = FALSE]
  message("Temporal layers: ", before, " -> ", nrow(meta), "; method=", mode,
    "; reference year=", reference_year %||% "unavailable", ".")
  vars <- meta$layer; cols <- c("lon", "lat", "presence", vars)
  split$train <- split$train[, cols, drop = FALSE]
  split$test <- split$test[, cols, drop = FALSE]; split$env_vars <- vars
  list(data = data[, cols, drop = FALSE], split = split, meta = meta, matching = matching)
}

case_predictor_trace <- function(pool, qualified, matching, screen) {
  fields <- c("layer", "group", "product", "construct_id", "scale", "stat", "year", "role")
  trace <- pool[, intersect(fields, names(pool)), drop = FALSE]
  at <- match(trace$layer, qualified$layer)
  time <- match(trace$layer, matching$layer)
  model <- match(trace$layer, screen$scores$variable)
  trace$domain_coverage <- qualified$coverage[at]
  trace$presence_coverage <- qualified$presence_coverage[at]
  trace$selected <- trace$layer %in% screen$selected
  constructs <- pool$construct_id[trace$layer %in% matching$layer[matching$retained]]
  trace$construct_variants <- as.integer(table(constructs)[trace$construct_id])
  score_fields <- intersect(c("initial_vif", "final_vif", "univariate_bic", "conditional_bic"), names(screen$scores))
  trace[score_fields] <- screen$scores[model, score_fields, drop = FALSE]
  trace$decision <- ifelse(is.na(time), "excluded_from_prepared_predictors", matching$rule[time])
  excluded <- !is.na(at) & !qualified$eligible[at]
  trace$decision[excluded] <- qualified$reason[at[excluded]]
  screened <- !is.na(model)
  trace$decision[screened] <- screen$scores$reason[model[screened]]
  trace
}

case_point_design <- function(split, protocol, out) {
  plan <- tryCatch(castSDM:::.cast_cv_plan(split$train, k = protocol$cv_k,
    block_method = protocol$block_method, block_size = protocol$block_size,
    coords_crs = protocol$coords_crs, buffer = protocol$buffer,
    buffer_unit = protocol$buffer_unit, n_repeat = protocol$n_repeat, seed = protocol$seed),
    error = function(e) {
      writeLines(conditionMessage(e), file.path(out, "cv_design_error.txt"))
      stop(e)
    })
  utils::write.csv(plan$balance, file.path(out, "cv_fold_design.csv"), row.names = FALSE)
  castSDM:::.cast_cv_check_plan(plan)
  baseline <- castSDM:::.cast_spatial_baseline(split, protocol$coords_crs)
  if (!is.null(baseline)) {
    utils::write.csv(baseline, file.path(out, "spatial_baseline.csv"), row.names = FALSE)
    message("Preflight hold-out AUC using only distance to the nearest training presence: ",
      formatC(baseline$auc, format = "f", digits = 4L), ".")
  }
  xy <- c("lon", "lat")
  crs <- if (!is.null(protocol$coords_crs)) sf::st_crs(protocol$coords_crs)
  metric <- isTRUE(crs$units_gdal %in% c("metre", "meter"))
  if (!metric) message("Distance columns are unavailable without a projected metre CRS.")
  # Keep the recorded presences separate from sampled background labels.
  assess <- function(train, test, stage, replicate, fold) {
    nearest <- if (metric)
      FNN::get.knnx(as.matrix(train[, xy]), as.matrix(test[, xy]), k = 1)$nn.dist[, 1L]/1000 else
      rep(NA_real_, nrow(test))
    bounds <- castSDM:::.cast_support_bounds(train[, split$env_vars, drop = FALSE], c(0, 1))
    inside <- castSDM:::.cast_attribution_inside(test, bounds)
    do.call(rbind, lapply(c(0L, 1L), function(label) {
      i <- test$presence == label
      data.frame(stage = stage, replicate = replicate, fold = fold,
        response = label, n_training = sum(train$presence == label), n_test = sum(i),
        nearest_training_record_median_km = if (any(i)) stats::median(nearest[i]) else NA_real_,
        n_test_within_marginal_candidate_ranges = sum(inside & i),
        n_candidates = length(bounds))
    }))
  }
  challenge <- list(assess(split$train, split$test, "outer_holdout", NA_integer_, NA_integer_))
  locations <- vector("list", length(plan$folds))
  for (ri in seq_along(plan$folds)) {
    ids <- plan$folds[[ri]]
    for (i in seq_len(protocol$cv_k)) challenge[[length(challenge)+1L]] <- assess(
      split$train[plan$train_indices[[ri]][[i]], , drop = FALSE],
      split$train[ids == i, , drop = FALSE], "inner_cv", ri, i)
    locations[[ri]] <- rbind(
      data.frame(split$train[, xy], presence = split$train$presence, split = "training",
        row = split$train_index, replicate = ri, fold = as.integer(ids)),
      data.frame(split$test[, xy], presence = split$test$presence, split = "holdout",
        row = split$test_index, replicate = ri, fold = NA_integer_))
  }
  utils::write.csv(do.call(rbind, challenge), file.path(out, "validation_design.csv"), row.names = FALSE)
  utils::write.csv(do.call(rbind, locations), file.path(out, "validation_locations.csv"), row.names = FALSE)
  invisible(plan$balance)
}

run_species <- function(cfg, design_only = FALSE) {
  manifest <- !is.null(cfg$layer_manifest)
  run_id <- Sys.getenv("CAST_RUN_ID", castSDM:::.cast_workflow_run_id(manifest))
  if (!grepl("^[A-Za-z0-9_-]+$", run_id)) stop("CAST_RUN_ID must contain only letters, digits, _ and -.")
  scientific_cfg <- cfg[setdiff(names(cfg), c("runtime", "resources", "projection_cores", "example_root",
    "output_root", "cache_root", "preparation_root", "diagnostic_thresholds",
    "figure_response_method", "figure_response_grid", "figure_display_resolution"))]
  scientific_cfg$protocol$num_threads <- NULL
  case_start <- Sys.time()
  input_clock <- proc.time()[["elapsed"]]
  current_pool <- wf_load_current_stack(cfg, verbose = TRUE)
  prep_inputs <- case_preparation_inputs(cfg, current_pool)
  workflow_files <- file.path(cfg$example_root, c("01_config.R", "02_pipeline.R",
    "data_adapter.R", "inventory.R", "prepare_data.R", "scenario_case.R"))
  claim <- list(schema = "cast_case_claim/5", config = scientific_cfg,
    preparation = prep_inputs,
    sources = stats::setNames(unname(tools::md5sum(workflow_files)), basename(workflow_files)))
  if (!design_only) {
    future <- case_inventory_read_future(cfg)
    future_files <- if (manifest) future$path else future$path[future$product == "chelsa21-ensmean" &
      future$ssp %in% cfg$scenario_ssps & future$period %in% cfg$scenario_periods]
    claim$future <- case_file_manifest(future_files)
    claim$future_inventory <- tools::md5sum(cfg$future_layers_csv)
  }
  claim$key <- digest::digest(claim, algo = "sha256")
  out <- if (design_only) file.path(cfg$output_root, ".design", cfg$species_name, substr(claim$key, 1L, 16L)) else
    file.path(cfg$output_root, run_id, cfg$species_name)
  lock <- castSDM:::.cast_lock(file.path(out, ".case.lock"))
  on.exit(filelock::unlock(lock), add = TRUE)
  claim_file <- file.path(out, "run_claim.rds")
  previous <- if (file.exists(claim_file)) readRDS(claim_file) else NULL
  if ((!is.null(previous) && !identical(previous$key, claim$key)) ||
      (is.null(previous) && file.exists(file.path(out, "case.rds"))))
    stop("The declared analysis or input files changed. Choose a new CAST_RUN_ID. Prior results are preserved at ", out)
  if (is.null(previous)) castSDM:::.cast_atomic_rds(claim, claim_file)
  # A failed rerun must never leave a previous completion marker.
  completion <- file.path(out, if (design_only) "design_complete.rds" else "completion.rds")
  if (file.exists(completion)) unlink(completion)
  timings <- list()
  record_time <- function(stage, start, seconds, status) {
    timings[[length(timings)+1L]] <<- data.frame(stage = stage,
      started = format(start, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
      elapsed_s = seconds, status = status)
    utils::write.csv(do.call(rbind, timings), file.path(out, "workflow_timings.csv"), row.names = FALSE)
  }
  timed <- function(stage, expr) {
    start <- Sys.time(); clock <- proc.time()[["elapsed"]]; status <- "failed_or_interrupted"
    on.exit({
      seconds <- proc.time()[["elapsed"]]-clock
      try(record_time(stage, start, seconds, status), silent = TRUE)
      message("Workflow stage ", stage, ": ", round(seconds, 1), " s; ", status, ".")
    }, add = TRUE)
    value <- force(expr); status <- "completed"; value
  }
  input_elapsed <- proc.time()[["elapsed"]] - input_clock
  record_time("input_identity", case_start, input_elapsed, "completed")
  message("Exact input identity verified in ", round(input_elapsed, 1), " s.")
  on.exit(try(record_time("workflow_wall", case_start,
    proc.time()[["elapsed"]]-input_clock, if (file.exists(completion)) "completed" else "incomplete"),
    silent = TRUE), add = TRUE, after = FALSE)
  message("Record-year interpretation: ", cfg$occurrence_year_semantics,
    "; spatial validation remains conditional on the declared preprocessing domain.")
  preparation <- timed("preparation", prepare_species(cfg, current_pool, prep_inputs))
  qc <- data.table::fread(file.path(preparation, "occurrence_qc.csv"), data.table = FALSE)
  used <- qc$used_in_model %in% TRUE
  taxon_names <- if ("species" %in% names(qc)) qc$species else rep(cfg$species_name, nrow(qc))
  excluded_taxa <- as.data.frame(table(taxon = taxon_names[!used], reason = qc$qc_reason[!used]))
  utils::write.csv(excluded_taxa[excluded_taxa$Freq > 0, ], file.path(out, "excluded_records_by_taxon.csv"), row.names = FALSE)
  years <- suppressWarnings(as.numeric(qc$year[qc$used_in_model %in% TRUE]))
  periods <- cut(years, c(-Inf, 1949, 1979, 1999, 2009, 2019, Inf),
    labels = c("before_1950", "1950_1979", "1980_1999", "2000_2009", "2010_2019", "2020_onward"))
  year_counts <- as.data.frame(table(periods, useNA = "always"))
  names(year_counts) <- c("record_period", "n_model_presences")
  utils::write.csv(year_counts, file.path(out, "occurrence_years.csv"), row.names = FALSE)
  utils::write.csv(data.frame(taxon = cfg$species_name, taxon_level = cfg$taxon_level,
    year_semantics = cfg$occurrence_year_semantics,
    declared_first_year = (cfg$occurrence_year_range %||% c(NA_real_, NA_real_))[1L],
    declared_last_year = (cfg$occurrence_year_range %||% c(NA_real_, NA_real_))[2L],
    preprocessing_scope = cfg$preprocessing_scope,
    domain = cfg$domain_mode, validation_target = cfg$validation_target,
    background = prep_inputs$background_mode,
    candidate_pool = if (is.null(cfg$predictor_file)) "eligible_inventory" else cfg$predictor_file,
    n_taxon_names = length(unique(taxon_names[used])),
    source_metadata_available = "sampling_year_verified" %in% names(qc),
    interpretation = "Pooled historical records; spatial hold-out is not external or temporal validation."),
    file.path(out, "case_design.csv"), row.names = FALSE)
  if (!is.null(cfg$predictor_file) && file.exists(cfg$predictor_file))
    file.copy(cfg$predictor_file, file.path(out, "predictor_pool_config.csv"), overwrite = TRUE)
  data <- data.table::fread(file.path(preparation,
    paste0(cfg$species_name, "_model_data.csv")), data.table = FALSE)
  p <- cfg$protocol
  split <- timed("spatial_split", castSDM::cast_prepare(data, train_fraction = p$train_fraction,
    n_blocks = p$holdout_blocks, block_method = p$block_method, seed = p$seed,
    coords_crs = p$coords_crs, block_size = p$holdout_block_size %||% p$block_size))
  if (is.data.frame(split$fold_design$class_balance))
    utils::write.csv(split$fold_design$class_balance, file.path(out,"split_class_balance.csv"), row.names=FALSE)
  meta <- case_pool_metadata(cfg, split$env_vars)
  temporal_reference <- case_training_year(preparation, split)
  year <- temporal_reference$year
  if (is.null(year)) message("Usable training sampling years unavailable: temporal matching skipped.") else
    message("Temporal reference source: ", temporal_reference$source, ". A reference year is not record-wise environmental matching.")
  matched <- timed("temporal_matching", case_match_training_layers(data, split, meta, year, cfg$select_temporal_match))
  utils::write.csv(matched$matching, file.path(out, "temporal_layer_matching.csv"), row.names = FALSE)
  prepared_meta <- meta
  meta <- matched$meta
  utils::write.csv(data.frame(reference_year = year %||% NA_real_,
    source = if (is.null(year)) "unavailable" else temporal_reference$source,
    method = cfg$select_temporal_match), file.path(out, "temporal_matching.csv"), row.names = FALSE)
  utils::write.csv(meta, file.path(out, "training_pool.csv"), row.names = FALSE)
  if (design_only) {
    balance <- timed("validation_design", case_point_design(matched$split, p, out))
    castSDM:::.cast_atomic_rds(list(key = claim$key, preparation = preparation,
      balance = balance), completion)
    message("Validation design ready: ", out, ". No models fitted or scenarios projected.")
    return(invisible(out))
  }
  if (is.null(p$select_preference) && isTRUE(cfg$prioritize_scenario_predictors)) {
    dyn_pref <- if (manifest) {
      intersect(unique(future$layer), meta$layer)
    } else if ("future_policy" %in% names(meta)) {
      meta$layer[meta$future_policy != "static"]
    } else character()
    if (length(dyn_pref)) {
      p$select_preference <- dyn_pref
      message("Scenario-prioritized collinear screening: prioritizing ", length(dyn_pref),
        " dynamic scenario predictors ahead of correlated static proxies ",
        "(set prioritize_scenario_predictors = FALSE for agnostic screening).")
    }
  }
  result <- timed("training_validation", castSDM::cast_run(matched$data, prepared = matched$split, protocol = p,
    select_var_id = stats::setNames(meta$construct_id, meta$layer),
    select_category = stats::setNames(meta$group, meta$layer),
    select_roles = stats::setNames(meta$role, meta$layer),
    response_data = if (!manifest) case_response_validation(cfg, matched$split, meta),
    cache_dir = cfg$cache_root, output_dir = file.path(out, "training"),
    report_meta = list(taxon = cfg$species_name,
      purpose = if (manifest) "Paired predictions from declared environmental layers" else
        "CHELSA ensemble-mean climate projections; nonclimate predictors held current")))
  selected <- result$screen$selected
  # Preserve the meaning of repeated library layers without inventing an
  # ecological ranking or silently choosing a depth/scale for the user.
  qualified <- utils::read.csv(file.path(preparation, "predictor_qualification.csv"))
  semantics <- case_predictor_trace(attr(current_pool, "nsdm_layers"), qualified,
    matched$matching, result$screen)
  utils::write.csv(semantics, file.path(out, "predictor_semantics.csv"), row.names = FALSE)
  groups <- sort(unique(prepared_meta$group))
  pool_summary <- data.frame(group = groups,
    prepared = vapply(groups, function(g) sum(prepared_meta$group == g), integer(1)),
    temporally_retained = vapply(groups, function(g) sum(meta$group == g), integer(1)),
    selected = vapply(groups, function(g) sum(meta$group == g & meta$layer %in% selected), integer(1)))
  utils::write.csv(pool_summary, file.path(out, "predictor_pool_summary.csv"), row.names = FALSE)
  message("Retained predictor categories: ", paste(paste0(pool_summary$group, "=", pool_summary$selected), collapse = ", "),
    " (method=", p$select_method, ").")
  message("Predictor context: ", sum(semantics$selected & semantics$construct_variants > 1L, na.rm = TRUE),
    " retained layers share a construct with another candidate. See predictor_semantics.csv for the coverage, decision and VIF of every loaded layer.")
  excluded <- qc[qc$qc_reason == "missing_environment", , drop = FALSE]
  if (nrow(excluded) && "missing_predictors" %in% names(excluded)) {
    excluded$missing_final_predictors <- vapply(strsplit(excluded$missing_predictors, ";", fixed = TRUE),
      function(z) paste(intersect(z, selected), collapse = ";"), character(1))
    excluded$complete_on_final_predictors <- !nzchar(excluded$missing_final_predictors)
    excluded$cohort_policy <- "Excluded before splitting on the declared candidate pool; not reintroduced after hold-out evaluation"
    utils::write.csv(excluded, file.path(out, "excluded_cohort_final_predictors.csv"), row.names = FALSE)
    message("Frozen validation cohort: ", sum(excluded$complete_on_final_predictors),
      " excluded records are complete on final predictors. They are not added after validation; candidate-pool or missingness policy changes require a new declared run.")
  }
  current <- timed("selected_environment", current_pool[[selected]])
  message("Current projection stack: ", terra::nlyr(current), " fitted layers from the verified input stack.")
  scenarios <- timed("scenario_inputs", case_scenarios(cfg, selected, current, out))
  mask <- terra::rast(file.path(preparation, "analysis_domain_mask.tif"))
  projection_resources <- cfg$resources
  projection_resources$cores <- cfg$projection_cores %||% cfg$resources$cores
  comparison <- timed("scenario_comparison", castSDM::cast_compare(result, current, scenarios$future,
    groups = scenarios$groups, mask = mask, support_probs = cfg$support_probs,
    domain = "common", resources = projection_resources,
    output_dir = file.path(out, "comparison"), thresholds = cfg$diagnostic_thresholds))
  footprint <- comparison$summary[, c("scenario", "n_valid", "n_supported", "support_share")]
  domain_summary <- utils::read.csv(file.path(preparation, "analysis_domain_summary.csv"))
  footprint$domain_cells <- domain_summary$domain_cells[1L]
  footprint$national_mask_cells <- domain_summary$national_mask_cells[1L]
  footprint$prediction_share_national <- footprint$n_valid/footprint$national_mask_cells
  footprint$n_inside_domain_without_paired_prediction <- footprint$domain_cells-footprint$n_valid
  footprint$scope <- "Declared analysis domain; continuous maps do not discard values below the binary threshold."
  utils::write.csv(footprint, file.path(out, "spatial_output_qc.csv"), row.names = FALSE)
  diagnostic <- timed("diagnostics", castSDM::cast_diagnose(result, comparison = comparison,
    output_dir = file.path(out, "diagnostics")))
  sensitivity <- diagnostic$response_spatial_sensitivity
  if (is.data.frame(sensitivity) && "n_common" %in% names(sensitivity)) {
    scope <- unique(sensitivity[sensitivity$scenario == scenarios$report & sensitivity$model == "ensemble",
      c("criterion", "n_available", "n_locations", "n_common", "n_common_presence", "n_common_background")])
    for (i in seq_len(nrow(scope))) message("Response evidence (", scope$criterion[i], "): ",
      scope$n_common[i], "/", scope$n_locations[i], " hold-out locations covered in all ",
      scope$n_available[i], " spatial fits (", scope$n_common_presence[i], " presences; ",
      scope$n_common_background[i], " backgrounds). See diagnostics/response_spatial_sensitivity.csv.")
  }
  terms <- diagnostic$gam_concurvity
  if (is.data.frame(terms) && nrow(terms)) {
    terms <- terms[terms$term != "para", ]
    message("GAM response diagnostics: ", nrow(terms), " smooths; ",
      sum(terms$estimate > .9, na.rm = TRUE), " with concurvity estimate > 0.9; ",
      sum(terms$edf < .1, na.rm = TRUE), " with EDF < 0.1. These summaries do not remove predictors or identify causal effects.")
  }
  report_scope <- footprint[footprint$scenario == scenarios$report, ]
  support_label <- if (identical(as.numeric(cfg$support_probs), c(0, 1)))
    "the observed marginal training ranges" else "the declared marginal training-quantile envelope"
  message("Reporting map scope: ", report_scope$n_valid, " paired valid cells; ",
    report_scope$n_supported, " inside ", support_label,
    ". Blank areas are outside the declared analysis domain or lack paired predictions.")
  case <- list(schema = "cast_single_species/1", analysis_key = claim$key, species = cfg$species_name,
    cfg = cfg, report_scenario = scenarios$report, preparation = preparation,
    training = "training/result.rds", comparison = "comparison/comparison.rds",
    script_hashes = cfg$runtime$script_hashes %||%
      tools::md5sum(list.files(cfg$example_root, pattern = "\\.R$", full.names = TRUE)),
    session = utils::capture.output(utils::sessionInfo()))
  dictionary <- file.path(cfg$example_root, "config", "predictor_metadata.csv")
  if (!manifest && file.exists(dictionary))
    file.copy(dictionary, file.path(out, "predictor_metadata.csv"), overwrite = TRUE)
  case_file <- file.path(out, "case.rds")
  castSDM:::.cast_atomic_rds(case, case_file)
  # Export core figures, including focal counterfactual driver map (03) when
  # changing predictors are present and compact.
  figures <- c("01_model_validation", "02_habitat_change",
    if (length(comparison$changing_predictors) >= 1L && length(comparison$changing_predictors) <= 10L)
      "03_environmental_driver",
    "04_support_and_disagreement")
  timed("figure_exports", case_figures(comparison, out, scenarios$report,
    result = result, cfg = cfg, include = figures))
  sensitivity <- summary(comparison, thresholds = cfg$diagnostic_thresholds)
  utils::write.csv(sensitivity, file.path(out, "threshold_sensitivity.csv"), row.names = FALSE)
  castSDM:::.cast_atomic_rds(list(finished_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    package_version = as.character(utils::packageVersion("castSDM")), case = "case.rds",
    analysis_key = claim$key, case_md5 = unname(tools::md5sum(case_file))), completion)
  message("Single-predictor change maps are available in Shiny or through 04_REPLOT.R.")
  message("Outputs: ", out)
  invisible(out)
}
