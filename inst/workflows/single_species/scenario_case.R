# CHELSA current versus ensemble-mean future climate; other predictors static.
case_pool_metadata <- function(cfg, vars) {
  pool <- nsdm_pool_layers(cfg$nsdm_pool_csv)
  hit <- match(vars, pool$layer)
  if (anyNA(hit)) stop("Prepared predictors absent from pool: ", paste(vars[is.na(hit)], collapse = ", "))
  pool[hit, , drop = FALSE]
}
case_scenarios <- function(cfg, selected, current, out_dir) {
  if (!is.null(cfg$layer_manifest)) {
    table <- case_inventory_read_future(cfg)
    table$family <- "environment"
    table$climate_model <- table$ssp <- table$period <- NA_character_
    table$climate_year <- table$baseline_period <- NA_character_
    table$source <- "declared_replacement"
    table$used_by_model <- table$layer %in% selected
    path <- file.path(out_dir, "scenario_table.csv")
    utils::write.csv(table, path, row.names = FALSE)
    future <- nsdm_build_scenario_stacks(current, selected, path)
    report <- cfg$report_scenario %||% utils::tail(names(future), 1L)
    if (length(report) != 1L || !report %in% names(future))
      stop("report_scenario must name a scenario in the layer manifest.")
    return(list(future = future, groups = list(environment = selected[selected %in% table$layer]),
      report = report, table = table))
  }
  meta <- case_pool_metadata(cfg, selected)
  groups <- list(climate = selected[meta$future_policy == "climate"])
  mapping <- meta[meta$future_policy == "climate", , drop = FALSE]
  if (!nrow(mapping)) {
    message("No climate predictor retained: report climate-insensitive fitted predictions; no climate variable is forced into the model.")
    pool <- nsdm_pool_layers(cfg$nsdm_pool_csv)
    mapping <- pool[pool$future_policy == "climate", , drop = FALSE]
  }
  if (any(!meta$future_policy %in% c("climate", "static")))
    stop("Every nonclimate predictor must have a declared static future policy.")
  future <- case_inventory_read_future(cfg)
  rows <- list()
  for (ssp in cfg$scenario_ssps) for (period in cfg$scenario_periods) {
    scenario <- paste("climate", "ensmean", ssp, period, sep = "_")
    for (i in seq_len(nrow(mapping))) {
      m <- mapping[i, ]
      hit <- future$construct_id == m$construct_id & future$ssp == ssp &
        future$period == period & future$product == "chelsa21-ensmean"
      matched <- future[which(hit %in% TRUE), , drop = FALSE]
      if (nrow(matched) != 1L) stop("Expected one CHELSA ensemble layer: ", m$layer, " / ", scenario)
      rows[[length(rows) + 1L]] <- data.frame(scenario = scenario, family = "climate",
        climate_model = "ensmean", ssp = ssp, period = period, baseline_period = "1981_2010",
        climate_year = matched$year, layer = m$layer, path = matched$path, source = "future_climate", used_by_model = m$layer %in% selected)
    }
  }
  table <- do.call(rbind, rows)
  path <- file.path(out_dir, "scenario_table.csv")
  utils::write.csv(table, path, row.names = FALSE)
  utils::write.csv(data.frame(layer = selected, policy = meta$future_policy,
    current_path = meta$path, baseline_period = "1981_2010",
    future_assumption = ifelse(meta$future_policy == "climate", "CHELSA ensemble-mean climate", "held at observed current value; future ecological changes in this predictor are unmodelled")),
    file.path(out_dir, "projection_assumptions.csv"), row.names = FALSE)
  utils::write.csv(data.frame(
    members = "GFDL-ESM4; IPSL-CM6A-LR; MPI-ESM1-2-HR; MRI-ESM2-0; UKESM1-0-LL",
    interpretation = "Prediction at ensemble-mean climate is not the mean of GCM predictions.",
    missingness = "Delivered ensemble uses available-member means; per-cell member counts are not provided.",
    uncertainty = "Algorithm disagreement excludes between-GCM uncertainty; no GCM interval is estimated."),
    file.path(out_dir, "climate_ensemble.csv"), row.names = FALSE)
  stacks <- nsdm_build_scenario_stacks(current, selected, path)
  report <- paste("climate", "ensmean", cfg$scenario_report_ssp, cfg$scenario_report_period, sep = "_")
  if (!report %in% names(stacks)) stop("Report scenario was not requested: ", report)
  list(future = stacks, groups = groups, report = report, table = table)
}

# Actual report-scenario values at the untouched hold-out locations. Prepare
# ALL candidates so fold-specific selections never inherit present climate.
case_response_validation <- function(cfg, split, meta) {
  drivers <- meta$layer[meta$future_policy == "climate"]
  future <- split$test[, split$env_vars, drop = FALSE]
  inventory <- case_inventory_read_future(cfg)
  paths <- vapply(drivers, function(v) {
    m <- meta[meta$layer == v, ]
    hit <- which(inventory$construct_id == m$construct_id &
      inventory$ssp == cfg$scenario_report_ssp & inventory$period == cfg$scenario_report_period &
      inventory$product == "chelsa21-ensmean")
    if (length(hit) != 1L) stop("Expected one report-scenario layer for ", v)
    inventory$path[hit]
  }, character(1))
  if (length(paths)) {
    r <- terra::rast(paths); names(r) <- drivers
    future[drivers] <- terra::extract(r, as.matrix(split$test[, c("lon", "lat")]))
  }
  list(current = split$test[, split$env_vars, drop = FALSE], future = future,
    drivers = drivers, scenario = paste("climate_ensmean", cfg$scenario_report_ssp,
      cfg$scenario_report_period, sep = "_"), support_probs = cfg$support_probs)
}
