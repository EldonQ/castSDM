# Manifest-based counterfactual scenario resolution.
case_pool_metadata <- function(cfg, vars) {
  pool <- nsdm_pool_layers(cfg$nsdm_pool_csv)
  hit <- match(vars, pool$layer)
  if (anyNA(hit)) stop("Prepared predictors absent from pool: ", paste(vars[is.na(hit)], collapse = ", "))
  pool[hit, , drop = FALSE]
}

case_scenarios <- function(cfg, selected, current, out_dir) {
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
  if (length(report) != 1L || !report %in% names(future)) {
    stop("report_scenario must name a scenario in the layer manifest.")
  }
  list(future = future, groups = list(environment = selected[selected %in% table$layer]),
       report = report, table = table)
}

case_response_validation <- function(cfg, split, meta) {
  future <- split$test[, split$env_vars, drop = FALSE]
  table <- case_inventory_read_future(cfg)
  report <- cfg$report_scenario %||% utils::tail(unique(table$scenario), 1L)
  rows <- table[table$scenario == report & table$layer %in% split$env_vars, , drop = FALSE]
  if (nrow(rows)) {
    r <- terra::rast(rows$path)
    names(r) <- rows$layer
    future[rows$layer] <- terra::extract(r, as.matrix(split$test[, c("lon", "lat")]))
  }
  list(current = split$test[, split$env_vars, drop = FALSE], future = future,
       drivers = rows$layer, scenario = report, support_probs = cfg$support_probs)
}
