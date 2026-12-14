.cast_app_bundle <- function(directory, state, file) {
  check_suggested("zip", "for the downloadable analysis bundle")
  if (!is.list(state$request) || length(state$request$operation) != 1L ||
      !state$request$operation %in% c("view", "response"))
    cli::cli_abort("A completed view or response request is required for export.")
  files <- list.files(directory, full.names = FALSE)
  files <- files[!grepl("\\.lock$|^\\.", files)]
  bundle <- tempfile("cast-view-export-"); dir.create(bundle)
  if (length(files) && any(!file.copy(file.path(directory, files), bundle, recursive = TRUE)))
    cli::cli_abort("Cannot copy analysis artifacts into the export bundle.")
  receipt <- file.path(directory, if (file.exists(file.path(directory,"exploration.rds"))) "exploration.rds" else "view.rds")
  envelope <- tryCatch(readRDS(receipt), error=function(e) NULL)
  result <- if (!is.null(envelope$key)) .cast_cache_read(receipt,envelope$key)
  if (is.null(result)) cli::cli_abort("The completed result failed verification; regenerate it before exporting.")
  copied <- character()
  for (field in c("raster_file","model_raster_file")) {
    source <- result[[field]]
    if (is.null(source) || source %in% copied) next
    if (!file.exists(source) || !identical(unname(tools::md5sum(source)), result$raster_hashes[[field]]))
      cli::cli_abort("The native result changed or is missing; regenerate the view before exporting.")
    if (normalizePath(dirname(source),winslash="/") != normalizePath(directory,winslash="/")) {
      name <- if (field == "raster_file") "native_response.tif" else "native_model_scenario.tif"
      if (!file.copy(source,file.path(bundle,name))) cli::cli_abort("Cannot archive the verified native result.")
    }
    copied <- c(copied,source)
  }
  saveRDS(state, file.path(bundle, "view_state.rds"))
  writeLines(c("# Run from the extracted bundle; original real-case inputs must remain available.",
    "library(castSDM)", "state <- readRDS('view_state.rds')",
    "cast_app(state$request$case_dir, state = state)"), file.path(bundle, "reproduce_view.R"))
  zip::zipr(file, files = list.files(bundle, full.names = TRUE), root = bundle)
  invisible(file)
}

.cast_app_identity <- function() {
  functions <- c(".cast_app_task", "cast_explore", "cast_attribution", "cast_response_groups")
  list(version = as.character(utils::packageVersion("castSDM")),
    path = normalizePath(getNamespaceInfo(asNamespace("castSDM"), "path"), winslash = "/"),
    code = vapply(functions, function(n) .cast_code_identity(get(n, asNamespace("castSDM"))), character(1)))
}

.cast_app_start <- function(request, logfile) {
  worker <- function(request, libraries, expected) {
    .libPaths(libraries)
    ns <- loadNamespace("castSDM")
    actual <- get(".cast_app_identity", ns)()
    if (!identical(actual, expected))
      stop("Background castSDM differs from the calling installation. Reinstall and reopen the app.")
    get(".cast_app_task", ns)(request)
  }
  # No package namespace/source reference may be deserialised before libPaths.
  environment(worker) <- baseenv()
  callr::r_bg(worker, args = list(request = request, libraries = .libPaths(),
    expected = .cast_app_identity()), libpath = .libPaths(),
    stdout = logfile, stderr = "2>&1", supervise = TRUE,
    system_profile = FALSE, user_profile = FALSE)
}

.cast_app_layer <- function(result, layer) {
  source <- if (length(layer) == 1L && grepl("^change_|^sign_conflict_joint$", layer) &&
    !is.null(result$model_raster_file)) result$model_raster_file else result$raster_file
  r <- terra::rast(source)
  name <- layer
  aliases <- c(future = "joint", total_change = "joint_change", support_total = "support", total_sd = "sd_joint_change")
  fallback <- !name %in% names(r) & name %in% names(aliases)
  name[fallback] <- unname(aliases[name[fallback]])
  out <- r[[name]]; names(out) <- layer
  out
}

.cast_app_point <- function(project, result, longitude, latitude, driver) {
  settings <- result$settings
  if (is.null(result$raster_file) && is.null(settings$shifts))
    result$raster_file <- result$model_raster_file
  source_paths <- c(project$pool$path, project$scenarios$path[project$scenarios$scenario == settings$scenario])
  compatible <- identical(project$comparison$prediction_policy, "regular_gam/1")
  if ((any(!file.exists(source_paths)) || !compatible) && !is.null(result$raster_file)) {
    # Native results remain inspectable when historical source inputs are archived.
    basic <- c("current", "future", "total_change", "support_total", "total_sd")
    details <- if (!is.null(settings$focus)) paste0(c("effect_", "retained_", "effect_agreement_",
      "retained_agreement_", "context_direction_", "context_gap_", "support_effect_", "support_retained_"), settings$focus)
    has_details <- length(details) == 8L && all(details %in% names(terra::rast(result$raster_file)))
    raster <- .cast_app_layer(result, c(basic, if (has_details) details))
    xy <- terra::project(matrix(c(longitude, latitude), ncol = 2L), "EPSG:4326", terra::crs(raster))
    native <- terra::extract(raster, xy); values <- native[, basic, drop = FALSE]
    if (!is.finite(values$current)) cli::cli_abort("Click inside the saved analysis domain.")
    values <- cbind(values, .cast_app_model_values(project, settings, xy))
    return(list(values = values, group = NA_integer_, environment = NULL, curve = NULL,
      driver_response = if (has_details) native[, details[1:6], drop = FALSE],
      driver_support = if (has_details) native[, details[7:8], drop = FALSE],
      driver = driver, longitude = longitude, latitude = latitude,
      note = if (compatible) "Native saved values only: environmental sources are unavailable for profiles or new responses." else
        "Native saved values only: this case used an earlier prediction approximation. Rerun the current workflow before computing new profiles or responses."))
  }
  pair <- .cast_explore_pair(project, settings$scenario, settings$variables,
    settings$shifts, settings$context)
  xy <- matrix(c(longitude, latitude), ncol = 2L)
  xy <- terra::project(xy, "EPSG:4326", terra::crs(pair$current))
  inputs <- .cast_paired_extract(pair$current, pair$future, xy)
  before <- inputs$current
  after <- inputs$future
  for (v in names(settings$shifts)) after[[v]] <- after[[v]] + settings$shifts[[v]]
  vars <- project$fit$env_vars
  if (!all(is.finite(unlist(before[vars]))) || !all(is.finite(unlist(after[vars]))))
    cli::cli_abort("\u8be5\u4f4d\u7f6e\u7f3a\u5c11\u5b8c\u6574\u73af\u5883\u503c\uff0c\u8bf7\u5728\u5206\u6790\u57df\u5185\u70b9\u51fb\u3002")
  focus <- settings$focus
  paired <- cast_attribution(project$fit, before, after, drivers = focus %||% character(),
    weights = settings$weights, support_probs = project$comparison$support_probs,
    clamp = settings$clamp %||% FALSE, verbose = FALSE, diagnostics = TRUE)
  values <- paired$data[1L, c("current", "future", "total_change", "support_total", "total_sd")]
  detail_fields <- if (!is.null(focus)) paste0(c("effect_", "retained_", "effect_agreement_",
    "retained_agreement_", "context_direction_", "context_gap_", "support_effect_", "support_retained_"), focus)
  details <- if (length(detail_fields)) paired$data[, detail_fields, drop = FALSE] else NULL
  # Read the native analysis mask/results, not a smoothed display pixel.
  if (!is.null(result$raster_file)) {
    available <- intersect(detail_fields, names(terra::rast(result$raster_file)))
    native <- terra::extract(.cast_app_layer(result, c(names(values), available)), xy)
    values <- native[, names(values), drop = FALSE]
    if (length(available)) details[, available] <- native[, available, drop = FALSE]
    domain <- values$current
  } else domain <- terra::extract(terra::rast(file.path(project$case$preparation, "analysis_domain_mask.tif")), xy)[1L, 1L]
  if (!is.finite(domain) || (is.null(result$raster_file) && domain == 0))
    cli::cli_abort("\u8be5\u4f4d\u7f6e\u4e0d\u5728\u8fd9\u9879\u5206\u6790\u7684\u5171\u540c\u6709\u6548\u57df\u5185\u3002")
  group <- if (!is.null(result$groups) && isTRUE(values$support_total == 1))
    stats::predict(result$groups, before)[1L] else NA_integer_
  reference <- .cast_reference(project$fit, vars)[[driver]]
  grid <- unique(as.numeric(stats::quantile(reference[is.finite(reference)],
    probs = seq(0, 1, length.out = 40L), type = 1L, names = FALSE)))
  profile <- before[rep(1L, length(grid)), , drop = FALSE]
  profile[[driver]] <- grid
  context <- .cast_prediction_context(project$fit, settings$weights,
    profile, profile, settings$clamp %||% FALSE)
  predicted <- context$predict()
  curve <- as.numeric(predicted %*% settings$weights)
  curve[rowSums(!is.finite(predicted)) > 0L] <- NA_real_
  values <- cbind(values, .cast_app_model_values(project, settings, xy))
  list(values = values, group = group,
    driver_response = if (!is.null(details)) details[, seq_len(6L), drop = FALSE],
    driver_support = if (!is.null(details)) details[, 7:8, drop = FALSE],
    environment = data.frame(variable = vars, before = unlist(before[vars], use.names = FALSE),
      after = unlist(after[vars], use.names = FALSE), row.names = NULL),
    curve = data.frame(environment = grid, suitability = curve), driver = driver,
    longitude = longitude, latitude = latitude)
}

.cast_app_server <- function(case_dir, workflow, state = NULL) {
  force(case_dir); force(workflow); force(state)
  function(input, output, session) {
    project <- shiny::reactiveVal(NULL)
    restore_state <- state
    active <- shiny::reactiveVal(NULL)
    active_request <- shiny::reactiveVal(NULL)
    point <- shiny::reactiveVal(NULL)
    status <- shiny::reactiveVal("\u6253\u5f00\u5df2\u5b8c\u6210\u6848\u4f8b\uff0c\u6216\u8fd0\u884c\u5df2\u914d\u7f6e\u7684\u5de5\u4f5c\u6d41\u3002")
    log_text <- shiny::reactiveVal("")
    job_busy <- shiny::reactiveVal(FALSE)
    status_kind <- shiny::reactiveVal("ready")
    job <- NULL; logfile <- NULL; pending <- NULL
    notify_error <- function(e) {
      log_text(paste(log_text(), conditionMessage(e), sep = "\n"))
      while (inherits(e$parent, "condition")) e <- e$parent
      message <- substr(strsplit(conditionMessage(e), "\n", fixed = TRUE)[[1L]][1L], 1L, 180L)
      status(message); status_kind("error")
      shiny::showNotification(message, type = "error", duration = 10)
    }
    start <- function(request) {
      if (!is.null(job)) {
        shiny::showNotification("\u5df2\u6709\u540e\u53f0\u4efb\u52a1\uff0c\u8bf7\u7b49\u5f85\u5b83\u5b8c\u6210\u3002", type = "message")
        return(invisible(FALSE))
      }
      logfile <<- tempfile("cast-app-", fileext = ".log")
      pending <<- request
      job <<- .cast_app_start(request, logfile)
      job_busy(TRUE); status_kind("busy")
      status("\u8ba1\u7b97\u4e2d\u2026")
      invisible(TRUE)
    }
    load_project <- function(view = TRUE, directory = NULL) {
      p <- .cast_explore_project(directory %||% input$case_dir %||% case_dir)
      project(p); active(NULL); point(NULL)
      scenarios <- names(p$comparison$results)
      shiny::updateSelectInput(session, "scenario", choices = stats::setNames(scenarios, .cast_app_scenario_label(scenarios)), selected = p$case$report_scenario)
      groups <- names(p$comparison$groups)[lengths(p$comparison$groups) > 0L]
      choices <- c(stats::setNames(".all", "\u5168\u90e8\u60c5\u666f\u56e0\u5b50"),
        stats::setNames(paste0(".group:", groups), paste0("\u7ec4\uff1a", groups)),
        stats::setNames(p$fit$env_vars, .cast_app_driver_label(p, p$fit$env_vars)))
      shiny::updateSelectInput(session, "variables", choices = choices)
      shiny::updateSelectInput(session, "profile_driver", choices = stats::setNames(p$fit$env_vars, .cast_app_driver_label(p, p$fit$env_vars)))
      files <- list.files(file.path(p$directory, "figures"), pattern = "\\.png$", full.names = FALSE)
      shiny::updateSelectInput(session, "figure", choices = files)
      status(paste("\u5df2\u6253\u5f00", p$case$species, "\uff1b\u8bfb\u53d6\u5df2\u6709\u6a21\u578b\u4e0e\u7ed3\u679c\u3002"))
      if (view) start(list(operation = "view", case_dir = p$directory, scenario = p$case$report_scenario))
      invisible(p)
    }
    session$onFlushed(function() {
      if (file.exists(file.path(case_dir, "case.rds"))) tryCatch(shiny::isolate({
        load_project(view = is.null(restore_state))
        if (!is.null(restore_state)) {
          request <- restore_state$request; request$case_dir <- case_dir
          shiny::updateSelectInput(session, "scenario", selected = request$scenario)
          shiny::updateSelectInput(session, "context", selected = request$context %||% "current")
          vars <- request$variables %||% project()$fit$env_vars
          choice <- if (setequal(vars, project()$fit$env_vars)) ".all" else if (length(vars) == 1L) vars else {
            groups <- project()$comparison$groups
            matched <- names(groups)[vapply(groups, function(x) setequal(x, vars), logical(1))]
            if (!length(matched)) stop("Saved predictor selection no longer matches the case's groups.")
            paste0(".group:", matched[1L])
          }
          shiny::updateSelectInput(session, "variables", selected = choice)
          shiny::updateRadioButtons(session, "mode", selected = if (is.null(request$shifts)) "scenario" else "shift")
          if (!is.null(request$shifts)) shiny::updateNumericInput(session, "shift", value = unname(request$shifts[1L]))
          shiny::updateSelectInput(session, "profile_driver", selected = restore_state$profile_driver)
          shiny::updateCheckboxInput(session, "supported_only", value = isTRUE(restore_state$supported_only))
          if (!is.null(request$grouping)) shiny::updateCheckboxInput(session, "grouping", value = request$grouping)
          if (!is.null(request$maxdepth)) shiny::updateNumericInput(session, "maxdepth", value = request$maxdepth)
          if (!is.null(request$maps)) shiny::updateCheckboxInput(session, "maps", value = request$maps)
          start(request)
        }
      }), error = notify_error)
    }, once = TRUE)
    shiny::observeEvent(input$load_case, {
      if (!is.null(job)) {
        shiny::showNotification("\u8bf7\u7b49\u5f85\u5f53\u524d\u4efb\u52a1\u5b8c\u6210\u540e\u518d\u5207\u6362\u6848\u4f8b\u3002", type = "message")
      } else tryCatch(load_project(), error = notify_error)
    })
    shiny::observeEvent(input$view, {
      shiny::req(project(), input$scenario)
      tryCatch(start(list(operation = "view", case_dir = project()$directory,
        scenario = input$scenario)), error = notify_error)
    })
    shiny::observeEvent(input$cancel_job, {
      if (!is.null(job) && job$is_alive()) job$kill_tree()
      job <<- NULL; pending <<- NULL; job_busy(FALSE); status_kind("ready")
      status("\u5df2\u505c\u6b62\uff0c\u5df2\u6709\u7ed3\u679c\u4fdd\u7559\u3002")
    })
    shiny::observeEvent(input$analyse, {
      shiny::req(project(), input$scenario, input$variables)
      tryCatch({
        p <- project(); choice <- input$variables
        variables <- if (choice == ".all") NULL else if (startsWith(choice, ".group:"))
          p$comparison$groups[[substring(choice, 8L)]] else choice
        shifts <- NULL
        if (identical(input$mode, "shift")) {
          if (!choice %in% p$fit$env_vars) stop("\u5047\u8bbe\u6539\u53d8\u6a21\u5f0f\u8bf7\u9009\u62e9\u4e00\u4e2a\u5177\u4f53\u6307\u6807\u3002")
          if (is.null(input$shift) || !is.finite(input$shift) || input$shift == 0)
            stop("\u8bf7\u8f93\u5165\u6709\u9650\u3001\u975e\u96f6\u7684\u539f\u59cb\u5355\u4f4d\u6539\u53d8\u5e45\u5ea6\u3002")
          shifts <- stats::setNames(input$shift, choice)
        }
        if (is.null(shifts) && !length(unlist(p$comparison$groups, use.names = FALSE)))
          stop("\u6a21\u578b\u6ca1\u6709\u4f7f\u7528\u672c\u7ec4\u60c5\u666f\u4e2d\u53d1\u751f\u53d8\u5316\u7684\u56e0\u5b50\uff0c\u65e0\u6cd5\u8bc4\u4f30\u6c14\u5019\u54cd\u5e94\u3002\u53ef\u9009\u62e9\u4e00\u4e2a\u5165\u6a21\u6307\u6807\uff0c\u663e\u5f0f\u8bbe\u7f6e\u5047\u8bbe\u6539\u53d8\u6765\u67e5\u770b\u6a21\u578b\u654f\u611f\u6027\u3002")
        start(list(operation = "response", case_dir = p$directory, scenario = input$scenario,
          variables = variables, shifts = shifts, context = input$context,
          maxdepth = input$maxdepth, maps = input$maps, grouping = isTRUE(input$grouping),
          resources = list(cores = input$cores, workers = 1L, memory_mb = 2048)))
      }, error = notify_error)
    })
    shiny::observeEvent(input$map_driver, {
      shiny::req(active()$evidence, input$focus_driver)
      s <- active()$settings
      tryCatch(start(list(operation = "response", case_dir = active()$case_dir,
        scenario = s$scenario, variables = s$variables, shifts = s$shifts,
        context = s$context, sample_n = s$sample_n, maxdepth = s$maxdepth,
        maps = TRUE, focus = input$focus_driver, grouping = s$grouping %||% FALSE,
        resources = list(cores = input$cores, workers = 1L, memory_mb = 2048))), error = notify_error)
    })
    shiny::observeEvent(input$driver_pick, {
      shiny::req(active()$evidence, input$driver_pick %in% active()$settings$variables)
      shiny::updateSelectInput(session, "focus_driver", selected = input$driver_pick)
    })
    setup_result <- shiny::reactiveVal(NULL)
    setup_request <- function(run) {
      optional_path <- function(value) if (nzchar(trimws(value %||% ""))) trimws(value)
      manifest <- optional_path(input$setup_manifest)
      if (is.null(manifest)) cli::cli_abort("Supply a layer manifest CSV.")
      list(operation = "setup", path = input$setup_path, data_dir = dirname(manifest),
        occurrence_file = input$setup_occurrence, species = input$setup_species,
        design_only = FALSE,
        settings = list(domain = "custom_mask", layer_manifest = manifest,
          domain_mask = input$setup_domain_mask, occurrence_crs = optional_path(input$setup_occurrence_crs),
          input_type = input$setup_input,
          validation_target = input$setup_validation_target,
          predictor_file = optional_path(input$setup_predictor_file),
          target_group_file = optional_path(input$setup_target_group),
          projection_cores = if (is.finite(input$setup_projection_cores %||% NA_real_)) input$setup_projection_cores else NULL,
          models = input$setup_models, cv_k = input$setup_cv, select_method = input$setup_select %||% "vif",
          block_method = input$setup_block_method,
          block_size = if (identical(input$setup_block_method, "blockcv") && is.finite(input$setup_block_size %||% NA_real_)) input$setup_block_size else NULL,
          holdout_block_size = if (identical(input$setup_block_method, "blockcv") && is.finite(input$setup_holdout_block_size %||% NA_real_)) input$setup_holdout_block_size else NULL,
          thin_km = input$setup_thin %||% 0, predictor_min_coverage = input$setup_coverage %||% .95,
          background_points = if (is.finite(input$setup_background %||% NA_real_)) input$setup_background else NULL,
          vif_threshold = input$setup_vif %||% formals(cast_protocol)$select_vif_threshold,
          predictor_missing = input$setup_missing %||% "complete_cases",
          resources = list(cores = input$setup_cores, workers = input$setup_workers, memory_mb = input$setup_memory)), run = run)
    }
    shiny::observeEvent(input$check_inputs, {
      setup_result(NULL)
      tryCatch(start(setup_request(FALSE)), error = notify_error)
    })
    shiny::observeEvent(input$start_analysis, {
      setup_result(NULL)
      tryCatch({
        if (isTRUE(start(setup_request(TRUE)))) {
          # A cancelled/failed rerun must not expose a stale in-memory case
          # while its result files are being replaced by the workflow.
          project(NULL); active(NULL); point(NULL); active_request(NULL)
        }
      }, error = notify_error)
    })
    output$setup_summary <- shiny::renderUI({
      x <- setup_result(); if (is.null(x)) return(NULL)
      if (isTRUE(x$run)) return(shiny::tags$p(class = "cast-setup-receipt", "Analysis completed.", shiny::tags$br(), x$case_dir))
      if (is.null(x$design_dir)) return(shiny::tags$p(class = "cast-setup-receipt", "Input checks passed.", shiny::tags$br(), x$path))
      balance <- utils::read.csv(file.path(x$design_dir, "cv_fold_design.csv"))
      shiny::tags$p(class = "cast-setup-receipt",
        sprintf("\u7a7a\u95f4\u9884\u68c0\u5b8c\u6210\uff0c%d/%d \u6298\u53ef\u8ba1\u7b97\u533a\u5206\u5ea6\uff0c\u6700\u5c11\u8bad\u7ec3\u51fa\u73b0\u70b9\u4e3a %d\u3002",
          sum(balance$discrimination_defined), nrow(balance), min(balance$train_presence)),
        shiny::tags$br(), x$design_dir)
    })
    shiny::observe({
      shiny::invalidateLater(750, session)
      if (is.null(job)) return()
      if (!is.null(logfile) && file.exists(logfile))
        log_text(paste(utils::tail(readLines(logfile, warn = FALSE, encoding = "UTF-8"), 60L), collapse = "\n"))
      if (identical(pending$operation, "setup") && isTRUE(pending$run)) {
        directory <- file.path(pending$path, "output", .cast_workflow_run_id(!is.null(pending$settings$layer_manifest)), pending$species, "comparison", "progress")
        files <- if (dir.exists(directory)) list.files(directory, pattern = "[.]rds$", full.names = TRUE) else character()
        states <- lapply(files, function(f) tryCatch(readRDS(f), error = function(e) NULL))
        states <- Filter(Negate(is.null), states)
        if (length(states)) {
          lines <- vapply(states, function(x) paste(x$scenario, x$phase,
            if (is.finite(x$row)) paste0(" / raster row ", x$row) else ""), character(1))
          log_text(paste(log_text(), paste(lines, collapse = "\n"), sep = "\n"))
        }
      }
      if (job$is_alive()) return()
      finished <- job; job <<- NULL; job_busy(FALSE)
      tryCatch({
        value <- finished$get_result()
        if (identical(pending$operation, "setup")) {
          setup_result(value)
          if (isTRUE(value$run)) {
            shiny::updateTextInput(session, "case_dir", value = value$case_dir)
            load_project(directory = value$case_dir)
          } else {
            status_kind("ready"); status("Spatial design checked; review fold balance before fitting.")
          }
        } else {
          previous <- active()
          if (is.null(value$preview) && !is.null(previous$preview) &&
              (is.null(value$raster_file) || identical(value$raster_file, previous$raster_file)) &&
              (is.null(previous$settings$focus) || identical(value$settings$focus, previous$settings$focus)) &&
              identical(value$settings$scenario, previous$settings$scenario) &&
              identical(value$settings$shifts, previous$settings$shifts) &&
              identical(value$settings$weights, previous$settings$weights) &&
              identical(value$settings$clamp, previous$settings$clamp) &&
              (is.null(value$settings$shifts) || identical(value$settings$context, previous$settings$context))) {
            for (field in c("preview", "raster_file", "model_raster_file")) value[[field]] <- previous[[field]]
            value$settings$response_limits <- previous$settings$response_limits
          }
          active(value); active_request(pending); point(NULL)
          if (!is.null(value$evidence)) shiny::updateSelectInput(session, "focus_driver",
            choices = stats::setNames(value$evidence$summary$driver,
              .cast_app_driver_label(project(), value$evidence$summary$driver)), selected = value$settings$focus)
          shiny::updateTabsetPanel(session, "result_tab", selected =
            if (!is.null(value$evidence) && !isTRUE(pending$maps)) "drivers" else "map")
          layers <- c("total_change", "current", "future", "support_total", "total_sd")
          labels <- c("\u603b\u9002\u5b9c\u5ea6\u53d8\u5316", "\u6539\u53d8\u524d", "\u6539\u53d8\u540e",
            "\u603b\u53d8\u5316\u8303\u56f4\u652f\u6301", "\u603b\u53d8\u5316\u6a21\u578b\u5206\u6b67")
          focus <- value$settings$focus
          if (!is.null(focus) && is.null(restore_state))
            shiny::updateSelectInput(session, "profile_driver", selected = focus)
          if (!is.null(focus) && !is.null(value$preview) &&
              all(paste0(c("effect_", "retained_"), focus) %in% names(terra::rast(value$preview)))) {
            layers <- c(layers, paste0(c("effect_", "retained_", "context_direction_",
              "context_gap_", "effect_agreement_", "retained_agreement_"), focus))
            labels <- c(labels, paste(.cast_app_driver_label(project(), focus), c("| \u6bd4\u8f83\u524d\u80cc\u666f\u54cd\u5e94", "| \u6bd4\u8f83\u540e\u80cc\u666f\u54cd\u5e94",
              "| \u80cc\u666f\u65b9\u5411\u4e00\u81f4\u6027", "| \u4e24\u80cc\u666f\u54cd\u5e94\u5dee",
              "| \u6bd4\u8f83\u524d\u80cc\u666f\u6a21\u578b\u540c\u5411\u6bd4\u4f8b", "| \u6bd4\u8f83\u540e\u80cc\u666f\u6a21\u578b\u540c\u5411\u6bd4\u4f8b")))
          }
          if (!is.null(value$preview)) {
            model_layers <- grep("^change_|^sign_conflict_joint$", names(terra::rast(value$preview)), value = TRUE)
            layers <- c(layers, model_layers); labels <- c(labels, model_layers)
          }
          if (!is.null(value$group_file)) {
            layers <- c(layers, "response_group"); labels <- c(labels, "\u73af\u5883\u54cd\u5e94\u5206\u7ec4")
          }
          effect <- paste0("effect_", focus)
          selected <- if (!is.null(focus) && effect %in% layers) effect else "total_change"
          shiny::updateSelectInput(session, "layer", choices = stats::setNames(layers, labels), selected = selected)
          if (!is.null(restore_state)) {
            if (restore_state$layer %in% layers) shiny::updateSelectInput(session, "layer", selected = restore_state$layer)
            if (!is.null(restore_state$center) && !is.null(restore_state$zoom))
              leaflet::setView(leaflet::leafletProxy("map", session),
                lng = restore_state$center$lng, lat = restore_state$center$lat, zoom = restore_state$zoom)
            if (!is.null(restore_state$click)) point(.cast_app_point(project(), value,
              restore_state$click$lng, restore_state$click$lat, restore_state$profile_driver))
            restore_state <<- NULL
          }
          status_kind("ready"); status("\u8ba1\u7b97\u5b8c\u6210")
        }
      }, error = notify_error)
    })
    session$onSessionEnded(function() {
      if (!is.null(job) && job$is_alive()) job$kill_tree()
    })
    shiny::observe({
      x <- active(); p <- project()
      figure <- input$figure
      figure_available <- !is.null(p) && length(figure) == 1L &&
        identical(basename(figure), figure) && file.exists(file.path(p$directory, "figures", figure))
      session$sendCustomMessage("cast_ui", list(busy = job_busy(), case_available = !is.null(p),
        map_available = !is.null(x$evidence), bundle_available = !is.null(x),
        points_available = !is.null(x$points_file), figure_available = figure_available,
        case_export_available = !is.null(p)))
    })
    output$status <- shiny::renderUI(shiny::tags$span(class = paste0("cast-status-", status_kind()), status()))
    output$case_label <- shiny::renderUI({
      p <- project()
      label <- if (is.null(p)) "\u672a\u6253\u5f00\u6848\u4f8b" else gsub("_", " ", p$case$species)
      shiny::tags$span(class = "cast-case-label", label)
    })
    output$log <- shiny::renderUI(shiny::tags$pre(log_text()))
    output$shift_reference <- shiny::renderUI({
      p <- project(); v <- input$variables
      if (is.null(p) || length(v) != 1L || !v %in% p$fit$env_vars) return(NULL)
      x <- p$fit$scaling$reference[[v]]; x <- x[is.finite(x)]
      if (!length(x)) return(NULL)
      units <- p$metadata$units[match(v, p$metadata$layer)]
      shiny::tags$p(class = "cast-note", sprintf("\u8bad\u7ec3\u89c2\u6d4b\u8303\u56f4\uff1a%s \u81f3 %s\uff1b\u4e2d\u4f4d\u6570 %s\uff1b\u5355\u4f4d %s\u3002\u4e0b\u65b9\u8f93\u5165\u7edf\u4e00\u589e\u51cf\u91cf\uff0c\u6bcf\u4e2a\u4f4d\u7f6e\u53e6\u505a\u8303\u56f4\u652f\u6301\u68c0\u67e5\u3002",
        signif(min(x), 5), signif(max(x), 5), signif(stats::median(x), 5), units %||% "\u89c1\u6307\u6807\u5b9a\u4e49"))
    })
    output$map_caption <- shiny::renderUI({
      x <- active(); if (is.null(x)) return(shiny::tags$h2("\u9009\u62e9\u60c5\u666f\uff0c\u67e5\u770b\u73af\u5883\u54cd\u5e94"))
      if (is.null(x$settings$shifts) && !length(unlist(project()$comparison$groups, use.names = FALSE)))
        return(shiny::tagList(shiny::tags$h2("\u6a21\u578b\u65e0\u6cd5\u8bc4\u4f30\u8fd9\u7ec4\u6c14\u5019\u53d8\u5316"),
          shiny::tags$p(class = "cast-subtitle", "\u5165\u6a21\u53d8\u91cf\u6ca1\u6709\u968f\u60c5\u666f\u6539\u53d8\uff1b\u76f8\u540c\u9884\u6d4b\u4e0d\u8868\u793a\u6c14\u5019\u6ca1\u6709\u751f\u6001\u5f71\u54cd\u3002\u5f53\u524d\u9002\u5b9c\u6027\u5730\u56fe\u4ecd\u53ef\u67e5\u770b\u3002")))
      vars <- x$settings$variables
      selection <- if (length(vars) == length(project()$fit$env_vars)) "\u5168\u90e8\u5165\u6a21\u56e0\u5b50" else
        paste(.cast_app_driver_label(project(), vars), collapse = "\u3001")
      shiny::tagList(shiny::tags$h2(.cast_app_scenario_label(x$settings$scenario)),
        shiny::tags$p(class = "cast-subtitle", paste(selection,
          if (is.null(x$settings$shifts)) "\u5b9e\u9645\u60c5\u666f" else "\u5047\u8bbe\u6539\u53d8", sep = " \u00b7 ")))
    })
    output$map_hint <- shiny::renderUI({
      x <- active()
      if (!is.null(x$preview)) return(NULL)
      shiny::div(class = "cast-map-hint", if (!is.null(x$evidence))
        "\u6837\u70b9\u6982\u89c8\u5df2\u5b8c\u6210\u3002\u5728\u73af\u5883\u54cd\u5e94\u9875\u751f\u6210\u56e0\u5b50\u5730\u56fe\u540e\uff0c\u5373\u53ef\u67e5\u770b\u7a7a\u95f4\u53d8\u5316\u3002" else
        "\u8bfb\u53d6\u5df2\u6709\u60c5\u666f\u5730\u56fe\u2026")
    })
    output$map <- leaflet::renderLeaflet({
      m <- leaflet::leaflet(options = leaflet::leafletOptions(preferCanvas = TRUE))
      m <- leaflet::addTiles(m, options = leaflet::tileOptions(opacity = .3))
      leaflet::setView(m, lng = 104, lat = 35, zoom = 4)
    })
    shiny::observe({
      x <- active(); layer <- input$layer
      proxy <- leaflet::leafletProxy("map", session)
      if (is.null(x) || is.null(layer) || is.null(x$preview) || !file.exists(x$preview)) {
        leaflet::clearControls(leaflet::clearImages(proxy)); return()
      }
      r <- terra::rast(x$preview)
      if (!layer %in% names(r)) return()
      proxy <- leaflet::clearImages(proxy); proxy <- leaflet::clearControls(proxy)
      support <- if (startsWith(layer, "effect_")) paste0("support_effect_", x$settings$focus) else
        if (startsWith(layer, "retained_")) paste0("support_retained_", x$settings$focus) else "support_total"
      supported <- isTRUE(input$supported_only) || startsWith(layer, "context_")
      field <- if (supported && paste0("supported_", layer) %in% names(r)) paste0("supported_", layer) else layer
      if (supported && field == layer && !layer %in% c("support_total", "response_group"))
        r[[layer]] <- terra::mask(r[[layer]], r[[support]], maskvalues = 0)
      r <- r[[field]]
      direction <- startsWith(layer, "context_direction_")
      signed <- layer == "total_change" || startsWith(layer, "context_gap_") ||
        layer %in% paste0(c("effect_", "retained_"), x$settings$focus)
      signed <- signed || startsWith(layer, "change_")
      if (signed) {
        # Shared observed case scale; no per-layer stretching or clipping.
        limits <- x$settings$response_limits %||% .cast_app_response_limits(project(), x$raster_file)
        palette <- leaflet::colorNumeric(c("#B35806", "#F7F7F7", "#2166AC"), limits, na.color = "#00000000")
      } else if (direction) {
        ids <- c(-1, 0, 1, 2, 3)
        palette <- leaflet::colorFactor(c("#B35806", "#D9D9D9", "#2166AC", "#8C2981", "#F2A541"),
          domain = ids, levels = ids, na.color = "#00000000")
      } else if (layer == "support_total") {
        palette <- leaflet::colorFactor(c("#D9D9D9", "#2166AC", "#F2A541"), c(0, 1, 2), na.color = "#00000000")
      } else if (layer == "sign_conflict_joint") {
        palette <- leaflet::colorFactor(c("#DFE8E8", "#B35806"), c(0, 1), na.color = "#00000000")
      } else if (layer == "response_group") {
        ids <- x$groups$summary$group
        palette <- leaflet::colorFactor(grDevices::hcl.colors(max(3L, length(ids)), "Dark 3"), domain = ids,
          na.color = "#00000000")
      } else palette <- leaflet::colorNumeric(c("#F5F7FA", "#468FAF", "#014F86"), c(0, 1), na.color = "#00000000")
      proxy <- leaflet::addRasterImage(proxy, r, colors = palette, project = FALSE,
        opacity = .85, layerId = "response", maxBytes = 8 * 1024 * 1024)
      cmp <- project()
      range_support <- !is.null(cmp) && is.data.frame(cmp$comparison$support_scope) &&
        nrow(cmp$comparison$support_scope) && all(cmp$comparison$support_scope$criterion == "observed_training_range")
      if (layer == "support_total") leaflet::addLegend(proxy,
        colors = palette(c(0, 1, 2)),
        labels = if (range_support) c("Outside observed range", "Inside observed range", "Mixed native cells") else
          c("Outside quantile box", "Inside quantile box", "Mixed native cells"),
        title = if (range_support) "Observed range" else "Quantile envelope", opacity = .85) else
      if (direction) leaflet::addLegend(proxy,
        colors = palette(ids), labels = c("Both negative", "Both zero", "Both positive", "Opposite signs", "Zero in one background"),
        title = "Background directions", opacity = .85) else
        leaflet::addLegend(proxy, pal = palette, values = if (layer == "response_group") ids else
          if (signed) limits else c(0, 1), title = if (signed) "Suitability response" else layer, opacity = .85)
    })
    shiny::observe({
      input$layer; input$supported_only
      p <- project(); x <- active()
      proxy <- leaflet::leafletProxy("map", session)
      proxy <- leaflet::clearGroup(proxy, "refit_support")
      proxy <- leaflet::removeControl(proxy, "refit_legend")
      if (!isTRUE(input$refit_support) || is.null(p) || is.null(x) || !is.null(x$settings$shifts)) return()
      d <- p$run$diagnostics$response_refit_locations
      if (!is.data.frame(d) || !"scenario" %in% names(d)) return()
      d <- d[d$scenario == x$settings$scenario & d$in_common & is.finite(d$refit_agreement), , drop = FALSE]
      if (!nrow(d)) return()
      points <- sf::st_as_sf(d, coords = c("lon", "lat"),
        crs = sf::st_crs(p$run$protocol$coords_crs %||% 4326))
      points <- sf::st_transform(points, 4326)
      xy <- sf::st_coordinates(points)
      palette <- leaflet::colorNumeric(c("#B35806", "#F7F7F7", "#2166AC"),
        domain = c(0, 1), na.color = "#00000000")
      proxy <- leaflet::addCircleMarkers(proxy, lng = xy[, 1L], lat = xy[, 2L],
        radius = 4, color = "#FFFFFF", weight = .6, fillColor = palette(d$refit_agreement),
        fillOpacity = .9, group = "refit_support")
      leaflet::addLegend(proxy, "bottomleft", pal = palette, values = c(0, 1),
        title = "Refit sign agreement", layerId = "refit_legend", opacity = .9)
    })
    shiny::observeEvent(list(input$map_click, input$profile_driver, active()), {
      shiny::req(project(), active(), input$profile_driver)
      click <- input$map_click %||% if (!is.null(point())) list(lng = point()$longitude, lat = point()$latitude)
      shiny::req(click)
      tryCatch(point(.cast_app_point(project(), active(), click$lng,
        click$lat, input$profile_driver)), error = function(e) {
          point(NULL); shiny::showNotification(conditionMessage(e), type = "message", duration = 6)
        })
    }, ignoreInit = TRUE)
    shiny::observe({
      p <- point()
      session$sendCustomMessage("cast_point", !is.null(p))
      proxy <- leaflet::clearGroup(leaflet::leafletProxy("map", session), "query")
      if (!is.null(p)) leaflet::addCircleMarkers(proxy, lng = p$longitude,
        lat = p$latitude, radius = 5, color = "#17252A", fillColor = "#FFFFFF",
        fillOpacity = 1, weight = 2, group = "query")
    })
    output$point <- shiny::renderTable({
      shiny::validate(shiny::need(point(), "\u8bf7\u5728\u5206\u6790\u57df\u5185\u70b9\u51fb\u5730\u56fe\u3002"))
      p <- point(); z <- unlist(p$values)
      cmp <- project()
      range_support <- !is.null(cmp) && is.data.frame(cmp$comparison$support_scope) &&
        nrow(cmp$comparison$support_scope) && all(cmp$comparison$support_scope$criterion == "observed_training_range")
      labels <- c(current = "Suitability before", future = "Suitability after", total_change = "Change",
        support_total = if (range_support) "Observed range (1/0)" else "Quantile envelope (1/0)",
        total_sd = "Model disagreement")
      fields <- names(z)
      known <- fields %in% names(labels)
      fields[known] <- unname(labels[fields[known]])
      data.frame(item = c("Longitude", "Latitude", fields, "Response group"),
        value = c(p$longitude, p$latitude, unname(z), p$group))
    }, digits = 5)
    output$point_summary <- shiny::renderUI({
      p <- point()
      if (is.null(p)) return(shiny::tags$p(class = "cast-note", "\u70b9\u51fb\u5730\u56fe\u4e2d\u7684\u5206\u6790\u4f4d\u7f6e\u3002"))
      v <- .cast_app_point_contrast(p, input$layer, active()$settings$focus)
      labels <- if (v$kind == "gap") c("\u6bd4\u8f83\u524d\u54cd\u5e94", "\u6bd4\u8f83\u540e\u54cd\u5e94", "\u54cd\u5e94\u5dee") else
        c("\u6539\u53d8\u524d", "\u6539\u53d8\u540e", "\u53d8\u5316")
      shiny::tagList(shiny::tags$p(class = "cast-point-meta", paste(sprintf("%.5f, %.5f", p$longitude, p$latitude),
        if (length(v$selected)) paste("|", sprintf("%.4f", v$selected)) else "")),
        shiny::div(class = "cast-point-summary",
          .cast_app_metric(labels[1L], sprintf("%.3f", v$before)),
          .cast_app_metric(labels[2L], sprintf("%.3f", v$after)),
          .cast_app_metric(labels[3L], sprintf("%+.3f", v$change))),
        shiny::tags$p(class = "cast-note", if (isTRUE(v$supported)) "\u8be5\u4f4d\u7f6e\u4f4d\u4e8e\u8bad\u7ec3\u5206\u4f4d\u6570\u5305\u7edc\u5185\uff1b\u4e0d\u4ee3\u8868\u8054\u5408\u652f\u6301\u6216\u56e0\u679c\u8bc6\u522b\u3002" else
          "\u8be5\u4f4d\u7f6e\u4e0d\u5728\u8bad\u7ec3\u5206\u4f4d\u6570\u5305\u7edc\u5185\uff1b\u4e0d\u7b49\u4e8e\u8d85\u51fa\u5b9e\u9645\u89c2\u6d4b\u8303\u56f4\uff0c\u9700\u5ba1\u614e\u89e3\u91ca\u3002"))
    })
    output$environment <- shiny::renderTable({ shiny::req(point()); point()$environment }, digits = 5)
    output$metadata <- shiny::renderTable({ shiny::req(project()); project()$metadata })
    output$variable_definition <- shiny::renderUI({
      shiny::req(project(), input$variables)
      m <- project()$metadata
      m <- m[m$layer == input$variables, , drop = FALSE]
      if (!nrow(m) || is.na(m$definition[1L])) return(NULL)
      shiny::tags$p(class = "cast-note", paste(m$definition[1L], "|", m$units[1L]))
    })
    output$profile <- shiny::renderPlot({
      shiny::req(point())
      p <- point()
      shiny::validate(shiny::need(!is.null(p$curve), p$note %||% "No environmental profile available."))
      old <- graphics::par(mar = c(3.8, 4, 1, 1), fg = "#74818A", col.axis = "#74818A", col.lab = "#74818A", cex = .85)
      on.exit(graphics::par(old))
      graphics::plot(p$curve$environment, p$curve$suitability, type = "l", col = "#206B61", lwd = 2,
        xlab = p$driver, ylab = "Relative suitability", bty = "l")
      value <- p$environment$before[p$environment$variable == p$driver]
      graphics::abline(v = value, lty = 3, col = "#A8B1B7")
    })
    output$group_note <- shiny::renderUI({
      shiny::req(active()); shiny::tags$span(active()$group_note %||% paste(
        "\u652f\u6301\u6837\u70b9\uff1a", active()$groups$settings$n_supported,
        "\uff1b\u7a7a\u95f4\u6298\uff1a", active()$groups$settings$folds, "\uff1b\u91c7\u7528\u4e00\u6807\u51c6\u8bef\u5dee\u526a\u679d\u3002"))
    })
    driver_summary <- shiny::reactive({
      shiny::req(active()$evidence)
      active()$evidence$summary
    })
    output$interpretation_scope <- shiny::renderUI({
      p <- project()
      .cast_app_interpretation_scope(p, active()$settings$scenario %||% input$scenario,
        active()$settings$shifts)
    })
    output$evidence_note <- shiny::renderUI({
      shiny::req(active()$evidence)
      p <- active()$evidence$population
      shiny::tags$p(class = "cast-note", paste("\u8bad\u7ec3\u53c2\u8003\u4f4d\u7f6e\u4e2d\u7684\u5171\u540c\u652f\u6301\u6837\u70b9", p$n_common, "/", p$n_input,
        "\u00b7 \u54cd\u5e94\u548c\u53cd\u53f7\u7387\u4f7f\u7528\u540c\u4e00\u6279\u4f4d\u7f6e\uff0c\u540c\u5411\u7387\u4ec5\u9488\u5bf9\u5b9e\u9645\u53d8\u5316\u6837\u70b9\u3002\u6bd4\u4f8b\u4e0d\u4ee3\u8868\u9762\u79ef\u3002"))
    })
    output$model_population <- shiny::renderUI({
      shiny::tags$p(class = "cast-note", active()$model_summary_population %||% "Saved training-CV locations")
    })
    output$model_response <- shiny::renderTable({
      d <- active()$model_summary_common %||% active()$model_summary
      shiny::req(d)
      focus <- input$focus_driver %||% ""
      d <- d[is.na(d$driver) & d$contrast == "total" | (!is.na(d$driver) & d$driver == focus), , drop = FALSE]
      d <- d[, c("model", "driver", "contrast", "n", "support", "mean_signed", "mean_signed_supported")]
      names(d) <- c("\u6a21\u578b", "\u56e0\u5b50", "\u5bf9\u6bd4", "\u6709\u6548\u6837\u70b9",
        "\u8fb9\u9645\u652f\u6301\u6bd4\u4f8b", "\u5e73\u5747\u54cd\u5e94", "\u652f\u6301\u57df\u5e73\u5747\u54cd\u5e94")
      d
    }, digits = 5)
    output$spatial_response_validation <- shiny::renderTable({
      p <- project(); x <- active()
      shiny::req(p, x)
      shiny::validate(shiny::need(is.null(x$settings$shifts),
        "Spatial refit evidence is tied to saved scenarios and is unavailable for a hypothetical change."))
      d <- p$run$diagnostics$response_spatial_sensitivity %||%
        .cast_response_validation_summary(p$run$cv, p$comparison$weights)
      shiny::req(d)
      if (!"model" %in% names(d)) return(d)
      focus <- input$focus_driver %||% x$settings$focus
      scenario <- x$settings$scenario
      shiny::validate(shiny::need(scenario %in% d$scenario,
        "Spatial refit evidence is available for the reporting scenario only."))
      d <- d[d$scenario == scenario & d$model == "ensemble" &
        (d$contrast == "total" | d$driver %in% focus), , drop = FALSE]
      d$criterion <- ifelse(d$criterion == "observed_training_range",
        "\u5b9e\u9645\u89c2\u6d4b\u8303\u56f4", "\u4e2d\u592e\u5206\u4f4d\u6570\u5305\u7edc")
      for (nm in c("reference_n_common", "reference_agreement_mean", "reference_all_agree_fraction",
          "reference_majority_oppose_fraction")) if (!nm %in% names(d)) d[[nm]] <- NA_real_
      d <- d[, c("driver", "contrast", "criterion", "n_locations", "n_common",
        "n_common_presence", "n_common_background", "n_driver_selected",
        "n_direction_agree_when_selected", "direction_agree_when_selected",
        "direction_unanimous_fraction", "reference_n_common", "reference_agreement_mean",
        "reference_all_agree_fraction", "reference_majority_oppose_fraction")]
      names(d) <- c("\u56e0\u5b50", "\u5bf9\u6bd4", "\u8303\u56f4\u53e3\u5f84", "\u7559\u51fa\u4f4d\u7f6e\u6570", "\u5171\u540c\u4f4d\u7f6e",
        "\u5b58\u5728\u70b9", "\u80cc\u666f\u70b9", "\u5165\u9009\u6298\u6570",
        "\u5165\u9009\u540e\u540c\u5411\u4f4d\u7f6e", "\u5165\u9009\u540e\u540c\u5411\u6bd4\u4f8b",
        "\u6240\u6709\u6298\u540c\u65b9\u5411\u6bd4\u4f8b", "\u53ef\u4e0e\u53d1\u5e03\u56fe\u5bf9\u7167\u70b9\u6570", "\u4e0e\u53d1\u5e03\u56fe\u5e73\u5747\u540c\u5411",
        "\u4e0e\u53d1\u5e03\u56fe\u5168\u6298\u540c\u5411", "\u591a\u6570\u6298\u53cd\u5411\u53d1\u5e03\u56fe")
      d
    }, digits = 5)
    output$native_response <- shiny::renderTable({
      d <- active()$native_summary
      shiny::req(d)
      focus <- input$focus_driver %||% active()$settings$focus
      d <- d[d$contrast == "total" | d$driver %in% focus,
        c("driver", "contrast", "n", "mean_signed", "mean_abs")]
      names(d) <- c("\u56e0\u5b50", "\u5bf9\u6bd4", "\u5171\u540c\u652f\u6301\u7f51\u683c\u6570", "\u5e73\u5747\u54cd\u5e94", "\u5e73\u5747\u7edd\u5bf9\u54cd\u5e94")
      d
    }, digits = 5)
    output$response_summary <- shiny::renderUI({
      x <- active()
      if (is.null(x$evidence)) return(shiny::div(class = "cast-empty", "\u70b9\u51fb\u5de6\u4fa7\u201c\u5206\u6790\u73af\u5883\u54cd\u5e94\u201d\uff0c\u4f7f\u7528\u5df2\u6709\u6a21\u578b\u751f\u6210\u6837\u70b9\u6982\u89c8\u3002"))
      p <- x$evidence$population; loc <- x$evidence$locations
      flip <- if (p$n_common) sum(loc$context_reversals > 0L, na.rm = TRUE) else NA_integer_
      changed <- if (p$n_common) sum(loc$same_largest == 0L, na.rm = TRUE) else NA_integer_
      # Exact ties and no-response cases stay unresolved, outside this fraction.
      resolved <- sum(!is.na(loc$same_largest))
      shiny::div(class = "cast-summary",
        .cast_app_metric("\u652f\u6301\u6837\u70b9", p$n_common, paste0("/ ", p$n_input)),
        .cast_app_metric("\u81f3\u5c11\u4e00\u4e2a\u56e0\u5b50\u53cd\u53f7", if (is.na(flip)) "\u2014" else flip, paste0("/ ", p$n_common)),
        .cast_app_metric("\u6700\u5927\u54cd\u5e94\u56e0\u5b50\u6539\u53d8", if (is.na(changed)) "\u2014" else changed, paste0("/ ", resolved),
          title = "\u4ec5\u6bd4\u8f83\u4e24\u79cd\u80cc\u666f\u4e0b\u5747\u80fd\u552f\u4e00\u5f52\u5c5e\u7684\u4f4d\u7f6e\uff1b\u5e76\u5217\u548c\u96f6\u54cd\u5e94\u4f4d\u7f6e\u4e0d\u8ba1\u5165\u6b64\u5206\u6bcd\u3002"))
    })
    output$drivers <- shiny::renderUI({
      shiny::req(active()$evidence)
      d <- driver_summary(); d <- d[!is.na(d$rank), , drop = FALSE]
      if (!nrow(d)) return(shiny::tags$p(class = "cast-note", "\u672a\u5f97\u5230\u53ef\u6392\u5e8f\u7684\u53d8\u5316\u56e0\u5b50\uff0c\u8bf7\u67e5\u770b\u672a\u6392\u5e8f\u56e0\u5b50\u548c\u8303\u56f4\u652f\u6301\u3002"))
      .cast_app_driver_table(project(), d)
    })
    output$drivers_inactive <- shiny::renderUI({
      shiny::req(active()$evidence)
      d <- driver_summary(); d <- d[is.na(d$rank), , drop = FALSE]
      if (!nrow(d)) return(shiny::tags$p(class = "cast-note", "\u5168\u90e8\u56e0\u5b50\u5df2\u53c2\u4e0e\u6392\u5e8f\u3002"))
      statuses <- c(unchanged_scenario = "\u672c\u6279\u6837\u70b9\u672a\u6539\u53d8", unchanged_on_common_domain = "\u5171\u540c\u4f4d\u7f6e\u672a\u6539\u53d8",
        no_common_support = "\u7f3a\u4e4f\u5171\u540c\u652f\u6301", zero_model_response = "\u6a21\u578b\u54cd\u5e94\u4e3a\u96f6",
        missing_predictor_pairs = "\u7f3a\u5c11\u73af\u5883\u5bf9", unchanged_known_pairs = "\u5df2\u77e5\u4f4d\u7f6e\u672a\u6539\u53d8")
      shiny::div(class = "cast-inactive", lapply(seq_len(nrow(d)), function(i)
        shiny::tags$span(title = paste(d$driver[i], statuses[d$status[i]]), .cast_app_driver_label(project(), d$driver[i]))))
    })
    output$point_driver <- shiny::renderTable({
      shiny::req(point()$driver_response)
      data.frame(item = c("Before-background response", "After-background response", "Model agreement: before",
        "Model agreement: after", "Background direction class", "Background response gap"),
        value = as.numeric(point()$driver_response[1L, ]))
    }, digits = 5)
    output$driver_plot <- shiny::renderPlot({
      d <- driver_summary()
      d <- d[!is.na(d$rank), , drop = FALSE]
      shiny::req(nrow(d), any(is.finite(d$mean_only)))
      old <- graphics::par(mar = c(4, 17, 1, 1), cex = .85, col.axis = "#74818A", col.lab = "#74818A"); on.exit(graphics::par(old))
      graphics::barplot(rbind(rev(d$mean_only), rev(d$mean_retained)), names.arg = rev(d$driver), beside = TRUE,
        horiz = TRUE, las = 1, cex.names = .7,
        border = NA, col = c("#B9C6CA", "#206B61"), legend.text = c("Before", "After"),
        args.legend = list(x = "bottomright", bty = "n", cex = .8),
        xlab = "Mean fitted response on the same supported saved locations")
      graphics::abline(v = 0, col = "grey60")
    })
    output$groups <- shiny::renderTable({ shiny::req(active()$groups); active()$groups$summary }, digits = 5)
    output$tuning <- shiny::renderTable({ shiny::req(active()$groups); active()$groups$cv }, digits = 6)
    output$group_plot <- shiny::renderPlot({
      shiny::req(active()$groups)
      d <- active()$groups$summary
      graphics::barplot(d$mean_response, names.arg = d$group, col = ifelse(d$mean_response >= 0,
        "#2166AC", "#B35806"), xlab = "Environmental response group", ylab = "Mean fitted response")
      graphics::abline(h = 0, col = "grey60")
    })
    output$evaluation <- shiny::renderTable({
      shiny::req(project())
      tables <- Filter(is.data.frame, project()$run$eval)
      shiny::req(length(tables)); tables[[1L]]
    }, digits = 4)
    publication <- shiny::reactive({
      shiny::req(project(), input$figure)
      # Dropdown values must remain a basename in the case's figure directory.
      shiny::req(identical(basename(input$figure), input$figure))
      path <- file.path(project()$directory, "figures", input$figure)
      shiny::req(file.exists(path)); path
    })
    output$publication <- shiny::renderImage({
      list(src = publication(), contentType = "image/png", width = "100%", alt = input$figure)
    }, deleteFile = FALSE)
    output$download_points <- shiny::downloadHandler(filename = function() "castSDM_responses.csv",
      content = function(file) {
        shiny::req(active()$points_file); file.copy(active()$points_file, file, overwrite = TRUE)
      })
    output$download_case <- shiny::downloadHandler(filename = function() "castSDM_case.zip",
      content = function(file) {
        shiny::req(project()); directory <- project()$directory
        check_suggested("zip", "for the downloadable case")
        files <- list.files(directory, recursive = TRUE, full.names = FALSE)
        files <- files[!grepl("(^|/)(interactive|stages|figure_data)/|[.]lock$", files)]
        zip::zipr(file, files = file.path(directory, files), root = directory)
      })
    output$download_figure <- shiny::downloadHandler(filename = function() input$figure,
      content = function(file) file.copy(publication(), file, overwrite = TRUE))
    output$download_bundle <- shiny::downloadHandler(filename = function() "castSDM_exploration.zip",
      content = function(file) {
        shiny::req(active()); directory <- active()$directory
        state <- list(schema = "cast_app_state/1", package_version = as.character(utils::packageVersion("castSDM")), request = active_request(), layer = input$layer,
          supported_only = input$supported_only, center = input$map_center, zoom = input$map_zoom,
          click = if (!is.null(point())) list(lng = point()$longitude, lat = point()$latitude),
          profile_driver = input$profile_driver)
        .cast_app_bundle(directory, state, file)
      })
  }
}

#' Open the Environmental Response Shiny Application
#'
#' Browse completed cases, query native-grid responses, explore explicit
#' environmental changes and descriptive response groups, and export results.
#' A configured workflow can be submitted manually to an isolated background
#' R process. Opening the app never starts model fitting.
#'
#' @param case_dir Optional completed single-species workflow directory.
#'   Omit it to start with the no-code setup form. It may be a
#'   not-yet-created output directory when `workflow` is supplied.
#' @param workflow Optional path to a configured `00_RUN_ALL.R` entry.
#' @param run Run the application, default `TRUE`. `FALSE` returns a Shiny app
#'   object without starting a server, computations or model fitting.
#' @param launch.browser Open a browser when running, default `interactive()`.
#' @param host,port Local Shiny server settings. Host defaults to `127.0.0.1`.
#' @param state Optional view-state list from an exported `view_state.rds`.
#'   Restores a saved view/response request, layer, map position and point query.
#'   Original case files must remain available. It never submits a workflow.
#' @return Invisibly the result of `shiny::runApp()`, or the app when `run = FALSE`.
#' @details Shiny, bslib, leaflet and callr are required only for the interactive
#'   app; modeling and raster maps do not load them. Background jobs receive
#'   paths/settings and pin the calling installation.
#'   Map previews are downsampled; point queries use native-grid results.
#'   Model responses, descriptive groups and model disagreement do not identify
#'   ecological causal effects, CATE, probability changes or sampling intervals.
#'   Original publication figures remain available separately.
#' @export
cast_app <- function(case_dir = NULL, workflow = NULL, run = TRUE,
                      launch.browser = interactive(), host = "127.0.0.1", port = NULL,
                      state = NULL) {
  for (pkg in c("shiny", "bslib", "leaflet", "callr", "terra"))
    check_suggested(pkg, "for the environmental response application")
  if (is.null(case_dir)) {
    root <- if (!is.null(workflow)) dirname(workflow) else file.path(getwd(), "castSDM_analysis")
    saved <- .cast_workflow_selection(root, allow_unconfigured = TRUE)
    case_dir <- if (!is.null(saved$species)) file.path(root, "output",
      .cast_workflow_run_id(!is.null(saved$settings$layer_manifest)), saved$species) else root
  }
  if (!is.character(case_dir) || length(case_dir) != 1L || is.na(case_dir) || !nzchar(case_dir))
    cli::cli_abort("Supply a case directory.")
  case_dir <- normalizePath(case_dir, winslash = "/", mustWork = FALSE)
  if (!is.null(workflow)) workflow <- normalizePath(workflow, winslash = "/", mustWork = TRUE)
  if (!is.null(state) && (!is.list(state) || !identical(state$schema, "cast_app_state/1") ||
      !is.list(state$request) || length(state$request$operation) != 1L ||
      !state$request$operation %in% c("view", "response") || length(state$layer) != 1L ||
      length(state$profile_driver) != 1L))
    cli::cli_abort("Supply a castSDM view/response state exported by the app.")
  app <- shiny::shinyApp(.cast_app_ui(case_dir, workflow), .cast_app_server(case_dir, workflow, state))
  if (!run) return(app)
  shiny::runApp(app, launch.browser = launch.browser, host = host, port = port)
}

# Coordinates already use the aligned native environmental grid CRS.
.cast_app_model_values <- function(project, settings, xy) {
  if (!is.null(settings$shifts)) return(NULL)
  path <- project$comparison$results[[settings$scenario]]$raster_file
  if (is.null(path) || !file.exists(path)) return(NULL)
  r <- terra::rast(path)
  fields <- grep("^(current_|future_|change_)|^sign_conflict_joint$", names(r), value = TRUE)
  if (!length(fields)) return(NULL)
  terra::extract(r[[fields]], xy)
}

# ---- Merged from app-workflow.R ----

.cast_app_setup_defaults <- function(case_dir, workflow) {
  root <- if (!is.null(workflow)) dirname(workflow) else file.path(getwd(), "castSDM_analysis")
  selection <- .cast_workflow_selection(root, allow_unconfigured = TRUE)
  settings <- selection$settings
  settings <- settings %||% list()
  utils::modifyList(list(path = root, data_dir = Sys.getenv("CAST_DATA_ROOT", ""),
    occurrence_file = "", species = "", domain = "custom_mask",
    input_type = "coordinates", models = c("rf", "maxent", "gam"), cv_k = 5L,
    resources = list(cores = 4L, workers = 1L, memory_mb = 4096)), settings)
}

.cast_app_setup_ui <- function(defaults) {
  shiny::tabPanel("\u5f00\u59cb", value = "setup",
    shiny::div(class = "cast-view-heading", shiny::tags$h2("\u4ece\u6570\u636e\u5230\u73af\u5883\u54cd\u5e94"),
      shiny::tags$p(class = "cast-subtitle", "\u4f7f\u7528\u81ea\u5df1\u7684\u7269\u79cd\u8bb0\u5f55\u3001\u73af\u5883\u56fe\u5c42\u548c\u60c5\u666f\u3002")),
    shiny::div(class = "cast-setup-form",
      shiny::textInput("setup_manifest", "\u73af\u5883\u56fe\u5c42\u6e05\u5355 CSV (layer, path, scenario)", defaults$layer_manifest %||% ""),
      shiny::textInput("setup_occurrence", "\u7269\u79cd\u8bb0\u5f55\u6587\u4ef6", defaults$occurrence_file),
      shiny::textInput("setup_species", "\u5206\u6790\u7c7b\u7fa4\uff08\u82f1\u6587\u6807\u8bc6\uff09", defaults$species),
      shiny::textInput("setup_domain_mask", "\u7814\u7a76\u57df\u6805\u683c\u8def\u5f84\uff08\u6b63\u503c\u7f51\u683c\u6709\u6548\uff09", defaults$domain_mask %||% ""),
      shiny::textInput("setup_path", "\u5de5\u4f5c\u4e0e\u8f93\u51fa\u76ee\u5f55", defaults$path),
      shiny::tags$details(class = "cast-detail", shiny::tags$summary("\u5206\u6790\u8bbe\u7f6e"),
        shiny::checkboxGroupInput("setup_models", "\u6a21\u578b", choices = stats::setNames(c("rf", "maxent", "gam"), c("Random forest", "MaxEnt", "GAM")), selected = defaults$models, inline = TRUE),
        shiny::div(class = "cast-setup-grid",
          shiny::selectInput("setup_validation_target", "\u9a8c\u8bc1\u76ee\u6807",
            stats::setNames(c("within_domain", "spatial_transfer"), c("\u57df\u5185\u9884\u6d4b", "\u8de8\u533a\u57df\u5916\u63a8")),
            defaults$validation_target %||% "spatial_transfer"),
          shiny::textInput("setup_predictor_file", "\u5019\u9009\u53d8\u91cf CSV\uff08\u53ef\u9009\uff09", defaults$predictor_file %||% ""),
          shiny::textInput("setup_target_group", "\u540c\u7c7b\u8c03\u67e5\u80cc\u666f\u70b9\u6587\u4ef6\uff08\u53ef\u9009\uff09", defaults$target_group_file %||% ""),
          shiny::numericInput("setup_background", "\u80cc\u666f\u70b9\u6570\u91cf\uff08\u7559\u7a7a\u81ea\u52a8\uff09", defaults$background_points %||% NA_real_, min = 1L, step = 1000L),
          shiny::numericInput("setup_thin", "\u8ddd\u79bb\u7a00\u758f\u5316\uff08km\uff1b0 \u4e3a\u4e0d\u7a00\u758f\uff09", defaults$thin_km %||% 0, min = 0),
          shiny::numericInput("setup_coverage", "\u5019\u9009\u53d8\u91cf\u6700\u4f4e\u57df\u5185\u8986\u76d6\u7387\uff080\u20131\uff09", defaults$predictor_min_coverage %||% .95, min = 0, max = 1),
          shiny::selectInput("setup_select", "\u53d8\u91cf\u7b5b\u9009", c("Collinear + BIC" = "collinear_bic", "Collinear" = "collinear", "VIF" = "vif", "BIC (experimental)" = "bic", "Full set" = "full"), defaults$select_method %||% "collinear_bic"),
          shiny::conditionalPanel("input.setup_select == 'vif' || input.setup_select == 'collinear' || input.setup_select == 'collinear_bic'",
            shiny::numericInput("setup_vif", "VIF \u9608\u503c", defaults$vif_threshold %||% formals(cast_protocol)$select_vif_threshold, min = 1, step = 1)),
          shiny::selectInput("setup_missing", "\u7f3a\u5931\u73af\u5883\u6307\u6807", stats::setNames(c("complete_cases", "drop_predictors"), c("\u4fdd\u7559\u6307\u6807\uff0c\u53ea\u7528\u5b8c\u6574\u6837\u672c", "\u4e25\u683c\u5254\u9664\u7f3a\u5931\u6307\u6807\uff0c\u4fdd\u7559\u4f4d\u7f6e")), defaults$predictor_missing %||% "complete_cases"),
          shiny::selectInput("setup_block_method", "\u7a7a\u95f4\u5206\u5757",
            stats::setNames(c("auto", "blockcv", "grid"), c("\u81ea\u52a8", "blockCV", "\u5730\u7406\u7f51\u683c")),
            defaults$block_method %||% "auto"),
          shiny::conditionalPanel("input.setup_block_method == 'blockcv'",
            shiny::numericInput("setup_block_size", "\u5185\u5c42\u5757\u8fb9\u957f\uff08\u7c73\uff1b\u7559\u7a7a\u81ea\u52a8\uff09", defaults$block_size %||% NA_real_, min = 1),
            shiny::numericInput("setup_holdout_block_size", "\u5916\u5c42\u5757\u8fb9\u957f\uff08\u7c73\uff1b\u53ef\u7559\u7a7a\uff09", defaults$holdout_block_size %||% NA_real_, min = 1)),
          shiny::numericInput("setup_cv", "\u7a7a\u95f4\u4ea4\u53c9\u9a8c\u8bc1\u6298\u6570", defaults$cv_k, min = 3L, step = 1L),
          shiny::numericInput("setup_cores", "\u603b\u8ba1\u7b97\u7ebf\u7a0b", defaults$resources$cores, min = 1L, step = 1L),
          shiny::numericInput("setup_projection_cores", "\u60c5\u666f\u9884\u6d4b\u7ebf\u7a0b\uff08\u53ef\u7559\u7a7a\uff09", defaults$projection_cores %||% NA_real_, min = 1L, step = 1L),
          shiny::numericInput("setup_workers", "\u5e76\u884c\u60c5\u666f\u6570", defaults$resources$workers, min = 1L, step = 1L),
          shiny::numericInput("setup_memory", "\u603b\u5185\u5b58\u9884\u7b97 MB", defaults$resources$memory_mb, min = 256L, step = 512L),
          shiny::selectInput("setup_input", "\u8bb0\u5f55\u683c\u5f0f", c("Coordinates (lon, lat)" = "coordinates", "GBIF" = "gbif"),
            if (identical(defaults$input_type, "gbif") && !is.null(defaults$layer_manifest)) "gbif" else "coordinates"),
          shiny::textInput("setup_occurrence_crs", "\u5750\u6807\u7cfb\uff08\u7559\u7a7a\u4f7f\u7528\u63a9\u819c\u5750\u6807\u7cfb\uff09", defaults$occurrence_crs %||% ""))),
      shiny::div(class = "cast-export-actions",
        shiny::actionButton("check_inputs", "\u68c0\u67e5\u6570\u636e", class = "btn-outline-secondary", `data-cast-action` = ""),
        shiny::actionButton("start_analysis", "\u8fd0\u884c\u5b8c\u6574\u5206\u6790", class = "btn-primary", `data-cast-action` = "")),
      shiny::uiOutput("setup_summary"),
      shiny::tags$details(class = "cast-detail", shiny::tags$summary("\u8fd0\u884c\u65e5\u5fd7"), shiny::uiOutput("log"))))
}
