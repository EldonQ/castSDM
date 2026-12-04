# Bounded-height publication pages preserve every computed response curve.
.cast_figure_response_panel <- function(response, variables, title, caption) {
  response <- response[response$variable %in% variables, , drop = FALSE]
  plot(response, ensemble = FALSE) +
    ggplot2::facet_wrap(~variable, scales = "free", ncol = 3,
      labeller = ggplot2::as_labeller(.cast_figure_variable_labels)) +
    ggplot2::labs(title = title, caption = .cast_figure_wrap(caption)) + .cast_figure_theme() +
    ggplot2::theme(plot.margin = ggplot2::margin(6, 12, 6, 10))
}

# AI-assisted restoration; scope and verification: inst/AI_ASSISTANCE.md.
# Reuses the established package cartography and the original paper layouts.
.cast_figure_theme <- function() {
  theme_cast(base_size = 7) + ggplot2::theme(
    plot.title = ggplot2::element_text(size = 8, face = "bold"),
    plot.subtitle = ggplot2::element_text(size = 6.5),
    plot.caption = ggplot2::element_text(size = 6, hjust = 0),
    axis.text = ggplot2::element_text(size = 6),
    axis.title = ggplot2::element_text(size = 7),
    legend.text = ggplot2::element_text(size = 6),
    legend.title = ggplot2::element_text(size = 6.5),
    strip.text = ggplot2::element_text(size = 7),
    plot.tag = ggplot2::element_text(size = 9, face = "bold"),
    legend.position = "bottom")
}

.cast_figure_wrap <- function(x, width = 140) {
  if (is.null(x)) return(NULL)
  ratio <- getOption("castSDM.figure_width_mm", 183)/183
  paste(strwrap(x, max(25, floor(width*ratio))), collapse = "\n")
}

.cast_figure_annotation <- function(title, caption = NULL) {
  patchwork::plot_annotation(title = .cast_figure_wrap(title, 85),
    caption = .cast_figure_wrap(caption),
    tag_levels = "a", theme = .cast_figure_theme())
}

.cast_figure_variable_labels <- function(x) vapply(.cast_var_label(x), function(label)
  paste(strwrap(label, 24), collapse = "\n"), character(1))

.cast_figure_compact <- function(p, discrete = FALSE) {
  p + ggplot2::labs(caption = NULL) + ggplot2::guides(fill = if (discrete)
    ggplot2::guide_legend(ncol = 1, keyheight = grid::unit(3, "mm"), keywidth = grid::unit(3, "mm")) else
    ggplot2::guide_colourbar(barheight = grid::unit(22, "mm"), barwidth = grid::unit(3, "mm"))) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 7.5, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 6),
      legend.title = ggplot2::element_text(size = 6.5),
      legend.text = ggplot2::element_text(size = 6),
      plot.margin = ggplot2::margin(3, 4, 3, 3))
}

.cast_figure_bound <- function(paths, layers, signed = FALSE) {
  paths <- unique(unlist(paths, use.names = FALSE))
  cache <- getOption("castSDM.figure_display_cache")
  info <- file.info(paths)
  key <- paste0("bound_", .cast_digest(list(paths, info$size, as.numeric(info$mtime), layers, signed)))
  if (is.environment(cache) && !is.null(cache[[key]])) return(cache[[key]])
  values <- unlist(lapply(unique(paths), function(path) {
    r <- terra::rast(path); present <- intersect(layers, names(r))
    if (!length(present)) return(numeric())
    x <- terra::values(r[[present]], mat = FALSE); x[is.finite(x)]
  }), use.names = FALSE)
  if (!length(values)) return(if (signed) c(-.01, .01) else c(0, 1))
  upper <- max(.01, unname(stats::quantile(if (signed) abs(values) else values, .995, names = FALSE)))
  value <- if (signed) c(-upper, upper) else c(0, upper)
  if (is.environment(cache)) cache[[key]] <- value
  value
}

.cast_figure_map <- function(path, layer, title, basemap, kind = "continuous",
                             limits = NULL, legend = NULL, resolution = .02) {
  title <- paste(strwrap(title, width = 32), collapse = "\n")
  cache <- getOption("castSDM.figure_map_cache")
  info <- file.info(path)
  key <- .cast_digest(list(path, info$size, as.numeric(info$mtime), layer, basemap,
    kind, limits, legend, resolution, getOption("castSDM.font_family")))
  if (is.environment(cache) && identical(cache$key, key))
    return(cache$plot + ggplot2::labs(title = title))
  stack <- terra::rast(path)
  r <- stack[[layer]]
  d <- terra::as.data.frame(r, xy = TRUE, na.rm = TRUE)
  names(d) <- c("lon", "lat", "value")
  if (!nrow(d)) return(ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0,
    label = "Unassessed: no finite eligible cells", size = 2.5) +
    ggplot2::labs(title = title) + ggplot2::theme_void())
  categorical <- kind %in% c("range", "support", "positivity", "effect_tier", "novelty", "conflict", "context")
  subtitle <- NULL
  if (categorical) {
    levels <- if (kind == "range") c(-1, 0, 1, 2) else if (kind == "effect_tier") c(-1, 0, 1, 2) else
      if (kind == "context") c(-1, 0, 1, 2, 3) else
      if (kind %in% c("support", "positivity")) c(0, 1, 2) else c(0, 1)
    support_labels <- if (identical(legend, "Observed range"))
      c("Outside observed range", "Inside observed range", "Mixed native cells") else
      c("Outside quantile box", "Inside quantile box", "Mixed native cells")
    labels <- switch(kind,
      context = c("Consistent decrease", "No response", "Consistent increase", "Opposite signs", "One background zero"),
      range = c("Loss", "Stable absent", "Gain", "Stable present"),
      effect_tier = c("Positivity caution (AOA)", "Uncertain / noise-dominated",
        "High-confidence decrease", "High-confidence increase"),
      positivity = c("Outside multivariate AOA", "Inside multivariate positivity", "Mixed native cells"),
      support = support_labels, novelty = c("Within observed range", "Novel (MESS < 0)"),
      conflict = c("No opposite signs", "Positive/negative conflict"))
    colors <- switch(kind,
      context = c("#B35806", "#EDF2F4", "#2166AC", "#7B3294", "#999999"),
      range = c("#CB4335", "#F2F2F2", "#2E9E5B", "#2E86C1"),
      effect_tier = c("#F4A582", "#DFE4EA", "#B35806", "#2166AC"),
      positivity = c("#F4A582", "#0B3D5C", "#999999"),
      support = c("#F4A582", "#0B3D5C", "#999999"), novelty = c("#EDF2F4", "#0B3D5C"),
      conflict = c("#EDF2F4", "#B35806"))
    d$value <- factor(d$value, levels = levels, labels = labels)
    scale <- function(guide) ggplot2::scale_fill_manual(values = stats::setNames(colors, labels),
      drop = FALSE, na.translate = FALSE, na.value = NA, name = legend,
      guide = if (guide == "none") "none" else "legend")
  } else {
    signed <- identical(kind, "signed")
    if (is.null(limits)) limits <- if (signed) {
      hi <- max(.01, unname(stats::quantile(abs(d$value), .995, names = FALSE))); c(-hi, hi)
    } else c(0, max(.01, unname(stats::quantile(d$value, .995, names = FALSE))))
    clipped <- sum(d$value < limits[1] | d$value > limits[2])
    subtitle <- if (clipped) sprintf("Display limits [%s, %s]; %s cells colour-clipped", signif(limits[1], 3),
      signif(limits[2], 3), format(clipped, big.mark = ",")) else NULL
    scale <- if (signed) function(guide) ggplot2::scale_fill_gradient2(
      low = "#B35806", mid = "#F2F2F2", high = "#2166AC", midpoint = 0,
      limits = limits, oob = scales::squish, na.value = NA, name = legend,
      guide = if (guide == "none") "none" else "colourbar") else function(guide)
        ggplot2::scale_fill_gradientn(colours = c("#EDF2F4", "#9FD3DB", "#4FA3BE", "#256E92", "#0B3D5C"),
          limits = limits, oob = scales::squish, na.value = NA, name = legend,
          guide = if (guide == "none") "none" else "colourbar")
  }
  if (!is.null(subtitle)) subtitle <- paste(strwrap(subtitle, width = 34), collapse = "\n")
  p <- .cast_map_surface(d, "value", scale, title, subtitle = subtitle,
    legend_name = legend, cell_size = resolution, basemap = basemap, raster = TRUE)
  p <- .cast_figure_compact(p, categorical)
  # Keep a single panel in memory: shared current/common-support atlases reuse
  # its raster, basemap and inset, while each panel keeps its own title.
  if (is.environment(cache)) { cache$key <- key; cache$plot <- p }
  p
}

.cast_figure_refit_map <- function(locations, crs, basemap) {
  d <- locations[locations$in_common & is.finite(locations$refit_agreement), , drop = FALSE]
  if (!nrow(d)) return(ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0,
    label = "Unavailable: no common refit locations", size = 2.5) +
    ggplot2::labs(title = "Spatial-refit support for published map") + ggplot2::theme_void())
  points <- sf::st_as_sf(d, coords = c("lon", "lat"), crs = sf::st_crs(crs %||% 4326))
  points <- sf::st_transform(points, 4326)
  bm <- if (basemap == "none") NULL else load_basemap(basemap)
  p <- ggplot2::ggplot()
  if (!is.null(bm)) p <- p + ggplot2::geom_sf(data = bm, fill = "#F5F7FA",
    color = "#bdc3c7", linewidth = 0.2)
  p <- p + ggplot2::geom_sf(data = points,
    ggplot2::aes(fill = .data$refit_agreement), shape = 21, color = "white", size = 1.2) +
    ggplot2::scale_fill_gradient2(low = "#B35806", mid = "#F7F7F7", high = "#2166AC",
      midpoint = .5, limits = c(0, 1), breaks = c(0, .5, 1), labels = c("0", "0.5", "1"),
      oob = scales::squish, name = "Fold agreement") +
    ggplot2::labs(title = "Spatial refit agreement",
      subtitle = "Sign match at hold-out sites", x = NULL, y = NULL) +
    ggplot2::theme_void(base_size = 10, base_family = getOption("castSDM.font_family", "sans")) +
    ggplot2::theme(text = ggplot2::element_text(family = getOption("castSDM.font_family", "sans")),
      plot.title = ggplot2::element_text(face = "bold", hjust = .5, size = 8),
      plot.subtitle = ggplot2::element_text(hjust = .5, color = "grey40", size = 6.5),
      legend.title = ggplot2::element_text(size = 6.5), legend.text = ggplot2::element_text(size = 6),
      legend.position = "bottom", plot.margin = ggplot2::margin(4, 8, 4, 6))
  p <- .add_china_dashline(p, basemap)
  pts_xy <- as.data.frame(sf::st_coordinates(points))
  names(pts_xy) <- c("lon", "lat")
  p <- .add_china_outline(p, basemap) + .coord_for_map(basemap, data = pts_xy)
  .cast_figure_compact(p) + ggplot2::guides(fill = ggplot2::guide_colourbar(
    direction = "horizontal", title.position = "top", barwidth = grid::unit(23, "mm"),
    barheight = grid::unit(2.5, "mm")))
}

.cast_figure_scenarios <- function(d) {
  s <- as.character(d$scenario)
  d$ssp <- ifelse(grepl("ssp[0-9]+", s), toupper(sub(".*(ssp[0-9]+).*", "\\1", s)), s)
  d$period <- ifelse(grepl("[0-9]{4}_[0-9]{4}$", s), sub(".*([0-9]{4})_([0-9]{4})$", "\\1-\\2", s), s)
  d$period <- factor(d$period, levels = sort(unique(d$period)))
  d
}

.cast_figure_scenario_colors <- function(groups) {
  colors <- c(SSP126 = "#009E73", SSP245 = "#E69F00", SSP370 = "#D55E00", SSP585 = "#CC79A7")
  other <- setdiff(unique(as.character(groups)), names(colors))
  if (length(other)) colors <- c(colors, stats::setNames(grDevices::hcl.colors(length(other), "Dark 3"), other))
  colors
}

.cast_figure_scenario_label <- function(scenario) {
  if (!grepl("_ssp[0-9]+_[0-9]{4}_[0-9]{4}$", scenario)) return(gsub("_", " ", scenario))
  parts <- regmatches(scenario, regexec("^(.*)_(ssp[0-9]+)_([0-9]{4})_([0-9]{4})$", scenario))[[1L]]
  paste(toupper(gsub("_", "-", sub("^joint_", "", parts[2L]))),
    toupper(parts[3L]), paste(parts[4L], parts[5L], sep = "-"))
}

.cast_figure_trend <- function(data, components = c("climate_main", "lulc_main", "joint_change"),
                               y = "pct_of_current", title = "Thresholded range change", domain = NULL,
                               group_labels = c("First group", "Second group")) {
  components <- intersect(components, unique(data$component))
  d <- data[data$component %in% components, , drop = FALSE]
  if (!is.null(domain) && "domain" %in% names(d)) d <- d[d$domain %in% domain, , drop = FALSE]
  d <- .cast_figure_scenarios(d)
  labels <- c(climate_main = paste(group_labels[1L], "baseline effect"),
    lulc_main = paste(group_labels[2L], "baseline effect"), joint_change = "Future change", interaction = "Interaction",
    climate_conditional = paste(group_labels[1L], "conditional effect"),
    lulc_conditional = paste(group_labels[2L], "conditional effect"),
    climate_average = paste(group_labels[1L], "average effect"),
    lulc_average = paste(group_labels[2L], "average effect"))
  d$component_label <- factor(unname(labels[d$component]), levels = unname(labels[components]))
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$period, .data[[y]], colour = .data$ssp, group = .data$ssp)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .3, colour = "grey65") +
    (if (nlevels(d$period) > 1L) ggplot2::geom_line(linewidth = .5)) + ggplot2::geom_point(size = 1.4) +
    ggplot2::facet_wrap(~component_label, ncol = if (length(components) <= 3L) 1 else 2) +
    ggplot2::scale_colour_manual(values = .cast_figure_scenario_colors(d$ssp)) +
    ggplot2::labs(title = title, x = NULL, y = if (y == "pct_of_current") "Net range change (%)" else y,
      colour = NULL) + .cast_figure_theme()
  p
}

.cast_figure_performance <- function(data) {
  d <- data$curves
  roc <- ggplot2::ggplot(d, ggplot2::aes(.data$fpr, .data$recall,
    colour = .data$model, linetype = .data$dataset)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "grey70", linewidth = .3) +
    ggplot2::geom_line(linewidth = .45) + ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::scale_colour_brewer(palette = "Dark2") +
    ggplot2::labs(title = "ROC", x = "False positive rate", y = "True positive rate", colour = NULL, linetype = NULL)
  pr <- ggplot2::ggplot(d, ggplot2::aes(.data$recall, .data$precision,
    colour = .data$model, linetype = .data$dataset)) +
    ggplot2::geom_hline(data = unique(d[, c("dataset", "sampled_prevalence")]),
      ggplot2::aes(yintercept = .data$sampled_prevalence, linetype = .data$dataset),
      colour = "grey65", linewidth = .3, show.legend = FALSE) +
    ggplot2::geom_line(linewidth = .45) + ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::scale_colour_brewer(palette = "Dark2") +
    ggplot2::labs(title = "Precision-recall", x = "Recall", y = "Precision", colour = NULL, linetype = NULL)
  b <- data$reliability
  b <- b[b$n > 0 & b$dataset == "Hold-out", , drop = FALSE]
  calibration <- ggplot2::ggplot(b, ggplot2::aes(.data$mean_score,
    .data$sampled_positive_fraction, colour = .data$model)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "grey70", linewidth = .3) +
    ggplot2::geom_line(linewidth = .45) + ggplot2::geom_point(ggplot2::aes(size = .data$n)) +
    ggplot2::scale_colour_brewer(palette = "Dark2") + ggplot2::guides(size = "none", colour = "none") +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::labs(title = "Hold-out reliability\n(sampled responses)", x = "Mean predicted score",
      y = "Sampled positive fraction", colour = NULL)
  caption <- "Grey PR lines mark sampled positive fractions (AP baselines). OOF curves are descriptive; hold-out labels do not choose weights or thresholds. Reliability concerns sampled labels, not ecological occurrence probabilities."
  if ("legacy_clamp_mismatch" %in% data$diagnostics$notes$code) caption <- paste(caption,
    "Legacy validation was unclamped while maps were clamped; historical metrics are preserved.")
  patchwork::wrap_plots(roc, pr, calibration, ncol = 3, guides = "collect") +
    .cast_figure_annotation("Model performance and score interpretation",
      caption) & .cast_figure_theme()
}

.cast_figure_registry <- function(data, basemap) {
  cmp <- data$comparison; report <- data$scenario
  group_labels <- names(cmp$groups)
  if (length(group_labels) != 2L) group_labels <- c("First group", "Second group")
  group_labels <- vapply(group_labels, function(x) if (tolower(x) == "lulc") "LULC" else
    tools::toTitleCase(gsub("_", " ", x)), character(1))
  path <- data$displays[[report]]; att <- data$attribution
  suitability_limits <- local({
    value <- NULL
    function() {
      if (is.null(value)) value <<- if (length(data$displays))
        .cast_figure_bound(data$displays, c("current", "joint")) else c(0, 1)
      value
    }
  })
  paired <- identical(cmp$design, "paired")
  effects <- if (paired) "joint_change" else .cast_factorial_names()
  names_short <- c(current = "Current suitability", joint = "Joint future suitability",
    climate = paste(group_labels[1L], "only suitability"), lulc = paste(group_labels[2L], "only suitability"),
    climate_main = paste(group_labels[1L], "baseline effect"), lulc_main = paste(group_labels[2L], "baseline effect"),
    joint_change = "Joint suitability change", interaction = "Two-group interaction",
    climate_conditional = paste(group_labels[1L], "conditional effect"), lulc_conditional = paste(group_labels[2L], "conditional effect"),
    climate_average = paste(group_labels[1L], "average effect"), lulc_average = paste(group_labels[2L], "average effect"))
  if (paired) names_short[c("joint", "joint_change")] <- c("Future suitability", "Future suitability change")
  registry <- list()
  add <- function(name, build, height, available = TRUE, reason = "Required saved product is unavailable.") {
    registry[[name]] <<- list(build = build, height_mm = height, available = available, reason = reason)
  }
  map <- function(layer, title = unname(names_short[layer]), kind = "continuous", limits = NULL,
                  source = path, legend = "Suitability") .cast_figure_map(source, layer,
    title, basemap, kind, limits, legend, data$display_resolution)
  add("01_model_validation", function() {
    info <- data$folds
    cv <- data$cv
    if ("replicate" %in% names(cv$fold_metrics)) {
      cv$fold_metrics <- cv$fold_metrics[cv$fold_metrics$replicate == 1L, ]
      if (!is.null(cv$repeat_status)) cv$fold_status <- cv$repeat_status$status[cv$repeat_status$replicate == 1L]
    }
    p <- plot(cv, lon = info$lon, lat = info$lat, basemap = basemap, metric = "auc")
    p & .cast_figure_theme()
  }, 100, !is.null(data$cv))
  has_tier <- !is.null(path) && "effect_tier" %in% names(terra::rast(path))
  add("02_habitat_change", function() {
    plots <- list(map("current", limits = suitability_limits()), map("joint", limits = suitability_limits()),
      map("joint_change", kind = "signed", legend = "Future - current"))
    cred_note <- NULL
    if (has_tier) {
      plots[[4L]] <- map("effect_tier", "Credible counterfactual effect", kind = "effect_tier",
        legend = "Effect tier")
      if (is.data.frame(cmp$credibility)) {
        cr <- cmp$credibility[cmp$credibility$scenario == report, , drop = FALSE]
        if (nrow(cr)) cred_note <- sprintf(
          "Credible tiers: %.1f%% high-confidence (%.1f%% increase, %.1f%% decrease), %.1f%% uncertain/noise-dominated, %.1f%% positivity caution.",
          100 * cr$share_confident_total[1L], 100 * cr$share_confident_increase[1L],
          100 * cr$share_confident_decrease[1L], 100 * cr$share_uncertain[1L],
          100 * cr$share_positivity_caution[1L])
      }
    }
    change <- cmp$summary[cmp$summary$scenario == report & cmp$summary$component == "joint_change", ]
    magnitude <- if (length(change$mean_abs) == 1L && is.finite(change$mean_abs))
      sprintf("Mean absolute change per native cell is %.4g.", change$mean_abs)
    patchwork::wrap_plots(plots, ncol = if (has_tier) 2 else 3) + .cast_figure_annotation(
      if (!length(unlist(cmp$groups, use.names = FALSE))) "No changing predictor in the fitted model" else "Counterfactual habitat change and credible effect tiers",
      paste(c(paste0("Reporting scenario: ", report, ". Current and future share a suitability scale."),
        magnitude, cred_note,
        "High-confidence cells satisfy multivariate positivity, cross-model directional agreement, and |delta| > cross-model SD."), collapse = " "))
  }, if (has_tier) 118 else 76, !is.null(path))
  add("03_environmental_driver", function() {
    common <- !is.null(att$common_summary)
    source <- if (common) data$attribution_supported_display else data$attribution_display
    scope_summary <- if (common) att$common_summary else att$summary
    only <- scope_summary[scope_summary$contrast == "only", ]
    top <- data$focus_driver
    limits <- .cast_figure_bound(data$attribution_display, paste0("effect_", top), signed = TRUE)
    d <- data$diagnostics$response_spatial_sensitivity
    evidence <- "Spatial refit evidence is unavailable for this scenario."
    evidence_title <- NULL
    if (is.data.frame(d) && "n_direction_agree_when_selected" %in% names(d)) {
      d <- d[which(d$scenario == data$scenario & d$contrast == "only" &
        d$driver == top & d$model == "ensemble"), , drop = FALSE]
      if (nrow(d)) {
        agreement <- ifelse(is.na(d$n_direction_agree_when_selected), "unavailable",
          paste0(d$n_direction_agree_when_selected, "/", d$n_common))
        evidence_title <- paste0("(selected in ", d$n_driver_selected[1L], "/", d$n_available[1L], " spatial fits)")
        evidence <- paste0(ifelse(d$criterion == "observed_training_range",
            "Observed range", "Quantile envelope"), ": ", d$n_common, " common locations (",
            d$n_common_presence, " presences), same nonzero direction in selected fits ", agreement,
            ".", collapse = " ")
      }
    }
    response <- map(paste0("effect_", top),
      paste(c(paste("Only", .cast_var_label(top), "changes"), evidence_title), collapse = " "),
      "signed", limits, source = source, legend = "Suitability change")
    patchwork::wrap_plots(response) + .cast_figure_annotation("Where the fitted model responds",
      paste(if (common) sprintf("Displayed within paired quantile coverage (%s native cells).",
        format(only$n[match(top, only$driver)], big.mark = ",")) else "Displayed across the full paired domain.",
        if (common) "Uncoloured areas lack a mapped comparison under this criterion.",
        sprintf("Mean suitability change: %+.4f.", only$mean_signed[match(top, only$driver)]),
        evidence, "These contrasts describe model responses to the supplied environment."))
  }, 125, !is.null(att) && length(att$drivers) > 0L && !is.null(data$attribution_display) &&
      (is.null(att$common_summary) || !is.null(data$attribution_supported_display)) &&
      (is.null(att$common_summary) || any(att$common_summary$n > 0)),
    if (!length(unlist(cmp$groups, use.names = FALSE))) "No fitted predictor changes in the supplied scenario; per-factor scenario maps are inapplicable." else
      if (is.null(att) && !any(data$notes$product == "03_environmental_driver"))
        "On demand. Select an environmental variable in Shiny or request figure 03 through the replot entry." else
        "The supported response map needs raw scenario predictors and a nonempty common coverage domain.")
  has_pos <- !is.null(path) && "positivity" %in% names(terra::rast(path))
  add("04_support_and_disagreement", function() {
    range_support <- is.data.frame(cmp$support_scope) && nrow(cmp$support_scope) &&
      all(cmp$support_scope$criterion == "observed_training_range")
    if (has_pos) {
      support_panel <- map("positivity", "Multivariate positivity (AOA)", "positivity",
        legend = "Multivariate positivity")
      support_note <- "Multivariate positivity combines regularized Mahalanobis overlap (Tukey upper fence in training predictor space) with marginal support across current and future environments."
    } else {
      support_title <- if (range_support) "Training observed range" else "Training quantile envelope"
      support_legend <- if (range_support) "Observed range" else "Quantile envelope"
      support_panel <- map("support", support_title, "support", legend = support_legend)
      support_note <- if (range_support)
        "The observed training range screens marginal extrapolation; it does not establish joint support or AOA." else
        "The central marginal-quantile envelope screens tails on raw inputs; outside it need not mean outside observed training ranges."
    }
    plots <- list(support_panel,
      map("sd_joint_change", "Paired cross-model disagreement", limits = .cast_figure_bound(path, "sd_joint_change"),
        legend = "SD of change"))
    refit_note <- NULL
    refit <- data$diagnostics$response_refit_locations
    if (is.data.frame(refit) && any(refit$scenario == report)) {
      refit <- refit[refit$scenario == report, , drop = FALSE]
      plots[[3L]] <- .cast_figure_refit_map(refit, data$coords_crs, basemap)
      summary <- data$diagnostics$response_spatial_sensitivity
      row <- summary[summary$scenario == report & summary$contrast == "total" &
        summary$model == "ensemble" & summary$criterion == "observed_training_range", , drop = FALSE]
      if (nrow(row) && all(is.finite(unlist(row[c("reference_agreement_mean",
          "reference_all_agree_fraction", "reference_majority_oppose_fraction")]))))
        refit_note <- sprintf("Across %s hold-out sites within every refit's observed ranges, the mean match with the published sign is %.0f%%. All folds match at %.0f%% of sites and a majority oppose it at %.0f%%.",
          format(row$reference_n_common, big.mark = ","), 100*row$reference_agreement_mean,
          100*row$reference_all_agree_fraction, 100*row$reference_majority_oppose_fraction)
    }
    patchwork::wrap_plots(plots, ncol = length(plots)) + .cast_figure_annotation(
      "Where counterfactual interpretation needs caution",
      paste(support_note, refit_note,
        "Grey cells mix native positivity classes. SD of paired model changes is not a confidence interval. Uncoloured basemap areas are unpredicted geographic context."))
  }, 82, !is.null(path))
  if (!paired) add("05_factorial_attribution", function() {
    plots <- list(.cast_figure_trend(cmp$binary, c("climate_main", "lulc_main", "joint_change", "interaction"),
      title = "Factorial range contrasts", group_labels = group_labels), map("climate_main", kind = "signed", legend = "Suitability change"),
      map("lulc_main", kind = "signed", legend = "Suitability change"),
      map("interaction", kind = "signed", legend = "Suitability change"))
    patchwork::wrap_plots(plots, ncol = 2) + .cast_figure_annotation(
      paste("Paired scenario contrasts:", paste(group_labels, collapse = " and ")),
      "Baseline effects compare each partial scenario with current. Interaction = joint - first-only - second-only + current. Model-conditional contrasts, not identified ecological causation. Inspect average and conditional effects in the supplementary atlases.")
  }, 150, !is.null(path) && !is.null(cmp$binary))
  response_variables <- intersect(unlist(cmp$groups, use.names = FALSE), data$variables)
  if (!length(response_variables)) response_variables <- data$variables
  main_variables <- utils::head(response_variables, 12L)
  curve <- data$responses$ale %||% data$responses$pdp
  curve_type <- if (!is.null(data$responses$ale)) "ALE" else "PDP"
  add("06_response_curves", function() .cast_figure_response_panel(curve, main_variables,
    if (curve_type == "ALE") "Accumulated local effects" else "Partial dependence",
    paste("Reference rows:", data$response_reference_n,
      ". Scenario-changing predictors shown when available. Curves describe centred fitted-score responses, not causal effects.")),
    max(110, ceiling(length(main_variables)/3)*39), !is.null(curve))
  add("07_model_performance", function() .cast_figure_performance(data), 100,
    !is.null(data$curves) && !is.null(data$reliability))
  add("08_range_change_class", function() {
    layers <- names(terra::rast(path)); use <- intersect(c("range_class", "range_class_supported",
      "range_class_common_support"), layers)
    titles <- c(range_class = "Full domain", range_class_supported = "Scenario-supported domain",
      range_class_common_support = "All-scenario common support")
    plots <- lapply(use, function(layer) map(layer, titles[[layer]], "range", legend = "Range change"))
    maps <- patchwork::wrap_plots(plots, ncol = length(plots))
    panel <- patchwork::wrap_plots(maps, .cast_figure_trend(cmp$binary, group_labels = group_labels),
      ncol = 1, heights = c(1, .7))
    panel + .cast_figure_annotation(
      "Thresholded range loss, gain and persistence",
      sprintf("Classification uses native-grid current/future scores >= %.6g before any display reprojection. Supported-domain panels exclude unsupported cells; the full domain retains them.", cmp$threshold))
  }, 145, !is.null(path) && "range_class" %in% names(terra::rast(path)))
  add("09_extrapolation_mess", function() {
    patchwork::wrap_plots(map("novel_current", "Current environmental novelty", "novelty", legend = "MESS < 0", source = data$mess_display),
      map("novel_future", "Future environmental novelty", "novelty", legend = "MESS < 0", source = data$mess_display), ncol = 2) +
      .cast_figure_annotation("Environmental novelty beyond the training envelope",
        "MESS is calculated on original native-grid predictors. MESS < 0 indicates at least one out-of-range predictor. This is distinct from marginal quantile support and multivariate AOA.")
  }, 110, !is.null(data$mess_display),
    "Raw predictor stacks or a saved MESS diagnostic product are required.")
  add("10_future_suitability", function() {
    plots <- lapply(names(data$displays), function(s) map("joint", .cast_figure_scenario_label(s),
      limits = suitability_limits(), source = data$displays[[s]]))
    patchwork::wrap_plots(plots, ncol = min(3L, length(plots))) +
      .cast_figure_annotation(if (!length(unlist(cmp$groups, use.names = FALSE))) "Model cannot evaluate the supplied climate changes" else "Future suitability across every requested scenario",
        "All panels use the same colour limits and frozen model weights. Uncoloured basemap areas provide geographic context. Source scenario inputs and time matching are recorded by the workflow.")
  }, max(90, ceiling(length(data$displays)/3)*65), length(data$displays) > 0)
  add("11_variable_selection", function() {
    counts <- data.frame(status = c("Eligible", "Retained", "Excluded"),
      n = c(sum(data$screen$scores$eligible %||% rep(TRUE, nrow(data$screen$scores))),
        length(data$screen$selected), nrow(data$screen$scores)-length(data$screen$selected)))
    a <- ggplot2::ggplot(counts, ggplot2::aes(.data$status, .data$n)) +
      ggplot2::geom_col(fill = "#4FA3BE", width = .65) +
      ggplot2::geom_text(ggplot2::aes(label = .data$n), vjust = -.3, size = 3) +
      ggplot2::labs(title = "Screening summary", x = NULL, y = "Predictors",
        subtitle = paste("Method:", data$screen$method)) + .cast_figure_theme()
    freq <- data$cv$selection_freq
    counts <- stats::aggregate(list(n = freq$variable), list(frequency = freq$freq), length)
    b <- ggplot2::ggplot(counts, ggplot2::aes(factor(.data$frequency), .data$n)) +
      ggplot2::geom_col(fill = "#256E92", width = .72) +
      ggplot2::geom_text(ggplot2::aes(label = .data$n), vjust = -.3, size = 3) +
      ggplot2::labs(title = "Spatial-fold selection stability", x = "Selection frequency", y = "Predictors") +
      .cast_figure_theme()
    patchwork::wrap_plots(a, b, ncol = 2) + .cast_figure_annotation(
      "Variable screening and selection stability", "Overview counts every predictor in the saved fold-frequency table, including zero-frequency candidates in current runs. Per-variable results remain in the S_selection and S_stability catalogues and source tables. VIF and inclusion frequency are not ecological importance.")
  }, 190,
    !is.null(data$screen) && !is.null(data$cv$selection_freq))
  add("12_threshold_sensitivity", function() {
    d <- data$thresholds[data$thresholds$component == "joint_change", ]; d <- .cast_figure_scenarios(d)
    d$threshold_label <- factor(signif(d$threshold, 4))
    ggplot2::ggplot(d, ggplot2::aes(.data$period, .data$pct_of_current, colour = .data$ssp,
      group = interaction(.data$ssp, .data$threshold_label), linetype = .data$threshold_label)) +
      ggplot2::geom_hline(yintercept = 0, linewidth = .3, colour = "grey65") +
      (if (nlevels(d$period) > 1L) ggplot2::geom_line(linewidth = .45)) + ggplot2::geom_point(size = 1.2) +
      ggplot2::facet_wrap(~domain, ncol = 1) +
      ggplot2::scale_colour_manual(values = .cast_figure_scenario_colors(d$ssp)) +
      ggplot2::labs(title = "Threshold and support sensitivity", x = NULL, y = "Net range change (%)",
        colour = NULL, linetype = "Threshold", caption = .cast_figure_wrap("Each threshold/domain has its own explicitly recorded native-grid denominator. No threshold is selected from these future projections.")) + .cast_figure_theme()
  }, 145, !is.null(data$thresholds))
  add("13_model_weights_and_scores", function() {
    d <- data.frame(model = names(cmp$weights), weight = as.numeric(cmp$weights))
    a <- ggplot2::ggplot(d, ggplot2::aes(.data$model, .data$weight)) +
      ggplot2::geom_col(fill = "#256E92", width = .65) + ggplot2::labs(title = "Frozen model weights", x = NULL, y = "Weight")
    e <- data$diagnostics$holdout
    b <- ggplot2::ggplot(e, ggplot2::aes(stats::reorder(.data$model, .data$brier), .data$brier)) +
      ggplot2::geom_col(fill = "#4FA3BE", width = .65) + ggplot2::coord_flip() +
      ggplot2::labs(title = "Hold-out sampled-response Brier score", x = NULL, y = "Brier score")
    patchwork::wrap_plots(a, b, ncol = 2) + .cast_figure_annotation(
      "Ensemble policy and sampled-response loss", "Weights are frozen from training CV. The constant baseline uses training prevalence. Brier score concerns sampled labels, not calibrated ecological occurrence probability.") & .cast_figure_theme()
  }, 100, length(cmp$weights) > 0 && !is.null(data$diagnostics$holdout))
  add("14_fixed_response_profiles", function() .cast_figure_response_panel(data$responses$fixed,
    main_variables, "Fixed response profiles",
    "Other predictors are held at training medians. Fixed profiles and ALE describe fitted responses; they do not identify causal effects."),
    max(110, ceiling(length(main_variables)/3)*39), !is.null(data$responses$fixed))
  for (kind in c(tolower(curve_type), "fixed")) {
    response <- if (kind == "fixed") data$responses$fixed else curve
    if (is.null(response)) next
    if (!all(data$variables %in% unique(response$variable))) next
    variables <- intersect(data$variables, unique(response$variable))
    pages <- split(variables, ceiling(seq_along(variables)/12L))
    for (page in seq_along(pages)) local({
      number <- page; subset <- pages[[number]]; value <- response; label <- kind
      total <- length(pages)
      add(sprintf("R_%s_%02d", label, number), function() .cast_figure_response_panel(value,
        subset, sprintf("Complete %s responses: page %d of %d", toupper(label), number, total),
        "Every fitted predictor is retained across the atlas pages. Page size is a display setting and does not select model variables. Curves are model-conditional, not causal."),
        max(110, ceiling(length(subset)/3)*39))
    })
  }
  add("15_area_of_applicability", function() {
    a <- data$cv$aoa
    caption <- "The dashed line is the recorded training-side AOA threshold. OOF diagnostics refer to repeat 1 and do not by themselves explain a weak spatial fold."
    if (length(data$training_version) == 1L && !is.na(data$training_version) &&
        utils::compareVersion(data$training_version, "0.27.0") < 0)
      caption <- paste(caption, "Stored legacy AOA; version 0.27 corrected nearest-neighbour distances. Recompute before scientific interpretation.")
    d <- rbind(data.frame(di = a$di_train, set = "Training"), data.frame(di = a$di_oof, set = "Training OOF"))
    d <- d[is.finite(d$di), ]
    ggplot2::ggplot(d, ggplot2::aes(.data$di, colour = .data$set)) +
      ggplot2::stat_ecdf(linewidth = .5) + ggplot2::geom_vline(xintercept = a$threshold, linetype = 2, colour = "#B35806") +
      ggplot2::labs(title = "Area-of-applicability calibration", x = "Dissimilarity index", y = "Empirical cumulative fraction",
        colour = NULL, caption = .cast_figure_wrap(caption)) + .cast_figure_theme()
  }, 95, !is.null(data$cv$aoa) && is.finite(data$cv$aoa$threshold %||% NA_real_))
  if (!is.null(data$screen) && is.data.frame(data$screen$scores)) {
    scored <- plot(data$screen, top = NULL)$data
    pages <- split(seq_len(nrow(scored)), ceiling(seq_len(nrow(scored))/25L))
    for (page in seq_along(pages)) local({
      number <- page; rows <- pages[[number]]
      add(sprintf("S_selection_%02d", number), function() {
        screen <- data$screen
        screen$scores <- screen$scores[match(scored$variable[rows], screen$scores$variable), , drop = FALSE]
        plot(screen, top = NULL) + .cast_figure_theme() +
          ggplot2::scale_y_discrete(labels = .cast_figure_variable_labels) +
          ggplot2::labs(title = sprintf("Complete screening ranks: page %d of %d", number, length(pages)),
            subtitle = sprintf("Ranks %d-%d of %d scored predictors", min(rows), max(rows), nrow(scored)),
            caption = .cast_figure_wrap("Every scored predictor is retained across these pages. Scores describe fitted selector components (historical screens retain their original score definitions); original values and qualification exclusions remain in screening.csv. Display ordering does not determine the selected set or identify causal importance."))
      }, max(100, length(rows)*7+45))
    })
  }
  if (is.data.frame(data$cv$selection_freq) && nrow(data$cv$selection_freq)) {
    freq <- data$cv$selection_freq
    pages <- split(seq_len(nrow(freq)), ceiling(seq_len(nrow(freq))/25L))
    for (page in seq_along(pages)) local({
      number <- page; d <- freq[pages[[number]], , drop = FALSE]
      add(sprintf("S_stability_%02d", number), function()
        ggplot2::ggplot(d, ggplot2::aes(.data$freq, stats::reorder(.data$variable, .data$freq))) +
          ggplot2::geom_col(fill = "#256E92", width = .72) +
          ggplot2::scale_y_discrete(labels = .cast_figure_variable_labels) +
          ggplot2::labs(title = sprintf("Complete fold inclusion: page %d of %d", number, length(pages)),
            x = "Selection frequency", y = NULL) + .cast_figure_theme(),
        max(100, nrow(d)*7+35))
    })
  }
  if (length(data$displays)) {
    layers <- names(terra::rast(path))
    atlas_layers <- setdiff(layers, c("current", "joint",
      "novel_current", "novel_future", "mess_current", "mess_future"))
    for (layer in atlas_layers) local({
      v <- layer
      available <- data$displays[vapply(data$displays, function(p) v %in% names(terra::rast(p)), logical(1))]
      shared_baseline <- identical(cmp$domain, "common") &&
        (startsWith(v, "current_") || v == "common_support")
      if (shared_baseline) available <- available[1L]
      kind <- if (startsWith(v, "range_class")) "range" else if (v %in% effects || startsWith(v, "change_")) "signed" else if (v %in% c("support", "common_support")) "support" else
        if (v == "sign_conflict_joint") "conflict" else "continuous"
      add(paste0("S_", v), function() {
        limits <- if (kind %in% c("continuous", "signed")) .cast_figure_bound(available, v, kind == "signed") else NULL
        plots <- lapply(names(available), function(s) map(v,
          if (shared_baseline) { if (v == "common_support") "Shared common support" else "Shared current baseline" } else .cast_figure_scenario_label(s), kind,
          limits, source = available[[s]], legend = gsub("_", " ", v)))
        patchwork::wrap_plots(plots, ncol = min(3L, length(plots))) +
          .cast_figure_annotation(gsub("_", " ", v),
            if (shared_baseline) "The frozen current model or common support domain is identical across futures and is drawn once. Native rasters and source tables are retained." else
              "Every requested scenario is retained; shared display limits. Native values and domain denominators are preserved in source tables. SD and sign agreement describe model disagreement, not statistical confidence.")
      }, max(90, ceiling(length(available)/3)*65),
      available = !startsWith(v, "sd_") || length(cmp$weights) > 1L,
      reason = "Cross-model SD is unassessed with fewer than two positive-weight models.")
    })
  }
  if (!is.null(data$attribution_display)) for (driver in att$drivers) local({
    v <- driver
    add(paste0("D_", v), function() {
      layers <- paste0(c("effect_", "retained_"), v)
      limits <- .cast_figure_bound(data$attribution_display, layers, TRUE)
      plots <- lapply(seq_along(layers), function(i) map(layers[i],
        paste(c("Driver-only:", "Retained-driver:")[i], .cast_var_label(v)), "signed", limits,
        source = data$attribution_display, legend = "Suitability change"))
      patchwork::wrap_plots(plots, ncol = 2) + .cast_figure_annotation(.cast_var_label(v),
        "Frozen-model single-driver scenario contrasts. No refit or probability recalibration; static inputs remain current.")
    }, 105)
    needed <- paste0(c("context_direction_", "context_gap_", "effect_agreement_", "retained_agreement_"), v)
    add(paste0("E_", v), function() {
      source <- data$attribution_supported_display
      gap <- .cast_figure_bound(source, needed[2L], TRUE)
      plots <- list(
        map(needed[1L], "Response direction in both backgrounds", "context",
          source = source, legend = "Background consistency"),
        map(needed[2L], "Difference between background responses", "signed", gap,
          source = source, legend = "Response difference"),
        map(needed[3L], "Engine agreement: current background", limits = c(0, 1),
          source = source, legend = "Agreement fraction"),
        map(needed[4L], "Engine agreement: future background", limits = c(0, 1),
          source = source, legend = "Agreement fraction"))
      patchwork::wrap_plots(plots, ncol = 2) + .cast_figure_annotation(
        paste("Environmental response consistency:", .cast_var_label(v)),
        "The same factor is compared in current and future backgrounds. Both-background range support is applied on the native grid before display aggregation. Sign reversals indicate background dependence; engine agreement is descriptive, not confidence or causal identification. Counts and denominators are in response_consistency.csv.")
    }, 165, !is.null(data$attribution_supported_display) &&
      all(needed %in% names(terra::rast(data$attribution_supported_display))),
      "Background consistency requires diagnostics = TRUE and rebuilt native-masked figure data.")
  })
  registry
}
