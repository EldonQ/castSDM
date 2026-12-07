# Shared cartographic renderer; preserves explicit cell size and package assets.
.cast_regular_raster_grid <- function(df, cell_size) {
  if (is.null(cell_size) || nrow(df) < 2L ||
      any(!is.finite(df$lon) | !is.finite(df$lat))) return(NULL)
  dx <- cell_size[1]; dy <- utils::tail(cell_size, 1)
  regular <- function(x, step) {
    d <- diff(sort(unique(x)))
    length(d) && all(abs(d/step-round(d/step)) < 1e-5)
  }
  if (!regular(df$lon, dx) || !regular(df$lat, dy)) return(NULL)
  # Transparent anchors retain fully absent grid rows/columns without
  # inventing values or allocating a second complete Cartesian table.
  x0 <- min(df$lon); y0 <- min(df$lat)
  ix <- round((df$lon-x0)/dx); iy <- round((df$lat-y0)/dy)
  missing_x <- setdiff(seq.int(0L, max(ix)), unique(ix))
  missing_y <- setdiff(seq.int(0L, max(iy)), unique(iy))
  n <- length(missing_x)+length(missing_y)
  if (n) {
    anchors <- df[rep(NA_integer_, n), , drop = FALSE]
    anchors$lon <- c(x0+missing_x*dx, rep(x0, length(missing_y)))
    anchors$lat <- c(rep(y0, length(missing_x)), y0+missing_y*dy)
    df <- rbind(df, anchors)
  }
  df
}

.cast_map_surface <- function(df, value_col, scale_fn, title, subtitle = NULL,
                             legend_name = NULL,
                             bg = .cast_map_bg(), boundary = NULL,
                             bounds = NULL, context = 0, feather = 0,
                             alpha_col = NULL, cell_size = 0.02,
                             basemap = "world", raster = FALSE) {
  outside <- NULL
  if (".inside" %in% names(df)) {
    outside <- df[!df$.inside, , drop = FALSE]
    df <- df[df$.inside, , drop = FALSE]
  }
  bm <- if (basemap == "none") NULL else load_basemap(basemap)
  if (!is.null(bm) && !is.null(boundary)) {
    boundary <- sf::st_transform(boundary, 4326)
    bm <- suppressWarnings(sf::st_intersection(bm, boundary))
  }
  p <- ggplot2::ggplot()
  if (!is.null(bm)) {
    p <- p + ggplot2::geom_sf(data = bm, fill = bg, color = "#bdc3c7", linewidth = 0.2)
  }
  if (!is.null(outside) && nrow(outside) && context > 0) {
    p <- p + ggplot2::geom_tile(data = outside,
      ggplot2::aes(x = .data$lon, y = .data$lat), fill = "#FFFFFF",
      alpha = context, width = cell_size[1], height = utils::tail(cell_size, 1))
  }
  map_aes <- if (!is.null(alpha_col) && alpha_col %in% names(df)) {
    ggplot2::aes(x = .data$lon, y = .data$lat, fill = .data[[value_col]],
                 alpha = .data[[alpha_col]])
  } else if (!is.null(feather) && feather > 0 && ".dist_deg" %in% names(df)) {
    ggplot2::aes(x = .data$lon, y = .data$lat, fill = .data[[value_col]],
                 alpha = .data$.dist_deg)
  } else {
    ggplot2::aes(x = .data$lon, y = .data$lat, fill = .data[[value_col]])
  }
  if (!is.null(alpha_col) && alpha_col %in% names(df)) {
    p <- p + ggplot2::scale_alpha_identity(guide = "none")
  }
  # Dense regular display grids are embedded as a raster in PDF; boundaries,
  # labels and legends remain vector. Sparse/nonregular inputs retain tiles.
  raster_df <- if (isTRUE(raster)) .cast_regular_raster_grid(df, cell_size)
  p <- p + if (!is.null(raster_df)) ggplot2::geom_raster(data = raster_df, mapping = map_aes,
    na.rm = TRUE, show.legend = TRUE) else
    ggplot2::geom_tile(data = df, mapping = map_aes,
      width = cell_size[1], height = utils::tail(cell_size, 1), show.legend = TRUE)
  p <- p + scale_fn("main")
  if (!is.null(boundary)) {
    p <- p + ggplot2::geom_sf(data = boundary, fill = NA,
      color = "#4D4D4D", linewidth = 0.3, linetype = "dashed")
  }
  if ((is.null(alpha_col) || !alpha_col %in% names(df)) &&
      !is.null(feather) && feather > 0 && ".dist_deg" %in% names(df)) {
    p <- p + ggplot2::scale_alpha(range = c(0, 1), limits = c(0, feather),
      guide = "none", na.value = 1, oob = scales::squish)
  }
  p <- p +
    ggplot2::labs(title = title, subtitle = subtitle, x = NULL, y = NULL,
                  fill = legend_name) +
    ggplot2::theme_void(base_size = 10,
      base_family = getOption("castSDM.font_family", "sans")) +
    ggplot2::theme(
      text = ggplot2::element_text(family = getOption("castSDM.font_family", "sans")),
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 8),
      plot.subtitle = ggplot2::element_text(hjust = 0.5, color = "grey40", size = 6.5),
      plot.background = ggplot2::element_rect(fill = "transparent", color = NA),
      panel.background = ggplot2::element_rect(fill = "transparent", color = NA),
      legend.background = ggplot2::element_rect(fill = "transparent", color = NA),
      legend.box.background = ggplot2::element_rect(fill = "transparent", color = NA),
      legend.title = ggplot2::element_text(size = 8, face = "bold"),
      legend.text = ggplot2::element_text(size = 7),
      legend.position = "right",
      legend.key.width = ggplot2::unit(0.5, "cm"),
      legend.key.height = ggplot2::unit(1.5, "cm"),
      plot.margin = ggplot2::margin(4, 12, 4, 6),
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank())
  p <- .add_china_dashline(p, basemap)
  p <- .add_china_outline(p, basemap)
  p <- p + if (!is.null(bounds)) {
    ggplot2::coord_sf(xlim = bounds[c(1L, 3L)], ylim = bounds[c(2L, 4L)],
                      expand = FALSE, label_graticule = "")
  } else {
    bb <- if (basemap == "china") .china_main_bounds() else .cast_data_bounds(df)
    if (is.null(bb)) {
      ggplot2::coord_sf(expand = FALSE, label_graticule = "")
    } else {
      ggplot2::coord_sf(xlim = bb[c(1L, 3L)], ylim = bb[c(2L, 4L)],
                        expand = FALSE, label_graticule = "")
    }
  }
  wrap_label <- function(x, width) {
    if (is.null(x)) return(NULL)
    lines <- strsplit(gsub("_", " ", x, fixed = TRUE), "\n", fixed = TRUE)[[1L]]
    paste(vapply(lines, function(line) paste(strwrap(line, width = width),
      collapse = "\n"), character(1)), collapse = "\n")
  }
  p <- p + ggplot2::labs(title = wrap_label(title, 48),
                         subtitle = wrap_label(subtitle, 72))
  .add_china_south_sea_inset(p, basemap, data = df, value_var = value_col,
    bg_fill = bg, raster = TRUE, scale = scale_fn("none"),
    cell_size = cell_size, alpha_col = alpha_col)
}

.cast_display_raster <- function(path, layer = 1L, res_deg = 0.02,
                                 method = "bilinear", mask = NULL,
                                 keep_outside = FALSE, feather_deg = 0) {
  rd <- terra::project(terra::rast(path)[[layer]], "EPSG:4326",
                       res = res_deg, method = method)
  df <- terra::as.data.frame(rd, xy = TRUE, na.rm = TRUE)
  names(df) <- c("lon", "lat", "val")
  if (!is.null(mask)) {
    inside <- try({
      m <- sf::st_within(
        sf::st_as_sf(data.frame(lon = df$lon, lat = df$lat),
                     coords = c("lon", "lat"), crs = 4326), mask, sparse = FALSE)
      as.logical(m[, 1L])
    }, silent = TRUE)
    if (!inherits(inside, "try-error") && length(inside) == nrow(df)) {
      df$.inside <- inside
      if (!keep_outside) df <- df[inside, , drop = FALSE]
      if (!is.null(feather_deg) && is.numeric(feather_deg) && feather_deg > 0) {
        pts <- sf::st_as_sf(data.frame(lon = df$lon, lat = df$lat),
                            coords = c("lon", "lat"), crs = 4326)
        bnd <- sf::st_cast(mask, "MULTILINESTRING")
        df$.dist_deg <- as.numeric(sf::st_distance(pts, bnd)) / 111320
      }
    } else {
      warning("study-area clip could not be applied to ", basename(path),
              " (inside length ", length(inside), " vs ", nrow(df),
              " cells); map shows the full prediction grid", call. = FALSE)
    }
  }
  df
}

.cast_plot_raster_layer <- function(path, layer, title, legend, signed = FALSE,
                                    limits = NULL, breaks = NULL, mask = NULL,
                                    boundary = NULL, bounds = NULL, feather = 0,
                                    method = c("bilinear", "near"), basemap = "world") {
  method <- match.arg(method)
  basemap <- match.arg(basemap, c("world", "china", "none"))
  if (is.null(path) || !file.exists(path)) stop("Missing raster for ", layer)
  df <- .cast_display_raster(path, layer = layer, method = method, mask = mask,
                             keep_outside = TRUE, feather_deg = feather)
  finite <- df$val[is.finite(df$val)]
  if (!length(finite)) {
    p <- ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0, y = 0, lineheight = 0.95, size = 2.4,
        colour = "grey30",
        label = paste0("Masked: no supported cells\n", layer)) +
      ggplot2::xlim(-0.5, 0.5) + ggplot2::ylim(-0.5, 0.5) +
      ggplot2::labs(title = title) +
      ggplot2::theme_void() +
      ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 8))
    return(p)
  }
  if (is.null(limits)) {
    bound <- unname(stats::quantile(abs(finite), 0.90, na.rm = TRUE))
    if (!is.finite(bound) || bound <= 0) bound <- max(abs(finite))
    if (!is.finite(bound) || bound == 0) bound <- 1e-6
    limits <- if (signed) c(-bound, bound) else c(0, bound)
    stretch_note <- sprintf("display clipped at p90 of |response| (%s)", format(bound, digits = 3))
  } else {
    stretch_note <- NULL
  }
  binary <- identical(method, "near") && !signed &&
    (identical(as.numeric(limits), c(0, 1)) ||
     (is.character(layer) && grepl("^(support|positivity)($|_)", layer))) &&
    all(finite %in% c(0, 1))
  if (binary) df$val <- factor(df$val, levels = c(0, 1))
  scale_fn <- if (binary) {
    function(guide) ggplot2::scale_fill_manual(
      values = c(`0` = "#EDF2F4", `1` = "#0B3D5C"),
      breaks = c("0", "1"), labels = c("Outside", "Inside"), drop = FALSE,
      na.value = NA, name = legend,
      guide = if (identical(guide, "none")) "none" else "legend")
  } else if (signed) {
    function(guide) ggplot2::scale_fill_gradient2(low = "#B35806", mid = "#F2F2F2",
      high = "#2166AC", midpoint = 0, limits = limits, oob = scales::squish,
      na.value = NA, name = legend,
      guide = if (identical(guide, "none")) "none" else "colourbar")
  } else {
    function(guide) ggplot2::scale_fill_gradientn(
      colours = c("#EDF2F4", "#9FD3DB", "#4FA3BE", "#256E92", "#0B3D5C"),
      limits = limits, breaks = breaks, oob = scales::squish, na.value = NA,
      name = legend, guide = if (identical(guide, "none")) "none" else "colourbar")
  }
  .cast_map_surface(df, "val", scale_fn, title,
    subtitle = paste(c(if (length(unique(finite)) == 1L)
      sprintf("Constant finite value: %g", finite[1]) else NULL, stretch_note),
      collapse = " | "),
    legend_name = legend, boundary = boundary, bounds = bounds, feather = feather,
    basemap = basemap, raster = TRUE)
}
