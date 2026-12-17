# Unified G-Computation Counterfactual Explanation & Statistical Uncertainty

#' Predict Both Probability and Link Scale for One Fitted Engine
#'
#' @param mdl_info A single engine entry from `fit$models`.
#' @param X_raw Imputed predictor data.frame (`env_vars`).
#' @param coords Optional `lon`/`lat` data.frame for spatial models.
#' @return A list with `prob` and `link` numeric vectors.
#' @keywords internal
#' @noRd
.cast_predict_link_and_prob <- function(mdl_info, X_raw, coords = NULL) {
  nm <- mdl_info$name %||% ""
  if (identical(nm, "smooth")) {
    m_list <- mdl_info$members
    if (!length(m_list)) {
      return(list(prob = rep(NA_real_, nrow(X_raw)), link = rep(NA_real_, nrow(X_raw))))
    }
    p_mat <- do.call(cbind, lapply(m_list, function(m) {
      as.numeric(predict_single_model(m, X_raw, coords = coords))
    }))
    prob <- rowMeans(p_mat, na.rm = TRUE)
    prob[!is.finite(prob)] <- NA_real_
    link <- stats::qlogis(pmin(pmax(prob, 1e-12), 1 - 1e-12))
    return(list(prob = prob, link = link))
  }

  prob <- as.numeric(predict_single_model(mdl_info, X_raw, coords = coords))
  offset <- mdl_info$offset %||% 0

  link <- if (is.null(mdl_info$model)) {
    rep(NA_real_, nrow(X_raw))
  } else if (identical(nm, "gam")) {
    tryCatch(
      as.numeric(stats::predict(mdl_info$model, newdata = X_raw, type = "link")) + offset,
      error = function(e) stats::qlogis(pmin(pmax(prob, 1e-12), 1 - 1e-12))
    )
  } else if (identical(nm, "maxent")) {
    tryCatch(
      as.numeric(stats::predict(mdl_info$model, X_raw, type = "link", clamp = FALSE)) + offset,
      error = function(e) stats::qlogis(pmin(pmax(prob, 1e-12), 1 - 1e-12))
    )
  } else if (identical(nm, "glm")) {
    tryCatch(
      suppressWarnings(as.numeric(stats::predict(mdl_info$model, newdata = X_raw, type = "link"))) + offset,
      error = function(e) stats::qlogis(pmin(pmax(prob, 1e-12), 1 - 1e-12))
    )
  } else if (identical(nm, "gbm")) {
    nt <- mdl_info$n_trees %||% mdl_info$model$n.trees %||% 300L
    tryCatch(
      as.numeric(gbm::predict.gbm(mdl_info$model, newdata = X_raw, n.trees = nt, type = "link")) + offset,
      error = function(e) stats::qlogis(pmin(pmax(prob, 1e-12), 1 - 1e-12))
    )
  } else {
    stats::qlogis(pmin(pmax(prob, 1e-12), 1 - 1e-12))
  }
  list(prob = prob, link = link)
}

#' Build Spatial-Block-Stratified Subsample Indices for Repeated Refitting
#'
#' Cycles through held-out spatial blocks and draws a presence/background
#' stratified subsample from the remaining training blocks.
#'
#' @keywords internal
#' @noRd
.cast_spatial_subsamples <- function(data,
                                     folds = NULL,
                                     n_boot = 20L,
                                     subsample_frac = 0.80,
                                     seed = 42L,
                                     response = "presence") {
  n <- nrow(data)
  y <- as.integer(data[[response]])
  pos_all <- which(y == 1L)
  bg_all <- which(y == 0L)

  if (is.null(folds) && all(c("lon", "lat") %in% names(data)) && n >= 50L) {
    xy <- scale(as.matrix(data[, c("lon", "lat"), drop = FALSE]))
    if (all(is.finite(xy)) && nrow(unique(xy)) >= 5L) {
      folds <- .cast_with_seed(seed, {
        stats::kmeans(xy, centers = 5L, nstart = 5L)$cluster
      })
    }
  }

  u_folds <- if (!is.null(folds) && length(folds) == n) {
    sort(unique(folds[is.finite(folds)]))
  } else {
    integer(0)
  }

  out <- vector("list", n_boot)
  for (b in seq_len(n_boot)) {
    out[[b]] <- .cast_with_seed(as.integer(seed) + b, {
      if (length(u_folds) >= 2L) {
        dk <- u_folds[((b - 1L) %% length(u_folds)) + 1L]
        keep <- folds != dk
        p_pool <- which(keep & y == 1L)
        b_pool <- which(keep & y == 0L)
        if (length(p_pool) < 15L) p_pool <- pos_all
        if (length(b_pool) < 15L) b_pool <- bg_all
      } else {
        p_pool <- pos_all
        b_pool <- bg_all
      }
      np <- min(length(p_pool), max(min(15L, length(p_pool)), as.integer(floor(subsample_frac * length(p_pool)))))
      nb <- min(length(b_pool), max(min(15L, length(b_pool)), as.integer(floor(subsample_frac * length(b_pool)))))
      idx <- c(sample(p_pool, np), sample(b_pool, nb))
      sort(idx)
    })
  }
  out
}

#' Resolve a Fitted SDM Engine or Refit It From Training Data
#'
#' @keywords internal
#' @noRd
.cast_resolve_engine <- function(fit,
                                 data,
                                 model_name,
                                 fixed_screen,
                                 response,
                                 seed,
                                 gam_backend = NULL) {
  if (identical(model_name, "smooth")) {
    sm_engines <- c("gam", "maxent", "glm")
    members <- list()
    for (sm in sm_engines) {
      pkg <- .cast_engine_package(sm)
      if (!is.null(pkg) && !requireNamespace(pkg, quietly = TRUE)) next
      sm_info <- .cast_resolve_engine(
        fit, data, sm, fixed_screen, response, seed,
        gam_backend = if (identical(sm, "gam")) gam_backend else NULL
      )
      if (!is.null(sm_info) && !is.null(sm_info$model)) {
        members[[sm]] <- sm_info
      }
    }
    if (!length(members)) return(NULL)
    return(list(
      name = "smooth",
      model = members,
      members = members,
      backend = gam_backend %||% fit$models$gam$backend %||% "bam"
    ))
  }

  info <- fit$models[[model_name]]
  if (!is.null(info) && !is.null(info$model)) return(info)

  fit_args <- list(
    data = data,
    screen = fixed_screen,
    models = model_name,
    response = response,
    seed = seed,
    verbose = FALSE
  )
  if (!is.null(gam_backend)) fit_args$gam_backend <- gam_backend

  refit <- tryCatch(do.call(cast_fit, fit_args), error = function(e) NULL)
  if (!is.null(refit)) refit$models[[model_name]] else NULL
}

#' Fit Spatial-Block-Stratified Repeated Refits for Primary Engine
#'
#' @keywords internal
#' @noRd
.cast_fit_refits <- function(data,
                             model,
                             fixed_screen,
                             folds,
                             n_boot,
                             subsample_frac,
                             seed,
                             response,
                             gam_backend) {
  if (n_boot <= 0L) return(list())
  sub_idx <- .cast_spatial_subsamples(
    data, folds = folds, n_boot = n_boot,
    subsample_frac = subsample_frac, seed = seed, response = response
  )
  boot_list <- list()
  if (identical(model, "smooth")) {
    sm_engines <- Filter(function(sm) {
      pkg <- .cast_engine_package(sm)
      is.null(pkg) || requireNamespace(pkg, quietly = TRUE)
    }, c("gam", "maxent", "glm"))
    for (b in seq_along(sub_idx)) {
      sub_df <- data[sub_idx[[b]], , drop = FALSE]
      fb <- tryCatch(
        cast_fit(sub_df, screen = fixed_screen, models = sm_engines, response = response,
                 gam_backend = gam_backend, seed = as.integer(seed) + b, verbose = FALSE),
        error = function(e) NULL
      )
      if (is.null(fb)) next
      members <- Filter(function(m) !is.null(m) && !is.null(m$model), fb$models[sm_engines])
      if (length(members) > 0L) {
        boot_list[[length(boot_list) + 1L]] <- list(
          name = "smooth",
          model = members,
          members = members
        )
      }
    }
    return(boot_list)
  }

  for (b in seq_along(sub_idx)) {
    sub_df <- data[sub_idx[[b]], , drop = FALSE]
    fb <- tryCatch(
      cast_fit(sub_df, screen = fixed_screen, models = model, response = response,
               gam_backend = gam_backend, seed = as.integer(seed) + b, verbose = FALSE),
      error = function(e) NULL
    )
    b_info <- if (!is.null(fb)) fb$models[[model]] else NULL
    if (!is.null(b_info) && !is.null(b_info$model)) {
      boot_list[[length(boot_list) + 1L]] <- b_info
    }
  }
  boot_list
}

#' Predict Counterfactual Shifts Across an Ensemble of Models
#'
#' @keywords internal
#' @noRd
.cast_collect_ensemble <- function(models,
                                   base_preds,
                                   X_cf,
                                   coords,
                                   primary_sign) {
  n_mod <- length(base_preds)
  n_obs <- nrow(X_cf)
  if (n_mod == 0L) {
    return(list(
      delta_mat = matrix(NA_real_, nrow = n_obs, ncol = 0L),
      sign_agreement = rep(NA_real_, n_obs)
    ))
  }

  delta_mat <- matrix(NA_real_, nrow = n_obs, ncol = n_mod)
  sign_mat <- matrix(FALSE, nrow = n_obs, ncol = n_mod)

  for (i in seq_len(n_mod)) {
    cf_i <- .cast_predict_link_and_prob(models[[i]], X_cf, coords = coords)
    delta_mat[, i] <- cf_i$prob - base_preds[[i]]$prob
    sign_mat[, i] <- sign(cf_i$link - base_preds[[i]]$link) == primary_sign
  }

  list(
    delta_mat = delta_mat,
    sign_agreement = rowMeans(sign_mat, na.rm = TRUE)
  )
}

#' Compute Row-Wise Empirical Quantiles, SD, and CI Direction
#'
#' @keywords internal
#' @noRd
.cast_bootstrap_ci <- function(delta_mat,
                               conf_level = 0.95,
                               ci_method = c("quantile", "normal")) {
  ci_method <- match.arg(ci_method)
  n_obs <- nrow(delta_mat)
  n_b <- ncol(delta_mat)
  if (n_b == 0L) {
    return(list(
      ci_lower = rep(NA_real_, n_obs),
      ci_upper = rep(NA_real_, n_obs),
      boot_se = rep(NA_real_, n_obs),
      direction = rep("uncertain", n_obs),
      direction_code = rep(0L, n_obs)
    ))
  }

  alpha <- 1 - conf_level
  probs <- c(alpha / 2, 1 - alpha / 2)
  z_crit <- stats::qnorm(1 - alpha / 2)
  ci_lower <- rep(NA_real_, n_obs)
  ci_upper <- rep(NA_real_, n_obs)
  boot_se <- rep(NA_real_, n_obs)

  for (r in seq_len(n_obs)) {
    v <- delta_mat[r, ]
    v <- v[is.finite(v)]
    if (length(v) >= 2L) {
      se_r <- stats::sd(v)
      boot_se[r] <- se_r
      if (identical(ci_method, "quantile")) {
        qs <- stats::quantile(v, probs = probs, na.rm = TRUE, names = FALSE)
        ci_lower[r] <- qs[1L]
        ci_upper[r] <- qs[2L]
      } else {
        m_r <- mean(v)
        ci_lower[r] <- m_r - z_crit * se_r
        ci_upper[r] <- m_r + z_crit * se_r
      }
    }
  }

  code <- ifelse(
    is.finite(ci_lower) & ci_lower > 0, 1L,
    ifelse(is.finite(ci_upper) & ci_upper < 0, -1L, 0L)
  )
  direction <- ifelse(
    code > 0L, "increase",
    ifelse(code < 0L, "decrease", "uncertain")
  )
  list(
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    boot_se = boot_se,
    direction = direction,
    direction_code = code
  )
}

#' Compute Row-Wise Cross-Model SD
#'
#' @keywords internal
#' @noRd
.cast_row_sd <- function(mat) {
  n_obs <- nrow(mat)
  if (ncol(mat) < 2L) return(rep(NA_real_, n_obs))
  out <- rep(NA_real_, n_obs)
  for (r in seq_len(n_obs)) {
    v <- mat[r, ]
    v <- v[is.finite(v)]
    if (length(v) >= 2L) out[r] <- stats::sd(v)
  }
  out
}

#' Shared Colorblind-Safe Palette for Statistical Direction Maps and Plots
#'
#' @keywords internal
#' @noRd
.cast_explain_palette <- function(conf_level = 0.95) {
  pct <- round(conf_level * 100)
  list(
    colors = c(
      increase = "#1B7837",
      uncertain = "#E5E7EB",
      decrease = "#762A83"
    ),
    labels = c(
      increase = sprintf("Increase (%d%% CI > 0)", pct),
      uncertain = "Uncertain (CI spans 0)",
      decrease = sprintf("Decrease (%d%% CI < 0)", pct)
    )
  )
}

#' Shared Map Surface Helper for Raster Explanations
#'
#' @keywords internal
#' @noRd
.cast_map_surface <- function(df,
                              val_col,
                              scale_fn,
                              title,
                              legend_name = NULL,
                              cell_size = NULL,
                              basemap = "none",
                              raster = TRUE) {
  p <- ggplot2::ggplot()
  if (!identical(basemap, "none") && requireNamespace("sf", quietly = TRUE)) {
    bm <- load_basemap(basemap)
    if (!is.null(bm)) {
      p <- p + ggplot2::geom_sf(data = bm, fill = "#F7F8F8", color = "#CBD5E1", linewidth = 0.25)
    }
  }
  if (isTRUE(raster) && !is.null(cell_size) && length(cell_size) >= 2L) {
    p <- p + ggplot2::geom_tile(
      data = df,
      ggplot2::aes(x = .data$lon, y = .data$lat, fill = .data[[val_col]]),
      width = cell_size[1L], height = utils::tail(cell_size, 1L)
    )
  } else {
    p <- p + ggplot2::geom_raster(
      data = df,
      ggplot2::aes(x = .data$lon, y = .data$lat, fill = .data[[val_col]])
    )
  }
  p <- p + scale_fn("legend") +
    ggplot2::labs(title = title, x = NULL, y = NULL) +
    ggplot2::theme_void(
      base_size = 10,
      base_family = getOption("castSDM.font_family", "sans")
    ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 10),
      legend.position = "right"
    )
  if (!identical(basemap, "none")) {
    p <- .add_china_dashline(p, basemap)
    p <- .add_china_outline(p, basemap) + .coord_for_map(basemap, data = df)
    p <- .add_china_south_sea_inset(
      p, basemap, data = df, value_var = val_col, raster = raster,
      cell_size = cell_size, scale = scale_fn("none")
    )
  } else {
    p <- p + ggplot2::coord_equal()
  }
  p
}

#' Validate and Align Raster Inputs for Counterfactual Mapping
#'
#' @keywords internal
#' @noRd
.cast_validate_explain_rasters <- function(current_raster,
                                           future_raster,
                                           env_vars,
                                           vars,
                                           mask) {
  if (is.character(current_raster)) current_raster <- terra::rast(current_raster)
  if (is.character(future_raster)) future_raster <- terra::rast(future_raster)
  if (!inherits(current_raster, "SpatRaster") || !inherits(future_raster, "SpatRaster")) {
    cli::cli_abort("{.arg current_raster} and {.arg future_raster} must be SpatRaster objects.")
  }

  miss_c <- setdiff(env_vars, names(current_raster))
  if (length(miss_c)) cli::cli_abort("{.arg current_raster} is missing fitted predictors: {.val {miss_c}}.")

  vars <- if (is.null(vars)) intersect(env_vars, names(future_raster)) else as.character(vars)
  if (!length(vars) || any(!vars %in% env_vars)) {
    cli::cli_abort("{.arg vars} must be non-empty and contained in fitted predictors.")
  }
  miss_f <- setdiff(vars, names(future_raster))
  if (length(miss_f)) cli::cli_abort("{.arg future_raster} is missing: {.val {miss_f}}.")

  r_c <- current_raster[[env_vars]]
  r_f <- future_raster[[vars]]
  if (!isTRUE(terra::compareGeom(r_c[[1L]], r_f[[1L]], stopOnError = FALSE))) {
    cli::cli_abort("{.arg future_raster} geometry does not match {.arg current_raster}.")
  }
  if (!is.null(mask)) {
    if (is.character(mask)) mask <- terra::rast(mask)
    if (!isTRUE(terra::compareGeom(r_c[[1L]], mask[[1L]], stopOnError = FALSE))) {
      cli::cli_abort("{.arg mask} geometry does not match {.arg current_raster}.")
    }
  }

  list(r_c = r_c, r_f = r_f, vars = vars, mask = mask)
}

#' Resolve Object, Training Data, Folds, Models, and Bootstrapped Refits
#'
#' @keywords internal
#' @noRd
.cast_prepare_explain <- function(object,
                                  data = NULL,
                                  model = "smooth",
                                  peer_models = NULL,
                                  n_boot = 50L,
                                  folds = NULL,
                                  conf_level = 0.95,
                                  ci_method = c("quantile", "normal"),
                                  subsample_frac = 0.80,
                                  seed = 42L,
                                  verbose = TRUE) {
  ci_method <- match.arg(ci_method)
  if (inherits(object, "cast_result")) {
    fit <- object$fit_full %||% object$fit
    data <- data %||% object$data
    folds <- folds %||% object$cv$folds
  } else if (inherits(object, "cast_fit")) {
    fit <- object
  } else {
    cli::cli_abort("{.arg object} must be a {.cls cast_result} or {.cls cast_fit} object.")
  }

  if (is.null(fit) || !inherits(fit, "cast_fit")) {
    cli::cli_abort("No valid {.cls cast_fit} found in {.arg object}.")
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    cli::cli_abort("{.arg conf_level} must be a numeric scalar strictly between 0 and 1.")
  }

  model <- tolower(as.character(model)[1L])
  peer_models <- if (is.null(peer_models)) {
    fitted_nms <- setdiff(tolower(names(fit$models)), "smooth")
    if (length(fitted_nms)) fitted_nms else c("gam", "maxent", "glm")
  } else {
    raw_peers <- unique(tolower(as.character(peer_models)))
    if (identical(model, "smooth")) {
      if (length(raw_peers)) unique(c("gam", raw_peers)) else character()
    } else {
      setdiff(raw_peers, model)
    }
  }
  env_vars <- fit$env_vars
  response <- "presence"

  if (is.null(data) || !is.data.frame(data)) {
    cli::cli_abort(
      "Training {.arg data} is required for repeated-refit and cross-engine uncertainty checks."
    )
  }
  miss_d <- setdiff(c(response, env_vars), names(data))
  if (length(miss_d)) {
    cli::cli_abort("{.arg data} is missing required columns: {.val {miss_d}}.")
  }

  fixed_screen <- new_cast_select(
    selected = env_vars,
    scores = data.frame(variable = env_vars, stringsAsFactors = FALSE),
    method = "fixed"
  )

  gam_bk <- fit$models$gam$backend %||% "bam"
  primary_info <- .cast_resolve_engine(
    fit, data, model, fixed_screen, response, seed,
    gam_backend = if (model %in% c("gam", "smooth")) gam_bk else NULL
  )
  if (is.null(primary_info) || is.null(primary_info$model)) {
    cli::cli_abort("Primary model {.val {model}} could not be resolved or fitted.")
  }

  peer_list <- list()
  for (pm in peer_models) {
    if (identical(model, "smooth") && !is.null(primary_info$members[[pm]])) {
      peer_list[[pm]] <- primary_info$members[[pm]]
      next
    }
    pkg <- .cast_engine_package(pm)
    if (!is.null(pkg) && !requireNamespace(pkg, quietly = TRUE)) next
    p_info <- .cast_resolve_engine(
      fit, data, pm, fixed_screen, response, seed,
      gam_backend = if (identical(pm, "gam")) gam_bk else NULL
    )
    if (!is.null(p_info) && !is.null(p_info$model)) {
      peer_list[[pm]] <- p_info
    }
  }

  n_boot <- as.integer(n_boot)
  boot_list <- .cast_fit_refits(
    data = data, model = model, fixed_screen = fixed_screen,
    folds = folds, n_boot = n_boot, subsample_frac = subsample_frac,
    seed = seed, response = response,
    gam_backend = primary_info$backend %||% "bam"
  )

  if (isTRUE(verbose)) {
    peer_txt <- if (length(peer_list)) paste(names(peer_list), collapse = ", ") else "none"
    cli::cli_inform(
      "Explanation ready: primary={.val {model}}, refits={length(boot_list)}/{n_boot}, peers={length(peer_list)} ({peer_txt}), conf_level={round(conf_level, 2)}."
    )
  }

  list(
    fit = fit,
    env_vars = env_vars,
    primary_model = model,
    primary_info = primary_info,
    boot_list = boot_list,
    peer_list = peer_list,
    conf_level = as.numeric(conf_level),
    ci_method = ci_method,
    n_boot = n_boot
  )
}

#' Compute Counterfactual G-Computation Contrasts and Uncertainty on a Frame
#'
#' @keywords internal
#' @noRd
.cast_score_counterfactual <- function(ens,
                                       base_df,
                                       fut_df,
                                       q_vars,
                                       base_cache = NULL) {
  env_vars <- ens$env_vars
  X_base <- as.data.frame(base_df[, env_vars, drop = FALSE], check.names = FALSE)
  X_base <- .cast_impute(X_base, ens$fit$scaling$impute)
  coords <- if (all(c("lon", "lat") %in% names(base_df))) {
    base_df[, c("lon", "lat"), drop = FALSE]
  } else NULL

  X_cf <- X_base
  for (v in q_vars) {
    X_cf[[v]] <- as.numeric(fut_df[[v]])
  }
  X_cf <- .cast_impute(X_cf, ens$fit$scaling$impute)

  if (is.null(base_cache)) {
    b_prim <- .cast_predict_link_and_prob(ens$primary_info, X_base, coords = coords)
    b_boot <- lapply(ens$boot_list, function(m) .cast_predict_link_and_prob(m, X_base, coords = coords))
    b_peer <- lapply(ens$peer_list, function(m) .cast_predict_link_and_prob(m, X_base, coords = coords))
  } else {
    b_prim <- base_cache$prim
    b_boot <- base_cache$boot
    b_peer <- base_cache$peer
  }

  c_prim <- .cast_predict_link_and_prob(ens$primary_info, X_cf, coords = coords)
  delta_p <- c_prim$prob - b_prim$prob
  delta_link <- c_prim$link - b_prim$link
  s_prim <- sign(delta_link)

  boot_res <- .cast_collect_ensemble(ens$boot_list, b_boot, X_cf, coords, s_prim)
  ci_res <- .cast_bootstrap_ci(
    boot_res$delta_mat,
    conf_level = ens$conf_level,
    ci_method = ens$ci_method %||% "quantile"
  )

  peer_res <- .cast_collect_ensemble(ens$peer_list, b_peer, X_cf, coords, s_prim)
  model_sd <- .cast_row_sd(peer_res$delta_mat)

  list(
    p_current = b_prim$prob,
    p_future = c_prim$prob,
    delta_p = delta_p,
    delta_link = delta_link,
    ci_lower = ci_res$ci_lower,
    ci_upper = ci_res$ci_upper,
    boot_se = ci_res$boot_se,
    boot_sign_agreement = boot_res$sign_agreement,
    boot_direction = ci_res$direction,
    boot_direction_code = ci_res$direction_code,
    model_sd = model_sd,
    model_sign_agreement = peer_res$sign_agreement,
    base_cache = list(prim = b_prim, boot = b_boot, peer = b_peer)
  )
}

#' Site-Level Counterfactual Climate Attribution and Statistical Uncertainty
#'
#' Quantifies site-specific suitability responses to counterfactual
#' environmental changes using G-computation (replacing only the target
#' predictor(s) at each site while holding remaining site conditions fixed),
#' paired with spatial-block bootstrap confidence intervals (`ci_lower`,
#' `ci_upper`, `boot_se`, `boot_direction`) and separate cross-algorithm
#' structural uncertainty (`model_sd`, `model_sign_agreement`).
#'
#' @param object A `cast_result` (from [cast_run()]) or `cast_fit` (from [cast_fit()]).
#' @param newdata A `data.frame` of baseline site conditions containing all
#'   fitted environmental predictors (and `lon`/`lat` if available).
#' @param future_data A `data.frame` with the same rows as `newdata` providing
#'   counterfactual/future values for `vars`.
#' @param vars Character vector of predictors to intervene on. Defaults to all
#'   variables shared by `fit$env_vars` and `names(future_data)`.
#' @param data Optional training `data.frame`. Required when `object` is a
#'   `cast_fit`; automatically taken from `object$data` for `cast_result`.
#' @param model Character. Primary SDM engine or smooth ensemble to explain:
#'   `"smooth"` (default equal-weight continuous smooth ensemble across `"gam"`,
#'   `"maxent"`, and `"glm"`), or a single fitted engine (`"gam"`, `"maxent"`,
#'   `"rf"`, `"glm"`, `"gbm"`).
#' @param peer_models Character vector of comparison SDM engines used to quantify
#'   cross-algorithm structural uncertainty (`model_sd` and
#'   `model_sign_agreement`). Default `NULL` automatically uses all fitted
#'   models present in `object` (pass `character()` to skip peer models).
#' @param mode One of `"joint"` (intervene on all `vars` simultaneously),
#'   `"single"` (each predictor separately), or `"both"` (each predictor plus
#'   joint when `length(vars) > 1`). Default `"joint"`.
#' @param n_boot Integer. Number of spatial-block-stratified bootstrap refits.
#'   Default `50L`.
#' @param folds Optional integer vector of spatial block labels for `data`.
#'   Automatically reused from `object$cv$folds` when available.
#' @param conf_level Numeric in `(0, 1)`. Confidence level for spatial-block
#'   bootstrap intervals (`ci_lower`, `ci_upper`) and directional inference
#'   (`boot_direction`). Default `0.95`.
#' @param ci_method Character. Confidence interval method: `"quantile"`
#'   (default empirical bootstrap percentiles) or `"normal"` (normal
#'   approximation using bootstrap mean and SE).
#' @param subsample_frac Numeric fraction drawn per spatial-block-stratified
#'   refit. Default `0.80`.
#' @param seed Integer RNG seed for deterministic resampling. Default `42L`.
#' @param verbose Logical. Print progress summary. Default `TRUE`.
#'
#' @return A `cast_explanation` object containing:
#'   - `sites`: data.frame of site-level baseline/future suitability
#'     (`p_current`, `p_future`), counterfactual shifts (`delta_p`, `delta_link`),
#'     bootstrap confidence intervals (`ci_lower`, `ci_upper`, `boot_se`,
#'     `boot_sign_agreement`, `boot_direction`), and cross-algorithm structural
#'     uncertainty (`model_sd`, `model_sign_agreement`).
#'   - `summary`: data.frame summarizing mean shifts, bootstrap CI direction
#'     shares (`sig_increase_share`, `sig_decrease_share`, `uncertain_share`),
#'     and mean cross-algorithm uncertainty per term.
#'
#' @references
#' Arel-Bundock, V., Greifer, N., & Heiss, A. (2024). How to interpret
#' statistical models using marginaleffects for R and Python. *Journal of
#' Statistical Software*, 111(9), 1-32.
#'
#' Hernan, M. A., & Robins, J. M. (2020). *Causal Inference: What If*.
#' Chapman & Hall/CRC.
#'
#' @seealso [cast_explain_raster()], [cast_run()], [cast_fit()], [cast_predict()]
#' @export
cast_explain <- function(object,
                         newdata,
                         future_data,
                         vars = NULL,
                         data = NULL,
                         model = "smooth",
                         peer_models = NULL,
                         mode = c("joint", "single", "both"),
                         n_boot = 50L,
                         folds = NULL,
                         conf_level = 0.95,
                         ci_method = c("quantile", "normal"),
                         subsample_frac = 0.80,
                         seed = 42L,
                         verbose = TRUE) {
  mode <- match.arg(mode)
  ci_method <- match.arg(ci_method)
  if (!is.data.frame(newdata) || !is.data.frame(future_data) ||
      nrow(newdata) != nrow(future_data)) {
    cli::cli_abort("{.arg newdata} and {.arg future_data} must be data.frames with matching row counts.")
  }

  ens <- .cast_prepare_explain(
    object = object, data = data, model = model, peer_models = peer_models,
    n_boot = n_boot, folds = folds, conf_level = conf_level,
    ci_method = ci_method, subsample_frac = subsample_frac, seed = seed, verbose = verbose
  )

  vars <- if (is.null(vars)) intersect(ens$env_vars, names(future_data)) else as.character(vars)
  if (!length(vars) || any(!vars %in% ens$env_vars)) {
    cli::cli_abort("{.arg vars} must be non-empty and contained in fitted predictors ({.val {ens$env_vars}}).")
  }
  miss_f <- setdiff(vars, names(future_data))
  if (length(miss_f)) cli::cli_abort("{.arg future_data} is missing: {.val {miss_f}}.")
  miss_n <- setdiff(ens$env_vars, names(newdata))
  if (length(miss_n)) cli::cli_abort("{.arg newdata} is missing fitted predictors: {.val {miss_n}}.")

  questions <- if (mode == "joint") {
    list(joint = vars)
  } else if (mode == "single") {
    stats::setNames(as.list(vars), vars)
  } else {
    ql <- stats::setNames(as.list(vars), vars)
    if (length(vars) > 1L) ql$joint <- vars
    ql
  }

  has_coords <- all(c("lon", "lat") %in% names(newdata))
  site_frames <- list()
  sum_rows <- list()
  base_cache <- NULL

  for (q_nm in names(questions)) {
    qv <- questions[[q_nm]]
    sc <- .cast_score_counterfactual(
      ens, base_df = newdata, fut_df = future_data,
      q_vars = qv, base_cache = base_cache
    )
    base_cache <- sc$base_cache
    env_var <- qv[1L]
    env_change <- as.numeric(future_data[[env_var]]) - as.numeric(newdata[[env_var]])

    df_q <- data.frame(
      site_id = seq_len(nrow(newdata)),
      term = q_nm,
      env_change_var = env_var,
      env_change = env_change,
      p_current = sc$p_current,
      p_future = sc$p_future,
      delta_p = sc$delta_p,
      delta_link = sc$delta_link,
      ci_lower = sc$ci_lower,
      ci_upper = sc$ci_upper,
      boot_se = sc$boot_se,
      boot_sign_agreement = sc$boot_sign_agreement,
      boot_direction = sc$boot_direction,
      model_sd = sc$model_sd,
      model_sign_agreement = sc$model_sign_agreement,
      stringsAsFactors = FALSE
    )
    if (has_coords) {
      df_q$lon <- newdata$lon
      df_q$lat <- newdata$lat
    }
    site_frames[[q_nm]] <- df_q

    sum_rows[[q_nm]] <- data.frame(
      term = q_nm,
      n_vars = length(qv),
      n_sites = nrow(newdata),
      n_boot_ok = length(ens$boot_list),
      n_peer_ok = length(ens$peer_list),
      mean_delta_p = mean(sc$delta_p, na.rm = TRUE),
      mean_abs_delta_p = mean(abs(sc$delta_p), na.rm = TRUE),
      mean_boot_se = mean(sc$boot_se, na.rm = TRUE),
      mean_boot_sign_agreement = mean(sc$boot_sign_agreement, na.rm = TRUE),
      sig_increase_share = mean(sc$boot_direction == "increase", na.rm = TRUE),
      sig_decrease_share = mean(sc$boot_direction == "decrease", na.rm = TRUE),
      uncertain_share = mean(sc$boot_direction == "uncertain", na.rm = TRUE),
      mean_model_sd = mean(sc$model_sd, na.rm = TRUE),
      mean_model_sign_agreement = mean(sc$model_sign_agreement, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }

  structure(
    list(
      sites = do.call(rbind, unname(site_frames)),
      summary = do.call(rbind, unname(sum_rows)),
      model = ens$primary_model,
      peer_models = names(ens$peer_list),
      vars = vars,
      conf_level = ens$conf_level,
      ci_method = ens$ci_method,
      n_boot = ens$n_boot,
      n_boot_ok = length(ens$boot_list)
    ),
    class = "cast_explanation"
  )
}

#' Stream Site-Level Climate Attribution and Statistical Uncertainty Maps
#'
#' Evaluates [cast_explain()] block-by-block across aligned `terra::SpatRaster`
#' stacks of baseline and future conditions using the exact same fitted primary
#' model for suitability predictions and uncertainty diagnostics. Returns an
#' 8-layer `SpatRaster`: `suitability_current`, `suitability_future`,
#' `suitability_change`, `boot_se`, `boot_direction`, `boot_sign_agreement`,
#' `model_sd`, and `model_sign_agreement`.
#'
#' @inheritParams cast_explain
#' @param current_raster `terra::SpatRaster` (or file path) containing all
#'   fitted environmental predictors.
#' @param future_raster `terra::SpatRaster` (or file path) matching the
#'   geometry of `current_raster` and supplying future/counterfactual values
#'   for `vars`.
#' @param suitability_threshold Optional numeric suitability threshold in
#'   `[0, 1]` (for example from [cast_evaluate()]) to compute consistent
#'   binary habitat `gain_share`, `stable_share`, and `loss_share` in `summary`.
#' @param mask Optional `terra::SpatRaster` study-area mask (`1` = inside,
#'   `0`/`NA` = outside).
#' @param filename Optional output GeoTIFF path. When `NULL`, layers are
#'   written to a temporary GeoTIFF and loaded cleanly as a `SpatRaster`.
#' @param block_size Integer target cells per processing block. Default
#'   `200000L`.
#' @param overwrite Logical. Overwrite existing file. Default `TRUE`.
#'
#' @return A `cast_explanation_raster` object containing `raster` (8-layer
#'   `terra::SpatRaster`), `summary`, `vars`, `conf_level`,
#'   `suitability_threshold`, `model`, and `peer_models`.
#' @seealso [cast_explain()], [plot.cast_explanation_raster()], [cast_run()]
#' @export
cast_explain_raster <- function(object,
                                current_raster,
                                future_raster,
                                vars = NULL,
                                data = NULL,
                                model = "smooth",
                                peer_models = NULL,
                                n_boot = 50L,
                                folds = NULL,
                                conf_level = 0.95,
                                ci_method = c("quantile", "normal"),
                                subsample_frac = 0.80,
                                suitability_threshold = NULL,
                                mask = NULL,
                                filename = NULL,
                                block_size = 200000L,
                                overwrite = TRUE,
                                seed = 42L,
                                verbose = TRUE) {
  check_suggested("terra", "for raster counterfactual mapping in cast_explain_raster()")
  ci_method <- match.arg(ci_method)
  if (!is.null(suitability_threshold)) {
    if (!is.numeric(suitability_threshold) || length(suitability_threshold) != 1L ||
        !is.finite(suitability_threshold) || suitability_threshold < 0 || suitability_threshold > 1) {
      cli::cli_abort("{.arg suitability_threshold} must be NULL or a numeric scalar in [0, 1].")
    }
  }

  ens <- .cast_prepare_explain(
    object = object, data = data, model = model, peer_models = peer_models,
    n_boot = n_boot, folds = folds, conf_level = conf_level,
    ci_method = ci_method, subsample_frac = subsample_frac, seed = seed, verbose = verbose
  )
  rv <- .cast_validate_explain_rasters(
    current_raster = current_raster, future_raster = future_raster,
    env_vars = ens$env_vars, vars = vars, mask = mask
  )
  r_c <- rv$r_c
  r_f <- rv$r_f
  vars <- rv$vars
  mask <- rv$mask

  layers <- c(
    "suitability_current", "suitability_future", "suitability_change",
    "boot_se", "boot_direction", "boot_sign_agreement",
    "model_sd", "model_sign_agreement"
  )
  if (is.null(filename)) filename <- tempfile("cast_explain_", fileext = ".tif")
  writer <- .cast_raster_writer(r_c[[1L]], filename, layers, datatype = "FLT4S", overwrite = overwrite)

  nr <- terra::nrow(r_c)
  nc <- terra::ncol(r_c)
  rows_per_block <- max(1L, min(nr, as.integer(floor(block_size / nc))))
  starts <- seq.int(1L, nr, by = rows_per_block)

  n_valid <- 0
  sum_p0 <- 0
  sum_p1 <- 0
  sum_dp <- 0
  sum_abs_dp <- 0
  sum_bse <- 0
  n_bse <- 0
  sum_bagr <- 0
  n_bagr <- 0
  sum_msd <- 0
  n_msd <- 0
  sum_magr <- 0
  n_magr <- 0
  n_inc <- 0
  n_dec <- 0
  n_unc <- 0
  n_gain <- 0
  n_stable <- 0
  n_loss <- 0

  t0 <- proc.time()[["elapsed"]]
  tryCatch({
    for (first in starts) {
      count <- min(rows_per_block, nr - first + 1L)
      vals_c <- .cast_raster_block(r_c, row = first, nrows = count)
      vals_f <- .cast_raster_block(r_f, row = first, nrows = count)
      df_c <- as.data.frame(vals_c, check.names = FALSE)
      df_f <- as.data.frame(vals_f, check.names = FALSE)
      ok <- stats::complete.cases(df_c) & stats::complete.cases(df_f)
      if (!is.null(mask)) {
        mv <- as.numeric(.cast_raster_block(mask[[1L]], row = first, nrows = count)[, 1L])
        ok <- ok & !is.na(mv) & (mv == 1)
      }

      out_mat <- matrix(NA_real_, nrow = nrow(df_c), ncol = length(layers))
      if (any(ok)) {
        sub_c <- df_c[ok, , drop = FALSE]
        sub_f <- df_f[ok, , drop = FALSE]
        sc <- .cast_score_counterfactual(ens, base_df = sub_c, fut_df = sub_f, q_vars = vars)

        out_mat[ok, 1L] <- sc$p_current
        out_mat[ok, 2L] <- sc$p_future
        out_mat[ok, 3L] <- sc$delta_p
        out_mat[ok, 4L] <- sc$boot_se
        out_mat[ok, 5L] <- sc$boot_direction_code
        out_mat[ok, 6L] <- sc$boot_sign_agreement
        out_mat[ok, 7L] <- sc$model_sd
        out_mat[ok, 8L] <- sc$model_sign_agreement

        n_valid <- n_valid + sum(ok)
        sum_p0 <- sum_p0 + sum(sc$p_current, na.rm = TRUE)
        sum_p1 <- sum_p1 + sum(sc$p_future, na.rm = TRUE)
        sum_dp <- sum_dp + sum(sc$delta_p, na.rm = TRUE)
        sum_abs_dp <- sum_abs_dp + sum(abs(sc$delta_p), na.rm = TRUE)

        fin_bse <- is.finite(sc$boot_se)
        sum_bse <- sum_bse + sum(sc$boot_se[fin_bse])
        n_bse <- n_bse + sum(fin_bse)

        fin_bagr <- is.finite(sc$boot_sign_agreement)
        sum_bagr <- sum_bagr + sum(sc$boot_sign_agreement[fin_bagr])
        n_bagr <- n_bagr + sum(fin_bagr)

        fin_msd <- is.finite(sc$model_sd)
        sum_msd <- sum_msd + sum(sc$model_sd[fin_msd])
        n_msd <- n_msd + sum(fin_msd)

        fin_magr <- is.finite(sc$model_sign_agreement)
        sum_magr <- sum_magr + sum(sc$model_sign_agreement[fin_magr])
        n_magr <- n_magr + sum(fin_magr)

        n_inc <- n_inc + sum(sc$boot_direction_code == 1L)
        n_dec <- n_dec + sum(sc$boot_direction_code == -1L)
        n_unc <- n_unc + sum(sc$boot_direction_code == 0L)

        if (!is.null(suitability_threshold)) {
          c_bin <- sc$p_current >= suitability_threshold
          f_bin <- sc$p_future >= suitability_threshold
          n_gain <- n_gain + sum(!c_bin & f_bin)
          n_stable <- n_stable + sum(c_bin & f_bin)
          n_loss <- n_loss + sum(c_bin & !f_bin)
        }
      }
      .cast_writer_block(writer, out_mat, first, count)
    }
    .cast_writer_finish(writer)
  }, error = function(e) {
    .cast_writer_abort(writer)
    stop(e)
  })

  elapsed_s <- proc.time()[["elapsed"]] - t0
  out_r <- terra::rast(filename)
  summ <- data.frame(
    n_valid = n_valid,
    n_boot_ok = length(ens$boot_list),
    n_peer_ok = length(ens$peer_list),
    elapsed_s = elapsed_s,
    mean_p_current = if (n_valid > 0) sum_p0 / n_valid else NA_real_,
    mean_p_future = if (n_valid > 0) sum_p1 / n_valid else NA_real_,
    mean_delta_p = if (n_valid > 0) sum_dp / n_valid else NA_real_,
    mean_abs_delta_p = if (n_valid > 0) sum_abs_dp / n_valid else NA_real_,
    mean_boot_se = if (n_bse > 0) sum_bse / n_bse else NA_real_,
    mean_boot_sign_agreement = if (n_bagr > 0) sum_bagr / n_bagr else NA_real_,
    sig_increase_share = if (n_valid > 0) n_inc / n_valid else NA_real_,
    sig_decrease_share = if (n_valid > 0) n_dec / n_valid else NA_real_,
    uncertain_share = if (n_valid > 0) n_unc / n_valid else NA_real_,
    mean_model_sd = if (n_msd > 0) sum_msd / n_msd else NA_real_,
    mean_model_sign_agreement = if (n_magr > 0) sum_magr / n_magr else NA_real_,
    stringsAsFactors = FALSE
  )
  if (!is.null(suitability_threshold)) {
    summ$suitability_threshold <- suitability_threshold
    summ$gain_share <- if (n_valid > 0) n_gain / n_valid else NA_real_
    summ$stable_share <- if (n_valid > 0) n_stable / n_valid else NA_real_
    summ$loss_share <- if (n_valid > 0) n_loss / n_valid else NA_real_
  }
  if (isTRUE(verbose)) {
    cli::cli_inform(
      "Explanation raster written ({n_valid} valid cells in {round(elapsed_s, 1)} s; sig +/- share = {round((summ$sig_increase_share + summ$sig_decrease_share) * 100, 1)}%): {.path {filename}}"
    )
  }

  structure(
    list(
      raster = out_r,
      summary = summ,
      vars = vars,
      conf_level = ens$conf_level,
      suitability_threshold = suitability_threshold,
      model = ens$primary_model,
      peer_models = names(ens$peer_list)
    ),
    class = "cast_explanation_raster"
  )
}

#' @rdname cast_explain
#' @param x A `cast_explanation` object.
#' @param ... Unused additional arguments.
#' @export
print.cast_explanation <- function(x, ...) {
  cat("<cast_explanation>\n")
  cat(sprintf("Primary engine: %s | Refits: %d/%d | Peer engines: %s | CI: %.0f%%\n",
              x$model, x$n_boot_ok, x$n_boot,
              if (length(x$peer_models)) paste(x$peer_models, collapse = ", ") else "none",
              x$conf_level * 100))
  print(x$summary, digits = 3, row.names = FALSE)
  invisible(x)
}

#' @rdname cast_explain
#' @param object A `cast_explanation` object.
#' @param ... Unused additional arguments.
#' @export
summary.cast_explanation <- function(object, ...) {
  object$summary
}

#' @rdname cast_explain_raster
#' @param x A `cast_explanation_raster` object.
#' @param ... Unused additional arguments.
#' @export
print.cast_explanation_raster <- function(x, ...) {
  cat("<cast_explanation_raster>\n")
  cat(sprintf("Primary engine: %s | Layers: %d | Peer engines: %s | CI: %.0f%%\n",
              x$model, terra::nlyr(x$raster),
              if (length(x$peer_models)) paste(x$peer_models, collapse = ", ") else "none",
              x$conf_level * 100))
  print(x$summary, digits = 3, row.names = FALSE)
  invisible(x)
}

#' Plot Counterfactual Explanation Summary and Uncertainty Breakdown
#'
#' @param x A `cast_explanation` object from [cast_explain()].
#' @param type One of `"distribution"` (suitability shift vs bootstrap SE) or
#'   `"summary"` (per-term bootstrap CI direction breakdown).
#' @param ... Unused additional arguments.
#' @return A `ggplot2` object.
#' @export
plot.cast_explanation <- function(x, type = c("distribution", "summary"), ...) {
  check_suggested("ggplot2", "for plotting cast_explanation objects")
  type <- match.arg(type)
  df <- x$sites
  pal <- .cast_explain_palette(x$conf_level %||% 0.95)

  if (type == "distribution") {
    df$cls <- factor(df$boot_direction, levels = names(pal$colors))
    p <- ggplot2::ggplot(df, ggplot2::aes(
      x = .data$delta_p, y = .data$boot_sign_agreement, color = .data$cls
    )) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "#4B5563") +
      ggplot2::geom_point(alpha = 0.65, size = 1.6) +
      ggplot2::facet_wrap(~term, scales = "free_x") +
      ggplot2::scale_color_manual(values = pal$colors, labels = pal$labels, name = "Bootstrap CI direction", drop = FALSE) +
      ggplot2::scale_y_continuous(limits = c(0, 1.02)) +
      ggplot2::labs(
        title = "Climate-driven suitability shift vs. bootstrap sign agreement",
        x = "Climate-driven suitability change",
        y = "Bootstrap sign agreement"
      ) +
      ggplot2::theme_classic(base_size = 10) +
      ggplot2::theme(legend.position = "bottom")
    return(p)
  }

  sm <- x$summary
  long <- rbind(
    data.frame(term = sm$term, tier = "increase", share = sm$sig_increase_share),
    data.frame(term = sm$term, tier = "uncertain", share = sm$uncertain_share),
    data.frame(term = sm$term, tier = "decrease", share = sm$sig_decrease_share)
  )
  long$tier <- factor(long$tier, levels = names(pal$colors))
  ggplot2::ggplot(long, ggplot2::aes(x = .data$term, y = .data$share, fill = .data$tier)) +
    ggplot2::geom_col(width = 0.62, color = "#222222", linewidth = 0.3) +
    ggplot2::scale_fill_manual(values = pal$colors, labels = pal$labels, name = "Bootstrap CI direction", drop = FALSE) +
    ggplot2::scale_y_continuous(limits = c(0, 1.02)) +
    ggplot2::labs(
      title = "Site-level statistical direction breakdown",
      x = NULL, y = "Share of evaluated sites"
    ) +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(legend.position = "bottom")
}

#' Plot Counterfactual Suitability and Uncertainty Raster Maps
#'
#' Renders publication-ready panels (`suitability_change`, `boot_direction`,
#' `model_sign_agreement`, `suitability_current`, `suitability_future`, `boot_se`,
#' `model_sd`) from a [cast_explain_raster()] object.
#'
#' @param x A `cast_explanation_raster` object.
#' @param type One of `"triptych"` (three-panel summary of `suitability_change`,
#'   `boot_direction`, and `model_sign_agreement`), `"suitability"`, `"current"`,
#'   `"future"`, `"direction"`, `"agreement"`, or `"uncertainty"`. Default `"triptych"`.
#' @param basemap Geographic basemap: `"none"`, `"world"`, or `"china"`.
#'   Default `"none"`.
#' @param display_resolution Target display resolution in degrees for WGS84
#'   reprojection when rendering `triptych` or `china` basemaps. Default `0.06`.
#' @param mask_unsuitable Logical. When `TRUE` and `x$suitability_threshold`
#'   is available, hides cells where both current and future suitability stay
#'   below the threshold. Default `FALSE`.
#' @param title Optional super-title passed to `patchwork::plot_annotation()`.
#' @param ... Unused additional arguments.
#' @return A `ggplot2` or `patchwork` plot object.
#' @export
plot.cast_explanation_raster <- function(x,
                                         type = c("triptych", "suitability", "current",
                                                  "future", "direction", "agreement", "uncertainty"),
                                         basemap = c("none", "world", "china"),
                                         display_resolution = 0.06,
                                         mask_unsuitable = FALSE,
                                         title = NULL,
                                         ...) {
  check_suggested("ggplot2", "for plotting cast_explanation_raster objects")
  check_suggested("terra", "for reading raster layers in plot.cast_explanation_raster()")
  type <- match.arg(type)
  basemap <- match.arg(basemap)
  if (type %in% c("triptych", "uncertainty")) {
    check_suggested("patchwork", "for multi-panel map assembly")
  }

  r <- x$raster
  if (isTRUE(mask_unsuitable) && !is.null(x$suitability_threshold) && is.finite(x$suitability_threshold)) {
    thr <- x$suitability_threshold
    active <- (r[["suitability_current"]] >= thr) | (r[["suitability_future"]] >= thr)
    r <- terra::mask(r, active, maskvalues = 0, updatevalue = NA)
  }

  if (isTRUE(terra::is.lonlat(r))) {
    agg_fact <- max(1L, as.integer(round(display_resolution / terra::res(r)[1L])))
    r_base <- if (agg_fact > 1L) terra::aggregate(r[[1L]], fact = agg_fact, fun = "mean", na.rm = TRUE) else r[[1L]]
  } else {
    r_base <- terra::project(r[[1L]], "EPSG:4326", res = display_resolution, method = "average")
  }
  res_xy <- terra::res(r_base)

  to_df <- function(layer_name, method = "average") {
    ri <- if (layer_name == names(r)[1L]) {
      r_base
    } else if (terra::compareGeom(r[[layer_name]], r_base, stopOnError = FALSE)) {
      r[[layer_name]]
    } else {
      terra::project(r[[layer_name]], r_base, method = method)
    }
    df <- terra::as.data.frame(ri, xy = TRUE, na.rm = TRUE)
    names(df) <- c("lon", "lat", "val")
    df
  }

  build_suit_level <- function(layer_name, ttl) {
    df <- to_df(layer_name, "average")
    sc_fn <- function(guide) {
      .cast_suitability_scale("fill", name = "Suitability", guide = if (identical(guide, "none")) "none" else "colourbar")
    }
    .cast_map_surface(df, "val", sc_fn, title = ttl, cell_size = res_xy, basemap = basemap, raster = TRUE)
  }

  build_suit_change <- function() {
    df <- to_df("suitability_change", "average")
    bnd <- max(0.05, unname(stats::quantile(abs(df$val), 0.99, na.rm = TRUE)))
    sc_fn <- function(guide) {
      ggplot2::scale_fill_gradient2(
        low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0,
        limits = c(-bnd, bnd), oob = scales::squish, na.value = NA, name = "Delta p",
        guide = if (identical(guide, "none")) "none" else "colourbar"
      )
    }
    .cast_map_surface(df, "val", sc_fn, title = "Climate-driven Delta suitability",
                      cell_size = res_xy, basemap = basemap, raster = TRUE)
  }

  build_dir <- function() {
    df <- to_df("boot_direction", "near")
    pal <- .cast_explain_palette(x$conf_level %||% 0.95)
    df$val_chr <- factor(
      ifelse(df$val > 0.5, "increase",
             ifelse(df$val < -0.5, "decrease", "uncertain")),
      levels = names(pal$colors)
    )
    sc_fn <- function(guide) {
      ggplot2::scale_fill_manual(
        values = pal$colors, labels = pal$labels,
        name = NULL, drop = FALSE,
        guide = if (identical(guide, "none")) "none" else "legend"
      )
    }
    .cast_map_surface(df, "val_chr", sc_fn,
                      title = sprintf("Bootstrap CI direction (%.0f%%)", (x$conf_level %||% 0.95) * 100),
                      cell_size = res_xy, basemap = basemap, raster = TRUE)
  }

  build_agreement <- function() {
    df <- to_df("model_sign_agreement", "average")
    sc_fn <- function(guide) {
      ggplot2::scale_fill_viridis_c(
        option = "viridis", limits = c(0, 1), na.value = NA, name = "Agree",
        guide = if (identical(guide, "none")) "none" else "colourbar"
      )
    }
    .cast_map_surface(df, "val", sc_fn, title = "Cross-model agreement",
                      cell_size = res_xy, basemap = basemap, raster = TRUE)
  }

  build_sd <- function(layer_name, ttl, leg) {
    df <- to_df(layer_name, "average")
    sc_fn <- function(guide) {
      ggplot2::scale_fill_viridis_c(
        option = "magma", na.value = NA, name = leg,
        guide = if (identical(guide, "none")) "none" else "colourbar"
      )
    }
    .cast_map_surface(df, "val", sc_fn, title = ttl, cell_size = res_xy, basemap = basemap, raster = TRUE)
  }

  if (type == "suitability") return(build_suit_change())
  if (type == "current") return(build_suit_level("suitability_current", "Current suitability"))
  if (type == "future") return(build_suit_level("suitability_future", "Future suitability"))
  if (type == "direction") return(build_dir())
  if (type == "agreement") return(build_agreement())
  if (type == "uncertainty") {
    out <- patchwork::wrap_plots(
      build_sd("boot_se", "Bootstrap SE", "SE"),
      build_sd("model_sd", "Cross-model SD", "SD"),
      ncol = 2L
    )
    if (!is.null(title)) out <- out + patchwork::plot_annotation(title = title)
    return(out)
  }

  out <- patchwork::wrap_plots(build_suit_change(), build_dir(), build_agreement(), ncol = 3L)
  if (!is.null(title)) {
    out <- out + patchwork::plot_annotation(title = title)
  }
  out
}
