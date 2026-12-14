# Unified G-Computation Counterfactual Explanation & Spatial Direction Consistency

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

#' Predict Counterfactual Shifts Once Across an Ensemble of Models and Vote on Sign
#'
#' @keywords internal
#' @noRd
.cast_vote_ensemble <- function(models,
                                 base_preds,
                                 X_cf,
                                 coords,
                                 primary_sign,
                                 compute_means = FALSE) {
  n_mod <- length(base_preds)
  n_obs <- nrow(X_cf)
  if (n_mod == 0L) {
    return(list(consistency = rep(NA_real_, n_obs), mean_shifts = numeric(0)))
  }

  sign_mat <- matrix(FALSE, nrow = n_obs, ncol = n_mod)
  mean_shifts <- if (compute_means) numeric(n_mod) else NULL

  for (i in seq_len(n_mod)) {
    cf_i <- .cast_predict_link_and_prob(models[[i]], X_cf, coords = coords)
    sign_mat[, i] <- sign(cf_i$link - base_preds[[i]]$link) == primary_sign
    if (compute_means) {
      mean_shifts[i] <- mean(cf_i$prob - base_preds[[i]]$prob, na.rm = TRUE)
    }
  }

  list(consistency = rowMeans(sign_mat), mean_shifts = mean_shifts)
}

#' Classify Sites into Direction-Reliability Tiers
#'
#' @keywords internal
#' @noRd
.cast_classify_reliability <- function(unified_cons,
                                       delta_link,
                                       threshold,
                                       delta_p = NULL,
                                       min_change = 0.01) {
  is_neg <- if (is.finite(min_change) && min_change > 0 && !is.null(delta_p)) {
    is.finite(delta_p) & abs(delta_p) < min_change
  } else {
    rep(FALSE, length(unified_cons))
  }
  is_rel <- !is_neg & is.finite(unified_cons) & unified_cons >= threshold
  code <- ifelse(
    is_neg, 2,
    ifelse(is_rel & delta_link > 0, 1,
           ifelse(is_rel & delta_link < 0, -1, 0))
  )
  label <- ifelse(
    code == 2, "negligible_change",
    ifelse(code > 0, "reliable_increase",
           ifelse(code < 0, "reliable_decrease", "uncertain"))
  )
  list(label = label, code = code)
}

#' Shared Colorblind-Safe Palette for Trend-Confidence Maps and Plots
#'
#' @keywords internal
#' @noRd
.cast_explain_palette <- function(uncertain_col = "#94A3B8") {
  list(
    colors = c(
      reliable_increase = "#1B7837",
      uncertain = uncertain_col,
      reliable_decrease = "#762A83",
      negligible_change = "#F1F5F9"
    ),
    labels = c(
      reliable_increase = "Confident gain",
      uncertain = "Uncertain",
      reliable_decrease = "Confident loss",
      negligible_change = "No major change"
    )
  )
}

#' Validate and Align Raster Inputs for Counterfactual Mapping
#'
#' @keywords internal
#' @noRd
.cast_validate_explain_rasters <- function(current_raster,
                                           future_raster,
                                           env_vars,
                                           vars,
                                           env_change_var,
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

  env_change_var <- env_change_var %||% vars[1L]
  if (!env_change_var %in% vars) {
    cli::cli_abort("{.arg env_change_var} ({.val {env_change_var}}) must be in {.arg vars}.")
  }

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

  list(r_c = r_c, r_f = r_f, vars = vars, env_change_var = env_change_var, mask = mask)
}

#' Resolve Object, Training Data, Folds, Models, and Bootstrapped Refits
#'
#' @keywords internal
#' @noRd
.cast_prepare_explain <- function(object,
                                  data = NULL,
                                  model = "smooth",
                                  peer_models = c("maxent", "glm"),
                                  peer_weight = 0.30,
                                  n_boot = 20L,
                                  folds = NULL,
                                  subsample_frac = 0.80,
                                  seed = 42L,
                                  verbose = TRUE) {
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
  if (!is.numeric(peer_weight) || length(peer_weight) != 1L ||
      !is.finite(peer_weight) || peer_weight < 0 || peer_weight > 1) {
    cli::cli_abort("{.arg peer_weight} must be a numeric scalar in [0, 1].")
  }
  model <- tolower(as.character(model)[1L])
  raw_peers <- unique(tolower(as.character(peer_models)))
  peer_models <- if (identical(model, "smooth")) {
    if (length(raw_peers)) unique(c("gam", raw_peers)) else character()
  } else {
    setdiff(raw_peers, model)
  }
  env_vars <- fit$env_vars
  response <- "presence"

  if (is.null(data) || !is.data.frame(data)) {
    cli::cli_abort(
      "Training {.arg data} is required for repeated-refit and cross-engine reliability checks."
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
      "Explanation ensemble ready: primary={.val {model}}, refits={length(boot_list)}/{n_boot}, peers={length(peer_list)} ({peer_txt}), peer_weight={round(peer_weight, 2)}."
    )
  }

  list(
    fit = fit,
    env_vars = env_vars,
    primary_model = model,
    primary_info = primary_info,
    boot_list = boot_list,
    peer_list = peer_list,
    peer_weight = as.numeric(peer_weight),
    n_boot = n_boot
  )
}

#' Compute Counterfactual G-Computation Contrasts and Reliability Scores on a Frame
#'
#' @keywords internal
#' @noRd
.cast_score_counterfactual <- function(ens,
                                       base_df,
                                       fut_df,
                                       q_vars,
                                       threshold = 0.80,
                                       min_change = 0.01,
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

  boot_vote <- .cast_vote_ensemble(ens$boot_list, b_boot, X_cf, coords, s_prim, compute_means = TRUE)
  resample_cons <- boot_vote$consistency
  scen_mean_cons <- if (length(boot_vote$mean_shifts)) {
    mean(sign(boot_vote$mean_shifts) == sign(mean(delta_p, na.rm = TRUE)), na.rm = TRUE)
  } else {
    NA_real_
  }

  peer_vote <- .cast_vote_ensemble(ens$peer_list, b_peer, X_cf, coords, s_prim, compute_means = FALSE)
  engine_cons <- peer_vote$consistency

  pw <- ens$peer_weight %||% 0.30
  unified_cons <- if (length(b_boot) > 0L && length(b_peer) > 0L) {
    (1 - pw) * resample_cons + pw * engine_cons
  } else if (length(b_boot) > 0L) {
    resample_cons
  } else {
    engine_cons
  }

  rel <- .cast_classify_reliability(
    unified_cons, delta_link, threshold,
    delta_p = delta_p, min_change = min_change
  )

  list(
    delta_p = delta_p,
    delta_link = delta_link,
    p0 = b_prim$prob,
    p1 = c_prim$prob,
    resample_consistency = resample_cons,
    engine_consistency = engine_cons,
    unified_consistency = unified_cons,
    reliability_class = rel$label,
    reliability_code = rel$code,
    scenario_mean_consistency = scen_mean_cons,
    base_cache = list(prim = b_prim, boot = b_boot, peer = b_peer)
  )
}

#' Site-Level Counterfactual Climate Attribution and Model-Consensus Reliability
#'
#' Quantifies site-specific suitability responses to counterfactual
#' environmental changes using G-computation (replacing only the target
#' predictor(s) at each site while holding remaining site conditions fixed),
#' and scores spatial prediction reliability via model-consensus direction
#' agreement across spatial-block-stratified repeated refits and peer SDM
#' engines.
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
#' @param peer_models Character vector of continuous peer engines used for
#'   cross-engine direction consistency. Default `c("maxent", "glm")`. When
#'   `model = "smooth"`, constituent smooth engines (`"gam"`, `"maxent"`,
#'   `"glm"`) vote together against the ensemble shift.
#' @param peer_weight Numeric in `[0, 1]`. Weight assigned to cross-engine peer
#'   agreement relative to spatial-block resampling agreement (`1 - peer_weight`).
#'   Default `0.30`.
#' @param mode One of `"joint"` (intervene on all `vars` simultaneously),
#'   `"single"` (each predictor separately), or `"both"` (each predictor plus
#'   joint when `length(vars) > 1`). Default `"joint"`.
#' @param n_boot Integer. Number of spatial-block-stratified repeated refits.
#'   Default `20L`.
#' @param folds Optional integer vector of spatial block labels for `data`.
#'   Automatically reused from `object$cv$folds` when available.
#' @param threshold Numeric in `(0, 1]`. Direction-consistency threshold used to
#'   classify substantive shifts as `"reliable_increase"` or `"reliable_decrease"`
#'   versus `"uncertain"`. Default `0.80`.
#' @param min_change Numeric >= 0. Minimum absolute probability change
#'   `|delta_p|` required to assign a directional confidence class; smaller
#'   shifts are labelled `"negligible_change"` (`code = 2`, displayed as
#'   `"No major change"`) to avoid highlighting trivial background noise. Set to
#'   `0` to classify all cells regardless of shift magnitude. Default `0.01`.
#' @param subsample_frac Numeric fraction drawn per spatial-block-stratified
#'   refit. Default `0.80`.
#' @param seed Integer RNG seed for deterministic resampling. Default `42L`.
#' @param verbose Logical. Print progress summary. Default `TRUE`.
#'
#' @return A `cast_explanation` object containing:
#'   - `sites`: data.frame of site-level counterfactual shifts (`delta_p`,
#'     `delta_link`), `resample_consistency`, `engine_consistency`,
#'     `unified_consistency`, and `reliability_class`.
#'   - `summary`: data.frame summarizing mean response, directional confidence
#'     shares (`reliable_increase_share`, `reliable_decrease_share`,
#'     `uncertain_share`, `negligible_share`), and overall grade per term.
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
                         peer_models = c("maxent", "glm"),
                         peer_weight = 0.30,
                         mode = c("joint", "single", "both"),
                         n_boot = 20L,
                         folds = NULL,
                         threshold = 0.80,
                         min_change = 0.01,
                         subsample_frac = 0.80,
                         seed = 42L,
                         verbose = TRUE) {
  mode <- match.arg(mode)
  if (!is.data.frame(newdata) || !is.data.frame(future_data) ||
      nrow(newdata) != nrow(future_data)) {
    cli::cli_abort("{.arg newdata} and {.arg future_data} must be data.frames with matching row counts.")
  }

  ens <- .cast_prepare_explain(
    object = object, data = data, model = model, peer_models = peer_models,
    peer_weight = peer_weight, n_boot = n_boot, folds = folds,
    subsample_frac = subsample_frac, seed = seed, verbose = verbose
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
      q_vars = qv, threshold = threshold, min_change = min_change,
      base_cache = base_cache
    )
    base_cache <- sc$base_cache
    env_var <- qv[1L]
    env_change <- as.numeric(future_data[[env_var]]) - as.numeric(newdata[[env_var]])

    df_q <- data.frame(
      site = seq_len(nrow(newdata)),
      term = q_nm,
      env_change_var = env_var,
      env_change = env_change,
      suitability_base = sc$p0,
      suitability_cf = sc$p1,
      delta_p = sc$delta_p,
      delta_link = sc$delta_link,
      resample_consistency = sc$resample_consistency,
      engine_consistency = sc$engine_consistency,
      unified_consistency = sc$unified_consistency,
      reliability_class = sc$reliability_class,
      stringsAsFactors = FALSE
    )
    if (has_coords) {
      df_q$lon <- newdata$lon
      df_q$lat <- newdata$lat
    }
    site_frames[[q_nm]] <- df_q

    active_idx <- sc$reliability_class != "negligible_change"
    m_u <- if (any(active_idx)) {
      mean(sc$unified_consistency[active_idx], na.rm = TRUE)
    } else {
      mean(sc$unified_consistency, na.rm = TRUE)
    }
    grade <- if (!is.finite(m_u)) NA_character_ else if (m_u >= 0.85) "high" else if (m_u >= 0.70) "moderate" else "low"
    sum_rows[[q_nm]] <- data.frame(
      term = q_nm,
      n_vars = length(qv),
      n_sites = nrow(newdata),
      n_boot_ok = length(ens$boot_list),
      n_peer_ok = length(ens$peer_list),
      mean_shift = mean(sc$delta_p, na.rm = TRUE),
      median_shift = stats::median(sc$delta_p, na.rm = TRUE),
      mean_resample_consistency = mean(sc$resample_consistency, na.rm = TRUE),
      mean_engine_consistency = mean(sc$engine_consistency, na.rm = TRUE),
      mean_unified_consistency = m_u,
      scenario_mean_consistency = sc$scenario_mean_consistency,
      reliable_share = mean(sc$reliability_class %in% c("reliable_increase", "reliable_decrease"), na.rm = TRUE),
      reliable_increase_share = mean(sc$reliability_class == "reliable_increase", na.rm = TRUE),
      reliable_decrease_share = mean(sc$reliability_class == "reliable_decrease", na.rm = TRUE),
      uncertain_share = mean(sc$reliability_class == "uncertain", na.rm = TRUE),
      negligible_share = mean(sc$reliability_class == "negligible_change", na.rm = TRUE),
      reliability_grade = grade,
      stringsAsFactors = FALSE
    )
  }

  structure(
    list(
      sites = do.call(rbind, unname(site_frames)),
      summary = do.call(rbind, unname(sum_rows)),
      model = ens$primary_model,
      peer_models = names(ens$peer_list),
      peer_weight = ens$peer_weight,
      vars = vars,
      threshold = threshold,
      min_change = min_change,
      n_boot = ens$n_boot,
      n_boot_ok = length(ens$boot_list)
    ),
    class = "cast_explanation"
  )
}

#' Stream Site-Level Climate Attribution and Consensus Reliability Maps
#'
#' Evaluates [cast_explain()] block-by-block across aligned `terra::SpatRaster`
#' stacks of baseline and counterfactual/future conditions, returning a 5-layer
#' raster product (`env_change`, `suitability_change`, `resample_consistency`,
#' `unified_consistency`, and `reliability_class`).
#'
#' @inheritParams cast_explain
#' @param current_raster `terra::SpatRaster` (or file path) containing all
#'   fitted environmental predictors.
#' @param future_raster `terra::SpatRaster` (or file path) matching the
#'   geometry of `current_raster` and supplying future/counterfactual values
#'   for `vars`.
#' @param env_change_var Character. Predictor name whose raw difference
#'   (`future - current`) is recorded in layer `env_change`. Defaults to
#'   `vars[1L]`.
#' @param mask Optional `terra::SpatRaster` study-area mask (`1` = inside,
#'   `0`/`NA` = outside).
#' @param filename Optional output GeoTIFF path. When `NULL`, layers are
#'   written to a temporary GeoTIFF and loaded cleanly as a `SpatRaster`.
#' @param block_size Integer target cells per processing block. Default
#'   `200000L`.
#' @param overwrite Logical. Overwrite existing file. Default `TRUE`.
#'
#' @return A `cast_explanation_raster` object containing `raster` (5-layer
#'   `terra::SpatRaster`), `summary`, `vars`, `env_change_var`, `threshold`,
#'   `model`, and `peer_models`.
#' @seealso [cast_explain()], [plot.cast_explanation_raster()], [cast_run()]
#' @export
cast_explain_raster <- function(object,
                                current_raster,
                                future_raster,
                                vars = NULL,
                                data = NULL,
                                model = "smooth",
                                peer_models = c("maxent", "glm"),
                                peer_weight = 0.30,
                                n_boot = 20L,
                                folds = NULL,
                                threshold = 0.80,
                                min_change = 0.01,
                                subsample_frac = 0.80,
                                env_change_var = NULL,
                                mask = NULL,
                                filename = NULL,
                                block_size = 200000L,
                                overwrite = TRUE,
                                seed = 42L,
                                verbose = TRUE) {
  check_suggested("terra", "for raster counterfactual mapping in cast_explain_raster()")
  ens <- .cast_prepare_explain(
    object = object, data = data, model = model, peer_models = peer_models,
    peer_weight = peer_weight, n_boot = n_boot, folds = folds,
    subsample_frac = subsample_frac, seed = seed, verbose = verbose
  )
  rv <- .cast_validate_explain_rasters(
    current_raster = current_raster, future_raster = future_raster,
    env_vars = ens$env_vars, vars = vars, env_change_var = env_change_var,
    mask = mask
  )
  r_c <- rv$r_c
  r_f <- rv$r_f
  vars <- rv$vars
  env_change_var <- rv$env_change_var
  mask <- rv$mask

  layers <- c("env_change", "suitability_change", "resample_consistency",
              "unified_consistency", "reliability_class")
  if (is.null(filename)) filename <- tempfile("cast_explain_", fileext = ".tif")
  writer <- .cast_raster_writer(r_c[[1L]], filename, layers, datatype = "FLT4S", overwrite = overwrite)

  nr <- terra::nrow(r_c)
  nc <- terra::ncol(r_c)
  rows_per_block <- max(1L, min(nr, as.integer(floor(block_size / nc))))
  starts <- seq.int(1L, nr, by = rows_per_block)

  n_valid <- 0
  sum_env <- 0
  sum_suit <- 0
  sum_res_cons <- 0
  sum_uni_cons <- 0
  n_inc <- 0
  n_dec <- 0
  n_unc <- 0
  n_neg <- 0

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
        sc <- .cast_score_counterfactual(
          ens, base_df = sub_c, fut_df = sub_f,
          q_vars = vars, threshold = threshold, min_change = min_change
        )
        d_env <- as.numeric(sub_f[[env_change_var]]) - as.numeric(sub_c[[env_change_var]])
        cls_num <- sc$reliability_code

        out_mat[ok, 1L] <- d_env
        out_mat[ok, 2L] <- sc$delta_p
        out_mat[ok, 3L] <- sc$resample_consistency
        out_mat[ok, 4L] <- sc$unified_consistency
        out_mat[ok, 5L] <- cls_num

        n_valid <- n_valid + sum(ok)
        sum_env <- sum_env + sum(d_env)
        sum_suit <- sum_suit + sum(sc$delta_p)
        sum_res_cons <- sum_res_cons + sum(sc$resample_consistency, na.rm = TRUE)
        sum_uni_cons <- sum_uni_cons + sum(sc$unified_consistency, na.rm = TRUE)
        n_inc <- n_inc + sum(cls_num == 1)
        n_dec <- n_dec + sum(cls_num == -1)
        n_unc <- n_unc + sum(cls_num == 0)
        n_neg <- n_neg + sum(cls_num == 2)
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
    mean_env_change = if (n_valid > 0) sum_env / n_valid else NA_real_,
    mean_suitability_change = if (n_valid > 0) sum_suit / n_valid else NA_real_,
    mean_resample_consistency = if (n_valid > 0) sum_res_cons / n_valid else NA_real_,
    mean_unified_consistency = if (n_valid > 0) sum_uni_cons / n_valid else NA_real_,
    reliable_share = if (n_valid > 0) (n_inc + n_dec) / n_valid else NA_real_,
    reliable_increase_share = if (n_valid > 0) n_inc / n_valid else NA_real_,
    reliable_decrease_share = if (n_valid > 0) n_dec / n_valid else NA_real_,
    uncertain_share = if (n_valid > 0) n_unc / n_valid else NA_real_,
    negligible_share = if (n_valid > 0) n_neg / n_valid else NA_real_,
    stringsAsFactors = FALSE
  )
  if (isTRUE(verbose)) {
    cli::cli_inform(
      "Explanation raster written ({n_valid} valid cells in {round(elapsed_s, 1)} s; confident shift share = {round(summ$reliable_share * 100, 1)}%): {.path {filename}}"
    )
  }

  structure(
    list(
      raster = out_r,
      summary = summ,
      vars = vars,
      env_change_var = env_change_var,
      threshold = threshold,
      min_change = min_change,
      model = ens$primary_model,
      peer_models = names(ens$peer_list),
      peer_weight = ens$peer_weight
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
  cat(sprintf("Primary engine: %s | Refits: %d/%d | Peer engines: %s\n",
              x$model, x$n_boot_ok, x$n_boot,
              if (length(x$peer_models)) paste(x$peer_models, collapse = ", ") else "none"))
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
  cat(sprintf("Primary engine: %s | Environmental change var: %s | Threshold: %.2f\n",
              x$model, x$env_change_var, x$threshold))
  print(x$summary, digits = 3, row.names = FALSE)
  invisible(x)
}

#' Plot Counterfactual Explanation Summary and Site Reliability
#'
#' @param x A `cast_explanation` object from [cast_explain()].
#' @param type One of `"distribution"` (suitability shift vs consistency) or
#'   `"summary"` (per-term reliable vs uncertain breakdown).
#' @param ... Unused additional arguments.
#' @return A `ggplot2` object.
#' @export
plot.cast_explanation <- function(x, type = c("distribution", "summary"), ...) {
  check_suggested("ggplot2", "for plotting cast_explanation objects")
  type <- match.arg(type)
  df <- x$sites
  pal <- .cast_explain_palette("#94A3B8")

  if (type == "distribution") {
    df$cls <- factor(df$reliability_class, levels = names(pal$colors))
    p <- ggplot2::ggplot(df, ggplot2::aes(
      x = .data$delta_p, y = .data$unified_consistency, color = .data$cls
    )) +
      ggplot2::geom_hline(yintercept = x$threshold, linetype = "dashed", color = "#4B5563") +
      ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "#4B5563") +
      ggplot2::geom_point(alpha = 0.65, size = 1.6) +
      ggplot2::facet_wrap(~term, scales = "free_x") +
      ggplot2::scale_color_manual(values = pal$colors, labels = pal$labels, name = "Trend confidence", drop = FALSE) +
      ggplot2::scale_y_continuous(limits = c(0, 1.02)) +
      ggplot2::labs(
        title = "Climate-driven suitability change vs. trend confidence",
        x = "Climate-driven suitability change",
        y = "Trend confidence"
      ) +
      ggplot2::theme_classic(base_size = 10) +
      ggplot2::theme(legend.position = "bottom")
    return(p)
  }

  sm <- x$summary
  long <- rbind(
    data.frame(term = sm$term, tier = "reliable_increase", share = sm$reliable_increase_share),
    data.frame(term = sm$term, tier = "uncertain", share = sm$uncertain_share),
    data.frame(term = sm$term, tier = "reliable_decrease", share = sm$reliable_decrease_share),
    data.frame(term = sm$term, tier = "negligible_change", share = sm$negligible_share %||% 0)
  )
  long$tier <- factor(long$tier, levels = names(pal$colors))
  ggplot2::ggplot(long, ggplot2::aes(x = .data$term, y = .data$share, fill = .data$tier)) +
    ggplot2::geom_col(width = 0.62, color = "#222222", linewidth = 0.3) +
    ggplot2::scale_fill_manual(values = pal$colors, labels = pal$labels, name = "Trend confidence", drop = FALSE) +
    ggplot2::scale_y_continuous(limits = c(0, 1.02)) +
    ggplot2::labs(
      title = "Site-level trend confidence breakdown",
      x = NULL, y = "Share of evaluated sites"
    ) +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(legend.position = "bottom")
}

#' Plot the Three Core Counterfactual and Spatial Reliability Maps
#'
#' Renders a publication-ready three-panel map triptych (`env_change`,
#' `suitability_change`, and `reliability_class`) from a
#' [cast_explain_raster()] object, with optional China boundaries and South China
#' Sea nine-dash-line inset.
#'
#' @param x A `cast_explanation_raster` object.
#' @param type One of `"triptych"`, `"env_change"`, `"suitability"`, or
#'   `"reliability"`. Default `"triptych"`.
#' @param basemap Geographic basemap: `"none"`, `"world"`, or `"china"`.
#'   Default `"none"`.
#' @param display_resolution Target display resolution in degrees for WGS84
#'   reprojection when rendering `triptych` or `china` basemaps. Default `0.06`.
#' @param title Optional super-title passed to `patchwork::plot_annotation()`.
#' @param ... Unused additional arguments.
#' @return A `ggplot2` or `patchwork` plot object.
#' @export
plot.cast_explanation_raster <- function(x,
                                         type = c("triptych", "env_change", "suitability", "reliability"),
                                         basemap = c("none", "world", "china"),
                                         display_resolution = 0.06,
                                         title = NULL,
                                         ...) {
  check_suggested("ggplot2", "for plotting cast_explanation_raster objects")
  check_suggested("terra", "for reading raster layers in plot.cast_explanation_raster()")
  type <- match.arg(type)
  basemap <- match.arg(basemap)
  if (type == "triptych") check_suggested("patchwork", "for triptych map assembly")

  r <- x$raster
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

  build_env <- function() {
    df <- to_df("env_change", "average")
    sc_fn <- function(guide) {
      ggplot2::scale_fill_viridis_c(
        option = "inferno", na.value = NA, name = x$env_change_var,
        guide = if (identical(guide, "none")) "none" else "colourbar"
      )
    }
    .cast_map_surface(
      df, "val", sc_fn,
      title = paste0("Environmental change (", x$env_change_var, ")"),
      legend_name = x$env_change_var,
      cell_size = res_xy, basemap = basemap, raster = TRUE
    )
  }

  build_suit <- function() {
    df <- to_df("suitability_change", "average")
    bnd <- max(0.05, unname(stats::quantile(abs(df$val), 0.99, na.rm = TRUE)))
    sc_fn <- function(guide) {
      ggplot2::scale_fill_gradient2(
        low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0,
        limits = c(-bnd, bnd), oob = scales::squish, na.value = NA, name = "Delta S",
        guide = if (identical(guide, "none")) "none" else "colourbar"
      )
    }
    .cast_map_surface(
      df, "val", sc_fn,
      title = "Climate-driven suitability change",
      legend_name = "Suitability change",
      cell_size = res_xy, basemap = basemap, raster = TRUE
    )
  }

  build_rel <- function() {
    df <- to_df("reliability_class", "near")
    pal <- .cast_explain_palette("#94A3B8")
    df$val_chr <- factor(
      ifelse(df$val > 1.5, "negligible_change",
             ifelse(df$val > 0.5, "reliable_increase",
                    ifelse(df$val < -0.5, "reliable_decrease", "uncertain"))),
      levels = names(pal$colors)
    )
    sc_fn <- function(guide) {
      ggplot2::scale_fill_manual(
        values = pal$colors, labels = pal$labels,
        name = NULL, drop = FALSE,
        guide = if (identical(guide, "none")) "none" else "legend"
      )
    }
    .cast_map_surface(
      df, "val_chr", sc_fn,
      title = sprintf("Trend confidence (>=%.0f%%)", x$threshold * 100),
      legend_name = NULL,
      cell_size = res_xy, basemap = basemap, raster = TRUE
    )
  }

  if (type == "env_change") return(build_env())
  if (type == "suitability") return(build_suit())
  if (type == "reliability") return(build_rel())

  out <- patchwork::wrap_plots(build_env(), build_suit(), build_rel(), ncol = 3L)
  if (!is.null(title)) {
    out <- out + patchwork::plot_annotation(title = title)
  }
  out
}
