#' Spatial Cross-Fitted Doubly-Robust Shift-Intervention SDM (DR-Shift)
#'
#' Estimates the debiased global average causal shift effect and spatially
#' heterogeneous shift effect surface (DR-Learner) under any user-declared
#' environmental shift or future scenario, without parametric linearity
#' assumptions or hardcoded variable heuristics.
#'
#' @details
#' For an environmental shift \eqn{X \mapsto X^\delta}, the Neyman-orthogonal
#' doubly-robust shift score (Kennedy 2023; Diaz et al. 2023) is computed across
#' out-of-fold spatial cross-fitting folds \eqn{k = 1, \dots, K}:
#' \deqn{\phi_i(\delta) = [\hat{m}^{(-k)}(X_i^\delta) - \hat{m}^{(-k)}(X_i)] + [\hat{r}^{(-k)}(X_i) - 1][Y_i - \hat{m}^{(-k)}(X_i)],}
#' where \eqn{\hat{m}^{(-k)}} is the cross-fitted suitability/outcome model and
#' \eqn{\hat{r}^{(-k)}(x) = \hat{p}(X^\delta = x) / \hat{p}(X = x)} is the
#' cross-fitted classification-based density ratio with quantile clipping and
#' Hajek normalization. Spatial cluster-robust standard errors account for
#' geographic autocorrelation, and a penalized GAM smooth (\code{mgcv::bam})
#' regresses \eqn{\phi_i(\delta)} on key environmental modifiers to produce a
#' spatially varying shift effect surface (\code{DR-Learner}).
#'
#' @param data A \code{data.frame} containing \code{response} and covariates, or
#'   a \code{cast_result} object returned by \code{\link{cast_run}}.
#' @param shift Environmental shift specification: either a named numeric vector
#'   or named list of additive raw-unit shifts (e.g. \code{c(bio11 = 2.0)}), or
#'   a counterfactual \code{data.frame} with shifted covariate columns matching
#'   rows of \code{data}.
#' @param covariates Optional character vector of adjustment covariates. Defaults
#'   to all varying numeric predictors in \code{data} (or \code{fit$env_vars}
#'   when \code{data} is a \code{cast_result}).
#' @param folds Optional integer/factor vector of spatial cross-fitting fold IDs.
#'   When \code{NULL}, inherited from \code{cast_result} or built automatically
#'   from \code{lon}/\code{lat} spatial k-means (or stratified random folds).
#' @param clusters Optional vector of spatial cluster IDs for cluster-robust
#'   standard errors. When \code{NULL}, built from a spatial grid over
#'   \code{lon}/\code{lat} (if present) or defaults to \code{folds}.
#' @param response Character. Outcome column name, default \code{"presence"}.
#' @param engine Character. Nuisance outcome learner: \code{"rf"} (default,
#'   probability/regression forest via \pkg{ranger}) or \code{"gam"}
#'   (\pkg{mgcv::bam}).
#' @param cate Logical. Fit heterogeneous spatial shift surface via DR-Learner
#'   (\code{mgcv::bam}), default \code{TRUE}.
#' @param modifiers Optional character vector of modifier covariates governing
#'   heterogeneity in the DR-Learner surface. Defaults to up to 3 covariates
#'   combining primary shifted driver(s) and top heterogeneity-correlated
#'   covariates.
#' @param cate_k Integer. Basis dimension per smooth term in DR-Learner GAM,
#'   default \code{5L}.
#' @param ntree Integer. Trees per cross-fitted nuisance forest, default
#'   \code{300L}.
#' @param min_node_size Integer. Minimum leaf size in nuisance forests, default
#'   \code{10L}.
#' @param clip_q Numeric quantile in \code{(0.5, 1]} for upper clipping of
#'   density-ratio weights before Hajek normalization, default \code{0.98}.
#' @param cluster_size Optional spatial grid edge length (in coordinate units of
#'   \code{lon}/\code{lat}) for automatic cluster construction when
#'   \code{clusters = NULL}.
#' @param num_threads Integer. Threads for \pkg{ranger} / \pkg{mgcv}, default
#'   \code{1L}.
#' @param seed Integer random seed, default \code{42L}.
#' @param verbose Logical. Print summary diagnostics, default \code{TRUE}.
#'
#' @return An object of class \code{"cast_causal_shift"} containing global
#'   \code{ate} (DR-Shift), \code{ate_plugin}, \code{bias_correction},
#'   \code{se_iid}, \code{se_cluster}, \code{cluster_inflation}, \code{ci_low},
#'   \code{ci_high}, \code{p_value}, \code{ess_ratio}, \code{scores} (per-row
#'   plug-in, density ratio, and orthogonal pseudo-outcomes), fitted
#'   \code{cate_fit}, and gradient summary.
#' @export
cast_causal_shift <- function(data,
                              shift,
                              covariates = NULL,
                              folds = NULL,
                              clusters = NULL,
                              response = "presence",
                              engine = c("rf", "gam"),
                              cate = TRUE,
                              modifiers = NULL,
                              cate_k = 5L,
                              ntree = 300L,
                              min_node_size = 10L,
                              clip_q = 0.98,
                              cluster_size = NULL,
                              num_threads = 1L,
                              seed = 42L,
                              verbose = TRUE) {
  engine <- match.arg(engine)
  check_suggested("ranger", "for cross-fitted nuisance and density-ratio models in cast_causal_shift()")
  if (engine == "gam" || isTRUE(cate)) {
    check_suggested("mgcv", "for GAM nuisance / DR-Learner CATE estimation in cast_causal_shift()")
  }
  num_threads <- .cast_check_scalar(num_threads, "num_threads", lower = 1, integer = TRUE)
  ntree <- .cast_check_scalar(ntree, "ntree", lower = 10, integer = TRUE)
  min_node_size <- .cast_check_scalar(min_node_size, "min_node_size", lower = 1, integer = TRUE)
  cate_k <- .cast_check_scalar(cate_k, "cate_k", lower = 3, integer = TRUE)
  clip_q <- .cast_check_scalar(clip_q, "clip_q", lower = 0.5, upper = 1, min_inclusive = FALSE)
  seed <- .cast_check_scalar(seed, "seed", integer = TRUE)

  prep <- .cast_shift_prepare_inputs(data, response, covariates, folds)
  data <- prep$data
  response <- prep$response
  covariates <- prep$covariates
  folds <- prep$folds

  cf <- .cast_shift_build_counterfactual(data, shift, covariates)
  df_shift_in <- cf$df_shift
  shifted_vars <- cf$shifted_vars
  shift_label <- cf$shift_label

  if (!is.null(folds) && length(folds) != nrow(data)) {
    cli::cli_abort("{.arg folds} length ({length(folds)}) must match nrow(data) ({nrow(data)}).")
  }
  if (!is.null(clusters) && length(clusters) != nrow(data)) {
    cli::cli_abort("{.arg clusters} length ({length(clusters)}) must match nrow(data) ({nrow(data)}).")
  }

  req_cols <- unique(c(response, covariates, if (!is.null(modifiers)) intersect(modifiers, names(data))))
  ok <- stats::complete.cases(data[, req_cols, drop = FALSE]) &
    stats::complete.cases(df_shift_in[, covariates, drop = FALSE])
  if (!is.null(folds)) ok <- ok & !is.na(folds)
  if (!is.null(clusters)) ok <- ok & !is.na(clusters)
  if (sum(ok) < 30L) cli::cli_abort("Insufficient complete finite observations ({sum(ok)}) for cast_causal_shift().")

  df <- data[ok, , drop = FALSE]
  df_shift <- df_shift_in[ok, , drop = FALSE]
  n <- nrow(df)
  y <- as.numeric(df[[response]])
  is_binary <- all(y %in% c(0, 1)) && length(unique(y)) == 2L

  fold_info <- .cast_shift_resolve_folds(df, y, is_binary, if (is.null(folds)) NULL else folds[ok], seed)
  f_vec <- fold_info$f_vec
  u_folds <- fold_info$u_folds
  cl_vec <- .cast_shift_resolve_clusters(df, if (is.null(clusters)) NULL else clusters[ok], cluster_size, f_vec)

  # Stage 1: Spatial Cross-Fitted Outcome & Density-Ratio Nuisance Models
  cf_fit <- .cast_shift_crossfit(
    df = df, df_shift = df_shift, response = response, covariates = covariates,
    is_binary = is_binary, f_vec = f_vec, u_folds = u_folds, engine = engine,
    ntree = ntree, min_node_size = min_node_size, num_threads = num_threads, seed = seed
  )
  m_obs <- cf_fit$m_obs
  m_shf <- cf_fit$m_shf
  r_raw <- cf_fit$r_raw

  # Hajek stabilization & overlap diagnostics
  cap <- as.numeric(stats::quantile(r_raw, clip_q, na.rm = TRUE))
  r_stab <- pmin(r_raw, cap)
  mean_r <- mean(r_stab, na.rm = TRUE)
  if (!is.finite(mean_r) || mean_r <= 0) cli::cli_abort("Degenerate density ratio weights under {.arg shift}.")
  r_stab <- r_stab / mean_r
  ess_ratio <- (sum(r_stab)^2 / sum(r_stab^2)) / n
  if (ess_ratio < 0.15) {
    cli::cli_warn("Low density-ratio effective sample size (ESS = {sprintf('%.1f%%', 100 * ess_ratio)}); shift moves many sites near/beyond observed covariate overlap.")
  }

  # Stage 2: Doubly-Robust Global Shift ATE & Spatial Cluster-Robust SE
  plugin_i <- m_shf - m_obs
  phi_i <- plugin_i + (r_stab - 1) * (y - m_obs)

  ate_plugin <- mean(plugin_i)
  g_stats <- .cast_shift_cluster_stats(phi_i, cl_vec)
  ate <- g_stats$ate
  bias_correction <- ate - ate_plugin
  se_iid <- g_stats$se_iid
  G <- g_stats$n_clusters
  se_cluster <- g_stats$se_cluster
  cluster_inflation <- g_stats$cluster_inflation
  t_stat <- g_stats$t_stat
  p_val <- g_stats$p_value
  ci_low <- g_stats$ci_low
  ci_high <- g_stats$ci_high

  # Stage 3: Heterogeneous Spatial Shift Effect via DR-Learner (mgcv::bam)
  cate_res <- .cast_shift_fit_cate(
    df = df, phi_i = phi_i, covariates = covariates, shifted_vars = shifted_vars,
    modifiers = modifiers, cate = cate, cate_k = cate_k, cl_vec = cl_vec
  )
  cate_fit <- cate_res$cate_fit
  used_modifiers <- cate_res$used_modifiers
  gradient <- cate_res$gradient
  mod_medians <- cate_res$mod_medians
  mod_ranges <- cate_res$mod_ranges

  spatial_diagnostics <- if (all(c("lon", "lat") %in% names(df))) {
    coords_m <- cbind(as.numeric(df$lon), as.numeric(df$lat))
    m_phi <- .cast_shift_moran_i(phi_i, coords_m)
    m_res <- if (!is.null(cate_fit)) {
      pred_tr <- as.numeric(stats::predict(cate_fit, newdata = df[, used_modifiers, drop = FALSE], discrete = FALSE))
      .cast_shift_moran_i(phi_i - pred_tr, coords_m)
    } else NULL
    list(
      moran_i_phi = m_phi$I,
      moran_p_phi = m_phi$p_value,
      moran_i_resid = if (!is.null(m_res)) m_res$I else NA_real_,
      moran_p_resid = if (!is.null(m_res)) m_res$p_value else NA_real_,
      knn_k = m_phi$k,
      n_clusters = G,
      kappa = cluster_inflation
    )
  } else NULL

  scores_df <- data.frame(
    y = y,
    m_obs = m_obs,
    m_shift = m_shf,
    plugin = plugin_i,
    density_ratio_raw = r_raw,
    density_ratio = r_stab,
    phi = phi_i,
    fold = f_vec,
    cluster = cl_vec,
    stringsAsFactors = FALSE
  )
  if (all(c("lon", "lat") %in% names(df))) {
    scores_df$lon <- df$lon
    scores_df$lat <- df$lat
  }

  res <- structure(
    list(
      shift_label = shift_label,
      shifted_vars = shifted_vars,
      covariates = covariates,
      modifiers = used_modifiers,
      engine = engine,
      response = response,
      n = n,
      n_folds = length(u_folds),
      n_clusters = G,
      ate = ate,
      ate_plugin = ate_plugin,
      bias_correction = bias_correction,
      se_iid = se_iid,
      se_cluster = se_cluster,
      cluster_inflation = cluster_inflation,
      t_stat = t_stat,
      p_value = p_val,
      ci_low = ci_low,
      ci_high = ci_high,
      ess_ratio = ess_ratio,
      clip_q = clip_q,
      scores = scores_df,
      cate_fit = cate_fit,
      modifier_data = if (length(used_modifiers)) df[, used_modifiers, drop = FALSE] else NULL,
      modifier_medians = mod_medians,
      modifier_ranges = mod_ranges,
      gradient = gradient,
      spatial_diagnostics = spatial_diagnostics
    ),
    class = "cast_causal_shift"
  )
  if (verbose) print(res)
  res
}

#' @export
print.cast_causal_shift <- function(x, ...) {
  cli::cli_h3("Spatial DR-Shift Causal Effect ({x$shift_label})")
  cli::cli_text("n = {x$n}, folds = {x$n_folds}, spatial clusters = {x$n_clusters}, engine = {x$engine}, ESS = {sprintf('%.1f%%', 100 * x$ess_ratio)}")
  cli::cli_text("DR-Shift ATE: {sprintf('%+.5f', x$ate)} (cluster SE = {sprintf('%.5f', x$se_cluster)}, 95% CI [{sprintf('%+.5f', x$ci_low)}, {sprintf('%+.5f', x$ci_high)}], p = {format.pval(x$p_value, digits = 3)})")
  cli::cli_text("Plug-in SDM mean: {sprintf('%+.5f', x$ate_plugin)} | Orthogonal bias correction: {sprintf('%+.5f', x$bias_correction)}")
  if (!is.null(x$cate_fit)) {
    cli::cli_text("DR-Learner CATE modifiers: {paste(x$modifiers, collapse = ', ')} (cluster inflation kappa = {sprintf('%.2f', x$cluster_inflation)})")
  }
  if (is.data.frame(x$gradient) && nrow(x$gradient) == 2L) {
    g <- x$gradient
    cli::cli_text("Gradient ({g$variable[1L]}): low half = {sprintf('%+.4f', g$ate[1L])} (p={format.pval(g$p_value[1L], digits=2)}) vs high half = {sprintf('%+.4f', g$ate[2L])} (p={format.pval(g$p_value[2L], digits=2)})")
  }
  sd_sp <- x$spatial_diagnostics
  if (is.list(sd_sp) && is.finite(sd_sp$moran_i_phi %||% NA_real_)) {
    if (is.finite(sd_sp$moran_i_resid %||% NA_real_)) {
      cli::cli_text("Spatial autocorrelation (k={sd_sp$knn_k}-NN Moran's I): phi = {sprintf('%+.3f', sd_sp$moran_i_phi)} (p={format.pval(sd_sp$moran_p_phi, digits=2)}), CATE residual = {sprintf('%+.3f', sd_sp$moran_i_resid)} (p={format.pval(sd_sp$moran_p_resid, digits=2)})")
    } else {
      cli::cli_text("Spatial autocorrelation (k={sd_sp$knn_k}-NN Moran's I): phi = {sprintf('%+.3f', sd_sp$moran_i_phi)} (p={format.pval(sd_sp$moran_p_phi, digits=2)})")
    }
  }
  invisible(x)
}

#' @export
summary.cast_causal_shift <- function(object, ...) {
  out <- data.frame(
    shift = object$shift_label,
    engine = object$engine,
    n = object$n,
    n_folds = object$n_folds,
    n_clusters = object$n_clusters,
    ate = object$ate,
    ate_plugin = object$ate_plugin,
    bias_correction = object$bias_correction,
    se_iid = object$se_iid,
    se_cluster = object$se_cluster,
    cluster_inflation = object$cluster_inflation,
    ci_low = object$ci_low,
    ci_high = object$ci_high,
    p_value = object$p_value,
    ess_ratio = object$ess_ratio,
    stringsAsFactors = FALSE
  )
  if (is.data.frame(object$gradient) && nrow(object$gradient) == 2L) {
    out$low_half_ate <- object$gradient$ate[1L]
    out$low_half_p <- object$gradient$p_value[1L]
    out$high_half_ate <- object$gradient$ate[2L]
    out$high_half_p <- object$gradient$p_value[2L]
  } else {
    out$low_half_ate <- NA_real_
    out$low_half_p <- NA_real_
    out$high_half_ate <- NA_real_
    out$high_half_p <- NA_real_
  }
  sd_sp <- object$spatial_diagnostics
  out$moran_i_phi <- if (is.list(sd_sp)) sd_sp$moran_i_phi %||% NA_real_ else NA_real_
  out$moran_i_resid <- if (is.list(sd_sp)) sd_sp$moran_i_resid %||% NA_real_ else NA_real_
  out$moran_p_resid <- if (is.list(sd_sp)) sd_sp$moran_p_resid %||% NA_real_ else NA_real_
  out
}

#' Predict Heterogeneous Spatial Shift Effects from a \code{cast_causal_shift} Object
#'
#' Evaluates the cross-fitted DR-Learner shift effect surface and spatial
#' cluster-adjusted confidence intervals on new covariate rows.
#'
#' @param object A \code{\link{cast_causal_shift}} object fitted with \code{cate = TRUE}.
#' @param newdata A \code{data.frame} containing columns in \code{object$modifiers}.
#' @param level Numeric confidence level in \code{(0, 1)}, default \code{0.95}.
#' @param adjust_cluster Logical. Scale GAM pointwise SEs by
#'   \code{object$cluster_inflation}, default \code{TRUE}.
#' @param ... Unused additional arguments.
#'
#' @return A \code{data.frame} with columns \code{cate}, \code{se},
#'   \code{se_cluster}, \code{ci_low}, \code{ci_high}, \code{z}, and
#'   \code{significant} (\code{1}, \code{-1}, or \code{0}).
#' @export
predict.cast_causal_shift <- function(object, newdata, level = 0.95, adjust_cluster = TRUE, ...) {
  if (!inherits(object, "cast_causal_shift")) cli::cli_abort("{.arg object} must be a {.cls cast_causal_shift} object.")
  if (is.null(object$cate_fit)) cli::cli_abort("This {.cls cast_causal_shift} object was fitted with {.code cate = FALSE}.")
  if (!is.data.frame(newdata)) cli::cli_abort("{.arg newdata} must be a data.frame.")
  miss <- setdiff(object$modifiers, names(newdata))
  if (length(miss)) cli::cli_abort("{.arg newdata} lacks CATE modifiers: {.val {miss}}.")

  nd <- newdata[, object$modifiers, drop = FALSE]
  ok <- stats::complete.cases(nd)
  n <- nrow(nd)
  out <- data.frame(
    cate = rep(NA_real_, n),
    se = rep(NA_real_, n),
    se_cluster = rep(NA_real_, n),
    ci_low = rep(NA_real_, n),
    ci_high = rep(NA_real_, n),
    z = rep(NA_real_, n),
    significant = rep(NA_real_, n)
  )
  if (!any(ok)) return(out)

  pr <- stats::predict(object$cate_fit, newdata = nd[ok, , drop = FALSE], se.fit = TRUE, discrete = FALSE)
  est <- as.numeric(pr$fit)
  se_raw <- as.numeric(pr$se.fit)
  kappa <- if (isTRUE(adjust_cluster)) object$cluster_inflation else 1
  se_adj <- se_raw * kappa
  z_crit <- stats::qnorm(0.5 + level / 2)
  ci_l <- est - z_crit * se_adj
  ci_h <- est + z_crit * se_adj
  z_val <- est / pmax(se_adj, 1e-12)
  sig <- ifelse(ci_l > 0, 1, ifelse(ci_h < 0, -1, 0))

  out$cate[ok] <- est
  out$se[ok] <- se_raw
  out$se_cluster[ok] <- se_adj
  out$ci_low[ok] <- ci_l
  out$ci_high[ok] <- ci_h
  out$z[ok] <- z_val
  out$significant[ok] <- sig
  out
}

#' Stream Heterogeneous DR-Shift Effect Maps to GeoTIFF
#'
#' Evaluates a \code{\link{cast_causal_shift}} DR-Learner surface across a
#' covariate \code{terra::SpatRaster} stack in memory-bounded blocks, writing
#' four float32 ZSTD bands: \code{cate}, \code{cate_se}, \code{cate_z}, and
#' \code{cate_sig}.
#'
#' @param shift_obj A \code{\link{cast_causal_shift}} object with \code{cate = TRUE}.
#' @param env_stack A \code{terra::SpatRaster} stack covering \code{shift_obj$modifiers}.
#' @param filename Optional output GeoTIFF path. Defaults to a temporary file.
#' @param block_size Integer target cells per block, default \code{500000L}.
#' @param level Numeric confidence level, default \code{0.95}.
#' @param adjust_cluster Logical. Scale pointwise SEs by spatial cluster inflation
#'   factor, default \code{TRUE}.
#' @param overwrite Logical. Overwrite existing file, default \code{TRUE}.
#' @param verbose Logical. Print summary statistics, default \code{TRUE}.
#'
#' @return A 4-layer \code{terra::SpatRaster} with a \code{cate_summary}
#'   attribute summarising valid-cell statistics.
#' @export
cast_causal_shift_raster <- function(shift_obj,
                                     env_stack,
                                     filename = NULL,
                                     block_size = 500000L,
                                     level = 0.95,
                                     adjust_cluster = TRUE,
                                     overwrite = TRUE,
                                     verbose = TRUE) {
  check_suggested("terra", "for Spatial DR-Shift raster mapping")
  if (!inherits(shift_obj, "cast_causal_shift") || is.null(shift_obj$cate_fit)) {
    cli::cli_abort("{.arg shift_obj} must be a {.cls cast_causal_shift} object with a fitted DR-Learner surface.")
  }
  if (is.character(env_stack)) env_stack <- terra::rast(env_stack)
  if (!inherits(env_stack, "SpatRaster")) cli::cli_abort("{.arg env_stack} must be a SpatRaster.")

  need <- shift_obj$modifiers
  miss <- setdiff(need, names(env_stack))
  if (length(miss)) cli::cli_abort("{.arg env_stack} lacks required DR-Learner modifiers: {.val {miss}}.")
  r_use <- env_stack[[need]]

  if (is.null(filename)) filename <- tempfile("cast_dr_shift_", fileext = ".tif")
  layers <- c("cate", "cate_se", "cate_z", "cate_sig")
  writer <- .cast_raster_writer(r_use[[1L]], filename, layers, datatype = "FLT4S", overwrite = overwrite)

  nr <- terra::nrow(r_use)
  nc <- terra::ncol(r_use)
  rows_per_block <- max(1L, min(nr, as.integer(floor(block_size / nc))))
  starts <- seq.int(1L, nr, by = rows_per_block)

  n_valid <- 0
  n_sig_pos <- 0
  n_sig_neg <- 0
  n_nonsig <- 0
  sum_cate <- 0
  sum_abs_cate <- 0

  tryCatch({
    for (first in starts) {
      count <- min(rows_per_block, nr - first + 1L)
      vals <- .cast_raster_block(r_use, row = first, nrows = count)
      df_blk <- as.data.frame(vals, check.names = FALSE)
      out_mat <- matrix(NA_real_, nrow = nrow(df_blk), ncol = 4L)
      ok <- stats::complete.cases(df_blk[, need, drop = FALSE])
      if (any(ok)) {
        pr <- stats::predict(shift_obj, newdata = df_blk[ok, need, drop = FALSE],
                             level = level, adjust_cluster = adjust_cluster)
        out_mat[ok, 1L] <- pr$cate
        out_mat[ok, 2L] <- pr$se_cluster
        out_mat[ok, 3L] <- pr$z
        out_mat[ok, 4L] <- pr$significant

        n_valid <- n_valid + sum(ok)
        sum_cate <- sum_cate + sum(pr$cate)
        sum_abs_cate <- sum_abs_cate + sum(abs(pr$cate))
        n_sig_pos <- n_sig_pos + sum(pr$significant == 1)
        n_sig_neg <- n_sig_neg + sum(pr$significant == -1)
        n_nonsig <- n_nonsig + sum(pr$significant == 0)
      }
      .cast_writer_block(writer, out_mat, first, count)
    }
    .cast_writer_finish(writer)
  }, error = function(e) {
    .cast_writer_abort(writer)
    stop(e)
  })

  out_r <- terra::rast(filename)
  summ <- data.frame(
    shift = shift_obj$shift_label,
    n_valid = n_valid,
    mean_cate = if (n_valid > 0) sum_cate / n_valid else NA_real_,
    mean_abs_cate = if (n_valid > 0) sum_abs_cate / n_valid else NA_real_,
    share_sig_increase = if (n_valid > 0) n_sig_pos / n_valid else NA_real_,
    share_sig_decrease = if (n_valid > 0) n_sig_neg / n_valid else NA_real_,
    share_nonsignificant = if (n_valid > 0) n_nonsig / n_valid else NA_real_,
    ess_ratio = shift_obj$ess_ratio,
    stringsAsFactors = FALSE
  )
  attr(out_r, "cate_summary") <- summ
  if (verbose) {
    cli::cli_inform(paste0(
      "Spatial DR-Shift map ({shift_obj$shift_label}, n = {n_valid}): ",
      "mean = {sprintf('%+.5f', summ$mean_cate)}, sig+ = {sprintf('%.1f%%', 100 * summ$share_sig_increase)}, ",
      "sig- = {sprintf('%.1f%%', 100 * summ$share_sig_decrease)}, nonsig = {sprintf('%.1f%%', 100 * summ$share_nonsignificant)}."
    ))
  }
  out_r
}

#' Plot a \code{cast_causal_shift} Result (Heterogeneous Curve or Spatial Map)
#'
#' @param x A \code{\link{cast_causal_shift}} object.
#' @param raster Optional 4-layer \code{terra::SpatRaster} (or GeoTIFF path) from
#'   \code{\link{cast_causal_shift_raster}}. When \code{NULL}, plots the
#'   1D heterogeneous shift response curve with 95% cluster-adjusted CI.
#' @param variable Optional modifier name for the curve x-axis (defaults to the
#'   primary modifier).
#' @param basemap Geographic background for map mode: \code{"world"} (default),
#'   \code{"china"}, or \code{"none"}.
#' @param display_resolution WGS84 display resolution in degrees for raster maps,
#'   default \code{0.05}.
#' @param title Optional plot title.
#' @param ... Unused additional arguments.
#'
#' @return A \code{ggplot} or \code{patchwork} object.
#' @export
plot.cast_causal_shift <- function(x,
                                   raster = NULL,
                                   variable = NULL,
                                   basemap = c("world", "china", "none"),
                                   display_resolution = 0.05,
                                   title = NULL,
                                   ...) {
  check_suggested("ggplot2", "for plotting cast_causal_shift results")
  if (is.null(x$cate_fit)) cli::cli_abort("Cannot plot DR-Learner results when {.code cate = FALSE}.")

  if (is.null(raster)) {
    return(.cast_shift_plot_curve(x, variable = variable, title = title))
  }
  .cast_shift_plot_map(
    x,
    raster = raster,
    basemap = match.arg(basemap),
    display_resolution = display_resolution,
    title = title
  )
}

# Unwrap cast_result inputs and validate response + covariate columns
.cast_shift_prepare_inputs <- function(data, response, covariates, folds) {
  if (inherits(data, "cast_result")) {
    fit_obj <- data$fit
    if (is.null(fit_obj) || is.null(fit_obj$scaling$reference) || is.null(fit_obj$scaling$response)) {
      cli::cli_abort("The supplied {.cls cast_result} does not contain stored training data.")
    }
    df_in <- as.data.frame(fit_obj$scaling$reference, check.names = FALSE)
    resp_nm <- fit_obj$scaling$response_name %||% "presence"
    df_in[[resp_nm]] <- fit_obj$scaling$response
    response <- resp_nm
    if (is.null(covariates)) covariates <- fit_obj$env_vars
    if (!is.null(data$cv$fold_info) && nrow(data$cv$fold_info) == nrow(df_in)) {
      if (is.null(folds)) folds <- data$cv$fold_info$fold
      if (!"lon" %in% names(df_in) && "lon" %in% names(data$cv$fold_info)) df_in$lon <- data$cv$fold_info$lon
      if (!"lat" %in% names(df_in) && "lat" %in% names(data$cv$fold_info)) df_in$lat <- data$cv$fold_info$lat
    }
    data <- df_in
  }

  if (!is.data.frame(data) || !nrow(data)) {
    cli::cli_abort("{.arg data} must be a non-empty data.frame or {.cls cast_result}.")
  }
  if (!is.character(response) || length(response) != 1L || !response %in% names(data)) {
    cli::cli_abort("Response column {.field {response}} not found in {.arg data}.")
  }

  if (is.null(covariates)) {
    cand_cov <- setdiff(names(data), c(response, "lon", "lat"))
    covariates <- cand_cov[vapply(cand_cov, function(v) is.numeric(data[[v]]) && .cast_is_varying(data[[v]]), logical(1))]
  } else {
    covariates <- intersect(unique(covariates), names(data))
  }
  if (!length(covariates)) cli::cli_abort("No valid numeric covariates available for {.fun cast_causal_shift}.")
  .cast_check_numeric_predictors(data[, covariates, drop = FALSE], arg = "data")

  list(data = data, response = response, covariates = covariates, folds = folds)
}

# Build shifted counterfactual table and human-readable label
.cast_shift_build_counterfactual <- function(data, shift, covariates) {
  df_shift <- data[, covariates, drop = FALSE]

  if (is.data.frame(shift)) {
    if (nrow(shift) != nrow(data)) {
      cli::cli_abort("Counterfactual {.arg shift} data.frame ({nrow(shift)} rows) must match {.arg data} ({nrow(data)} rows).")
    }
    shared_sh <- intersect(covariates, names(shift))
    if (!length(shared_sh)) cli::cli_abort("{.arg shift} data.frame shares no columns with {.arg covariates}.")
    .cast_check_numeric_predictors(shift[, shared_sh, drop = FALSE], arg = "shift")
    for (v in shared_sh) df_shift[[v]] <- as.numeric(shift[[v]])
    shifted_vars <- shared_sh[vapply(shared_sh, function(v) {
      d <- as.numeric(df_shift[[v]]) - as.numeric(data[[v]])
      any(is.finite(d) & abs(d) > 1e-12)
    }, logical(1))]
    shift_label <- if (length(shifted_vars) <= 3L) {
      paste0("scenario(", paste(shifted_vars, collapse = ", "), ")")
    } else {
      sprintf("scenario(%d shifted predictors)", length(shifted_vars))
    }
  } else if (is.numeric(shift) || is.list(shift)) {
    nm <- names(shift)
    if (is.null(nm) || anyNA(nm) || any(!nzchar(nm)) || anyDuplicated(nm)) {
      cli::cli_abort("Additive {.arg shift} must be a uniquely named numeric vector or list (e.g. c(bio11 = 2)).")
    }
    miss_sh <- setdiff(nm, covariates)
    if (length(miss_sh)) cli::cli_abort("{.arg shift} names variables absent from {.arg covariates}: {.val {miss_sh}}.")
    vals <- vapply(nm, function(v) {
      sv <- as.numeric(shift[[v]])
      if (length(sv) != 1L || !is.finite(sv)) cli::cli_abort("{.arg shift} entry for {.val {v}} must be one finite number.")
      sv
    }, numeric(1))
    for (v in nm) df_shift[[v]] <- as.numeric(df_shift[[v]]) + vals[[v]]
    shifted_vars <- nm[vals != 0]
    shift_label <- paste(sprintf("%s %+g", shifted_vars, vals[shifted_vars]), collapse = ", ")
  } else {
    cli::cli_abort("{.arg shift} must be a named numeric vector/list or a counterfactual data.frame.")
  }

  if (!length(shifted_vars)) {
    cli::cli_abort("No covariate actually changes under {.arg shift}; cannot estimate a non-zero shift effect.")
  }
  list(df_shift = df_shift, shifted_vars = shifted_vars, shift_label = shift_label)
}

# Resolve spatial k-means, stratified random, or user cross-fitting folds
.cast_shift_resolve_folds <- function(df, y, is_binary, folds_ok, seed) {
  n <- nrow(df)
  if (!is.null(folds_ok)) {
    f_vec <- as.integer(factor(folds_ok))
  } else if (all(c("lon", "lat") %in% names(df)) &&
             all(is.finite(df$lon)) && all(is.finite(df$lat)) &&
             nrow(unique(df[, c("lon", "lat"), drop = FALSE])) >= 5L) {
    f_vec <- .cast_with_seed(seed, {
      xy <- scale(cbind(as.numeric(df$lon), as.numeric(df$lat)))
      stats::kmeans(xy, centers = 5L, nstart = 10L)$cluster
    })
  } else {
    f_vec <- .cast_with_seed(seed, {
      out_f <- integer(n)
      if (is_binary) {
        i1 <- which(y == 1); i0 <- which(y == 0)
        out_f[i1] <- sample(rep(1:5, length.out = length(i1)))
        out_f[i0] <- sample(rep(1:5, length.out = length(i0)))
      } else {
        out_f <- sample(rep(1:5, length.out = n))
      }
      out_f
    })
  }
  u_folds <- sort(unique(f_vec))
  if (length(u_folds) < 3L) cli::cli_abort("At least 3 distinct cross-fitting folds are required.")
  list(f_vec = f_vec, u_folds = u_folds)
}

# Resolve spatial grid or user-supplied cluster IDs for cluster-robust SEs
.cast_shift_resolve_clusters <- function(df, clusters_ok, cluster_size, f_vec) {
  if (!is.null(clusters_ok)) return(as.integer(factor(clusters_ok)))

  has_coords <- all(c("lon", "lat") %in% names(df)) &&
    all(is.finite(df$lon)) && all(is.finite(df$lat)) &&
    stats::sd(df$lon) > 0 && stats::sd(df$lat) > 0
  if (!has_coords) return(f_vec)

  lon <- as.numeric(df$lon)
  lat <- as.numeric(df$lat)
  if (is.null(cluster_size)) {
    gx <- floor(12 * (lon - min(lon)) / max(diff(range(lon)), 1e-9))
    gy <- floor(12 * (lat - min(lat)) / max(diff(range(lat)), 1e-9))
    cl_raw <- paste0(pmin(gx, 11L), "_", pmin(gy, 11L))
  } else {
    cluster_size <- .cast_check_scalar(cluster_size, "cluster_size", lower = 1e-9, min_inclusive = FALSE)
    gx <- floor((lon - min(lon)) / cluster_size)
    gy <- floor((lat - min(lat)) / cluster_size)
    cl_raw <- paste0(gx, "_", gy)
  }
  if (length(unique(cl_raw)) >= 10L) as.integer(factor(cl_raw)) else f_vec
}

.cast_shift_qname <- function(nm) sprintf("`%s`", gsub("`", "", nm))

# Cross-fit nuisance outcome models and classification density ratios
.cast_shift_crossfit <- function(df, df_shift, response, covariates, is_binary,
                                 f_vec, u_folds, engine, ntree, min_node_size,
                                 num_threads, seed) {
  n <- nrow(df)
  qcovs <- vapply(covariates, .cast_shift_qname, character(1))
  rhs <- paste(qcovs, collapse = " + ")
  f_y <- stats::as.formula(paste(.cast_shift_qname(response), "~", rhs))
  f_r <- stats::as.formula(paste(".is_shifted ~", rhs))

  m_obs <- numeric(n)
  m_shf <- numeric(n)
  r_raw <- numeric(n)

  for (fk in u_folds) {
    tr <- f_vec != fk
    te <- f_vec == fk

    d_tr <- df[tr, c(response, covariates), drop = FALSE]
    d_te_obs <- df[te, covariates, drop = FALSE]
    d_te_shf <- df_shift[te, covariates, drop = FALSE]

    if (engine == "rf") {
      if (is_binary) d_tr[[response]] <- factor(d_tr[[response]], levels = c(0, 1))
      mod_m <- ranger::ranger(
        formula = f_y, data = d_tr,
        probability = is_binary,
        num.trees = ntree, min.node.size = min_node_size,
        num.threads = num_threads, seed = seed + fk, verbose = FALSE
      )
      pr_obs <- stats::predict(mod_m, data = d_te_obs, num.threads = num_threads, seed = seed + fk)$predictions
      pr_shf <- stats::predict(mod_m, data = d_te_shf, num.threads = num_threads, seed = seed + fk)$predictions
      m_obs[te] <- if (is_binary) pr_obs[, "1"] else as.numeric(pr_obs)
      m_shf[te] <- if (is_binary) pr_shf[, "1"] else as.numeric(pr_shf)
    } else {
      gam_terms <- vapply(covariates, function(v) {
        xv <- d_tr[[v]]
        nm <- .cast_shift_qname(v)
        if (length(unique(xv)) >= 8L && length(unique(stats::quantile(xv, seq(0, 1, length.out = 5L), na.rm = TRUE))) >= 5L) {
          sprintf("s(%s, k = 5, bs = 'cr')", nm)
        } else if (length(unique(xv)) >= 6L) {
          sprintf("s(%s, k = 4, bs = 'tp')", nm)
        } else {
          nm
        }
      }, character(1))
      f_gam <- stats::as.formula(paste(.cast_shift_qname(response), "~", paste(gam_terms, collapse = " + ")), env = asNamespace("mgcv"))
      fam <- if (is_binary) stats::binomial() else stats::gaussian()
      mod_m <- mgcv::bam(f_gam, data = d_tr, family = fam, method = "fREML", select = TRUE,
                         discrete = any(grepl("^s\\(", gam_terms)), nthreads = num_threads)
      m_obs[te] <- as.numeric(stats::predict(mod_m, newdata = d_te_obs, type = "response", discrete = FALSE))
      m_shf[te] <- as.numeric(stats::predict(mod_m, newdata = d_te_shf, type = "response", discrete = FALSE))
    }

    # Classification-based density ratio r(x) = p(X_shift = x) / p(X = x)
    d0 <- df[tr, covariates, drop = FALSE]
    d0$.is_shifted <- factor(0L, levels = c(0L, 1L))
    d1 <- df_shift[tr, covariates, drop = FALSE]
    d1$.is_shifted <- factor(1L, levels = c(0L, 1L))
    d_cls <- rbind(d0, d1)

    mod_r <- ranger::ranger(
      formula = f_r, data = d_cls, probability = TRUE,
      num.trees = ntree, min.node.size = max(15L, min_node_size),
      num.threads = num_threads, seed = seed + 200L + fk, verbose = FALSE
    )
    p1 <- stats::predict(mod_r, data = d_te_obs, num.threads = num_threads, seed = seed + 200L + fk)$predictions[, "1"]
    p1 <- pmin(pmax(as.numeric(p1), 0.01), 0.99)
    r_raw[te] <- p1 / (1 - p1)
  }

  list(m_obs = m_obs, m_shf = m_shf, r_raw = r_raw)
}

# Shared cluster-robust inference for global ATE and gradient half strata
.cast_shift_cluster_stats <- function(vals, cl_ids) {
  n_v <- length(vals)
  ate <- mean(vals)
  se_iid <- stats::sd(vals) / sqrt(n_v)
  cl_sums <- tapply(vals - ate, cl_ids, sum)
  G <- length(cl_sums)
  se_cluster <- if (G >= 2L) sqrt((G / (G - 1)) * sum(cl_sums^2) / (n_v^2)) else se_iid
  cluster_inflation <- max(1, se_cluster / max(se_iid, 1e-12))

  df_t <- max(1L, G - 1L)
  t_stat <- ate / max(se_cluster, 1e-12)
  p_value <- 2 * stats::pt(-abs(t_stat), df = df_t)
  crit <- stats::qt(0.975, df = df_t)

  list(
    n = n_v,
    n_clusters = G,
    ate = ate,
    se_iid = se_iid,
    se_cluster = se_cluster,
    cluster_inflation = cluster_inflation,
    t_stat = t_stat,
    p_value = p_value,
    ci_low = ate - crit * se_cluster,
    ci_high = ate + crit * se_cluster
  )
}

# Row-standardized k-NN Moran's I diagnostic for orthogonal pseudo-outcomes/residuals
.cast_shift_moran_i <- function(values, coords, k = 8L) {
  empty <- list(I = NA_real_, z = NA_real_, p_value = NA_real_, k = as.integer(k))
  ok <- is.finite(values) & is.finite(coords[, 1L]) & is.finite(coords[, 2L])
  if (sum(ok) < 12L) return(empty)
  x <- as.numeric(values[ok])
  xy <- coords[ok, , drop = FALSE]
  if (!requireNamespace("FNN", quietly = TRUE) && nrow(xy) > 2000L) {
    sub <- round(seq(1, nrow(xy), length.out = 2000L))
    x <- x[sub]
    xy <- xy[sub, , drop = FALSE]
  }
  n <- length(x)
  k_use <- min(as.integer(k), n - 1L)
  if (k_use < 1L) return(empty)
  z <- x - mean(x)
  m2 <- sum(z^2)
  if (!is.finite(m2) || m2 <= 1e-15) return(empty)

  idx <- if (requireNamespace("FNN", quietly = TRUE)) {
    FNN::get.knn(xy, k = k_use)$nn.index
  } else {
    dmat <- as.matrix(stats::dist(xy))
    diag(dmat) <- Inf
    t(apply(dmat, 1L, function(row) order(row, method = "radix")[seq_len(k_use)]))
  }

  nbr_mean <- rowMeans(matrix(z[idx], nrow = n, ncol = k_use))
  moran_i <- sum(z * nbr_mean) / m2
  s0 <- n
  col_sums <- tabulate(as.vector(idx), nbins = n) / k_use
  s2 <- sum((1 + col_sums)^2)
  fwd <- rep(seq_len(n), times = k_use) * (n + 1) + as.vector(idx)
  rev_edge <- as.vector(idx) * (n + 1) + rep(seq_len(n), times = k_use)
  n_recip <- sum(!is.na(match(fwd, rev_edge)))
  s1 <- (n / k_use) + n_recip / (k_use^2)

  exp_i <- -1 / (n - 1)
  var_i <- (n^2 * s1 - n * s2 + 3 * s0^2) / (s0^2 * (n^2 - 1)) - exp_i^2
  if (!is.finite(var_i) || var_i <= 1e-15) return(empty)
  z_stat <- (moran_i - exp_i) / sqrt(var_i)
  list(I = moran_i, z = z_stat, p_value = 2 * stats::pnorm(-abs(z_stat)), k = k_use)
}

# Fit Stage 3 DR-Learner smooth CATE surface and cold/warm half gradient contrast
.cast_shift_fit_cate <- function(df, phi_i, covariates, shifted_vars, modifiers, cate, cate_k, cl_vec) {
  if (is.null(modifiers)) {
    valid_mod <- function(v) is.numeric(df[[v]]) && length(unique(df[[v]][is.finite(df[[v]])])) >= 6L
    sh_mods <- shifted_vars[vapply(shifted_vars, valid_mod, logical(1))]
    other_mods <- setdiff(covariates, sh_mods)
    other_mods <- other_mods[vapply(other_mods, valid_mod, logical(1))]
    if (length(other_mods)) {
      het_cor <- vapply(other_mods, function(v) {
        cval <- suppressWarnings(stats::cor(phi_i, as.numeric(df[[v]])))
        if (is.finite(cval)) abs(cval) else 0
      }, numeric(1))
      other_mods <- other_mods[order(-het_cor, other_mods, method = "radix")]
    }
    modifiers <- utils::head(c(sh_mods, other_mods), 3L)
  } else {
    modifiers <- intersect(unique(modifiers), covariates)
  }

  cate_fit <- NULL
  used_modifiers <- character(0)
  gradient <- NULL
  if (isTRUE(cate) && length(modifiers) > 0L) {
    smooth_terms <- character(0)
    for (mv in modifiers) {
      xv <- as.numeric(df[[mv]])
      nu <- length(unique(xv[is.finite(xv)]))
      if (nu >= 4L) {
        k_use <- min(as.integer(cate_k), max(3L, nu - 1L))
        q_ok <- length(unique(stats::quantile(xv, seq(0, 1, length.out = k_use), na.rm = TRUE))) >= k_use
        bs_use <- if (q_ok) "cr" else "tp"
        smooth_terms <- c(smooth_terms, sprintf("s(%s, k = %d, bs = '%s')", .cast_shift_qname(mv), k_use, bs_use))
        used_modifiers <- c(used_modifiers, mv)
      }
    }
    if (length(smooth_terms) > 0L) {
      d_cate <- df[, used_modifiers, drop = FALSE]
      d_cate$.phi <- phi_i
      fml_cate <- stats::as.formula(paste(".phi ~", paste(smooth_terms, collapse = " + ")), env = asNamespace("mgcv"))
      cate_fit <- mgcv::bam(fml_cate, data = d_cate, method = "fREML", select = TRUE, discrete = FALSE)

      # Primary modifier low-vs-high half contrast (reveals unimodal/regime flips)
      pm <- used_modifiers[1L]
      lo_idx <- df[[pm]] <= stats::median(df[[pm]], na.rm = TRUE)
      lo_st <- .cast_shift_cluster_stats(phi_i[lo_idx], cl_vec[lo_idx])
      hi_st <- .cast_shift_cluster_stats(phi_i[!lo_idx], cl_vec[!lo_idx])
      gradient <- data.frame(
        stratum = c("low_half", "high_half"),
        variable = c(pm, pm),
        n = c(lo_st$n, hi_st$n),
        ate = c(lo_st$ate, hi_st$ate),
        se_cluster = c(lo_st$se_cluster, hi_st$se_cluster),
        p_value = c(lo_st$p_value, hi_st$p_value),
        stringsAsFactors = FALSE
      )
    }
  }

  mod_medians <- if (length(used_modifiers)) {
    stats::setNames(vapply(used_modifiers, function(v) stats::median(as.numeric(df[[v]]), na.rm = TRUE), numeric(1)), used_modifiers)
  } else numeric(0)
  mod_ranges <- if (length(used_modifiers)) {
    stats::setNames(lapply(used_modifiers, function(v) stats::quantile(as.numeric(df[[v]]), c(0.01, 0.99), na.rm = TRUE)), used_modifiers)
  } else list()

  list(
    cate_fit = cate_fit,
    used_modifiers = used_modifiers,
    gradient = gradient,
    mod_medians = mod_medians,
    mod_ranges = mod_ranges
  )
}

# Plot 1D heterogeneous DR-Learner curve with cluster-adjusted 95% CI
.cast_shift_plot_curve <- function(x, variable = NULL, title = NULL) {
  v <- variable %||% x$modifiers[1L]
  if (!v %in% x$modifiers) cli::cli_abort("Variable {.val {v}} is not in fitted CATE modifiers: {.val {x$modifiers}}.")
  rng <- x$modifier_ranges[[v]] %||% range(x$modifier_data[[v]], na.rm = TRUE)
  grid <- as.data.frame(as.list(x$modifier_medians), check.names = FALSE)
  grid <- grid[rep(1L, 120L), , drop = FALSE]
  grid[[v]] <- seq(rng[1L], rng[2L], length.out = 120L)
  pr <- stats::predict(x, newdata = grid, level = 0.95, adjust_cluster = TRUE)
  df_p <- cbind(x_val = grid[[v]], pr)

  rug_vals <- x$modifier_data[[v]]
  rug_vals <- rug_vals[is.finite(rug_vals) & rug_vals >= rng[1L] & rug_vals <= rng[2L]]
  if (length(rug_vals) > 500L) {
    rug_vals <- rug_vals[round(seq(1, length(rug_vals), length.out = 500L))]
  }

  sub_txt <- sprintf(
    "DR-Shift ATE = %+.4f (95%% CI [%+.3f, %+.3f], p = %s)\nPlug-in = %+.4f | ESS = %.1f%%",
    x$ate, x$ci_low, x$ci_high, format.pval(x$p_value, digits = 2),
    x$ate_plugin, 100 * x$ess_ratio
  )
  ggplot2::ggplot(df_p, ggplot2::aes(x = .data$x_val, y = .data$cate)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "#6E7781", linewidth = 0.5) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$ci_low, ymax = .data$ci_high),
                         fill = "#2166AC", alpha = 0.18) +
    ggplot2::geom_line(colour = "#0B3D5C", linewidth = 0.95) +
    ggplot2::geom_rug(data = data.frame(x_val = rug_vals), ggplot2::aes(x = .data$x_val),
                      inherit.aes = FALSE, sides = "b", alpha = 0.25,
                      length = ggplot2::unit(0.025, "npc")) +
    ggplot2::labs(
      title = title %||% sprintf("Heterogeneous DR-Shift effect (%s)", x$shift_label),
      subtitle = sub_txt,
      x = .cast_var_label(v),
      y = "Debiased shift effect (dHSS)"
    ) +
    theme_cast(base_size = 10) +
    ggplot2::theme(
      plot.subtitle = ggplot2::element_text(size = 8, lineheight = 1.15),
      plot.margin = ggplot2::margin(6, 10, 6, 6)
    )
}

# Plot two-panel spatial CATE and cluster-significance raster maps
.cast_shift_plot_map <- function(x, raster, basemap, display_resolution, title = NULL) {
  check_suggested("terra", "for raster map plotting")
  check_suggested("patchwork", "for multi-panel DR-Shift map layout")
  r <- if (is.character(raster)) terra::rast(raster) else raster
  if (!inherits(r, "SpatRaster") || !all(c("cate", "cate_sig") %in% names(r))) {
    cli::cli_abort("{.arg raster} must be a SpatRaster with 'cate' and 'cate_sig' bands.")
  }

  r_c <- terra::project(r[["cate"]], "EPSG:4326", res = display_resolution, method = "average")
  r_s <- terra::project(r[["cate_sig"]], r_c, method = "near")
  res_xy <- terra::res(r_c)
  df_c <- terra::as.data.frame(r_c, xy = TRUE, na.rm = TRUE)
  names(df_c) <- c("lon", "lat", "val")
  df_s <- terra::as.data.frame(r_s, xy = TRUE, na.rm = TRUE)
  names(df_s) <- c("lon", "lat", "val")

  fin <- df_c$val[is.finite(df_c$val)]
  bnd <- unname(stats::quantile(abs(fin), 0.99, na.rm = TRUE))
  if (!is.finite(bnd) || bnd <= 0) bnd <- max(abs(fin), 1e-4)
  limits <- c(-bnd, bnd)
  scale_div <- function(guide) {
    ggplot2::scale_fill_gradient2(
      low = "#B35806", mid = "#F5F5F5", high = "#2166AC", midpoint = 0,
      limits = limits, oob = scales::squish, na.value = NA,
      name = "DR-Shift\ndHSS",
      guide = if (identical(guide, "none")) "none" else "colourbar"
    )
  }

  df_s$val <- factor(as.integer(round(df_s$val)), levels = c(-1L, 0L, 1L))
  scale_sig <- function(guide) {
    ggplot2::scale_fill_manual(
      values = c(`-1` = "#B35806", `0` = "#DCE1E6", `1` = "#2166AC"),
      breaks = c("-1", "0", "1"),
      labels = c("Sig. decrease", "Not significant", "Sig. increase"),
      drop = FALSE, na.value = NA, name = "95% Cluster CI",
      guide = if (identical(guide, "none")) "none" else "legend"
    )
  }

  p1_title <- if (!is.null(title)) paste0(title, " \u2014 Debiased effect") else "Debiased spatial shift effect"
  p1 <- .cast_map_surface(
    df_c, "val", scale_div,
    title = p1_title,
    subtitle = sprintf("99%% clip [%.3f, +%.3f]", -bnd, bnd),
    legend_name = "DR-Shift\ndHSS",
    cell_size = res_xy, basemap = basemap, raster = TRUE
  ) + ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 9.5),
    plot.subtitle = ggplot2::element_text(hjust = 0.5, colour = "grey35", size = 8)
  )
  p2 <- .cast_map_surface(
    df_s, "val", scale_sig,
    title = "Significant effect regions",
    subtitle = sprintf("Cluster-adjusted CI (kappa = %.2f)", x$cluster_inflation),
    legend_name = "95% Cluster CI",
    cell_size = res_xy, basemap = basemap, raster = TRUE
  ) + ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 9.5),
    plot.subtitle = ggplot2::element_text(hjust = 0.5, colour = "grey35", size = 8),
    legend.key.height = ggplot2::unit(0.45, "cm"),
    legend.key.width = ggplot2::unit(0.45, "cm")
  )
  (p1 + p2) + patchwork::plot_layout(ncol = 2L)
}
