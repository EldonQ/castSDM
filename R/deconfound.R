#' Nonlinear Spatial+ Deconfounding for Causal Species Distribution Models
#'
#' Fits Dupont, Wood & Augustin (2022) and Dupont & Augustin (2024)
#' basis-level Nonlinear Spatial+ using \pkg{mgcv} to separate unmeasured spatial
#' confounding \eqn{g(s)} from nonlinear environmental response curves
#' \eqn{h_j(X_j)} and compute causal identifiability diagnostics under
#' Gilbert et al. (2026).
#'
#' @details
#' Stage 1 constructs penalized cubic regression spline bases \eqn{B_j(X_j)}
#' (\code{mgcv::smoothCon}) and residualizes every basis column against a shared
#' isotropic thin-plate spatial spline \eqn{s(s_x, s_y)} (\code{bs = "tp"}) to
#' quantify local non-spatial variance share \eqn{R^2_{\text{local}, j}}.
#' Stage 2 fits a penalized spatial GAM (\code{mgcv::gam} / \code{mgcv::bam}
#' with \code{paraPen}) on the spatially deconfounded bases \eqn{\tilde{B}_j}
#' plus the shared spatial basis. Because both stages share the same spatial
#' spline basis, the stripped spatial confounder \eqn{g(s)} collapses
#' algebraically to a single coefficient vector \code{delta_gamma}, preserving
#' an exact identity on the training linear predictor and enabling fast
#' block-streamed raster projection.
#'
#' @param data A \code{data.frame} containing species occurrence/background
#'   labels, spatial coordinates, and environmental predictors, OR a
#'   \code{cast_result} object from \code{\link{cast_run}}.
#' @param covariates Character vector of predictor column names. Defaults to
#'   all screened environmental variables when \code{data} is a \code{cast_result},
#'   or \code{get_env_vars(data)}.
#' @param response Name of binary response column (`0`/`1`), default
#'   \code{"presence"}.
#' @param coords Character vector of length 2 giving spatial coordinate columns,
#'   default \code{c("lon", "lat")}.
#' @param k_x Integer basis dimension for univariate environmental smooths,
#'   default \code{6L}.
#' @param k_s Integer basis dimension for the 2D thin-plate spatial spline,
#'   default \code{60L}.
#' @param max_knots Integer maximum knots for thin-plate spline approximation,
#'   default \code{400L}.
#' @param identifiability_threshold Numeric threshold in \code{(0, 1)} below
#'   which predictors trigger a low-identifiability diagnostic flag, default
#'   \code{0.15}.
#' @param fit_naive Logical. Also fit a matched non-spatial GAM baseline for
#'   direct response-curve and projection-bias comparison? Default \code{TRUE}.
#' @param verbose Logical. Print progress and diagnostics, default \code{TRUE}.
#'
#' @return An object of class \code{"cast_deconfound"}.
#' @references
#' Dupont, E., Wood, S. N., & Augustin, N. H. (2022). Spatial+: a novel
#' approach to spatial confounding. \emph{Biometrics}, 78(4), 1279-1290.
#'
#' Dupont, E., & Augustin, N. H. (2024). Spatial confounding and Spatial+ for
#' nonlinear covariate effects. \emph{Journal of Agricultural, Biological and
#' Environmental Statistics}, 29, 455-470.
#'
#' Gilbert, B., Datta, A., Casey, J. A., & Ogburn, E. L. (2026). A causal
#' inference framework for spatial confounding. \emph{Journal of the Royal
#' Statistical Society Series A}, in press.
#' @seealso [predict.cast_deconfound()], [cast_deconfound_raster()],
#'   [plot.cast_deconfound()], [cast_figures()]
#' @export
cast_deconfound <- function(data,
                            covariates = NULL,
                            response = "presence",
                            coords = c("lon", "lat"),
                            k_x = 6L,
                            k_s = 60L,
                            max_knots = 400L,
                            identifiability_threshold = 0.15,
                            fit_naive = TRUE,
                            verbose = TRUE) {
  check_suggested("mgcv", "for Nonlinear Spatial+ deconfounding in cast_deconfound()")

  if (inherits(data, "cast_result")) {
    if (inherits(data$deconfound, "cast_deconfound") &&
        is.null(covariates) &&
        identical(as.logical(fit_naive), !is.null(data$deconfound$naive_fit)) &&
        identical(as.integer(k_x), as.integer(data$deconfound$k_x)) &&
        identical(as.integer(k_s), as.integer(data$deconfound$k_s))) {
      return(data$deconfound)
    }
    df <- NULL
    if (is.data.frame(data$data)) {
      df <- data$data
    } else if (!is.null(data$fit_full) && is.data.frame(data$fit_full$data)) {
      df <- data$fit_full$data
    } else if (!is.null(data$fit) && is.data.frame(data$fit$data)) {
      df <- data$fit$data
    } else if (!is.null(data$output_dir) && file.exists(file.path(data$output_dir, "stages/01_prepare.rds"))) {
      prep <- readRDS(file.path(data$output_dir, "stages/01_prepare.rds"))
      df <- rbind(prep$train, prep$test)
    }
    if (!is.data.frame(df)) {
      cli::cli_abort("Supplied {.cls cast_result} object does not retain training data.")
    }
    if (is.null(covariates)) {
      covariates <- (data$fit_full %||% data$fit)$env_vars
    }
  } else if (is.data.frame(data)) {
    df <- data
  } else {
    cli::cli_abort("{.arg data} must be a data.frame or a {.cls cast_result} object.")
  }

  if (length(coords) != 2L || !all(coords %in% names(df))) {
    cli::cli_abort("{.arg coords} must name two coordinate columns present in {.arg data}.")
  }
  if (!response %in% names(df)) {
    cli::cli_abort("Response column {.val {response}} not found in {.arg data}.")
  }
  if (is.null(covariates)) {
    covariates <- setdiff(get_env_vars(df), c(response, coords, "fold", ".fold"))
  }
  if (!is.character(covariates) || !length(covariates) || any(!covariates %in% names(df))) {
    cli::cli_abort("{.arg covariates} must name valid numeric columns in {.arg data}.")
  }

  k_x <- .cast_check_scalar(k_x, "k_x", lower = 3L, integer = TRUE)
  k_s <- .cast_check_scalar(k_s, "k_s", lower = 12L, integer = TRUE)
  max_knots <- .cast_check_scalar(max_knots, "max_knots", lower = k_s, integer = TRUE)
  identifiability_threshold <- .cast_check_scalar(
    identifiability_threshold, "identifiability_threshold",
    lower = 0, upper = 1, min_inclusive = FALSE
  )

  cols <- unique(c(response, coords, covariates))
  ok <- stats::complete.cases(df[, cols, drop = FALSE]) &
    Reduce(`&`, lapply(cols, function(c) is.finite(df[[c]])))
  df <- df[ok, cols, drop = FALSE]
  n <- nrow(df)
  if (n < 30L) {
    cli::cli_abort("Insufficient complete finite observations ({n}) for cast_deconfound().")
  }
  y <- as.numeric(df[[response]])
  if (!all(y %in% c(0, 1)) || length(unique(y)) < 2L) {
    cli::cli_abort("Response {.val {response}} must contain both 0 and 1 values.")
  }

  # Isotropic coordinate standardization (preserves meter/degree aspect ratio)
  lon_mean <- mean(df[[coords[1L]]])
  lat_mean <- mean(df[[coords[2L]]])
  coord_sd <- max(stats::sd(df[[coords[1L]]]), stats::sd(df[[coords[2L]]]))
  if (!is.finite(coord_sd) || coord_sd <= 0) coord_sd <- 1
  sx <- (df[[coords[1L]]] - lon_mean) / coord_sd
  sy <- (df[[coords[2L]]] - lat_mean) / coord_sd

  k_s_use <- as.integer(min(k_s, max(12L, floor(n / 6L))))
  sp_df <- data.frame(sx = sx, sy = sy)

  # Deterministic shared spatial spline basis across Stage 1 and Stage 2
  sm_sp <- .cast_with_seed(1L, {
    mgcv::smoothCon(
      mgcv::s(sx, sy, bs = "tp", k = k_s_use, xt = list(max.knots = max_knots)),
      data = sp_df,
      absorb.cons = TRUE
    )[[1L]]
  })
  X_sp <- sm_sp$X
  S_sp <- sm_sp$S[[1L]]

  fit_spatial_1d <- function(vec) {
    f_s <- mgcv::gam(
      y_val ~ X_sp,
      data = list(y_val = vec, X_sp = X_sp),
      paraPen = list(X_sp = list(S_sp)),
      method = "REML"
    )
    sp_idx <- grep("^X_sp([0-9]+)?$", names(stats::coef(f_s)))
    list(
      b0 = unname(stats::coef(f_s)[1L]),
      gamma = unname(stats::coef(f_s)[sp_idx]),
      fitted = as.numeric(stats::fitted(f_s)),
      resid = as.numeric(stats::residuals(f_s))
    )
  }

  smooth_objs <- list()
  B_list <- list()
  Btilde_list <- list()
  G_list <- list()
  Gamma_basis_list <- list()
  S_list <- list()
  diag_rows <- list()
  var_ranges <- list()
  is_linear <- stats::setNames(logical(length(covariates)), covariates)
  x_centers <- stats::setNames(numeric(length(covariates)), covariates)

  for (v in covariates) {
    xv <- df[[v]]
    var_ranges[[v]] <- range(xv)
    n_uniq <- length(unique(xv))
    raw_sp <- fit_spatial_1d(xv)
    v_tot <- stats::var(xv)
    v_loc <- stats::var(raw_sp$resid)
    r2_local <- if (v_tot > 0) min(1, max(0, v_loc / v_tot)) else 0

    if (n_uniq < 5L) {
      is_linear[[v]] <- TRUE
      x_centers[[v]] <- mean(xv)
      B_v <- matrix(xv - x_centers[[v]], ncol = 1L)
      S_v <- matrix(0, nrow = 1L, ncol = 1L)
      smooth_objs[[v]] <- NULL
    } else {
      is_linear[[v]] <- FALSE
      k_use <- as.integer(min(k_x, max(4L, n_uniq - 2L)))
      sm <- mgcv::smoothCon(
        mgcv::s(x_tmp, bs = "cr", k = k_use),
        data = data.frame(x_tmp = xv),
        absorb.cons = TRUE
      )[[1L]]
      B_v <- sm$X
      S_v <- sm$S[[1L]]
      smooth_objs[[v]] <- sm
    }

    m_v <- ncol(B_v)
    Btilde_v <- matrix(0, nrow = n, ncol = m_v)
    G_v <- matrix(0, nrow = n, ncol = m_v)
    Gamma_mat <- matrix(0, nrow = ncol(X_sp), ncol = m_v)

    for (j in seq_len(m_v)) {
      fb <- fit_spatial_1d(B_v[, j])
      Btilde_v[, j] <- fb$resid
      G_v[, j] <- fb$fitted
      Gamma_mat[, j] <- fb$gamma
    }

    B_list[[v]] <- B_v
    Btilde_list[[v]] <- Btilde_v
    G_list[[v]] <- G_v
    Gamma_basis_list[[v]] <- Gamma_mat
    S_list[[v]] <- S_v

    diag_rows[[v]] <- data.frame(
      variable = v,
      r2_local = r2_local,
      spatial_confounding = 1 - r2_local,
      low_identifiability = r2_local < identifiability_threshold,
      n_basis = m_v,
      k_x = if (is_linear[[v]]) 1L else smooth_objs[[v]]$bs.dim,
      stringsAsFactors = FALSE
    )
  }

  # Stage 2: Deconfounded spatial GAM
  bt_names <- paste0("Bt_", make.names(covariates))
  names(bt_names) <- covariates
  dat_list <- list(y_resp = y, X_sp = X_sp)
  para_pen <- list(X_sp = list(S_sp))
  for (v in covariates) {
    nm <- bt_names[[v]]
    dat_list[[nm]] <- Btilde_list[[v]]
    if (!is_linear[[v]]) {
      para_pen[[nm]] <- list(S_list[[v]])
    }
  }

  rhs <- paste(c(unname(bt_names), "X_sp"), collapse = " + ")
  fml <- stats::as.formula(paste("y_resp ~", rhs))
  fit <- if (n <= 10000L) {
    mgcv::gam(fml, data = dat_list, family = stats::binomial(),
              paraPen = para_pen, method = "REML")
  } else {
    mgcv::bam(fml, data = dat_list, family = stats::binomial(),
              paraPen = para_pen, method = "fREML", discrete = TRUE)
  }

  coef_names <- names(stats::coef(fit))
  idx_map <- list()
  for (v in covariates) {
    nm <- bt_names[[v]]
    pat <- paste0("^", gsub("([.|()\\^{}+$*?\\[\\]])", "\\\\\\1", nm), "([0-9]+)?$")
    hits <- grep(pat, coef_names)
    if (length(hits) != ncol(Btilde_list[[v]])) {
      cli::cli_abort("Internal coefficient slice mismatch for {.val {v}}.")
    }
    idx_map[[v]] <- hits
  }
  sp_idx <- grep("^X_sp([0-9]+)?$", coef_names)
  gamma_plus <- unname(stats::coef(fit)[sp_idx])
  b0 <- unname(stats::coef(fit)[1L])

  # Exact algebraic collapse of g_hat(s) = g+(s) - sum_v G_v(s) %*% beta_v
  H_env_train <- matrix(0, nrow = n, ncol = length(covariates))
  G_beta_train <- matrix(0, nrow = n, ncol = length(covariates))
  gamma_env_sp <- numeric(ncol(X_sp))
  for (k in seq_along(covariates)) {
    v <- covariates[k]
    beta_v <- unname(stats::coef(fit)[idx_map[[v]]])
    H_env_train[, k] <- as.numeric(B_list[[v]] %*% beta_v)
    G_beta_train[, k] <- as.numeric(G_list[[v]] %*% beta_v)
    gamma_env_sp <- gamma_env_sp + as.numeric(Gamma_basis_list[[v]] %*% beta_v)
  }

  delta_gamma <- gamma_plus - gamma_env_sp
  g_sp_train <- as.numeric(X_sp %*% delta_gamma)
  g_exact_train <- as.numeric(X_sp %*% gamma_plus) - rowSums(G_beta_train)
  c_g0 <- mean(g_exact_train - g_sp_train)
  g_hat_train <- c_g0 + g_sp_train
  max_ident_err <- max(abs(as.numeric(stats::predict(fit, type = "link")) -
                             (b0 + c_g0 + rowSums(H_env_train) + g_sp_train)))

  diagnostics <- do.call(rbind, diag_rows)
  rownames(diagnostics) <- NULL

  # Matched non-spatial GAM baseline (optional, for curve and projection bias contrast)
  naive_fit <- NULL
  if (isTRUE(fit_naive)) {
    ns_terms <- vapply(covariates, function(v) {
      if (is_linear[[v]]) v else paste0("s(", v, ", bs='cr', k=", smooth_objs[[v]]$bs.dim, ")")
    }, character(1))
    fml_ns <- stats::as.formula(paste(response, "~", paste(ns_terms, collapse = " + ")))
    naive_fit <- if (n <= 10000L) {
      mgcv::gam(fml_ns, data = df, family = stats::binomial(), method = "REML")
    } else {
      mgcv::bam(fml_ns, data = df, family = stats::binomial(), method = "fREML", discrete = TRUE)
    }
    diagnostics$curve_rmse_vs_naive <- vapply(covariates, function(v) {
      if (is_linear[[v]]) return(NA_real_)
      xg <- seq(var_ranges[[v]][1L], var_ranges[[v]][2L], length.out = 50L)
      c_sp <- .cast_deconfound_curve(smooth_objs[[v]], is_linear[[v]], x_centers[[v]],
                                     stats::coef(fit)[idx_map[[v]]],
                                     fit$Vp[idx_map[[v]], idx_map[[v]], drop = FALSE], xg)
      c_ns <- .cast_naive_gam_curve(naive_fit, df, v, xg)
      if (is.null(c_ns)) NA_real_ else sqrt(mean(((c_sp$est - mean(c_sp$est)) -
                                                    (c_ns$est - mean(c_ns$est)))^2))
    }, numeric(1))
  }

  low_vars <- diagnostics$variable[diagnostics$low_identifiability]
  if (length(low_vars)) {
    cli::cli_warn(c(
      "Low non-spatial local variation detected (R2_local < {identifiability_threshold}): {.val {low_vars}}.",
      "i" = "Causal curves for highly collinear predictors carry wide uncertainty."
    ))
  }

  out <- list(
    fit = fit,
    naive_fit = naive_fit,
    covariates = covariates,
    response = response,
    coords = coords,
    n = n,
    k_x = k_x,
    k_s = k_s_use,
    max_knots = max_knots,
    identifiability_threshold = identifiability_threshold,
    lon_mean = lon_mean,
    lat_mean = lat_mean,
    coord_sd = coord_sd,
    sm_sp = sm_sp,
    smooth_objs = smooth_objs,
    is_linear = is_linear,
    x_centers = x_centers,
    idx_map = idx_map,
    b0 = b0,
    c_g0 = c_g0,
    delta_gamma = delta_gamma,
    g_mean_train = mean(g_hat_train),
    var_ranges = var_ranges,
    train_medians = stats::setNames(lapply(covariates, function(v) stats::median(df[[v]])), covariates),
    diagnostics = diagnostics,
    max_ident_err = max_ident_err
  )
  class(out) <- "cast_deconfound"
  if (isTRUE(verbose)) print(out)
  out
}

# Internal helper: evaluate one Spatial+ smooth curve + 95% analytical CI
.cast_deconfound_curve <- function(sm, is_lin, x_ctr, beta_v, Vp_v, x_grid, level = 0.95) {
  B_grid <- if (isTRUE(is_lin)) {
    matrix(x_grid - x_ctr, ncol = 1L)
  } else {
    mgcv::PredictMat(sm, data.frame(x_tmp = x_grid))
  }
  est <- as.numeric(B_grid %*% beta_v)
  se <- sqrt(pmax(0, rowSums((B_grid %*% Vp_v) * B_grid)))
  z_crit <- stats::qnorm(0.5 + level / 2)
  data.frame(
    x = x_grid,
    est = est,
    se = se,
    lwr = est - z_crit * se,
    upr = est + z_crit * se
  )
}

# Internal helper: evaluate matched non-spatial GAM centered smooth term
.cast_naive_gam_curve <- function(gam_fit, ref_df, v_name, x_grid) {
  if (is.null(gam_fit)) return(NULL)
  nd <- as.data.frame(lapply(ref_df[1L, , drop = FALSE], function(col) rep(col, length(x_grid))))
  for (nm in names(nd)) if (is.numeric(nd[[nm]])) nd[[nm]] <- stats::median(ref_df[[nm]])
  nd[[v_name]] <- x_grid
  pr <- stats::predict(gam_fit, newdata = nd, type = "terms", se.fit = TRUE)
  hit <- grep(paste0("^s\\(", gsub("([.|()\\^{}+$*?\\[\\]])", "\\\\\\1", v_name), "\\)$"),
              colnames(pr$fit))
  if (length(hit) != 1L) hit <- match(v_name, colnames(pr$fit))
  if (is.na(hit) || length(hit) != 1L) return(NULL)
  est <- as.numeric(pr$fit[, hit])
  se <- as.numeric(pr$se.fit[, hit])
  est_c <- est - mean(est)
  data.frame(x = x_grid, est = est_c, se = se,
             lwr = est_c - 1.96 * se, upr = est_c + 1.96 * se)
}

# Internal helper: compute pure environmental linear predictor sum_v B_v(X_v) %*% beta_v
.cast_deconfound_eta_env <- function(object, df) {
  eta <- numeric(nrow(df))
  for (v in object$covariates) {
    B_v <- if (object$is_linear[[v]]) {
      matrix(df[[v]] - object$x_centers[[v]], ncol = 1L)
    } else {
      mgcv::PredictMat(object$smooth_objs[[v]], data.frame(x_tmp = df[[v]]))
    }
    beta_v <- unname(stats::coef(object$fit)[object$idx_map[[v]]])
    eta <- eta + as.numeric(B_v %*% beta_v)
  }
  eta
}

# Internal helper: evaluate stripped spatial confounder g(s) cleanly
.cast_deconfound_g <- function(object, df, X_sp = NULL) {
  if (is.null(X_sp)) {
    sx <- (df[[object$coords[1L]]] - object$lon_mean) / object$coord_sd
    sy <- (df[[object$coords[2L]]] - object$lat_mean) / object$coord_sd
    X_sp <- mgcv::PredictMat(object$sm_sp, data.frame(sx = sx, sy = sy))
  }
  object$c_g0 + as.numeric(X_sp %*% object$delta_gamma)
}

#' @export
print.cast_deconfound <- function(x, ...) {
  cli::cli_h3("Nonlinear Spatial+ Deconfounded SDM")
  cli::cli_text("n = {x$n}, predictors = {length(x$covariates)}, k_x = {x$k_x}, k_s = {x$k_s}, converged = {isTRUE(x$fit$converged)}")
  cli::cli_text("Algebraic separation max error: {format(x$max_ident_err, scientific = TRUE, digits = 3)}")
  print(x$diagnostics, digits = 3, row.names = FALSE)
  invisible(x)
}

#' @export
summary.cast_deconfound <- function(object, ...) {
  list(
    n = object$n,
    covariates = object$covariates,
    converged = isTRUE(object$fit$converged),
    max_ident_err = object$max_ident_err,
    diagnostics = object$diagnostics,
    gam_summary = summary(object$fit)
  )
}

#' Predict from a Nonlinear Spatial+ Model
#'
#' @param object A \code{\link{cast_deconfound}} object.
#' @param newdata A \code{data.frame} of predictor values (plus coordinate
#'   columns for \code{type = "full"}, \code{"confounder"}, or \code{mode = "full"}).
#' @param type Prediction output type: \code{"env"} (pure causal environmental
#'   suitability at mean spatial background), \code{"full"} (environmental +
#'   spatial confounder \eqn{g(s)}), \code{"confounder"} (stripped spatial
#'   field \eqn{g(s)} on logit scale), \code{"curve"} (unconfounded nonlinear
#'   response curve for \code{variable}), or \code{"delta"} (counterfactual
#'   suitability shift from \code{newdata} to \code{future}).
#' @param variable Predictor name when \code{type = "curve"}.
#' @param future Optional counterfactual \code{data.frame} when
#'   \code{type = "delta"}.
#' @param grid_n Integer number of evaluation points when \code{type = "curve"}
#'   and \code{newdata} is omitted.
#' @param mode For \code{type = "delta"}: hold spatial confounder \eqn{g(s)}
#'   fixed (\code{"full"}, default) or evaluate pure environmental change
#'   (\code{"env"}).
#' @param ... Unused additional arguments.
#' @return Numeric vector (for \code{"env"}, \code{"full"}, \code{"confounder"})
#'   or \code{data.frame} (for \code{"curve"} or \code{"delta"}).
#' @export
predict.cast_deconfound <- function(object,
                                    newdata = NULL,
                                    type = c("env", "full", "confounder", "curve", "delta"),
                                    variable = NULL,
                                    future = NULL,
                                    grid_n = 50L,
                                    mode = c("full", "env"),
                                    ...) {
  if (!inherits(object, "cast_deconfound")) {
    cli::cli_abort("{.arg object} must be a {.cls cast_deconfound} object.")
  }
  type <- match.arg(type)
  mode <- match.arg(mode)

  if (type == "curve") {
    if (is.null(variable) || length(variable) != 1L || !variable %in% object$covariates) {
      cli::cli_abort("Specify a single fitted predictor in {.arg variable}.")
    }
    xg <- if (!is.null(newdata) && variable %in% names(newdata)) {
      newdata[[variable]]
    } else {
      rng <- object$var_ranges[[variable]]
      seq(rng[1L], rng[2L], length.out = grid_n)
    }
    idx <- object$idx_map[[variable]]
    return(.cast_deconfound_curve(
      object$smooth_objs[[variable]], object$is_linear[[variable]],
      object$x_centers[[variable]], stats::coef(object$fit)[idx],
      object$fit$Vp[idx, idx, drop = FALSE], xg
    ))
  }

  if (!is.data.frame(newdata)) cli::cli_abort("{.arg newdata} must be a data.frame.")
  need_coords <- type %in% c("full", "confounder") || (type == "delta" && mode == "full")
  need_covs <- if (type == "confounder") character() else object$covariates
  miss <- setdiff(c(if (need_coords) object$coords, need_covs), names(newdata))
  if (length(miss)) cli::cli_abort("{.arg newdata} is missing columns: {.val {miss}}.")

  if (type == "confounder") {
    return(.cast_deconfound_g(object, newdata))
  }
  if (type == "env") {
    return(stats::plogis(object$b0 + object$g_mean_train + .cast_deconfound_eta_env(object, newdata)))
  }
  if (type == "full") {
    g_hat <- .cast_deconfound_g(object, newdata)
    return(stats::plogis(object$b0 + .cast_deconfound_eta_env(object, newdata) + g_hat))
  }

  # type == "delta"
  if (!is.data.frame(future) || nrow(future) != nrow(newdata) ||
      any(!object$covariates %in% names(future))) {
    cli::cli_abort("{.arg future} must be a data.frame matching rows and covariates of {.arg newdata}.")
  }
  eta_c <- .cast_deconfound_eta_env(object, newdata)
  eta_f <- .cast_deconfound_eta_env(object, future)
  base <- if (mode == "env") {
    object$b0 + object$g_mean_train
  } else {
    object$b0 + .cast_deconfound_g(object, newdata)
  }
  p_c <- stats::plogis(base + eta_c)
  p_f <- stats::plogis(base + eta_f)
  out <- data.frame(
    suitability_curr = p_c,
    suitability_fut = p_f,
    delta_causal = p_f - p_c,
    delta_eta_env = eta_f - eta_c
  )
  if (!is.null(object$naive_fit)) {
    p_nc <- as.numeric(stats::predict(object$naive_fit, newdata = newdata, type = "response"))
    p_nf <- as.numeric(stats::predict(object$naive_fit, newdata = future, type = "response"))
    out$delta_naive <- p_nf - p_nc
    out$confounding_bias <- out$delta_naive - out$delta_causal
  }
  out
}

#' Stream Spatial+ Deconfounded Suitability and Confounding Bias Maps to GeoTIFF
#'
#' Evaluates a fitted \code{\link{cast_deconfound}} model across current (and
#' optional future) \code{terra::SpatRaster} stacks in memory-bounded blocks,
#' writing float32 ZSTD GeoTIFF layers cleanly.
#'
#' @param object A \code{\link{cast_deconfound}} object.
#' @param current Current-period \code{terra::SpatRaster} containing
#'   \code{object$covariates}.
#' @param future Optional future-scenario \code{terra::SpatRaster} containing
#'   \code{object$covariates}.
#' @param filename Optional output GeoTIFF path. Defaults to a temporary file.
#' @param compare_naive Logical. Include \code{delta_naive} and
#'   \code{confounding_bias} when \code{future} and \code{object$naive_fit} are
#'   present. Default \code{TRUE}.
#' @param block_size Integer target cells per chunk, default \code{200000L}.
#' @param overwrite Logical. Overwrite existing file, default \code{TRUE}.
#' @param verbose Logical. Print wall-clock summary, default \code{TRUE}.
#' @return Multi-layer \code{terra::SpatRaster} with a \code{deconfound_summary}
#'   attribute.
#' @export
cast_deconfound_raster <- function(object,
                                   current,
                                   future = NULL,
                                   filename = NULL,
                                   compare_naive = TRUE,
                                   block_size = 200000L,
                                   overwrite = TRUE,
                                   verbose = TRUE) {
  check_suggested("terra", "for raster projection in cast_deconfound_raster()")
  if (inherits(object, "cast_result")) {
    object <- object$deconfound %||%
      object$fit_full$models$deconfound$model %||%
      object$fit$models$deconfound$model
  }
  if (!inherits(object, "cast_deconfound")) {
    cli::cli_abort("{.arg object} must be a {.cls cast_deconfound} object (or a {.cls cast_result} fitted with {.val deconfound}).")
  }
  if (is.character(current)) current <- terra::rast(current)
  if (!inherits(current, "SpatRaster")) cli::cli_abort("{.arg current} must be a SpatRaster.")
  vars <- object$covariates
  miss_c <- setdiff(vars, names(current))
  if (length(miss_c)) cli::cli_abort("{.arg current} is missing bands: {.val {miss_c}}.")
  r_c <- current[[vars]]

  has_fut <- !is.null(future)
  if (has_fut) {
    if (is.character(future)) future <- terra::rast(future)
    if (!inherits(future, "SpatRaster")) cli::cli_abort("{.arg future} must be a SpatRaster.")
    miss_f <- setdiff(vars, names(future))
    if (length(miss_f)) cli::cli_abort("{.arg future} is missing bands: {.val {miss_f}}.")
    r_f <- future[[vars]]
    if (!isTRUE(terra::compareGeom(r_c[[1L]], r_f[[1L]], stopOnError = FALSE))) {
      cli::cli_abort("{.arg future} raster geometry does not match {.arg current}.")
    }
  }

  include_naive <- has_fut && isTRUE(compare_naive) && !is.null(object$naive_fit)
  layers <- c("g_confounder", "suitability_env", "suitability_full")
  if (has_fut) {
    layers <- c(layers, "delta_causal", "delta_env")
    if (include_naive) layers <- c(layers, "delta_naive", "confounding_bias")
  }

  if (is.null(filename)) filename <- tempfile("cast_deconfound_", fileext = ".tif")
  writer <- .cast_raster_writer(r_c[[1L]], filename, layers, datatype = "FLT4S", overwrite = overwrite)

  nr <- terra::nrow(r_c)
  nc <- terra::ncol(r_c)
  rows_per_block <- max(1L, min(nr, as.integer(floor(block_size / nc))))
  starts <- seq.int(1L, nr, by = rows_per_block)

  n_valid <- 0
  sum_d_causal <- 0
  sum_d_naive <- 0
  sum_abs_bias <- 0
  n_bias_gt10 <- 0
  n_sign_flip <- 0

  t0 <- proc.time()[["elapsed"]]
  tryCatch({
    for (first in starts) {
      count <- min(rows_per_block, nr - first + 1L)
      vals_c <- .cast_raster_block(r_c, row = first, nrows = count)
      df_c <- as.data.frame(vals_c, check.names = FALSE)
      ok <- stats::complete.cases(df_c)
      if (has_fut) {
        vals_f <- .cast_raster_block(r_f, row = first, nrows = count)
        df_f <- as.data.frame(vals_f, check.names = FALSE)
        ok <- ok & stats::complete.cases(df_f)
      }

      out_mat <- matrix(NA_real_, nrow = nrow(df_c), ncol = length(layers))
      if (any(ok)) {
        cell_idx <- ((first - 1L) * nc + 1L):((first + count - 1L) * nc)
        xy <- terra::xyFromCell(r_c[[1L]], cell_idx[ok])
        sub_c <- df_c[ok, , drop = FALSE]
        sub_c[[object$coords[1L]]] <- xy[, 1L]
        sub_c[[object$coords[2L]]] <- xy[, 2L]

        g_hat <- .cast_deconfound_g(object, sub_c)
        eta_c <- .cast_deconfound_eta_env(object, sub_c)
        p_env_c <- stats::plogis(object$b0 + object$g_mean_train + eta_c)
        p_full_c <- stats::plogis(object$b0 + g_hat + eta_c)

        out_mat[ok, 1L] <- g_hat
        out_mat[ok, 2L] <- p_env_c
        out_mat[ok, 3L] <- p_full_c

        k_ok <- sum(ok)
        n_valid <- n_valid + k_ok

        if (has_fut) {
          sub_f <- df_f[ok, , drop = FALSE]
          eta_f <- .cast_deconfound_eta_env(object, sub_f)
          p_env_f <- stats::plogis(object$b0 + object$g_mean_train + eta_f)
          p_full_f <- stats::plogis(object$b0 + g_hat + eta_f)
          d_causal <- p_full_f - p_full_c
          d_env <- p_env_f - p_env_c

          out_mat[ok, 4L] <- d_causal
          out_mat[ok, 5L] <- d_env
          sum_d_causal <- sum_d_causal + sum(d_causal)

          if (include_naive) {
            p_nc <- as.numeric(stats::predict(object$naive_fit, newdata = sub_c[, vars, drop = FALSE], type = "response"))
            p_nf <- as.numeric(stats::predict(object$naive_fit, newdata = sub_f[, vars, drop = FALSE], type = "response"))
            d_naive <- p_nf - p_nc
            bias <- d_naive - d_causal
            out_mat[ok, 6L] <- d_naive
            out_mat[ok, 7L] <- bias
            sum_d_naive <- sum_d_naive + sum(d_naive)
            sum_abs_bias <- sum_abs_bias + sum(abs(bias))
            n_bias_gt10 <- n_bias_gt10 + sum(abs(bias) > 0.10)
            n_sign_flip <- n_sign_flip + sum((d_naive > 0.02 & d_causal < -0.02) | (d_naive < -0.02 & d_causal > 0.02))
          }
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
    elapsed_s = elapsed_s,
    mean_delta_causal = if (has_fut && n_valid > 0) sum_d_causal / n_valid else NA_real_,
    mean_delta_naive = if (include_naive && n_valid > 0) sum_d_naive / n_valid else NA_real_,
    mean_abs_bias = if (include_naive && n_valid > 0) sum_abs_bias / n_valid else NA_real_,
    share_bias_gt_0.10 = if (include_naive && n_valid > 0) n_bias_gt10 / n_valid else NA_real_,
    share_sign_flip = if (include_naive && n_valid > 0) n_sign_flip / n_valid else NA_real_,
    stringsAsFactors = FALSE
  )
  attr(out_r, "deconfound_summary") <- summ
  if (isTRUE(verbose)) {
    cli::cli_inform("Spatial+ raster written ({n_valid} valid cells in {round(elapsed_s, 1)} s): {.path {filename}}")
  }
  out_r
}

#' Plot Nonlinear Spatial+ Diagnostics, Causal Curves, or Spatial Maps
#'
#' @param x A \code{\link{cast_deconfound}} object.
#' @param type One of \code{"diagnostics"} (causal identifiability \eqn{R^2_{\text{local}}}),
#'   \code{"curves"} (Spatial+ vs naive response curves with 95\% CI), or
#'   \code{"maps"} (spatial confounder, pure environmental niche, and bias maps).
#' @param variables Optional subset of covariate names for \code{type = "curves"}.
#' @param raster Optional \code{SpatRaster} or GeoTIFF path from
#'   \code{\link{cast_deconfound_raster}} when \code{type = "maps"}.
#' @param basemap Geographic basemap for \code{type = "maps"}: \code{"none"},
#'   \code{"world"}, or \code{"china"}.
#' @param display_resolution Numeric target resolution in degrees for map rendering,
#'   default \code{0.02}.
#' @param ... Unused additional arguments.
#' @return A \code{ggplot2} or \code{patchwork} plot object.
#' @export
plot.cast_deconfound <- function(x,
                                 type = c("diagnostics", "curves", "maps"),
                                 variables = NULL,
                                 raster = NULL,
                                 basemap = c("none", "world", "china"),
                                 display_resolution = 0.02,
                                 ...) {
  if (!inherits(x, "cast_deconfound")) {
    cli::cli_abort("{.arg x} must be a {.cls cast_deconfound} object.")
  }
  check_suggested("ggplot2", "for plotting cast_deconfound objects")
  type <- match.arg(type)
  basemap <- match.arg(basemap)

  if (type == "diagnostics") {
    d <- x$diagnostics
    d$flag <- factor(
      ifelse(d$low_identifiability, "Low local variation", "Identifiable"),
      levels = c("Identifiable", "Low local variation")
    )
    return(
      ggplot2::ggplot(d, ggplot2::aes(x = .data$r2_local, y = stats::reorder(.data$variable, .data$r2_local),
                                      colour = .data$flag)) +
        ggplot2::geom_vline(xintercept = x$identifiability_threshold, linetype = "dashed", colour = "#B2182B") +
        ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$r2_local,
                                           yend = stats::reorder(.data$variable, .data$r2_local)), linewidth = 0.85) +
        ggplot2::geom_point(size = 2.6) +
        ggplot2::scale_colour_manual(values = c("Identifiable" = "#005A4E", "Low local variation" = "#D95F02"),
                                     name = NULL) +
        ggplot2::scale_x_continuous(limits = c(0, 1), labels = function(z) paste0(round(100 * z), "%")) +
        ggplot2::labs(
          title = "Spatial Confounding Identifiability (R2_local)",
          subtitle = sprintf("Share of environmental variance orthogonal to smooth space (threshold = %.0f%%)",
                             100 * x$identifiability_threshold),
          x = "Local non-spatial variance share", y = NULL
        ) +
        theme_cast() +
        ggplot2::theme(legend.position = "bottom")
    )
  }

  if (type == "curves") {
    vars_use <- if (is.null(variables)) {
      utils::head(x$covariates[!x$is_linear], 6L)
    } else {
      intersect(variables, x$covariates)
    }
    if (!length(vars_use)) vars_use <- utils::head(x$covariates, 4L)
    rows <- list()
    med_df <- as.data.frame(x$train_medians, check.names = FALSE)
    for (v in vars_use) {
      c_sp <- predict.cast_deconfound(x, type = "curve", variable = v, grid_n = 50L)
      c_sp$est <- c_sp$est - mean(c_sp$est)
      c_sp$lwr <- c_sp$est - 1.96 * c_sp$se
      c_sp$upr <- c_sp$est + 1.96 * c_sp$se
      c_sp$method <- "Spatial+"
      c_sp$variable <- v
      rows[[length(rows) + 1L]] <- c_sp
      if (!is.null(x$naive_fit)) {
        c_ns <- .cast_naive_gam_curve(x$naive_fit, med_df, v, c_sp$x)
        if (!is.null(c_ns)) {
          c_ns$method <- "Naive GAM"
          c_ns$variable <- v
          rows[[length(rows) + 1L]] <- c_ns
        }
      }
    }
    df_c <- do.call(rbind, rows)
    df_c$method <- factor(df_c$method, levels = c("Naive GAM", "Spatial+"))
    rib <- df_c[df_c$method == "Spatial+", , drop = FALSE]
    return(
      ggplot2::ggplot(df_c, ggplot2::aes(x = .data$x, y = .data$est, colour = .data$method, linetype = .data$method)) +
        ggplot2::geom_hline(yintercept = 0, linetype = "dotted", colour = "grey65") +
        ggplot2::geom_ribbon(data = rib, ggplot2::aes(x = .data$x, ymin = .data$lwr, ymax = .data$upr),
                             inherit.aes = FALSE, fill = "#005A4E", alpha = 0.16) +
        ggplot2::geom_line(linewidth = 0.9) +
        ggplot2::facet_wrap(~variable, scales = "free", ncol = min(3L, length(vars_use))) +
        ggplot2::scale_colour_manual(values = c("Naive GAM" = "#D95F02", "Spatial+" = "#005A4E"), name = NULL) +
        ggplot2::scale_linetype_manual(values = c("Naive GAM" = "dashed", "Spatial+" = "solid"), name = NULL) +
        ggplot2::labs(
          title = "Deconfounded Spatial+ vs Naive Environmental Response Curves",
          subtitle = "Shaded band shows 95% analytical Bayesian CI of Spatial+",
          x = "Environmental predictor", y = "Centered logit effect"
        ) +
        theme_cast() +
        ggplot2::theme(legend.position = "bottom")
    )
  }

  # type == "maps"
  check_suggested("terra", "for Spatial+ raster plotting")
  check_suggested("patchwork", "for Spatial+ multi-panel maps")
  r <- if (is.character(raster)) terra::rast(raster) else raster
  if (!inherits(r, "SpatRaster") || !all(c("g_confounder", "suitability_env") %in% names(r))) {
    cli::cli_abort("{.arg raster} must be a SpatRaster from cast_deconfound_raster().")
  }
  panels <- list()
  band_specs <- list(
    list(name = "g_confounder", title = "Stripped spatial confounder g(s)", kind = "signed", leg = "logit"),
    list(name = "suitability_env", title = "Causal environmental suitability", kind = "prob", leg = "Suit.")
  )
  if ("delta_causal" %in% names(r)) {
    band_specs[[3L]] <- list(name = "delta_causal", title = "Causal suitability change", kind = "signed", leg = "dP")
  }
  if ("confounding_bias" %in% names(r)) {
    band_specs[[length(band_specs) + 1L]] <- list(name = "confounding_bias", title = "Naive SDM confounding bias", kind = "signed", leg = "Bias")
  }

  r_base <- terra::project(r[[1L]], "EPSG:4326", res = display_resolution, method = "average")
  res_xy <- terra::res(r_base)
  for (sp_i in band_specs) local({
    spec_cur <- sp_i
    ri <- if (spec_cur$name == names(r)[1L]) r_base else terra::project(r[[spec_cur$name]], r_base, method = "average")
    df_i <- terra::as.data.frame(ri, xy = TRUE, na.rm = TRUE)
    names(df_i) <- c("lon", "lat", "val")
    if (spec_cur$kind == "prob") {
      leg_lbl <- spec_cur$leg
      sc_fn <- function(guide) ggplot2::scale_fill_viridis_c(
        limits = c(0, 1), option = "mako", direction = -1, na.value = NA, name = leg_lbl,
        guide = if (identical(guide, "none")) "none" else "colourbar"
      )
    } else {
      bnd <- max(1e-4, unname(stats::quantile(abs(df_i$val), 0.99, na.rm = TRUE)))
      leg_lbl <- spec_cur$leg
      sc_fn <- function(guide) ggplot2::scale_fill_gradient2(
        low = "#2166AC", mid = "#F5F5F5", high = "#B2182B", midpoint = 0,
        limits = c(-bnd, bnd), oob = scales::squish, na.value = NA, name = leg_lbl,
        guide = if (identical(guide, "none")) "none" else "colourbar"
      )
    }
    panels[[length(panels) + 1L]] <<- .cast_map_surface(
      df_i, "val", sc_fn, title = spec_cur$title, legend_name = spec_cur$leg,
      cell_size = res_xy, basemap = basemap, raster = TRUE
    )
  })
  patchwork::wrap_plots(panels, ncol = 2L)
}
