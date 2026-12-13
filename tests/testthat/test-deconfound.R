test_that("cast_deconfound recovers nonlinear niche under spatial confounding and satisfies algebraic identity", {
  skip_if_not_installed("mgcv")
  set.seed(123)
  n <- 450L
  lon <- stats::runif(n, 0, 10)
  lat <- stats::runif(n, 0, 10)
  sx <- (lon - mean(lon)) / max(stats::sd(lon), stats::sd(lat))
  sy <- (lat - mean(lat)) / max(stats::sd(lon), stats::sd(lat))

  # Spatially smooth macro-gradient + independent local anomaly
  u_s <- 1.8 * sin(1.5 * sx) + 1.4 * cos(1.3 * sy)
  x1 <- 0.85 * u_s + stats::rnorm(n, sd = 0.65)
  x2 <- stats::rnorm(n, sd = 1.0)

  # Unimodal ecological response to x1 + monotonic threshold to x2 + confounder u_s
  h1_true <- function(v) -0.9 * (v - 0.3)^2 + 0.4 * v
  h2_true <- function(v) 0.7 * tanh(v)
  eta <- -0.1 + h1_true(x1) + h2_true(x2) + 1.4 * u_s
  y <- stats::rbinom(n, 1L, stats::plogis(eta))

  df <- data.frame(lon = lon, lat = lat, presence = y, x1 = x1, x2 = x2)
  dc <- cast_deconfound(df, covariates = c("x1", "x2"), k_x = 6L, k_s = 30L,
                        identifiability_threshold = 0.15, verbose = FALSE)

  expect_s3_class(dc, "cast_deconfound")
  expect_lt(dc$max_ident_err, 1e-10)
  expect_true(isTRUE(dc$fit$converged))
  expect_true(all(c("variable", "r2_local", "spatial_confounding", "low_identifiability") %in% names(dc$diagnostics)))
  expect_lt(dc$diagnostics$r2_local[dc$diagnostics$variable == "x1"],
            dc$diagnostics$r2_local[dc$diagnostics$variable == "x2"])

  # Compare curve RMSE on x1 against matched naive non-spatial GAM
  xg <- seq(stats::quantile(x1, 0.1), stats::quantile(x1, 0.9), length.out = 30L)
  c_sp <- stats::predict(dc, type = "curve", variable = "x1", newdata = data.frame(x1 = xg))
  c_ns <- castSDM:::.cast_naive_gam_curve(dc$naive_fit, df, "x1", xg)
  truth <- h1_true(xg) - mean(h1_true(xg))
  rmse_sp <- sqrt(mean(((c_sp$est - mean(c_sp$est)) - truth)^2))
  rmse_ns <- sqrt(mean(((c_ns$est - mean(c_ns$est)) - truth)^2))
  expect_lt(rmse_sp, rmse_ns)

  # Counterfactual shift prediction parity
  df_fut <- df
  df_fut$x1 <- df_fut$x1 + 0.8
  pr_env <- stats::predict(dc, df, type = "env")
  pr_full <- stats::predict(dc, df, type = "full")
  g_hat <- stats::predict(dc, df, type = "confounder")
  d_tbl <- stats::predict(dc, df, type = "delta", future = df_fut, mode = "full")

  expect_length(pr_env, n)
  expect_length(pr_full, n)
  expect_length(g_hat, n)
  expect_true(all(pr_env > 0 & pr_env < 1))
  expect_true(all(pr_full > 0 & pr_full < 1))
  expect_equal(pr_full, d_tbl$suitability_curr, tolerance = 1e-12)
  expect_true(all(c("delta_causal", "delta_naive", "confounding_bias") %in% names(d_tbl)))
})

test_that("cast_deconfound flags low-identifiability spatial predictors and accepts cast_result", {
  skip_if_not_installed("mgcv")
  set.seed(7)
  x <- real_case()
  at <- x$partition == "train"
  train_df <- x$data[at, c("lon", "lat", "presence", x$variables)]
  # Add a nearly purely spatial synthetic variable (very tiny noise)
  train_df$pure_lat <- train_df$lat + stats::rnorm(nrow(train_df), sd = 1e-3 * stats::sd(train_df$lat))
  expect_warning(
    dc_warn <- cast_deconfound(train_df, covariates = c(x$variables[1L], "pure_lat"),
                               k_x = 5L, k_s = 25L, identifiability_threshold = 0.15,
                               fit_naive = FALSE, verbose = FALSE),
    "Low non-spatial local variation"
  )
  expect_true(dc_warn$diagnostics$low_identifiability[dc_warn$diagnostics$variable == "pure_lat"])

  # Accept cast_result directly
  fit <- real_fit()
  res_mock <- structure(list(fit = fit, fit_full = fit, data = train_df), class = "cast_result")
  dc_res <- suppressWarnings(
    cast_deconfound(res_mock, k_x = 5L, k_s = 25L, verbose = FALSE)
  )
  expect_s3_class(dc_res, "cast_deconfound")
  expect_identical(dc_res$covariates, fit$env_vars)
  expect_output(print(dc_res), "r2_local")
  expect_type(summary(dc_res), "list")
})

test_that("cast_deconfound_raster matches tabular predictions and all plot types render", {
  skip_if_not_installed("mgcv")
  skip_if_not_installed("terra")
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")

  x <- real_case()
  at <- x$partition == "train"
  train_df <- x$data[at, c("lon", "lat", "presence", x$variables)]
  grids <- real_grids()

  dc <- suppressWarnings(
    cast_deconfound(train_df, covariates = x$variables, k_x = 5L, k_s = 25L, verbose = FALSE)
  )
  cur_r <- grids$current[[x$variables]]
  fut_r <- grids$future[[x$variables]]

  tif_out <- tempfile(fileext = ".tif")
  dc_r <- cast_deconfound_raster(dc, cur_r, fut_r, filename = tif_out,
                                 block_size = 500L, verbose = FALSE)
  expect_true(file.exists(tif_out))
  expect_true(all(c("g_confounder", "suitability_env", "suitability_full",
                    "delta_causal", "delta_env", "delta_naive", "confounding_bias") %in% names(dc_r)))

  # Compare raster bands against exact tabular predict.cast_deconfound()
  xy <- terra::xyFromCell(cur_r, seq_len(terra::ncell(cur_r)))
  vc <- as.data.frame(terra::values(cur_r))
  vf <- as.data.frame(terra::values(fut_r))
  ok <- stats::complete.cases(vc) & stats::complete.cases(vf)
  df_c <- vc[ok, , drop = FALSE]; df_c$lon <- xy[ok, 1L]; df_c$lat <- xy[ok, 2L]
  df_f <- vf[ok, , drop = FALSE]; df_f$lon <- xy[ok, 1L]; df_f$lat <- xy[ok, 2L]
  tab_d <- stats::predict(dc, df_c, type = "delta", future = df_f, mode = "full")
  r_vals <- as.data.frame(terra::values(dc_r))
  expect_equal(r_vals$delta_causal[ok], tab_d$delta_causal, tolerance = 1e-5)
  expect_equal(r_vals$confounding_bias[ok], tab_d$confounding_bias, tolerance = 1e-5)

  p1 <- plot(dc, type = "diagnostics")
  p2 <- plot(dc, type = "curves")
  p3 <- plot(dc, type = "maps", raster = dc_r, basemap = "none", display_resolution = 0.5)
  expect_s3_class(p1, "ggplot")
  expect_s3_class(p2, "ggplot")
  expect_s3_class(p3, "ggplot")
})

test_that("cast_deconfound validates inputs cleanly", {
  skip_if_not_installed("mgcv")
  expect_error(cast_deconfound(list()), "must be a data.frame")
  expect_error(cast_deconfound(data.frame(lon = 1:10, lat = 1:10, presence = rep(0:1, 5), x = 1:10),
                               covariates = "x"), "Insufficient complete")
  df <- data.frame(lon = 1:40, lat = 1:40, presence = rep(0, 40), x = rnorm(40))
  expect_error(cast_deconfound(df, covariates = "x"), "contain both 0 and 1")
  expect_error(cast_deconfound(df, covariates = "missing_col"), "must name valid")
})

test_that("deconfound integrates natively into cast_fit, cast_cv, cast_evaluate, cast_predict and cast_run", {
  skip_if_not_installed("mgcv")
  skip_if_not_installed("pROC")
  skip_if_not_installed("terra")
  set.seed(2026)
  n <- 360L
  lon <- stats::runif(n, 0, 10)
  lat <- stats::runif(n, 0, 10)
  u <- 1.4 * sin(0.7 * lon) + 1.1 * cos(0.6 * lat)
  x1 <- 0.7 * u + stats::rnorm(n, sd = 0.8)
  x2 <- stats::rnorm(n, sd = 1.0)
  eta <- -0.2 + 0.8 * x1 - 0.5 * x1^2 + 0.6 * x2 + 1.2 * u
  y <- stats::rbinom(n, 1L, stats::plogis(eta))
  df <- data.frame(lon = lon, lat = lat, presence = y, x1 = x1, x2 = x2)

  # 1. cast_fit + cast_evaluate + cast_predict
  tr <- df[1:260, ]
  te <- df[261:360, ]
  fit <- cast_fit(tr, models = c("gam", "deconfound"), gam_backend = "gam", verbose = FALSE)
  expect_true("deconfound" %in% names(fit$models))
  ev <- cast_evaluate(fit, te)
  expect_true(all(c("gam", "deconfound") %in% ev$metrics$model))
  expect_true(all(is.finite(ev$metrics$auc_mean)))
  expect_true(all(is.finite(ev$metrics$brier_mean)))

  pr <- cast_predict(fit, te)
  expect_true("HSS_deconfound" %in% names(pr$predictions))
  expect_true(all(is.finite(pr$predictions$HSS_deconfound)))
  expect_true(all(pr$predictions$HSS_deconfound > 0 & pr$predictions$HSS_deconfound < 1))

  # 2. cast_cv with deconfound as first-class engine
  cv <- cast_cv(
    df, k = 3L, models = c("gam", "deconfound"),
    block_method = "grid", gam_backend = "gam", aoa = FALSE, verbose = FALSE
  )
  expect_true(isTRUE(cv$complete))
  expect_true("deconfound" %in% names(cv$thresholds))
  expect_true("HSS_deconfound" %in% names(cv$oof))
  expect_true(all(is.finite(cv$oof$HSS_deconfound)))

  # 3. Unified cast_run() pipeline including deconfound -> cast_deconfound_raster(run)
  proto <- cast_protocol(
    models = c("gam", "deconfound"),
    select_method = "full",
    cv_k = 3L,
    block_method = "grid",
    holdout_blocks = 8L,
    gam_backend = "gam",
    ensemble_min_score = 0.2,
    aoa = FALSE,
    seed = 77L
  )
  run <- cast_run(df, protocol = proto, verbose = FALSE)
  expect_s3_class(run$deconfound, "cast_deconfound")
  expect_true("deconfound" %in% run$eval$metrics$model)
  expect_identical(cast_deconfound(run)$max_ident_err, run$deconfound$max_ident_err)

  r_cur <- terra::rast(nrows = 10L, ncols = 10L, xmin = 0, xmax = 10, ymin = 0, ymax = 10, crs = "EPSG:4326")
  terra::values(r_cur) <- stats::rnorm(100)
  r_cur2 <- r_cur; terra::values(r_cur2) <- stats::rnorm(100)
  stack_cur <- c(r_cur, r_cur2); names(stack_cur) <- c("x1", "x2")
  stack_fut <- stack_cur; terra::values(stack_fut[["x1"]]) <- terra::values(stack_fut[["x1"]]) + 0.5
  out_tif <- tempfile(fileext = ".tif")
  dc_r <- cast_deconfound_raster(run, stack_cur, stack_fut, filename = out_tif, verbose = FALSE)
  expect_s4_class(dc_r, "SpatRaster")
  expect_equal(names(dc_r), c("g_confounder", "suitability_env", "suitability_full",
                              "delta_causal", "delta_env", "delta_naive", "confounding_bias"))
})
