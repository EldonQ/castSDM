test_that("cast_causal_shift recovers unbiased nonlinear unimodal shift ATE and CATE", {
  skip_if_not_installed("ranger")
  skip_if_not_installed("mgcv")

  set.seed(2026)
  n <- 1600L
  lon <- rep(1:4, each = n / 4) * 2.0 + stats::rnorm(n, sd = 0.2)
  lat <- rep(rep(1:4, each = n / 16), times = 4) * 2.0 + stats::rnorm(n, sd = 0.2)
  folds <- rep(1:5, length.out = n)
  W1 <- stats::rnorm(n, mean = lon * 0.15, sd = 0.8)
  W2 <- stats::rnorm(n)
  temp <- 0.6 * W1 - 0.35 * W2 + stats::rnorm(n, sd = 0.65)

  eta_fun <- function(t, w1, w2) -0.7 - 0.9 * (t - 0.2)^2 + 0.7 * sin(w1) - 0.4 * w2^2 + 0.4 * w1
  p0 <- stats::plogis(eta_fun(temp, W1, W2))
  Y <- stats::rbinom(n, 1L, p0)
  delta <- 0.6
  true_ate <- mean(stats::plogis(eta_fun(temp + delta, W1, W2)) - p0)

  df <- data.frame(lon = lon, lat = lat, presence = Y, temp_cold = temp, precip = W1, topo_var = W2)
  dr <- cast_causal_shift(
    df,
    shift = c(temp_cold = delta),
    folds = folds,
    ntree = 200L,
    seed = 42L,
    verbose = FALSE
  )
  expect_s3_class(dr, "cast_causal_shift")
  expect_lt(abs(dr$ate - true_ate), 0.04)
  expect_lte(abs(dr$ate - true_ate), abs(dr$ate_plugin - true_ate) + 0.015)
  expect_gt(dr$ess_ratio, 0.2)
  expect_true(dr$ci_low <= true_ate && dr$ci_high >= true_ate)

  # Check heterogeneous DR-Learner curve recovery (unimodal shift flips sign from + at cold to - at warm)
  grid <- data.frame(
    temp_cold = seq(-1.5, 1.5, length.out = 25L),
    precip = rep(0, 25L),
    topo_var = rep(0, 25L)
  )
  true_cate <- stats::plogis(eta_fun(grid$temp_cold + delta, 0, 0)) - stats::plogis(eta_fun(grid$temp_cold, 0, 0))
  pr <- predict(dr, newdata = grid[, dr$modifiers, drop = FALSE])
  expect_equal(nrow(pr), 25L)
  expect_gt(stats::cor(pr$cate, true_cate), 0.85)
  expect_true(all(pr$se_cluster >= pr$se))

  sm <- summary(dr)
  expect_equal(nrow(sm), 1L)
  expect_true(all(c("ate", "ate_plugin", "se_cluster", "ess_ratio") %in% names(sm)))
})

test_that("cast_causal_shift supports data.frame counterfactual scenarios and cast_result inputs", {
  skip_if_not_installed("ranger")
  skip_if_not_installed("mgcv")

  x <- real_case()
  at <- x$partition == "train"
  train_df <- x$data[at, c("lon", "lat", "presence", x$variables)]
  fut_df <- x$future[at, x$variables, drop = FALSE]

  # 1. Counterfactual data.frame scenario shift
  dr_scen <- cast_causal_shift(
    train_df,
    shift = fut_df,
    folds = x$fold[at],
    ntree = 120L,
    seed = 42L,
    verbose = FALSE
  )
  expect_s3_class(dr_scen, "cast_causal_shift")
  expect_true(length(dr_scen$shifted_vars) >= 1L)
  expect_true(is.finite(dr_scen$ate))

  # 2. Direct cast_result input
  fit_obj <- real_fit()
  # Construct minimal cast_result carrying fit and cv fold_info matching fit_obj's reference rows
  cv_info <- data.frame(
    row = seq_len(nrow(fit_obj$scaling$reference)),
    fold = rep(1:5, length.out = nrow(fit_obj$scaling$reference)),
    obs = fit_obj$scaling$response
  )
  res_mock <- structure(
    list(fit = fit_obj, cv = list(fold_info = cv_info)),
    class = "cast_result"
  )
  v1 <- fit_obj$env_vars[1L]
  sh <- stats::setNames(0.25 * stats::sd(fit_obj$scaling$reference[[v1]]), v1)
  dr_res <- cast_causal_shift(res_mock, shift = sh, ntree = 100L, seed = 42L, verbose = FALSE)
  expect_s3_class(dr_res, "cast_causal_shift")
  expect_identical(dr_res$covariates, fit_obj$env_vars)
})

test_that("cast_causal_shift_raster and plot.cast_causal_shift work end-to-end", {
  skip_if_not_installed("ranger")
  skip_if_not_installed("mgcv")
  skip_if_not_installed("terra")
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")

  set.seed(12)
  n <- 360L
  df <- data.frame(
    lon = rep(100:111, length.out = n),
    lat = rep(25:34, each = 36L),
    presence = stats::rbinom(n, 1L, 0.45),
    var_a = stats::rnorm(n),
    var_b = stats::rnorm(n)
  )
  df$presence <- stats::rbinom(n, 1L, stats::plogis(-0.5 - 0.8 * df$var_a^2 + 0.5 * df$var_b))
  dr <- cast_causal_shift(df, shift = c(var_a = 0.5), ntree = 80L, seed = 12L, verbose = FALSE)

  r_a <- terra::rast(nrows = 8L, ncols = 8L, xmin = 100, xmax = 112, ymin = 24, ymax = 35,
                     crs = "EPSG:4326", vals = seq(-1.5, 1.5, length.out = 64L))
  r_b <- terra::rast(nrows = 8L, ncols = 8L, xmin = 100, xmax = 112, ymin = 24, ymax = 35,
                     crs = "EPSG:4326", vals = rep(0, 64L))
  stk <- c(r_a, r_b); names(stk) <- c("var_a", "var_b")

  out_r <- cast_causal_shift_raster(dr, stk, block_size = 20L, verbose = FALSE)
  expect_equal(names(out_r), c("cate", "cate_se", "cate_z", "cate_sig"))
  vals <- terra::values(out_r)
  expect_equal(nrow(vals), 64L)
  expect_true(all(vals[, "cate_sig"] %in% c(-1, 0, 1)))
  summ <- attr(out_r, "cate_summary")
  expect_equal(summ$n_valid, 64L)

  # Curve plot
  p_curve <- plot(dr)
  expect_s3_class(p_curve, "ggplot")

  # Map plot
  p_map <- plot(dr, raster = out_r, basemap = "none", display_resolution = 1.0)
  expect_s3_class(p_map, "patchwork")
})

test_that("cast_causal_shift handles GAM engine, continuous outcomes, cate=FALSE, and validation", {
  skip_if_not_installed("ranger")
  skip_if_not_installed("mgcv")

  set.seed(99)
  n <- 400L
  x1 <- stats::rnorm(n)
  x2 <- 0.4 * x1 + stats::rnorm(n, sd = 0.8)
  y_cont <- 1.5 - 0.8 * x1^2 + 0.6 * x2 + stats::rnorm(n, sd = 0.25)
  df <- data.frame(
    lon = rep(1:20, each = 20),
    lat = rep(1:20, times = 20),
    y = y_cont,
    x1 = x1,
    x2 = x2
  )

  # GAM nuisance engine + continuous response + cate = TRUE
  dr_gam <- cast_causal_shift(
    df,
    shift = c(x1 = 0.5),
    response = "y",
    engine = "gam",
    cate = TRUE,
    ntree = 60L,
    seed = 99L,
    verbose = FALSE
  )
  expect_s3_class(dr_gam, "cast_causal_shift")
  expect_identical(dr_gam$engine, "gam")
  expect_true(is.finite(dr_gam$ate) && is.finite(dr_gam$se_cluster))

  # cate = FALSE preserves exact summary() schema for row-binding
  dr_nocat <- cast_causal_shift(
    df,
    shift = c(x1 = 0.5),
    response = "y",
    engine = "rf",
    cate = FALSE,
    ntree = 60L,
    seed = 99L,
    verbose = FALSE
  )
  expect_null(dr_nocat$cate_model)
  sm1 <- summary(dr_gam)
  sm2 <- summary(dr_nocat)
  expect_identical(names(sm1), names(sm2))
  expect_true(is.na(sm2$low_half_ate) && is.na(sm2$high_half_ate))
  expect_equal(nrow(rbind(sm1, sm2)), 2L)

  # Input validation errors
  expect_error(cast_causal_shift(data.frame(), shift = c(x1 = 0.5), response = "y"))
  expect_error(cast_causal_shift(df, shift = c(missing_var = 0.5), response = "y"))
  expect_error(cast_causal_shift(df, shift = c(x1 = 0), response = "y"))
})

test_that("spatial Moran's I diagnostic detects residual spatial correlation vs i.i.d. noise", {
  skip_if_not_installed("ranger")
  skip_if_not_installed("mgcv")

  set.seed(123)
  gx <- rep(1:20, each = 20)
  gy <- rep(1:20, times = 20)
  n <- length(gx)
  x <- as.numeric(scale(sin(gx / 3) + cos(gy / 3))) + stats::rnorm(n, sd = 0.6)
  z <- stats::rnorm(n)

  # Unmeasured spatial block modifier (blk_eff * x) leaves residual CATE heterogeneity
  # spatially clustered after regressing phi on (x, z), yielding strong positive Moran's I.
  blk <- (gx %/% 5L) * 10L + (gy %/% 5L)
  blk_eff <- stats::rnorm(length(unique(blk)), sd = 1.8)[match(blk, sort(unique(blk)))]
  y_sp <- 0.5 * x - 0.3 * x^2 + 0.4 * z + blk_eff * x + stats::rnorm(n, sd = 0.3)
  df_sp <- data.frame(lon = gx, lat = gy, y = y_sp, x = x, z = z)
  dr_sp <- cast_causal_shift(df_sp, shift = c(x = 0.5), covariates = c("x", "z"),
    response = "y", clusters = blk, ntree = 60L, seed = 1L, verbose = FALSE)
  expect_true(is.list(dr_sp$spatial_diagnostics))
  expect_gt(dr_sp$spatial_diagnostics$moran_i_resid, 0.15)
  expect_lt(dr_sp$spatial_diagnostics$moran_p_resid, 0.05)

  # Pure i.i.d. smooth DGP on identical coordinates should have near-zero residual Moran's I
  y_iid <- 0.5 * x - 0.3 * x^2 + 0.4 * z + stats::rnorm(n, sd = 0.5)
  df_iid <- data.frame(lon = gx, lat = gy, y = y_iid, x = x, z = z)
  dr_iid <- cast_causal_shift(df_iid, shift = c(x = 0.5), covariates = c("x", "z"),
    response = "y", clusters = blk, ntree = 60L, seed = 1L, verbose = FALSE)
  expect_lt(abs(dr_iid$spatial_diagnostics$moran_i_resid), 0.15)
})

test_that("cluster-adjusted kappa CIs improve empirical coverage under spatial autocorrelation", {
  skip_if_not_installed("ranger")

  n_rep <- 20L
  n <- 360L
  gx <- rep(1:18, each = 20)
  gy <- rep(1:18, length.out = n)
  blk <- (gx %/% 3L) * 10L + (gy %/% 3L)
  u_blk <- sort(unique(blk))
  cl_id <- match(blk, u_blk)
  n_blk <- length(u_blk)

  # Known linear outcome: true ATE for +0.5 shift on X is 0.5 * 0.6 = 0.30
  cov_cluster <- logical(n_rep)
  cov_iid <- logical(n_rep)
  kappas <- numeric(n_rep)
  true_ate <- 0.30

  for (r in seq_len(n_rep)) {
    set.seed(500L + r)
    re_x <- stats::rnorm(n_blk, sd = 0.8)[cl_id]
    re_y <- stats::rnorm(n_blk, sd = 1.1)[cl_id]
    w <- stats::rnorm(n)
    x <- 0.5 * w + re_x + stats::rnorm(n, sd = 0.5)
    y <- 0.6 * x + 0.4 * w + re_y + stats::rnorm(n, sd = 0.4)
    df <- data.frame(lon = gx, lat = gy, y = y, x = x, w = w)
    dr <- cast_causal_shift(
      df, shift = c(x = 0.5), covariates = c("x", "w"),
      clusters = blk, response = "y", cate = FALSE, ntree = 60L,
      seed = 500L + r, verbose = FALSE
    )
    kappas[r] <- dr$cluster_inflation
    cov_cluster[r] <- (dr$ci_low <= true_ate && dr$ci_high >= true_ate)
    iid_lo <- dr$ate - 1.96 * dr$se_iid
    iid_hi <- dr$ate + 1.96 * dr$se_iid
    cov_iid[r] <- (iid_lo <= true_ate && iid_hi >= true_ate)
  }

  expect_gt(mean(kappas), 1.25)
  expect_gte(mean(cov_cluster), mean(cov_iid))
  expect_gt(mean(cov_cluster), 0.70)
})
