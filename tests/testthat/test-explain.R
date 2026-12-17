make_explain_toy_data <- function(n_pres = 90L, n_bg = 180L, seed = 101L) {
  set.seed(seed)
  n <- n_pres + n_bg
  lon <- runif(n, 100, 120)
  lat <- runif(n, 22, 38)
  bio01 <- 25 - 0.6 * (lat - 22) + rnorm(n, 0, 1.5)
  bio12 <- 1400 - 40 * (lon - 100) + rnorm(n, 0, 120)
  elev <- 300 + 80 * (38 - lat) + rnorm(n, 0, 150)
  eta <- -0.8 + 0.35 * (bio01 - mean(bio01)) - 0.002 * (bio12 - mean(bio12))
  p <- stats::plogis(eta)
  ord <- order(p, decreasing = TRUE)
  y <- integer(n)
  y[sample(ord[seq_len(floor(n * 0.65))], n_pres)] <- 1L
  data.frame(lon = lon, lat = lat, presence = y, bio01 = bio01, bio12 = bio12, elev = elev)
}

test_that("cast_explain matches marginaleffects G-computation to machine precision", {
  skip_if_not_installed("mgcv")
  skip_if_not_installed("marginaleffects")

  dat <- make_explain_toy_data()
  scr <- new_cast_select(
    selected = c("bio01", "bio12", "elev"),
    scores = data.frame(variable = c("bio01", "bio12", "elev")),
    method = "fixed"
  )
  fit <- cast_fit(dat, screen = scr, models = "gam", gam_backend = "gam", seed = 11L, verbose = FALSE)

  nd <- dat[1:30, c("lon", "lat", "bio01", "bio12", "elev")]
  fut <- nd
  fut$bio01 <- nd$bio01 + 2.5
  fut$bio12 <- nd$bio12 + 150

  ex <- cast_explain(
    fit, newdata = nd, future_data = fut, vars = c("bio01", "bio12"),
    data = dat, model = "gam", peer_models = character(),
    mode = "both", n_boot = 4L, seed = 11L, verbose = FALSE
  )
  expect_s3_class(ex, "cast_explanation")
  expect_equal(nrow(ex$summary), 3L)

  gm <- fit$models$gam$model
  sub_bio01 <- ex$sites[ex$sites$term == "bio01", ]
  cf_01 <- nd
  cf_01$bio01 <- fut$bio01
  p0 <- marginaleffects::predictions(gm, newdata = nd[, c("bio01", "bio12", "elev")], type = "response")$estimate
  p1 <- marginaleffects::predictions(gm, newdata = cf_01[, c("bio01", "bio12", "elev")], type = "response")$estimate
  expect_lt(max(abs(sub_bio01$delta_p - (p1 - p0))), 1e-10)
})

test_that("cast_explain computes bootstrap CIs, structural uncertainty, and plots", {
  skip_if_not_installed("mgcv")
  skip_if_not_installed("ggplot2")

  dat <- make_explain_toy_data()
  scr <- new_cast_select(
    selected = c("bio01", "bio12", "elev"),
    scores = data.frame(variable = c("bio01", "bio12", "elev")),
    method = "fixed"
  )
  peers <- character()
  if (requireNamespace("maxnet", quietly = TRUE)) peers <- c(peers, "maxent")
  if (requireNamespace("glm2", quietly = TRUE) || TRUE) peers <- c(peers, "glm")
  if (requireNamespace("ranger", quietly = TRUE)) peers <- c(peers, "rf")

  fit <- cast_fit(dat, screen = scr, models = c("gam", peers), gam_backend = "gam", seed = 21L, verbose = FALSE)
  nd <- dat[1:40, c("lon", "lat", "bio01", "bio12", "elev")]
  fut <- nd
  fut$bio01 <- nd$bio01 + 3.0
  fut$bio12 <- nd$bio12 - 100

  ex <- cast_explain(
    fit, newdata = nd, future_data = fut, vars = c("bio01", "bio12"),
    data = dat, model = "gam", peer_models = peers,
    mode = "both", n_boot = 6L, conf_level = 0.95, seed = 21L, verbose = FALSE
  )

  expect_false(any(c("negligible_change", "unified_consistency") %in% names(ex$sites)))
  expect_true(all(ex$sites$ci_lower <= ex$sites$ci_upper))
  expect_true(all(ex$sites$boot_se >= 0))
  expect_true(all(ex$sites$boot_sign_agreement >= 0 & ex$sites$boot_sign_agreement <= 1))
  expect_true(all(ex$sites$model_sign_agreement >= 0 & ex$sites$model_sign_agreement <= 1))
  expect_true(all(ex$sites$model_sd >= 0))
  expect_true(all(ex$sites$boot_direction %in% c("increase", "decrease", "uncertain")))
  expect_equal(ex$sites$boot_direction == "increase", ex$sites$ci_lower > 0)
  expect_equal(ex$sites$boot_direction == "decrease", ex$sites$ci_upper < 0)
  expect_equal(
    ex$summary$sig_increase_share + ex$summary$sig_decrease_share + ex$summary$uncertain_share,
    rep(1, nrow(ex$summary)), tolerance = 1e-10
  )

  expect_output(print(ex), "<cast_explanation>")
  expect_s3_class(summary(ex), "data.frame")
  expect_s3_class(plot(ex, type = "distribution"), "ggplot")
  expect_s3_class(plot(ex, type = "summary"), "ggplot")
})

test_that("cast_explain_raster streams 8 unified layers and plots triptych cleanly", {
  skip_if_not_installed("mgcv")
  skip_if_not_installed("terra")
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")

  dat <- make_explain_toy_data()
  scr <- new_cast_select(
    selected = c("bio01", "bio12", "elev"),
    scores = data.frame(variable = c("bio01", "bio12", "elev")),
    method = "fixed"
  )
  fit <- cast_fit(dat, screen = scr, models = c("gam", "glm"), gam_backend = "gam", seed = 31L, verbose = FALSE)

  r_cur <- terra::rast(nrows = 20L, ncols = 20L, xmin = 100, xmax = 120, ymin = 22, ymax = 38, crs = "EPSG:4326")
  bio01_r <- terra::init(r_cur, function(n) seq(10, 26, length.out = n))
  bio12_r <- terra::init(r_cur, function(n) seq(500, 1600, length.out = n))
  elev_r  <- terra::init(r_cur, function(n) seq(200, 1800, length.out = n))
  cur_stack <- c(bio01_r, bio12_r, elev_r)
  names(cur_stack) <- c("bio01", "bio12", "elev")

  fut_stack <- c(bio01_r + 3.0, bio12_r + 120)
  names(fut_stack) <- c("bio01", "bio12")

  tf <- tempfile(fileext = ".tif")
  on.exit(unlink(tf), add = TRUE)

  rex <- cast_explain_raster(
    fit, current_raster = cur_stack, future_raster = fut_stack,
    vars = c("bio01", "bio12"), data = dat, model = "gam",
    peer_models = c("gam", "glm"), n_boot = 5L, conf_level = 0.95,
    suitability_threshold = 0.4, filename = tf, seed = 31L, verbose = FALSE
  )

  expect_s3_class(rex, "cast_explanation_raster")
  expect_true(file.exists(tf))
  expect_equal(names(rex$raster), c(
    "suitability_current", "suitability_future", "suitability_change",
    "boot_se", "boot_direction", "boot_sign_agreement",
    "model_sd", "model_sign_agreement"
  ))
  v <- terra::values(rex$raster)
  expect_lt(max(abs((v[, "suitability_future"] - v[, "suitability_current"]) - v[, "suitability_change"])), 1e-6)
  expect_equal(rex$summary$n_valid, 400L)
  expect_equal(
    rex$summary$sig_increase_share + rex$summary$sig_decrease_share + rex$summary$uncertain_share,
    1, tolerance = 1e-10
  )
  expect_true(all(c("gain_share", "stable_share", "loss_share") %in% names(rex$summary)))
  expect_output(print(rex), "<cast_explanation_raster>")

  p <- plot(rex, type = "triptych", basemap = "none", display_resolution = 1.0)
  expect_s3_class(p, "patchwork")
})

test_that("smooth primary ensemble and 5 engines support structural comparison", {
  skip_if_not_installed("mgcv")
  skip_if_not_installed("maxnet")
  skip_if_not_installed("ranger")
  skip_if_not_installed("gbm")

  dat <- make_explain_toy_data()
  scr <- new_cast_select(
    selected = c("bio01", "bio12", "elev"),
    scores = data.frame(variable = c("bio01", "bio12", "elev")),
    method = "fixed"
  )
  fit <- cast_fit(
    dat, screen = scr,
    models = c("gam", "maxent", "rf", "glm", "gbm"),
    gam_backend = "gam", seed = 55L, verbose = FALSE
  )
  expect_true(all(c("gam", "maxent", "rf", "glm", "gbm") %in% names(fit$models)))

  nd <- dat[1:25, c("lon", "lat", "bio01", "bio12", "elev")]
  fut <- nd
  fut$bio01 <- nd$bio01 + 2.5
  fut$bio12 <- nd$bio12 + 120

  ex4 <- cast_explain(
    fit, newdata = nd, future_data = fut, vars = c("bio01", "bio12"),
    data = dat, model = "gam",
    peer_models = c("maxent", "rf", "glm", "gbm"),
    mode = "joint", n_boot = 5L, seed = 55L, verbose = FALSE
  )
  expect_equal(sort(ex4$peer_models), sort(c("maxent", "rf", "glm", "gbm")))
  expect_true(all(round(ex4$sites$model_sign_agreement * 4) %in% 0:4))

  ex_sm <- cast_explain(
    fit, newdata = nd, future_data = fut, vars = c("bio01", "bio12"),
    data = dat, mode = "joint", n_boot = 5L, seed = 55L, verbose = FALSE
  )
  expect_equal(ex_sm$model, "smooth")
  expect_equal(sort(ex_sm$peer_models), sort(c("gam", "maxent", "rf", "glm", "gbm")))
  expect_false(any(c("unified_consistency", "negligible_change") %in% names(ex_sm$sites)))

  ex_norm <- cast_explain(
    fit, newdata = nd, future_data = fut, vars = c("bio01", "bio12"),
    data = dat, model = "smooth", peer_models = character(),
    mode = "joint", n_boot = 6L, ci_method = "normal", seed = 55L, verbose = FALSE
  )
  expect_equal(ex_norm$ci_method, "normal")
  expect_true(all(ex_norm$sites$ci_lower <= ex_norm$sites$ci_upper))
})

test_that("cast_study_area supports polygon boundary and cast_fit defaults align with explain", {
  skip_if_not_installed("terra")
  skip_if_not_installed("sf")

  r <- terra::rast(nrows = 20L, ncols = 20L, xmin = 100, xmax = 110, ymin = 25, ymax = 35, crs = "EPSG:4326")
  terra::values(r) <- seq_len(terra::ncell(r))
  poly <- sf::st_as_sfc(sf::st_bbox(c(xmin = 102, xmax = 108, ymin = 27, ymax = 33), crs = 4326))
  occ <- data.frame(lon = c(103, 105, 106), lat = c(28, 30, 31))

  sa <- cast_study_area(occ, raster_template = r, method = "polygon", polygon = poly, min_cells = 10L, verbose = FALSE)
  expect_s3_class(sa, "cast_study_area")
  expect_equal(sa$method, "polygon")
  expect_true(is.na(sa$buffer_km))
  expect_true(sa$n_cells > 0L && sa$n_cells < terra::ncell(r))

  dat <- make_explain_toy_data()
  scr <- new_cast_select(
    selected = c("bio01", "bio12", "elev"),
    scores = data.frame(variable = c("bio01", "bio12", "elev")),
    method = "fixed"
  )
  fit_def <- cast_fit(dat, screen = scr, gam_backend = "gam", rf_ntree = 50L, seed = 1L, verbose = FALSE)
  expect_true(all(c("gam", "maxent", "glm") %in% names(fit_def$models)))
  ex_def <- cast_explain(fit_def, newdata = dat[1:15, ], future_data = transform(dat[1:15, ], bio01 = bio01 + 1),
                         vars = "bio01", data = dat, n_boot = 4L, seed = 1L, verbose = FALSE)
  expect_equal(ex_def$model, "smooth")
})
