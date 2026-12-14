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

test_that("cast_explain computes valid consistencies, tiers, summary, and ggplot output", {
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
  if (requireNamespace("ranger", quietly = TRUE)) peers <- c(peers, "rf")

  fit <- cast_fit(dat, screen = scr, models = c("gam", peers), gam_backend = "gam", seed = 21L, verbose = FALSE)
  nd <- dat[1:40, c("lon", "lat", "bio01", "bio12", "elev")]
  fut <- nd
  fut$bio01 <- nd$bio01 + 3.0
  fut$bio12 <- nd$bio12 - 100

  ex <- cast_explain(
    fit, newdata = nd, future_data = fut, vars = c("bio01", "bio12"),
    data = dat, model = "gam", peer_models = peers,
    mode = "both", n_boot = 5L, threshold = 0.80, min_change = 0, seed = 21L, verbose = FALSE
  )

  expect_true(all(ex$sites$resample_consistency >= 0 & ex$sites$resample_consistency <= 1))
  expect_true(all(ex$sites$unified_consistency >= 0 & ex$sites$unified_consistency <= 1))
  expect_true(all(ex$sites$reliability_class %in% c("reliable_increase", "reliable_decrease", "uncertain")))
  expect_equal(ex$summary$reliable_increase_share + ex$summary$reliable_decrease_share +
                 ex$summary$uncertain_share + ex$summary$negligible_share,
               rep(1, nrow(ex$summary)), tolerance = 1e-10)

  ex_masked <- cast_explain(
    fit, newdata = nd, future_data = fut, vars = c("bio01", "bio12"),
    data = dat, model = "gam", peer_models = peers,
    mode = "both", n_boot = 5L, threshold = 0.80, min_change = 0.01, seed = 21L, verbose = FALSE
  )
  expect_true(all(ex_masked$sites$reliability_class %in%
                    c("reliable_increase", "reliable_decrease", "uncertain", "negligible_change")))
  expect_true(all(
    (abs(ex_masked$sites$delta_p) < 0.01) == (ex_masked$sites$reliability_class == "negligible_change")
  ))
  expect_equal(ex_masked$summary$reliable_increase_share + ex_masked$summary$reliable_decrease_share +
                 ex_masked$summary$uncertain_share + ex_masked$summary$negligible_share,
               rep(1, nrow(ex_masked$summary)), tolerance = 1e-10)

  expect_output(print(ex), "<cast_explanation>")
  expect_s3_class(summary(ex), "data.frame")
  expect_s3_class(plot(ex, type = "distribution"), "ggplot")
  expect_s3_class(plot(ex, type = "summary"), "ggplot")
})

test_that("cast_explain_raster streams 5 layers and plots triptych cleanly", {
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
  fit <- cast_fit(dat, screen = scr, models = "gam", gam_backend = "gam", seed = 31L, verbose = FALSE)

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
    peer_models = character(), n_boot = 4L, filename = tf,
    seed = 31L, verbose = FALSE
  )

  expect_s3_class(rex, "cast_explanation_raster")
  expect_true(file.exists(tf))
  expect_equal(names(rex$raster),
               c("env_change", "suitability_change", "resample_consistency",
                 "unified_consistency", "reliability_class"))
  expect_equal(rex$summary$n_valid, 400L)
  expect_equal(rex$summary$reliable_increase_share + rex$summary$reliable_decrease_share +
                 rex$summary$uncertain_share + rex$summary$negligible_share, 1, tolerance = 1e-10)
  expect_output(print(rex), "<cast_explanation_raster>")

  p <- plot(rex, type = "triptych", basemap = "none", display_resolution = 1.0)
  expect_s3_class(p, "patchwork")
})

test_that("glm and gbm engines fit, predict, and support 4-peer consensus", {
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

  pr <- cast_predict(fit, nd, extrapolation = FALSE)
  expect_true(all(c("HSS_glm", "HSS_gbm") %in% names(pr$predictions)))

  ex4 <- cast_explain(
    fit, newdata = nd, future_data = fut, vars = c("bio01", "bio12"),
    data = dat, model = "gam",
    peer_models = c("maxent", "rf", "glm", "gbm"),
    peer_weight = 0.50,
    mode = "joint", n_boot = 4L, seed = 55L, verbose = FALSE
  )
  expect_equal(sort(ex4$peer_models), sort(c("maxent", "rf", "glm", "gbm")))
  expect_true(all(round(ex4$sites$engine_consistency * 4) %in% 0:4))

  ex_sm <- cast_explain(
    fit, newdata = nd, future_data = fut, vars = c("bio01", "bio12"),
    data = dat, mode = "joint", n_boot = 4L, seed = 55L, verbose = FALSE
  )
  expect_equal(ex_sm$model, "smooth")
  expect_equal(ex_sm$peer_weight, 0.30)
  expect_equal(sort(ex_sm$peer_models), sort(c("gam", "maxent", "glm")))
  expected_u <- 0.70 * ex_sm$sites$resample_consistency + 0.30 * ex_sm$sites$engine_consistency
  expect_equal(ex_sm$sites$unified_consistency, expected_u, tolerance = 1e-12)
})
