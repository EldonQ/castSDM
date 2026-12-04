test_that("actual raster and table contrasts agree and resume without recomputation", {
  fit <- real_fit(); grids <- real_grids(); x <- real_case()
  a <- as.data.frame(terra::values(grids$current)); b <- as.data.frame(terra::values(grids$future))
  valid <- complete.cases(a) & complete.cases(b)
  drivers <- x$variables
  w <- setNames(rep(1/length(fit$models), length(fit$models)), names(fit$models))
  folder <- tempfile("real_compare_")
  for (clamp in c(FALSE, TRUE)) {
    output <- paste0(folder, "_", clamp)
    raster <- cast_compare(fit, grids$current, list(actual = grids$future),
      groups = list(climate = drivers), weights = w, clamp = clamp,
      output_dir = output, verbose = FALSE)
    again <- cast_compare(fit, grids$current, list(actual = grids$future),
      groups = list(climate = drivers), weights = w, clamp = clamp,
      output_dir = output, verbose = FALSE)
    expect_true(all(again$events$cache_hit))
    expect_equal(raster$summary, again$summary)
    tabular <- cast_attribution(fit, a[valid, ], b[valid, ], drivers = drivers,
      weights = w, clamp = clamp, verbose = FALSE, diagnostics = TRUE)
    mapped <- cast_attribution(fit, grids$current, grids$future, drivers = drivers,
      weights = w, clamp = clamp, verbose = FALSE, diagnostics = TRUE,
      filename = file.path(output, "responses.tif"))
    values <- as.data.frame(terra::values(terra::rast(mapped$raster_file)))
    for (name in names(tabular$data)) expect_equal(values[[name]][valid],
      tabular$data[[name]], tolerance = 2^(-22))
    projected <- as.data.frame(terra::values(terra::rast(raster$results$actual$raster_file)))
    expect_equal(projected$joint_change[valid], tabular$data$total_change, tolerance = 2^(-22))
    expect_equal(tabular$data$total_change, tabular$data$future-tabular$data$current,
      tolerance = 1e-12)
    expect_true(all(c("positivity", "effect_tier") %in% names(projected)))
    expect_true(all(projected$positivity[valid] %in% c(0, 1)))
    expect_true(all(projected$effect_tier[valid] %in% c(-1, 0, 1, 2)))
    expect_true(is.data.frame(raster$credibility) && nrow(raster$credibility) == 1L)
    expect_equal(raster$credibility$n_valid, sum(valid))
  }
})

test_that("cast_effect_map writes positivity, sd, and 3-tier effect_tier layers", {
  fit <- real_fit(); grids <- real_grids(); x <- real_case()
  drv <- x$variables[1L]
  ef <- cast_effect_map(fit, grids$current, drivers = drv, shift = 0.5, shift_type = "sd",
    verbose = FALSE)
  expect_true(all(paste0(c("dHSS_", "absdHSS_", "support_", "sd_", "positivity_", "effect_tier_"), drv) %in%
    names(ef)))
  cred <- attr(ef, "credibility")
  expect_true(is.data.frame(cred) && nrow(cred) == 1L && identical(cred$driver, drv))
  vals <- terra::values(ef[[paste0("effect_tier_", drv)]], mat = FALSE)
  vals <- vals[is.finite(vals)]
  expect_true(all(vals %in% c(-1, 0, 1, 2)))
})

test_that("observed range is the default support policy and central tails remain explicit", {
  fit <- real_fit(); grids <- real_grids(); x <- real_case()
  w <- setNames(rep(1/length(fit$models), length(fit$models)), names(fit$models))
  default <- cast_compare(fit, grids$current, list(actual = grids$future),
    groups = list(climate = x$variables), weights = w,
    output_dir = tempfile("real_support_default_"), verbose = FALSE)
  expect_identical(default$support_probs, c(0, 1))
  expect_setequal(unique(default$support_scope$criterion), "observed_training_range")
  expect_true(all(c("model_robustness", "training_robustness", "selection_dependence") %in%
    default$contract$key))
  central <- cast_compare(fit, grids$current, list(actual = grids$future),
    groups = list(climate = x$variables), weights = w, support_probs = c(.01, .99),
    output_dir = tempfile("real_support_central_"), verbose = FALSE)
  expect_setequal(unique(central$support_scope$criterion),
    c("marginal_training_quantiles", "observed_training_range"))
})

test_that("tiled predictions use the same explicit raw clamp", {
  fit <- real_fit(); grids <- real_grids()
  data <- as.data.frame(terra::values(grids$future)); valid <- complete.cases(data)
  for (clamp in c(FALSE, TRUE)) {
    paths <- cast_predict_tiled(fit, grids$future, output_dir = tempfile("real_tiles_"),
      tile_size = terra::nrow(grids$future), clamp = clamp, verbose = FALSE)
    expected <- cast_predict(fit, data[valid, ], clamp = clamp, extrapolation = FALSE)$predictions
    for (model in names(fit$models)) expect_equal(
      terra::values(terra::rast(paths$rasters[[model]]), mat = FALSE)[valid],
      # Tiled exports explicitly use IEEE float32; kernels are checked to
      # double precision above. This bound is the float32 machine epsilon.
      expected[[paste0("HSS_", model)]], tolerance = 2^(-23))
  }
})
