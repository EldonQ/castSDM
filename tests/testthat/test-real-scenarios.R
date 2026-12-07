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
    expect_true("positivity" %in% names(projected))
    expect_false("effect_tier" %in% names(projected))
    expect_true(all(projected$positivity[valid] %in% c(0, 1)))
  }
})

test_that("single-worker resource default holds and core cast_figures exports Spatial+ panels cleanly", {
  expect_identical(castSDM:::.cast_resources(list(cores = 8))$workers, 1L)
  expect_identical(castSDM:::.cast_resources(list(cores = 8))$threads, 8L)

  x <- real_case()
  at <- x$partition == "train"
  train_df <- x$data[at, c("lon", "lat", "presence", x$variables)]
  grids <- real_grids()
  fit <- real_fit()
  w <- setNames(rep(1 / length(fit$models), length(fit$models)), names(fit$models))
  cmp <- cast_compare(fit, grids$current, list(actual = grids$future),
    groups = list(climate = x$variables), weights = w,
    output_dir = tempfile("core_fig_cmp_"), verbose = FALSE)
  res <- structure(list(fit = fit, fit_full = fit, cv = NULL,
    protocol = list(clamp = FALSE)), class = "cast_result")
  dc <- suppressWarnings(
    cast_deconfound(train_df, covariates = x$variables, k_x = 5L, k_s = 25L, verbose = FALSE)
  )
  dc_r <- cast_deconfound_raster(dc, grids$current[[x$variables]],
    grids$future[[x$variables]], verbose = FALSE)
  fig_dir <- tempfile("core_figs_")
  figs <- cast_figures(res, cmp, output_dir = fig_dir, basemap = "none",
    include = "core", formats = "png", dpi = 72L,
    deconfound = dc, deconfound_raster = dc_r, verbose = FALSE)
  expect_false("03_environmental_driver" %in% figs$status$figure)
  expect_true(all(c("02_habitat_change", "04_support_and_disagreement",
    "05a_deconfound_diagnostics", "05b_deconfound_curves", "05c_deconfound_maps") %in% figs$status$figure))
  expect_true(all(figs$status$status[figs$status$figure != "01_model_validation"] == "written_not_visually_checked"))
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
