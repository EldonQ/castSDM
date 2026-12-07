test_that("collinear and collinear_bic screening enforce correlation and VIF deterministically", {
  x <- real_case()
  data <- x$data[x$partition == "train", c("presence", x$variables)]
  col_a <- cast_select(data, method = "collinear", env_vars = x$variables, verbose = FALSE)
  col_b <- cast_select(data, method = "collinear", env_vars = rev(x$variables), verbose = FALSE)
  expect_identical(col_a$selected, col_b$selected)
  expect_true(length(col_a$selected) > 0L)
  sel_rows <- col_a$scores[col_a$scores$selected, ]
  expect_true(all(sel_rows$final_vif <= col_a$diagnostics$vif_threshold))
  if (length(col_a$selected) > 1L) {
    cm <- abs(stats::cor(data[, col_a$selected, drop = FALSE]))
    diag(cm) <- 0
    expect_true(max(cm) <= col_a$diagnostics$cor_threshold + 1e-12)
  }
  pref <- cast_select(data, method = "collinear", env_vars = x$variables,
    preference_order = x$variables[length(x$variables)], verbose = FALSE)
  expect_true(all(pref$scores$final_vif[pref$scores$selected] <= 5))

  cb <- cast_select(data, method = "collinear_bic", env_vars = x$variables, verbose = FALSE)
  expect_true(length(cb$selected) > 0L && length(cb$selected) <= length(col_a$selected))
  expect_true(all(cb$scores$final_vif[cb$scores$selected] <= 5))
  expect_identical(cast_protocol(select_method = "collinear_bic")$select_method, "collinear_bic")
})

test_that("collinear admission prevents lower-preference proxy swarms from evicting top predictors", {
  set.seed(123)
  n <- 600L
  z <- matrix(rnorm(n * 4L), nrow = n, ncol = 4L)
  # Strong primary driver is a noisy linear combination of 4 orthogonal proxies,
  # so each proxy has |r| ~ 0.45-0.55 < 0.7 with it, yet together their R^2 > 0.9
  # (joint VIF > 10 for the primary driver while proxies individually have VIF ~ 2-3).
  primary <- rowSums(z) + rnorm(n, sd = 0.25)
  proxies <- z + rnorm(n * 4L, sd = 0.25)
  colnames(proxies) <- paste0("proxy_", 1:4)
  prob <- stats::plogis(1.4 * as.numeric(scale(primary)))
  y <- stats::rbinom(n, 1L, prob)
  df <- data.frame(presence = y, primary = primary, proxies)
  res <- cast_select(df, method = "collinear", vif_threshold = 5, cor_threshold = 0.7, verbose = FALSE)
  expect_true("primary" %in% res$selected)
  expect_true(all(res$scores$final_vif[res$scores$selected] <= 5))
})

test_that("VIF screens actual training predictors without altering observations", {
  x <- real_case(); data <- x$data[x$partition == "train", c("presence", x$variables)]
  original <- data
  screen <- cast_select(data, method = "vif", env_vars = x$variables, verbose = FALSE)
  expect_identical(data, original)
  expect_true(all(screen$selected %in% x$variables))
  expect_true(length(screen$selected) > 0L)
  selected <- screen$scores[screen$scores$selected, ]
  expect_true(all(selected$final_vif <= screen$diagnostics$vif_threshold))
  expect_identical(cast_select(data, method = "vif", env_vars = x$variables, verbose = FALSE)$selected,
    screen$selected)
})

test_that("experimental BIC screening is deterministic for real training predictors", {
  x <- real_case()
  data <- x$data[x$partition == "train", c("presence", x$variables)]
  first <- cast_select(data, method = "bic", env_vars = x$variables, verbose = FALSE)
  second <- cast_select(data, method = "bic", env_vars = rev(x$variables), verbose = FALSE)
  expect_identical(first$selected, second$selected)
  expect_true(length(first$selected) > 0L)
  expect_lt(first$diagnostics$final_bic, first$diagnostics$null_bic)
  expect_true(all(first$scores$reason[first$scores$selected] == "bic_improved"))
  expect_identical(cast_protocol(select_method = "bic")$select_method, "bic")
})

test_that("scoped fit identities reuse unchanged fits and detect changed real references", {
  fit <- real_fit(); x <- real_case()
  old <- options(castSDM.fit_identity_cache = new.env(parent = emptyenv()))
  on.exit(options(old))
  a <- castSDM:::.cast_fit_identity(fit)
  expect_identical(castSDM:::.cast_fit_identity(fit), a)
  fit$scaling$reference <- x$data[, x$variables]
  b <- castSDM:::.cast_fit_identity(fit)
  expect_false(identical(a, b))
  expect_identical(castSDM:::.cast_fit_identity(fit), b)
})

test_that("cached actual data are verified before deserialization", {
  x <- real_case(); path <- tempfile(fileext = ".rds")
  key <- castSDM:::.cast_digest(x$data)
  castSDM:::.cast_cache_write(x$data, path, key)
  expect_identical(castSDM:::.cast_cache_read(path, key), x$data)
  expect_null(castSDM:::.cast_cache_read(path, paste0(key, "_different")))
  receipt <- readRDS(path); receipt$digest <- "damaged receipt"
  saveRDS(receipt, path)
  expect_null(castSDM:::.cast_cache_read(path, key))
})

test_that("GAM identity excludes temporary formula frames but keeps actual model values", {
  fit <- real_fit()
  frame <- new.env(parent = asNamespace("mgcv"))
  frame$execution_note <- "before save"
  model <- fit$models$gam$model
  # Change runtime metadata only; actual observations, formula and fit remain.
  environment(model$formula) <- frame
  fit$models$gam$model <- model
  key <- castSDM:::.cast_fit_identity(fit)
  frame$execution_note <- "after save"
  expect_identical(castSDM:::.cast_fit_identity(fit), key)
  restored <- unserialize(serialize(fit, NULL, version = 3L))
  expect_identical(castSDM:::.cast_fit_identity(restored), key)
  expect_identical(environment(real_fit()$models$gam$model$dinfo$gp$pf), asNamespace("mgcv"))
  actual <- real_case()$data[, fit$env_vars, drop = FALSE]
  expect_equal(castSDM:::predict_single_model(restored$models$gam, actual),
    castSDM:::predict_single_model(fit$models$gam, actual), tolerance = 1e-12)
  fit$scaling$reference <- actual
  expect_false(identical(castSDM:::.cast_fit_identity(fit), key))
})
