# Control-plane settings only: no occurrence records or environmental values
# are generated or altered by these selection/failure regressions.
test_that("generic screening defaults are explicit and taxon-independent", {
  expect_identical(cast_protocol()$select_vif_threshold, 5)
  expect_identical(formals(cast_select)$vif_threshold, 5)
  expect_identical(formals(cast_vif)$threshold, 5)
})

test_that("real training-cache identity depends on values and spatial row order", {
  x <- real_case(); original <- x$data
  a <- castSDM:::.cast_digest(original)
  reversed <- original[rev(seq_len(nrow(original))),,drop=FALSE]
  expect_false(identical(a,castSDM:::.cast_digest(reversed)))
  future <- original; future[x$variables] <- x$future
  expect_false(identical(a,castSDM:::.cast_digest(future)))
  expect_identical(x$data,original)
})

test_that("changing a declared real CRS representation cannot reuse the previous CV receipt", {
  for (pkg in c("terra","sf","blockCV","ranger","pROC")) skip_if_not_installed(pkg)
  x <- real_case(); data <- x$data
  alternative <- terra::crs(real_grids()$current,proj=TRUE)
  expect_true(isTRUE(sf::st_crs(x$crs) == sf::st_crs(alternative)))
  expect_false(identical(x$crs,alternative))
  prepared <- cast_prepare(data,coords_crs=x$crs,seed=x$fit_settings$seed,verbose=FALSE)
  protocol <- cast_protocol(models="rf",coords_crs=x$crs,cv_k=5L,ensemble_method="equal",
    rf_ntree=x$fit_settings$rf_ntree,num_threads=1L,seed=x$fit_settings$seed)
  cache <- tempfile("actual-training-cache-")
  first <- cast_run(data,prepared=prepared,protocol=protocol,cache_dir=cache,verbose=FALSE)
  if (requireNamespace("FNN", quietly=TRUE)) {
    benchmark <- cast_diagnose(first)$spatial_baseline
    expect_equal(benchmark$n_test_presence, sum(prepared$test$presence == 1L))
    expect_equal(benchmark$n_test_background_or_absence, sum(prepared$test$presence == 0L))
    expect_true(is.finite(benchmark$auc) && benchmark$auc >= 0 && benchmark$auc <= 1)
  }
  protocol$coords_crs <- alternative
  second <- cast_run(data,prepared=prepared,protocol=protocol,cache_dir=cache,verbose=FALSE)
  hit <- function(run,stage) {
    i <- which(vapply(run$receipts,`[[`,character(1),"stage") == stage)
    run$receipts[[i]]$cache_hit
  }
  expect_false(hit(second,"04_cv"))
  expect_true(hit(second,"03_fit"))
  expect_equal(second$cv$oof,first$cv$oof,tolerance=1e-12)
  expect_identical(second$fit$screen,second$screen)
  expect_identical(second$fit_full$screen,second$screen)
  expect_identical(data,x$data)
})
