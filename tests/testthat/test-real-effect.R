test_that("shift interfaces require explicit changes and align with causal shift inputs", {
  x <- real_case(); fit <- real_fit()
  current <- x$data[x$partition == "holdout", x$variables]
  future <- x$future[x$partition == "holdout", ]
  bounds <- castSDM:::.cast_support_bounds(fit$scaling$reference, c(.01, .99))
  supported <- castSDM:::.cast_attribution_inside(current, bounds) &
    castSDM:::.cast_attribution_inside(future, bounds) & current$bio08 != future$bio08
  i <- which(supported)[1L]
  expect_true(is.finite(i))
  a <- current[i, , drop = FALSE]; b <- a; b$bio08 <- future$bio08[i]
  for (clamp in c(FALSE, TRUE)) {
    paired <- cast_attribution(fit, a, b, drivers = "bio08", clamp = clamp, verbose = FALSE)
    expect_equal(paired$data$total_change, paired$data$future - paired$data$current, tolerance = 1e-12)
    expect_equal(paired$data$support_total, 1)
  }
})

test_that("unlimited exploration retains every real CV location", {
  x <- real_case(); grids <- real_grids()
  # Saved projected coordinates remain unchanged; extraction can legitimately
  # return NA where this small native crop does not contain those locations.
  info <- data.frame(x$data[x$partition == "train", c("lon", "lat")],
    fold = x$fold[x$partition == "train"])
  project <- list(run = list(cv = list(fold_info = info)))
  sample <- castSDM:::.cast_explore_sample(project, grids$current, grids$future, NULL)
  expect_identical(sample$row, seq_len(nrow(info)))
  expect_equal(nrow(sample$current), nrow(info))
  expect_equal(sample$xy, as.matrix(info[, c("lon", "lat")]))
})
