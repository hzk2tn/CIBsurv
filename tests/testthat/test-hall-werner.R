# Hall-Wellner bands use the two-sided Brownian-bridge (Kolmogorov) quantile.
test_that("Hall-Wellner returns Greenwood-range widths at arbitrary levels", {
  s <- c(0.8, 0.6)
  sigma <- c(0.1, 0.2)
  n <- 100
  a <- n * sigma^2 / (1 + n * sigma^2)

  width <- hall_wellner(s, sigma, n, 0.95)
  expect_equal(width, .band_hw_quantile(min(a), max(a), 0.95) *
                 s * (1 + n * sigma^2) / sqrt(n), tolerance = 1e-10)
  expect_gt(hall_wellner(s, sigma, n, 0.99)[1], width[1])
  expect_gt(width[1], hall_wellner(s, sigma, n, 0.90)[1])
})

test_that("Hall-Wellner critical values reflect the selected time interval", {
  full <- .band_hw_quantile(0, 1, 0.95)
  short <- .band_hw_quantile(0.02, 0.10, 0.95)
  long <- .band_hw_quantile(0.02, 0.30, 0.95)

  expect_equal(full, 1.358098639, tolerance = 1e-6)
  expect_lt(short, full)
  expect_gt(long, short)
})

test_that("Hall-Wellner validates the helper inputs", {
  expect_error(hall_wellner(c(0.8, 0.6), 0.1, 100, 0.95), "sigma")
  expect_error(hall_wellner(1, 0.1, 100, 0.95), "survival probabilities")
  expect_error(hall_wellner(0.8, 0.1, 100, 1), "conf_level")
})
