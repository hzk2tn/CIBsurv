# Hall-Wellner bands use the maximum absolute Brownian-bridge value on the
# Greenwood time interval.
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
  # Klein and Moeschberger's 95% table gives 0.6825 on [0.02, 0.10].
  expect_equal(short, 0.6825, tolerance = 0.01)
  expect_lt(short, full)
  expect_gt(long, short)
})

test_that("Hall-Wellner critical calculations stabilize as grids are refined", {
  coarse <- .band_hw_survival(0.6825, 0.02, 0.10, nodes = 41, steps = 40)
  fine <- .band_hw_survival(0.6825, 0.02, 0.10, nodes = 81, steps = 80)

  expect_lt(abs(fine - 0.95), abs(coarse - 0.95))
  expect_lt(abs(fine - 0.95), 0.005)
})

test_that("Hall-Wellner single-time limit is a pointwise normal quantile", {
  a <- 0.3
  critical <- .band_hw_quantile(a, a, 0.95)

  expect_equal(critical, sqrt(a * (1 - a)) * qnorm(0.975), tolerance = 1e-12)
})

test_that("Hall-Wellner supports confidence levels near zero and one", {
  lower <- .band_hw_quantile(0.02, 0.10, 0.01)
  upper <- .band_hw_quantile(0.02, 0.10, 0.999)

  expect_true(is.finite(lower) && lower > 0)
  expect_true(is.finite(upper) && upper > lower)
})

test_that("Hall-Wellner validates the helper inputs", {
  expect_error(hall_wellner(c(0.8, 0.6), 0.1, 100, 0.95), "sigma")
  expect_error(hall_wellner(1, 0.1, 100, 0.95), "survival probabilities")
  expect_error(hall_wellner(0.8, 0.1, 100, 1), "conf_level")
  expect_error(hall_wellner(0.8, 1e200, 100, 0.95), "nondegenerate Greenwood")
  expect_error(hall_wellner(0.8, 1e-200, 100, 0.95), "nondegenerate Greenwood")
  expect_error(.band_hw_survival(1, 0.02, 0.10, nodes = 2), "nodes")
})
