# Equal-precision bands use the standardized Greenwood standard error and an
# interval-specific weighted Brownian-bridge critical value.
test_that("equal-precision widths use the observed Greenwood time range", {
  s <- c(0.8, 0.7, 0.6)
  sigma <- c(0.08, 0.12, 0.2)
  width <- equal_precision(s, sigma, 100, 0.95)

  expect_length(width, length(s))
  expect_true(all(is.finite(width) & width > 0))
  expect_equal(width / (s * sigma), rep(width[1] / (s[1] * sigma[1]), length(s)),
               tolerance = 1e-12)
})

test_that("equal-precision critical values support arbitrary levels and ranges", {
  short <- .band_ep_quantile(0.02, 0.10, 0.95)
  long <- .band_ep_quantile(0.02, 0.30, 0.95)

  # The 95% reference value for [0.02, 0.10] is approximately 2.7591.
  expect_equal(short, 2.7591, tolerance = 0.02)
  expect_gt(long, short)
  expect_gt(.band_ep_quantile(0.02, 0.10, 0.99), short)
})

test_that("equal-precision critical calculations stabilize as grids are refined", {
  span <- qlogis(0.10) - qlogis(0.02)
  coarse <- .band_ep_survival(2.7591, span, nodes = 41, steps = 40)
  fine <- .band_ep_survival(2.7591, span, nodes = 81, steps = 80)

  expect_lt(abs(fine - 0.95), abs(coarse - 0.95))
  expect_lt(abs(fine - 0.95), 0.003)
})

test_that("equal-precision single-time limit is a pointwise normal quantile", {
  critical <- .band_ep_quantile(0.3, 0.3, 0.95)

  expect_equal(critical, qnorm(0.975), tolerance = 1e-12)
})

test_that("equal-precision supports confidence levels near zero and one", {
  lower <- .band_ep_quantile(0.02, 0.10, 0.01)
  upper <- .band_ep_quantile(0.02, 0.10, 0.999)

  expect_true(is.finite(lower) && lower > 0)
  expect_true(is.finite(upper) && upper > lower)
})

test_that("equal-precision validates the helper inputs", {
  expect_error(equal_precision(0.8, 0, 100, 0.95), "sigma")
  expect_error(equal_precision(c(0.8, 0.7), 0.1, 100, 0.95), "sigma")
  expect_error(equal_precision(0.8, 0.1, 100, 0), "conf_level")
  expect_error(.band_ep_quantile(0, 0.10, 0.95), "strictly inside")
  expect_error(equal_precision(0.8, 1e200, 100, 0.95), "nondegenerate Greenwood")
  expect_error(equal_precision(0.8, 1e-200, 100, 0.95), "nondegenerate Greenwood")
  expect_error(.band_ep_survival(2, 1, nodes = 2), "nodes")
})
