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

  # Nair's tabulated 95% value for [0.02, 0.10] is about 2.76.
  expect_equal(short, 2.7591, tolerance = 0.12)
  expect_gt(long, short)
  expect_gt(.band_ep_quantile(0.02, 0.10, 0.99), short)
})

test_that("equal-precision validates the helper inputs", {
  expect_error(equal_precision(0.8, 0, 100, 0.95), "sigma")
  expect_error(equal_precision(c(0.8, 0.7), 0.1, 100, 0.95), "sigma")
  expect_error(equal_precision(0.8, 0.1, 100, 0), "conf_level")
})
