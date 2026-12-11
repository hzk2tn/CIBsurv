test_that("restricted band critical values agree with independent references", {
  # Brownian killed-transition quadrature and OU finite-difference reference;
  # Hall-Wellner's moderate value also agrees with the published 0.6825 table.
  expect_equal(.band_hw_quantile(.02, .1, .95), .6824862, tolerance = 2e-4)
  expect_equal(.band_hw_quantile(.02, .98, .95), 1.3580986, tolerance = 2e-4)
  expect_equal(.band_ep_quantile(.02, .1, .95), 2.759110, tolerance = 2e-4)
  expect_equal(.band_ep_quantile(.02, .98, .95), 3.235425, tolerance = 2e-4)
  expect_equal(.band_ep_quantile(.5, .5001, .95), 1.975867, tolerance = 2e-4)
})

test_that("critical values have correct limits and interval symmetries", {
  single <- qnorm(.975)
  expect_equal(.band_ep_quantile(.5, .5, .95), single, tolerance = 1e-12)
  expect_equal(.band_hw_quantile(.5, .5, .95), single / 2, tolerance = 1e-12)
  expect_equal(.band_ep_quantile(.5, .5000000001, .95), single, tolerance = 2e-4)
  expect_equal(.band_hw_quantile(.5, .5000000001, .95), single / 2, tolerance = 2e-4)
  expect_equal(.band_hw_quantile(.00001, .001, .95),
               .band_hw_quantile(.999, .99999, .95), tolerance = 2e-6)
  expect_equal(.band_ep_quantile(.00001, .001, .95),
               .band_ep_quantile(.999, .99999, .95), tolerance = 2e-6)
  full <- .band_hw_quantile(0, 1, .95)
  expect_lte(.band_hw_quantile(.02, .98, .95), full)
  expect_lte(.band_hw_quantile(.02, .1, .95), .band_hw_quantile(.02, .98, .95))
})

test_that("critical values increase with level and unsupported ranges fail clearly", {
  hw <- vapply(c(.90, .95, .975, .99), function(p) .band_hw_quantile(.02, .1, p), numeric(1))
  ep <- vapply(c(.90, .95, .975, .99), function(p) .band_ep_quantile(.02, .1, p), numeric(1))
  expect_true(all(diff(hw) > 0))
  expect_true(all(diff(ep) > 0))
  expect_error(.band_ep_quantile(1e-12, .9, .95), "validated numerical range")
  expect_error(.band_ep_quantile(.5, .500001, .95), "did not converge")
  expect_error(.band_ep_quantile(.02, .1, .9999), "confidence levels")
  expect_error(.band_hw_quantile(.02, .1, .9999), "confidence levels")
  expect_error(.band_ep_quantile(.02, .1, .95, nodes = 81), "manual grid")
  expect_error(.band_hw_quantile(.02, .1, .95, steps = 80), "manual grid")
})
