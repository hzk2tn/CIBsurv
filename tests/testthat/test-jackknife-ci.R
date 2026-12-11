km_data <- function() {
  data.frame(time = c(1, 2, 2, 3, 4, 5), status = c(1, 1, 0, 1, 0, 1))
}

sim_data <- function(n = 120, seed = 31) {
  set.seed(seed)
  data.frame(time = rexp(n), status = rbinom(n, 1, 0.75))
}

test_that("jackknife_ci returns the agreed output format", {
  res <- jackknife_ci(km_data(), times = c(1.5, 2.5, 3.5), seed = 1)
  expect_s3_class(res, "data.frame")
  expect_identical(names(res)[1:4], c("time", "estimate", "lower", "upper"))
  info <- attr(res, "ci")
  expect_identical(info$interval, "simultaneous")
  expect_identical(info$adjustment, "maxt")
  expect_equal(dim(info$covariance), c(3L, 3L))
  expect_identical(attr(jackknife_ci(km_data(), times = 2.5, method = "none"), "ci")$interval,
                   "pointwise")
})

test_that("estimates are the full-sample Kaplan-Meier estimates", {
  dat <- sim_data()
  tt <- c(0.2, 0.5, 1)
  expect_equal(jackknife_ci(dat, times = tt, seed = 1)$estimate, surv_ci(dat, times = tt)$estimate)
})

test_that("without censoring the jackknife variance is S(1 - S) / (n - 1)", {
  dat <- data.frame(time = 1:10, status = rep(1, 10))
  res <- jackknife_ci(dat, times = c(2.5, 5.5), method = "none", conf_type = "plain")
  s <- c(0.8, 0.5)
  expect_equal(res$estimate, s)
  expect_equal(res$std_error, sqrt(s * (1 - s) / 9))
  z <- qnorm(0.975)
  expect_equal(res$lower, pmax(0, s - z * res$std_error))
  expect_equal(res$upper, pmin(1, s + z * res$std_error))
})

test_that("jackknife covariance matches a direct leave-one-out computation", {
  dat <- km_data()
  tt <- c(1.5, 2.5, 3.5)
  n <- nrow(dat)
  loo <- t(sapply(seq_len(n), function(i) {
    surv_ci(dat[-i, ], times = tt, conf_type = "plain")$estimate
  }))
  expected <- (n - 1) / n * crossprod(sweep(loo, 2, colMeans(loo)))
  res <- jackknife_ci(dat, times = tt, method = "none")
  expect_equal(unname(attr(res, "ci")$covariance), unname(expected))
})

test_that("jackknife standard errors are close to Greenwood's in a moderate sample", {
  dat <- sim_data(n = 300)
  tt <- c(0.2, 0.5, 1)
  jk <- jackknife_ci(dat, times = tt, method = "none")
  gw <- surv_ci(dat, times = tt)
  expect_equal(jk$std_error, gw$std_error, tolerance = 0.1)
})

test_that("adjustments are ordered and contain the pointwise intervals", {
  dat <- sim_data()
  tt <- c(0.2, 0.5, 1, 1.5)
  crit <- function(m) attr(jackknife_ci(dat, times = tt, method = m, seed = 2), "ci")$critical_value
  expect_equal(crit("none"), qnorm(0.975))
  expect_equal(crit("bonferroni"), qnorm(1 - 0.05 / 8))
  expect_gt(crit("maxt"), crit("none"))
  expect_lte(crit("maxt"), crit("sidak") + 0.03)

  point <- jackknife_ci(dat, times = tt, method = "none")
  joint <- jackknife_ci(dat, times = tt, seed = 2)
  expect_true(all(joint$lower <= point$lower & joint$upper >= point$upper))
  expect_true(all(joint$lower <= joint$estimate & joint$estimate <= joint$upper))
})

test_that("maxt is reproducible with seed and leaves the caller's RNG untouched", {
  dat <- sim_data()
  tt <- c(0.2, 0.5, 1)
  set.seed(42)
  before <- .Random.seed
  a <- jackknife_ci(dat, times = tt, seed = 9)
  expect_identical(.Random.seed, before)
  expect_identical(a, jackknife_ci(dat, times = tt, seed = 9))
})

test_that("times before the first event give the interval [1, 1]", {
  res <- jackknife_ci(km_data(), times = 0.5)
  expect_equal(c(res$estimate, res$lower, res$upper, res$std_error), c(1, 1, 1, 0))
})

test_that("times beyond the last censored observation return NA with a warning", {
  dat <- data.frame(time = c(1, 2, 3, 4), status = c(1, 1, 0, 0))
  expect_warning(res <- jackknife_ci(dat, times = c(1.5, 5), method = "none"), "NA returned")
  expect_true(is.na(res$estimate[2]))
  expect_false(is.na(res$lower[1]))
})

test_that("invalid inputs give clear errors", {
  expect_error(jackknife_ci(1, 1, times = 0.5), "at least two")
  expect_error(jackknife_ci(km_data()), "times must be supplied")
  expect_error(jackknife_ci(km_data(), times = 1, method = "bca"))
  expect_error(jackknife_ci(km_data(), times = 1, seed = 1.5), "seed")
})
