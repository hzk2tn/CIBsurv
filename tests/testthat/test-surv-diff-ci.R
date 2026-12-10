two_group_data <- function(n = 80, seed = 51) {
  set.seed(seed)
  data.frame(
    time = c(rexp(n, 1), rexp(n, 2)),
    status = rbinom(2 * n, 1, 0.8),
    group = rep(c("a", "b"), each = n)
  )
}

test_that("surv_diff_ci returns the agreed output format", {
  dat <- two_group_data()
  res <- surv_diff_ci(dat, times = c(0.2, 0.5))
  expect_s3_class(res, "data.frame")
  expect_identical(names(res)[1:4], c("time", "estimate", "lower", "upper"))
  expect_true(all(c("estimate_1", "estimate_2", "std_error") %in% names(res)))
  info <- attr(res, "ci")
  expect_identical(info$interval, "pointwise")
  expect_identical(info$groups, c("a", "b"))
  expect_equal(info$n, c(80L, 80L))
})

test_that("the difference and its interval match the per-group surv_ci results", {
  dat <- two_group_data()
  tt <- c(0.2, 0.5, 0.8)
  res <- surv_diff_ci(dat, times = tt, conf_level = 0.9)
  ga <- surv_ci(dat[dat$group == "a", c("time", "status")], times = tt)
  gb <- surv_ci(dat[dat$group == "b", c("time", "status")], times = tt)

  expect_equal(res$estimate_1, ga$estimate)
  expect_equal(res$estimate_2, gb$estimate)
  expect_equal(res$estimate, ga$estimate - gb$estimate)
  se <- sqrt(ga$std_error^2 + gb$std_error^2)
  expect_equal(res$std_error, se)
  z <- qnorm(0.95)
  expect_equal(res$lower, pmax(-1, res$estimate - z * se))
  expect_equal(res$upper, pmin(1, res$estimate + z * se))
})

test_that("group order follows the factor levels", {
  dat <- two_group_data()
  tt <- c(0.2, 0.5)
  ab <- surv_diff_ci(dat, times = tt)
  dat$group <- factor(dat$group, levels = c("b", "a"))
  ba <- surv_diff_ci(dat, times = tt)
  expect_equal(ba$estimate, -ab$estimate)
  expect_equal(ba$lower, -ab$upper)
  expect_identical(attr(ba, "ci")$groups, c("b", "a"))
})

test_that("identical groups give a difference of 0 with a symmetric interval", {
  one <- two_group_data()[1:60, c("time", "status")]
  dat <- rbind(one, one)
  res <- surv_diff_ci(dat$time, dat$status, rep(1:2, each = 60), times = c(0.2, 0.5))
  expect_equal(res$estimate, c(0, 0))
  expect_equal(res$lower, -res$upper)
})

test_that("vector and data frame inputs agree", {
  dat <- two_group_data()
  a <- surv_diff_ci(dat, times = c(0.2, 0.5))
  b <- surv_diff_ci(dat$time, dat$status, dat$group, times = c(0.2, 0.5))
  expect_equal(a, b)
})

test_that("Bonferroni and Sidak adjustments widen the intervals", {
  dat <- two_group_data()
  tt <- c(0.2, 0.5, 0.8)
  none <- surv_diff_ci(dat, times = tt)
  bon <- surv_diff_ci(dat, times = tt, method = "bonferroni")
  sid <- surv_diff_ci(dat, times = tt, method = "sidak")
  expect_equal(attr(bon, "ci")$critical_value, qnorm(1 - 0.05 / 6))
  expect_identical(attr(bon, "ci")$interval, "simultaneous")
  expect_true(all(bon$lower <= sid$lower & sid$lower <= none$lower))
  expect_true(all(bon$upper >= sid$upper & sid$upper >= none$upper))
})

test_that("times out of range for either group return NA with a warning", {
  dat <- data.frame(
    time = c(1, 2, 3, 4, 1, 2, 6, 8),
    status = c(1, 1, 0, 0, 1, 0, 1, 0),
    group = rep(c("a", "b"), each = 4)
  )
  expect_warning(res <- surv_diff_ci(dat, times = c(1.5, 5)), "NA returned")
  expect_false(is.na(res$estimate[1]))
  expect_true(is.na(res$estimate[2]))
  expect_false(is.na(res$estimate_2[2]))
})

test_that("invalid inputs give clear errors", {
  dat <- two_group_data()
  expect_error(surv_diff_ci(dat[c("time", "status")], times = 0.5), "group must be supplied")
  expect_error(surv_diff_ci(dat$time, dat$status, times = 0.5), "group must be a vector")
  expect_error(surv_diff_ci(dat$time, dat$status, dat$group[-1], times = 0.5), "same length")
  expect_error(surv_diff_ci(dat$time, dat$status, rep("a", nrow(dat)), times = 0.5),
               "exactly two")
  expect_error(surv_diff_ci(dat$time, dat$status, rep(1:3, length.out = nrow(dat)), times = 0.5),
               "exactly two")
  expect_error(surv_diff_ci(dat), "times must be supplied")
  expect_error(surv_diff_ci(dat, times = 0.5, method = "maxt"))
})
