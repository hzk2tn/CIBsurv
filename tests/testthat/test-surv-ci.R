# Small data set with a tie between an event and a censored time at t = 2.
# Event times 1, 2, 3, 5 with risk sets 6, 5, 3, 1:
#   S(1) = 5/6, S(2) = 2/3, S(3) = 4/9, S(5) = 0
#   Greenwood sums: 1/30, 1/30 + 1/20, ...
km_data <- function() {
  data.frame(time = c(1, 2, 2, 3, 4, 5), status = c(1, 1, 0, 1, 0, 1))
}

test_that("surv_ci returns the agreed output format", {
  res <- surv_ci(km_data(), times = c(1.5, 2.5))
  expect_s3_class(res, "data.frame")
  expect_identical(names(res)[1:4], c("time", "estimate", "lower", "upper"))
  expect_equal(res$time, c(1.5, 2.5))
  info <- attr(res, "ci")
  expect_identical(info$interval, "pointwise")
  expect_equal(info$conf_level, 0.95)
  expect_identical(info$conf_type, "log-log")
  expect_equal(info$n, 6L)
  expect_equal(info$n_events, 4)
})

test_that("surv_ci matches hand-computed Kaplan-Meier and Greenwood values", {
  res <- surv_ci(km_data(), times = c(1.5, 2.5), conf_type = "plain")
  s <- c(5 / 6, 2 / 3)
  se <- s * sqrt(c(1 / 30, 1 / 30 + 1 / 20))
  z <- qnorm(0.975)
  expect_equal(res$estimate, s)
  expect_equal(res$std_error, se)
  expect_equal(res$lower, pmax(0, s - z * se))
  expect_equal(res$upper, pmin(1, s + z * se))
})

test_that("log-log intervals match the textbook formula", {
  res <- surv_ci(km_data(), times = 2.5, conf_level = 0.9)
  s <- 2 / 3
  sigma <- sqrt(1 / 30 + 1 / 20)
  theta <- exp(qnorm(0.95) * sigma / log(s))
  expect_equal(res$lower, s^(1 / theta))
  expect_equal(res$upper, s^theta)
})

test_that("surv_ci agrees with survival::survfit for every conf_type", {
  skip_if_not_installed("survival")
  aml <- survival::aml
  tt <- c(10, 20, 30, 45)
  for (type in c("log-log", "log", "plain")) {
    fit <- survival::survfit(survival::Surv(time, status) ~ 1, data = aml,
                             conf.type = type, conf.int = 0.9)
    ref <- summary(fit, times = tt)
    res <- surv_ci(aml$time, aml$status, times = tt, conf_level = 0.9, conf_type = type)
    expect_equal(res$estimate, ref$surv, tolerance = 1e-10)
    expect_equal(res$std_error, ref$std.err, tolerance = 1e-10)
    expect_equal(res$lower, ref$lower, tolerance = 1e-10)
    expect_equal(res$upper, ref$upper, tolerance = 1e-10)
  }
})

test_that("intervals contain the estimate and widen with conf_level", {
  set.seed(11)
  dat <- data.frame(time = rexp(100), status = rbinom(100, 1, 0.7))
  tt <- c(0.2, 0.5, 1)
  for (type in c("log-log", "log", "plain")) {
    narrow <- surv_ci(dat, times = tt, conf_level = 0.8, conf_type = type)
    wide <- surv_ci(dat, times = tt, conf_level = 0.99, conf_type = type)
    expect_true(all(narrow$lower <= narrow$estimate & narrow$estimate <= narrow$upper))
    expect_true(all(wide$lower <= narrow$lower & wide$upper >= narrow$upper))
    expect_true(all(wide$lower >= 0 & wide$upper <= 1))
  }
})

test_that("times before the first event give the interval [1, 1]", {
  res <- surv_ci(km_data(), times = 0.5)
  expect_equal(c(res$estimate, res$lower, res$upper, res$std_error), c(1, 1, 1, 0))
})

test_that("times beyond the last censored observation return NA with a warning", {
  dat <- data.frame(time = c(1, 2, 3), status = c(1, 0, 0))
  expect_warning(res <- surv_ci(dat, times = c(1.5, 4)), "NA returned")
  expect_false(is.na(res$estimate[1]))
  expect_true(is.na(res$estimate[2]))
  expect_true(is.na(res$lower[2]) && is.na(res$upper[2]))
})

test_that("a zero survival estimate keeps the estimate but has NA bounds", {
  expect_warning(res <- surv_ci(km_data(), times = 6), "NA returned")
  expect_equal(res$estimate, 0)
  expect_true(is.na(res$lower))
})

test_that("vector, data frame and logical-status inputs agree", {
  dat <- km_data()
  a <- surv_ci(dat, times = c(1.5, 2.5))
  b <- surv_ci(dat$time, dat$status, times = c(1.5, 2.5))
  d <- surv_ci(dat$time, dat$status == 1, times = c(1.5, 2.5))
  expect_equal(a, b)
  expect_equal(a, d)
})

test_that("data without events gives survival 1 everywhere", {
  res <- surv_ci(c(1, 2, 3), c(0, 0, 0), times = c(0.5, 2.5))
  expect_equal(res$estimate, c(1, 1))
  expect_equal(res$lower, c(1, 1))
})

test_that("invalid inputs give clear errors", {
  expect_error(surv_ci(c(1, 2), c(1, 2), times = 1), "status must be")
  expect_error(surv_ci(c(1, 2), c(1, 0, 1), times = 1), "same length")
  expect_error(surv_ci(c(-1, 2), c(1, 0), times = 1), "time must be")
  expect_error(surv_ci(c(NA, 2), c(1, 0), times = 1), "time must be")
  expect_error(surv_ci(c(1, 2), times = 1), "status must be supplied")
  expect_error(surv_ci(km_data(), km_data()$status, times = 1), "not both")
  expect_error(surv_ci(data.frame(t = 1, s = 1), times = 1), "columns time and status")
  expect_error(surv_ci(c(1, 2), c(1, 0)), "times must be supplied")
  expect_error(surv_ci(c(1, 2), c(1, 0), times = c(2, 1)), "strictly increasing")
  expect_error(surv_ci(c(1, 2), c(1, 0), times = -1), "times must be")
  expect_error(surv_ci(c(1, 2), c(1, 0), times = 1, conf_level = 1), "conf_level")
  expect_error(surv_ci(c(1, 2), c(1, 0), times = 1, conf_type = "arcsine"))
})
