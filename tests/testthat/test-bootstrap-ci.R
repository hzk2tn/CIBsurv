km_data <- function() {
  data.frame(time = c(1, 2, 2, 3, 4, 5), status = c(1, 1, 0, 1, 0, 1))
}

sim_data <- function(n = 150, seed = 41) {
  set.seed(seed)
  data.frame(time = rexp(n), status = rbinom(n, 1, 0.75))
}

test_that("bootstrap_ci returns the agreed output format", {
  dat <- sim_data()
  res <- bootstrap_ci(dat, times = c(0.2, 0.5, 1), B = 200, seed = 1)
  expect_s3_class(res, "data.frame")
  expect_identical(names(res)[1:4], c("time", "estimate", "lower", "upper"))
  info <- attr(res, "ci")
  expect_identical(info$interval, "simultaneous")
  expect_equal(info$B, 200L)
  expect_equal(info$conf_level, 0.95)
})

test_that("estimates are the full-sample Kaplan-Meier estimates", {
  dat <- sim_data()
  tt <- c(0.2, 0.5, 1)
  expect_equal(bootstrap_ci(dat, times = tt, B = 100, seed = 1)$estimate,
               surv_ci(dat, times = tt)$estimate)
})

test_that("intervals contain the estimate and stay in [0, 1] for every conf_type", {
  dat <- sim_data()
  tt <- c(0.2, 0.5, 1, 1.5)
  for (type in c("log-log", "log", "plain")) {
    res <- bootstrap_ci(dat, times = tt, B = 300, seed = 2, conf_type = type)
    expect_true(all(res$lower <= res$estimate & res$estimate <= res$upper))
    expect_true(all(res$lower >= 0 & res$upper <= 1))
  }
})

test_that("the joint critical value exceeds the pointwise one", {
  dat <- sim_data()
  res <- bootstrap_ci(dat, times = c(0.2, 0.5, 1, 1.5), B = 500, seed = 3)
  expect_gt(attr(res, "ci")$critical_value, qnorm(0.975))
})

test_that("bootstrap standard errors are close to Greenwood's in a moderate sample", {
  dat <- sim_data(n = 300)
  tt <- c(0.2, 0.5, 1)
  bs <- bootstrap_ci(dat, times = tt, B = 1000, seed = 4)
  gw <- surv_ci(dat, times = tt)
  expect_equal(bs$std_error, gw$std_error, tolerance = 0.15)
})

test_that("results are reproducible with seed and the caller's RNG is untouched", {
  dat <- sim_data()
  tt <- c(0.2, 0.5, 1)
  set.seed(123)
  before <- .Random.seed
  a <- bootstrap_ci(dat, times = tt, B = 100, seed = 10)
  expect_identical(.Random.seed, before)
  expect_identical(a, bootstrap_ci(dat, times = tt, B = 100, seed = 10))
  expect_false(identical(a$std_error, bootstrap_ci(dat, times = tt, B = 100, seed = 11)$std_error))
})

test_that("results are reproducible with set.seed when seed is NULL", {
  dat <- sim_data()
  set.seed(5)
  a <- bootstrap_ci(dat, times = c(0.2, 0.5), B = 100)
  set.seed(5)
  b <- bootstrap_ci(dat, times = c(0.2, 0.5), B = 100)
  expect_identical(a, b)
})

test_that("seeded bootstrap preserves a cached Box-Muller state on rejection", {
  old <- RNGkind(); on.exit(do.call(RNGkind, as.list(old)), add = TRUE)
  RNGkind(normal.kind = "Box-Muller")
  set.seed(123); rnorm(1); expected <- rnorm(1)
  set.seed(123); rnorm(1); before <- .Random.seed
  expect_error(bootstrap_ci(km_data(), times = 1, B = 20, seed = 1), "Box-Muller")
  expect_identical(.Random.seed, before)
  expect_identical(rnorm(1), expected)
})

test_that("times before the first event give the interval [1, 1]", {
  res <- bootstrap_ci(km_data(), times = 0.5, B = 50, seed = 1)
  expect_equal(c(res$estimate, res$lower, res$upper, res$std_error), c(1, 1, 1, 0))
})

test_that("times beyond the last censored observation return NA with a warning", {
  dat <- sim_data()
  dat$status[which.max(dat$time)] <- 0
  late <- max(dat$time) + 1
  expect_warning(res <- bootstrap_ci(dat, times = c(0.5, late), B = 100, seed = 1),
                 "NA returned")
  expect_true(is.na(res$estimate[2]))
  expect_false(is.na(res$lower[1]))
})

test_that("invalid inputs give clear errors", {
  expect_error(bootstrap_ci(km_data()), "times must be supplied")
  expect_error(bootstrap_ci(km_data(), times = 1, B = 5), "B must be")
  expect_error(bootstrap_ci(km_data(), times = 1, B = 100.5), "B must be")
  expect_error(bootstrap_ci(km_data(), times = 1, B = .Machine$integer.max + 1), "B must be")
  expect_error(bootstrap_ci(km_data(), times = 1, seed = "a"), "seed")
  expect_error(bootstrap_ci(km_data(), times = 1, conf_type = "logit"))
})
