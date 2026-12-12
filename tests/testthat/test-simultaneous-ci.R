km_data <- function() {
  data.frame(time = c(1, 2, 2, 3, 4, 5), status = c(1, 1, 0, 1, 0, 1))
}

sim_data <- function(n = 150, seed = 21) {
  set.seed(seed)
  data.frame(time = rexp(n), status = rbinom(n, 1, 0.75))
}

test_that("simultaneous_ci returns the agreed output format", {
  res <- simultaneous_ci(km_data(), times = c(1.5, 2.5, 3.5))
  expect_s3_class(res, "data.frame")
  expect_identical(names(res)[1:4], c("time", "estimate", "lower", "upper"))
  info <- attr(res, "ci")
  expect_identical(info$interval, "simultaneous")
  expect_identical(info$adjustment, "bonferroni")
  expect_equal(info$n_times, 3L)
})

test_that("estimates match surv_ci", {
  dat <- sim_data()
  tt <- c(0.2, 0.5, 1, 1.5)
  expect_equal(simultaneous_ci(dat, times = tt)$estimate, surv_ci(dat, times = tt)$estimate)
})

test_that("Bonferroni and Sidak use the correct critical values", {
  tt <- c(1.5, 2.5, 3.5)
  bon <- simultaneous_ci(km_data(), times = tt, method = "bonferroni", conf_type = "plain")
  sid <- simultaneous_ci(km_data(), times = tt, method = "sidak", conf_type = "plain")
  expect_equal(attr(bon, "ci")$critical_value, qnorm(1 - 0.05 / 6))
  expect_equal(attr(sid, "ci")$critical_value, qnorm((1 + 0.95^(1 / 3)) / 2))

  z <- qnorm(1 - 0.05 / 6)
  expect_equal(bon$lower, pmax(0, bon$estimate - z * bon$std_error))
  expect_equal(bon$upper, pmin(1, bon$estimate + z * bon$std_error))
})

test_that("a single time reduces to the pointwise interval", {
  point <- surv_ci(km_data(), times = 2.5)
  for (m in c("bonferroni", "sidak", "maxt")) {
    res <- simultaneous_ci(km_data(), times = 2.5, method = m)
    expect_equal(res$lower, point$lower)
    expect_equal(res$upper, point$upper)
  }
})

test_that("critical values are ordered pointwise < maxt <= sidak < bonferroni", {
  dat <- sim_data()
  tt <- c(0.2, 0.5, 1, 1.5)
  crit <- function(m) {
    attr(simultaneous_ci(dat, times = tt, method = m, n_sim = 20000, seed = 1), "ci")$critical_value
  }
  z <- qnorm(0.975)
  expect_gt(crit("maxt"), z)
  expect_lte(crit("maxt"), crit("sidak") + 0.02)
  expect_lt(crit("sidak"), crit("bonferroni"))
})

test_that("simultaneous intervals contain the pointwise intervals", {
  dat <- sim_data()
  tt <- c(0.2, 0.5, 1, 1.5)
  point <- surv_ci(dat, times = tt)
  for (m in c("bonferroni", "sidak", "maxt")) {
    res <- simultaneous_ci(dat, times = tt, method = m, seed = 3)
    expect_true(all(res$lower <= point$lower & res$upper >= point$upper))
  }
})

test_that("maxt is reproducible with seed and leaves the caller's RNG untouched", {
  dat <- sim_data()
  tt <- c(0.2, 0.5, 1, 1.5)
  set.seed(99)
  before <- .Random.seed
  a <- simultaneous_ci(dat, times = tt, method = "maxt", seed = 5)
  expect_identical(.Random.seed, before)
  b <- simultaneous_ci(dat, times = tt, method = "maxt", seed = 5)
  expect_identical(a, b)
})

test_that("maxt is reproducible with set.seed when seed is NULL", {
  dat <- sim_data()
  tt <- c(0.2, 0.5, 1)
  set.seed(7)
  a <- simultaneous_ci(dat, times = tt, method = "maxt")
  set.seed(7)
  b <- simultaneous_ci(dat, times = tt, method = "maxt")
  expect_identical(a, b)
})

test_that("degenerate and out-of-range times are handled", {
  expect_warning(
    res <- simultaneous_ci(km_data(), times = c(0.5, 2.5, 7), method = "maxt", seed = 1),
    "NA returned"
  )
  expect_equal(c(res$lower[1], res$upper[1]), c(1, 1))
  expect_false(is.na(res$lower[2]))
  expect_true(is.na(res$lower[3]))
})

test_that("invalid inputs give clear errors", {
  expect_error(simultaneous_ci(km_data()), "times must be supplied")
  expect_error(simultaneous_ci(km_data(), times = 1, method = "hsd"))
  expect_error(simultaneous_ci(km_data(), times = 1, n_sim = 10), "n_sim")
  expect_error(simultaneous_ci(km_data(), times = 1, n_sim = .Machine$integer.max + 1), "n_sim")
  expect_error(simultaneous_ci(km_data(), times = 1, seed = -1), "seed")
  expect_error(simultaneous_ci(km_data(), times = 1, conf_level = 0), "conf_level")
})

test_that("seeded max-t does not disturb a cached Box-Muller normal", {
  old <- RNGkind(); on.exit(do.call(RNGkind, as.list(old)), add = TRUE)
  RNGkind(normal.kind = "Box-Muller")
  set.seed(123); rnorm(1); expected <- rnorm(1)
  set.seed(123); rnorm(1); before <- .Random.seed
  expect_error(simultaneous_ci(km_data(), times = c(1, 2), method = "maxt", seed = 1), "Box-Muller")
  expect_identical(.Random.seed, before)
  expect_identical(rnorm(1), expected)
})
