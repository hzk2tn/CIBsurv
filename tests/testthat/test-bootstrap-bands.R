test_that("bootstrap bands follow the shared simultaneous interval format", {
  dat <- data.frame(time = c(1, 2, 2, 3, 4, 5),
                    status = c(1, 1, 0, 1, 0, 1))
  times <- c(0, 1, 2, 3, 4)
  result <- bootstrap_bands(dat, times = times, conf_type = "plain",
                            B = 200, seed = 42)

  expect_s3_class(result, "data.frame")
  expect_named(result, c("time", "estimate", "lower", "upper", "std_error"))
  expect_equal(result$time, times)
  expect_true(all(result$lower >= 0 & result$lower <= result$estimate))
  expect_true(all(result$estimate <= result$upper & result$upper <= 1))
  info <- attr(result, "ci")
  expect_identical(info$interval, "simultaneous")
  expect_equal(info$conf_level, 0.95)
  expect_equal(info$B, 200L)
  expect_match(info$method, "bootstrap band")
})

test_that("bootstrap bands use the same max-t estimates and limits as bootstrap_ci", {
  dat <- data.frame(time = c(1, 2, 2, 3, 4, 5),
                    status = c(1, 1, 0, 1, 0, 1))
  times <- c(0, 1, 2, 3, 4)
  band <- bootstrap_bands(dat, times = times, conf_type = "plain",
                          B = 200, seed = 17)
  interval <- bootstrap_ci(dat, times = times, conf_type = "plain",
                           B = 200, seed = 17)

  columns <- c("time", "estimate", "lower", "upper", "std_error")
  expect_equal(as.matrix(band[columns]), as.matrix(interval[columns]))
  expect_equal(attr(band, "ci")$critical_value,
               attr(interval, "ci")$critical_value)
})

test_that("bootstrap bands preserve seeded RNG state and reproduce", {
  dat <- data.frame(time = c(1, 2, 3, 4, 5), status = c(1, 0, 1, 1, 0))
  set.seed(812)
  before <- .Random.seed

  first <- bootstrap_bands(dat, times = c(0, 1, 2, 4), conf_type = "plain",
                           B = 100, seed = 7)
  expect_identical(.Random.seed, before)
  second <- bootstrap_bands(dat, times = c(0, 1, 2, 4), conf_type = "plain",
                            B = 100, seed = 7)

  expect_identical(first, second)
})

test_that("bootstrap bands validate inputs through the shared survival API", {
  dat <- data.frame(time = c(1, 2, 3), status = c(1, 0, 1))

  expect_error(bootstrap_bands(dat), "times must be supplied")
  expect_error(bootstrap_bands(dat, times = 1, B = 5), "B must be")
  expect_error(bootstrap_bands(dat, times = 1, seed = -1), "seed")
  expect_error(bootstrap_bands(dat, times = 1, conf_type = "logit"), "one of")
})
