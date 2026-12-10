test_that("resampling intervals report zero survival as undefined", {
  dat <- data.frame(time = 1:5, status = rep(1, 5))
  for (type in c("plain", "log", "log-log")) {
    for (method in c("none", "bonferroni", "sidak", "maxt")) {
      expect_warning(res <- jackknife_ci(dat, times = c(5, 6), method = method,
        conf_type = type, n_sim = 100, seed = 9), "NA returned")
      expect_equal(res$estimate, c(0, 0))
      expect_true(all(is.na(res$lower) & is.na(res$upper)))
    }
    expect_warning(res <- bootstrap_ci(dat, times = c(5, 6), conf_type = type,
      B = 100, seed = 9), "NA returned")
    expect_equal(res$estimate, c(0, 0))
    expect_true(all(is.na(res$lower) & is.na(res$upper)))
  }
})

test_that("zero-survival points do not affect simultaneous calibration", {
  dat <- data.frame(time = 1:5, status = rep(1, 5))
  for (type in c("plain", "log", "log-log")) {
    for (method in c("bonferroni", "sidak", "maxt")) {
      one <- jackknife_ci(dat, times = 2, method = method, conf_type = type,
        n_sim = 100, seed = 9)
      mixed <- suppressWarnings(jackknife_ci(dat, times = c(2, 5, 6), method = method,
        conf_type = type, n_sim = 100, seed = 9))
      expect_equal(attr(mixed, "ci")$critical_value, attr(one, "ci")$critical_value)
      expect_equal(mixed[1, c("estimate", "lower", "upper")],
        one[1, c("estimate", "lower", "upper")], ignore_attr = TRUE)
    }
    one <- suppressWarnings(bootstrap_ci(dat, times = 2, conf_type = type, B = 100, seed = 9))
    mixed <- suppressWarnings(bootstrap_ci(dat, times = c(2, 5, 6), conf_type = type,
      B = 100, seed = 9))
    expect_equal(attr(mixed, "ci")$critical_value, attr(one, "ci")$critical_value)
    expect_equal(mixed[1, c("estimate", "lower", "upper")],
      one[1, c("estimate", "lower", "upper")], ignore_attr = TRUE)
  }
})

test_that("early survival-one intervals retain their original behavior", {
  dat <- data.frame(time = 1:5, status = rep(1, 5))
  for (type in c("plain", "log", "log-log")) {
    a <- jackknife_ci(dat, times = .5, method = "none", conf_type = type)
    b <- bootstrap_ci(dat, times = .5, conf_type = type, B = 20, seed = 1)
    expect_equal(unname(unlist(a[1, c("estimate", "lower", "upper")])), c(1, 1, 1))
    expect_equal(unname(unlist(b[1, c("estimate", "lower", "upper")])), c(1, 1, 1))
  }
})
