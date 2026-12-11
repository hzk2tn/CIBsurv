test_that("transformations reproduce example EP bands", {
  
  s <- 0.7363799
  se <- 0.05351609
  critical_value <- 2.5272
  w <- critical_value * se
  
  linear <- .band_transform(s, w, "linear")
  log_log <- .band_transform(s, w, "log_log")
  arcsine <- .band_transform(s, w, "arcsine")
  
  expect_equal(round(c(linear$lower, linear$upper), 3), c(0.601, 0.872))
  expect_equal(round(c(log_log$lower, log_log$upper), 3), c(0.573, 0.845))
  expect_equal(round(c(arcsine$lower, arcsine$upper), 3), c(0.592, 0.858))
})

test_that("transformations reproduce additional EP band results", {
  
  s <- 0.7837376
  se <- 0.04947939
  w <- 2.5272 * se
  
  linear <- .band_transform(s, w, "linear")
  log_log <- .band_transform(s, w, "log_log")
  arcsine <- .band_transform(s, w, "arcsine")
  
  expect_equal(round(c(linear$lower, linear$upper), 3), c(0.659, 0.909))
  expect_equal(round(c(log_log$lower, log_log$upper), 3), c(0.626, 0.881))
  expect_equal(round(c(arcsine$lower, arcsine$upper), 3), c(0.648, 0.894))
})

test_that("band transformations support vectorized inputs", {
  
  s <- c(0.2, 0.5, 0.8)
  w <- c(0.1, 0.15, 0.05)
  
  for (tr in c("linear", "log_log", "arcsine")) {
  
    result <- .band_transform(s, w, tr)
    expect_equal(nrow(result), length(s))
    expect_named(result, c("lower", "upper"))
    
    for (i in seq_along(s)) {
      
      individual <- .band_transform(s[i], w[i], tr)
      expect_equal(result$lower[i], individual$lower)
      expect_equal(result$upper[i], individual$upper)
    }
  }
})

test_that("transformed band bounds are valid probabilities", {
  
  s <- c(0.01, 0.3, 0.7, 0.99)
  w <- rep(0.3, length(s))
  
  for (tr in c("linear", "log_log", "arcsine")) {
    
    result <- .band_transform(s, w, tr)
    expect_true(all(result$lower >= 0))
    expect_true(all(result$upper <= 1))
    expect_true(all(result$lower <= s))
    expect_true(all(result$upper >= s))
  }
})

test_that("valid confidence levels are accepted", {
  
  expect_null(.band_check_level(0.95))
  expect_null(.band_check_level(0.90))
  expect_null(.band_check_level(0.975))
})

test_that("invalid confidence levels are rejected", {
  
  expect_error(.band_check_level(95), "conf_level")
  expect_error(.band_check_level(-0.1), "conf_level")
  expect_error(.band_check_level(0), "conf_level")
  expect_error(.band_check_level(1), "conf_level")
  expect_error(.band_check_level(NA), "conf_level")
  expect_error(.band_check_level(Inf), "conf_level")
  expect_error(.band_check_level("0.95"), "conf_level")
  expect_error(.band_check_level(c(0.90, 0.95)), "conf_level")
})

test_that("band_curve extracts the correct survival quantities", {
  
  fit <- survival::survfit(survival::Surv(time, status) ~ 1,
                           data = survival::lung)
  
  curve <- .band_curve(fit)
  expect_equal(curve$time, fit$time)
  expect_equal(curve$estimate, fit$surv)
  expect_equal(curve$n, fit$n)
  expect_length(curve$sigma, length(fit$time))
})

test_that("Greenwood standard errors agree with survival", {
  
  fit <- survival::survfit(survival::Surv(time, status) ~ 1,
                           data = survival::lung)
  
  curve <- .band_curve(fit)
  sf <- summary(fit, censored = TRUE)
  valid <- curve$estimate > 0 & is.finite(curve$sigma) & is.finite(sf$std.err)
  expect_equal(curve$time, sf$time)
  expect_equal(curve$estimate[valid] * curve$sigma[valid],
               sf$std.err[valid], tolerance = 1e-8)
})

test_that("Greenwood variance agrees with hand calculations", {
  
  dat <- data.frame(time = c(1, 2, 3, 4), status = c(1, 0, 1, 0))
  fit <- survival::survfit(survival::Surv(time, status) ~ 1, data = dat)
  curve <- .band_curve(fit)
  expected_variance <- c(1 / 12, 1 / 12, 1 / 12 + 1 / 2, 1 / 12 + 1 / 2)
  
  expect_equal(curve$sigma^2, expected_variance)
  expect_equal(curve$estimate, c(0.75, 0.75, 0.375, 0.375))
})

test_that("unsupported survival inputs are rejected", {
  
  expect_error(.band_curve("not a survival fit"), "survfit")
  
  fit_multiple <- survival::survfit(survival::Surv(time, status) ~ sex,
                                    data = survival::lung)
  
  expect_error(.band_curve(fit_multiple), "single survival curve")
  
  fit_na <- survival::survfit(survival::Surv(time, status) ~ 1,
                              data = survival::lung, stype = 2, ctype = 1)
  
  expect_error(.band_curve(fit_na), "Kaplan-Meier")
  
  dat <- data.frame(time = c(1, 2, 3), status = c(0, 0, 0))
  
  fit_no_events <- survival::survfit(survival::Surv(time, status) ~ 1,
                                     data = dat)
  
  expect_error(.band_curve(fit_no_events), "observed event")
})

test_that("band_grid includes requested endpoints", {
  
  curve <- list(time = c(5, 8, 12, 16, 22))
  expect_equal(.band_grid(curve, c(10, 20)), c(10, 12, 16, 20))
  expect_equal(.band_grid(curve, c(8, 16)), c(8, 12, 16))
  expect_equal(.band_grid(curve, c(13, 15)), c(13, 15))
})

test_that("band_range selects the correct default interval", {
  
  curve <- list(time = c(1, 2, 3, 4, 5),
                estimate = c(1, 0.9, 0.7, 0.5, 0),
                sigma = c(0, 0.1, 0.2, 0.3, Inf),
                n = 10)
  
  expect_equal(.band_range(list(curve)), c(2, 4))
  expect_equal(.band_range(list(curve), c(2.5, 3.5)), c(2.5, 3.5))
})

test_that("band_range rejects invalid time intervals", {
  
  curve <- list(time = c(1, 2, 3, 4, 5), estimate = c(1, 0.9, 0.7, 0.5, 0),
                sigma = c(0, 0.1, 0.2, 0.3, Inf), n = 10)
  
  expect_error(.band_range(list(curve), c(4, 2)), "increasing")
  expect_error(.band_range(list(curve), c(-1, 4)), "nonnegative")
  expect_error(.band_range(list(curve), c(2, 6)), "beyond observed follow-up")
  expect_error(.band_range(list(curve), c(2, 3, 4)), "two finite numeric endpoints")
  expect_error(.band_range(list(curve), c(1, 4)), "nondegenerate")
  expect_error(.band_range(list(curve), c(2, 5)), "nondegenerate")
  expect_error(.band_range(list(curve), c(0.5, 4)), "before the first recorded time")
})

test_that("band_range finds the common supported interval", {
  
  curve1 <- list(time = c(1, 2, 3, 4, 5), estimate = c(1, 0.9, 0.7, 0.5, 0),
                 sigma = c(0, 0.1, 0.2, 0.3, Inf), n = 10)
  
  curve2 <- list(time = c(2, 3, 4, 5, 6), estimate = c(1, 0.8, 0.6, 0.4, 0),
                 sigma = c(0, 0.1, 0.2, 0.3, Inf), n = 10)
  
  expect_equal(.band_range(list(curve1, curve2)), c(3, 4))
})

test_that("band_compute correctly constructs and transforms bands", {
  
  curve <- list(time = c(1, 2, 3, 4), estimate = c(0.9, 0.8, 0.6, 0.5),
                sigma = c(0.1, 0.2, 0.3, 0.4), n = 10)
  
  mock_width <- function(s, sigma, n, conf_level) {
    rep(0.1, length(s))
  }
  
  result <- .band_compute(curve = curve, method = "equal_precision",
                          transform = "linear", conf_level = 0.95,
                          time_range = c(1.5, 3.5), width_fun = mock_width)
  
  expect_equal(result$time, c(1.5, 2, 3, 3.5))
  expect_equal(result$estimate, c(0.9, 0.8, 0.6, 0.6))
  expect_equal(result$lower, c(0.8, 0.7, 0.5, 0.5))
  expect_equal(result$upper, c(1.0, 0.9, 0.7, 0.7))
  expect_true(all(result$method == "equal_precision"))
  expect_true(all(result$conf_level == 0.95))
  expect_true(all(result$transform == "linear"))
  expect_named(result, c("time", "estimate", "lower", "upper",
                         "method", "conf_level", "transform"))
})

test_that("band_compute rejects invalid half-widths", {
  
  curve <- list(time = c(1, 2, 3, 4), estimate = c(0.9, 0.8, 0.6, 0.5),
                sigma = c(0.1, 0.2, 0.3, 0.4), n = 10)
  
  negative_width <- function(s, sigma, n, conf_level) {
    rep(-0.1, length(s))
  }
  
  missing_width <- function(s, sigma, n, conf_level) {
    rep(NA_real_, length(s))
  }
  
  wrong_length <- function(s, sigma, n, conf_level) {
    0.1
  }
  
  nonnumeric_width <- function(s, sigma, n, conf_level) {
    rep("invalid", length(s))
  }
  
  for (fun in list(negative_width, missing_width, wrong_length, nonnumeric_width)) {
    
    expect_error(.band_compute(curve = curve, method = "equal_precision",
                               transform = "linear", conf_level = 0.95,
                               time_range = c(1, 4), width_fun = fun),
                 "invalid half-widths"
    )
  }
})

test_that("conf_bands rejects invalid arguments", {
  
  fit <- survival::survfit(survival::Surv(time, status) ~ 1,
                           data = survival::lung)
  
  expect_error(conf_bands(fit, method = "invalid"))
  expect_error(conf_bands(fit, transform = "invalid"))
  expect_error(conf_bands(fit, conf_level = 95), "conf_level")
  expect_error(conf_bands("invalid fit"), "survfit")
  expect_error(conf_bands(fit, time_range = c(500, 100)), "increasing")
})

test_that("conf_bands integrates with HW and EP methods", {
  
  fit <- survival::survfit(survival::Surv(time, status) ~ 1,
                           data = survival::lung)
  
  for (m in c("hall_wellner", "equal_precision")) {
    
    for (tr in c("linear", "log_log", "arcsine")) {
      
      result <- conf_bands(fit, method = m, transform = tr, conf_level = 0.95,
                           time_range = c(100, 500))
      
      expect_equal(range(result$time), c(100, 500))
      
      expect_true(all(is.finite(result$lower)))
      expect_true(all(is.finite(result$upper)))
      
      expect_true(all(result$lower >= 0))
      expect_true(all(result$upper <= 1))
      
      expect_true(all(result$lower <= result$estimate))
      expect_true(all(result$upper >= result$estimate))
      
      expect_true(all(result$method == m))
      expect_true(all(result$transform == tr))
    }
  }
})

test_that("higher confidence levels produce wider bands", {
  
  fit <- survival::survfit(survival::Surv(time, status) ~ 1,
                           data = survival::lung)
  
  for (m in c("hall_wellner", "equal_precision")) {
    
    b95 <- conf_bands(fit, method = m, conf_level = 0.95, time_range = c(100, 500))
    b975 <- conf_bands(fit, method = m, conf_level = 0.975, time_range = c(100, 500))
    
    expect_equal(b95$time, b975$time)
    expect_true(all(b975$lower <= b95$lower))
    expect_true(all(b975$upper >= b95$upper))
  }
})