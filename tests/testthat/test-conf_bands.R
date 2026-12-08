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