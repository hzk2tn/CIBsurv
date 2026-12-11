test_that("difference bands correctly align survival curves", {
  
  b1 <- data.frame(time = c(1, 2, 4), estimate = c(0.8, 0.6, 0.6), 
                   lower = c(0.7, 0.5, 0.5), upper = c(0.9, 0.7, 0.7))
  
  b2 <- data.frame(time = c(1, 3, 4), estimate = c(0.7, 0.4, 0.4),
                   lower = c(0.6, 0.3, 0.3), upper = c(0.8, 0.5, 0.5))
  
  result <- .band_difference(b1, b2, method = "hall_wellner", transform = "linear",
                             conf_level = 0.95, component_level = 0.975)
  
  expect_equal(result$time, c(1, 2, 3, 4))
  expect_equal(result$estimate, c(0.1, -0.1, 0.2, 0.2))
  expect_equal(result$lower, c(-0.1, -0.3, 0, 0))
  expect_equal(result$upper, c(0.3, 0.1, 0.4, 0.4))
})

test_that("surv_diff_bands returns valid difference bounds", {
  
  fit1 <- survival::survfit(survival::Surv(time, status) ~ 1,
                            data = subset(survival::lung, sex == 1))
  
  fit2 <- survival::survfit(survival::Surv(time, status) ~ 1,
                            data = subset(survival::lung, sex == 2))
  
  for (m in c("hall_wellner", "equal_precision")) {
    
    result <- surv_diff_bands(fit1, fit2, method = m, conf_level = 0.95,
                              time_range = c(100, 500))
    
    expect_equal(range(result$time), c(100, 500))
    
    expect_true(all(is.finite(result$lower)))
    expect_true(all(is.finite(result$upper)))
    
    expect_true(all(result$lower >= -1))
    expect_true(all(result$upper <= 1))
    
    expect_true(all(result$lower <= result$estimate))
    expect_true(all(result$upper >= result$estimate))
    
    expect_named(result, c("time", "estimate", "lower", "upper",
                           "method", "conf_level", "transform",
                           "group", "component_conf_level", "adjustment"))
  }
})

test_that("difference bands use Bonferroni-adjusted confidence levels", {
  
  fit1 <- survival::survfit(survival::Surv(time, status) ~ 1,
                            data = subset(survival::lung, sex == 1))
  
  fit2 <- survival::survfit(survival::Surv(time, status) ~ 1,
                            data = subset(survival::lung, sex == 2))
  
  result <- surv_diff_bands(fit1, fit2, method = "equal_precision",
                            conf_level = 0.95, time_range = c(100, 500))
  
  expect_equal(unique(result$conf_level), 0.95)
  expect_equal(unique(result$component_conf_level), 0.975)
  expect_true(all(result$adjustment == "bonferroni"))
  
  b1 <- conf_bands(fit1, method = "equal_precision", conf_level = 0.975,
                   time_range = c(100, 500))
  
  b2 <- conf_bands(fit2, method = "equal_precision", conf_level = 0.975,
                   time_range = c(100, 500))
  
  i <- findInterval(result$time, b1$time)
  j <- findInterval(result$time, b2$time)
  
  expect_equal(result$lower,b1$lower[i] - b2$upper[j])
  expect_equal(result$upper, b1$upper[i] - b2$lower[j])
})

test_that("reversing groups reverses difference band signs", {
  
  fit1 <- survival::survfit(survival::Surv(time, status) ~ 1,
                            data = subset(survival::lung, sex == 1))
  
  fit2 <- survival::survfit(survival::Surv(time, status) ~ 1,
                            data = subset(survival::lung, sex == 2))
  
  b12 <- surv_diff_bands(fit1, fit2, method = "equal_precision",
                         time_range = c(100, 500))
  
  b21 <- surv_diff_bands(fit2, fit1, method = "equal_precision",
                         time_range = c(100, 500))
  
  expect_equal(b12$time, b21$time)
  expect_equal(b21$estimate, -b12$estimate)
  expect_equal(b21$lower, -b12$upper)
  expect_equal(b21$upper, -b12$lower)
})

test_that("identical fitted curves have zero estimated difference", {
  
  fit <- survival::survfit(survival::Surv(time, status) ~ 1, data = survival::lung)
  
  result <- surv_diff_bands(fit, fit, method = "equal_precision", time_range = c(100, 500))
  
  expect_true(all(result$estimate == 0))
  expect_true(all(result$lower <= 0))
  expect_true(all(result$upper >= 0))
  expect_equal(result$lower, -result$upper)
})

test_that("surv_diff_bands rejects invalid arguments", {
  
  fit <- survival::survfit(survival::Surv(time, status) ~ 1, data = survival::lung)
  
  expect_error(surv_diff_bands(fit, fit, conf_level = 95), "conf_level")
  expect_error(surv_diff_bands(fit, fit, method = "invalid"))
  expect_error(surv_diff_bands(fit, fit, transform = "invalid"))
  expect_error(surv_diff_bands("invalid fit", fit), "survfit")
  expect_error(surv_diff_bands(fit, "invalid fit"), "survfit")
  expect_error(surv_diff_bands(fit, fit, time_range = c(500, 100)), "increasing")
})