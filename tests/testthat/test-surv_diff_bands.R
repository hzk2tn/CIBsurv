test_that("difference band bounds are calculated correctly", {
  
  b1 <- data.frame(time = c(1, 2), estimate = c(0.8, 0.6), lower = c(0.7, 0.5),
                   upper = c(0.9, 0.7))
  
  b2 <- data.frame(time = c(1, 2), estimate = c(0.7, 0.4), lower = c(0.6, 0.3),
                   upper = c(0.8, 0.5))
  
  result <- .band_difference(b1, b2, method = "hall_wellner", transform = "linear",
                             conf_level = 0.95, component_level = 0.975)
  
  expect_equal(result$estimate, c(0.1, 0.2))
  expect_equal(result$lower, c(-0.1, 0))
  expect_equal(result$upper, c(0.3, 0.4))
})
