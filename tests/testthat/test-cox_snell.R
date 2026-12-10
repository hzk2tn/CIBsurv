test_that("cox_snell calculates residuals and returns plot data", {
  
  lung_data <- survival::lung
  
  lung_data$status <- as.integer(lung_data$status == 2)
  
  fit <- survival::coxph(
    survival::Surv(time, status) ~ age + sex,
    data = lung_data
  )
  
  result <- cox_snell(fit, plot = FALSE)
  
  expect_s3_class(result, "cox_snell")
  expect_length(result$residuals, nrow(lung_data))
  expect_true(is.data.frame(result$plot_data))
  expect_true(all(c("residual", "cumulative_hazard") %in%
                    names(result$plot_data)))
  expect_true(all(is.finite(result$residuals)))
})