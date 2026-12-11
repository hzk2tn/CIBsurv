test_that("deviance_plot returns one residual per observation", {
  pdf(NULL)
  on.exit(dev.off())
  fit <- survival::coxph(survival::Surv(time, status) ~ age + sex,
                         data = survival::lung)
  out <- deviance_plot(fit)
  expect_s3_class(out, "data.frame")
  expect_named(out, c("x", "deviance"))
  expect_equal(nrow(out), fit$n)
})

test_that("deviance_plot works with against = 'index'", {
  pdf(NULL)
  on.exit(dev.off())
  fit <- survival::coxph(survival::Surv(time, status) ~ age + sex,
                         data = survival::lung)
  out <- deviance_plot(fit, against = "index")
  expect_equal(out$x, seq_len(fit$n))
})

test_that("deviance_plot works with smooth = FALSE", {
  pdf(NULL)
  on.exit(dev.off())
  fit <- survival::coxph(survival::Surv(time, status) ~ age + sex,
                         data = survival::lung)
  expect_no_error(deviance_plot(fit, smooth = FALSE))
})

test_that("deviance_plot rejects input that is not a coxph fit", {
  expect_error(deviance_plot(lm(mpg ~ wt, data = mtcars)), "coxph")
})
