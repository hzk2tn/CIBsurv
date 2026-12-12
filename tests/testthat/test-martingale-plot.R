test_that("martingale_plot returns one residual per observation", {
  pdf(NULL)
  on.exit(dev.off())
  d <- na.omit(survival::lung[, c("time", "status", "age")])
  fit0 <- survival::coxph(survival::Surv(time, status) ~ 1, data = d)
  out <- martingale_plot(fit0, d$age)
  expect_s3_class(out, "data.frame")
  expect_named(out, c("x", "martingale"))
  expect_equal(nrow(out), nrow(d))
})

test_that("martingale_plot works with smooth = FALSE", {
  pdf(NULL)
  on.exit(dev.off())
  d <- na.omit(survival::lung[, c("time", "status", "age")])
  fit0 <- survival::coxph(survival::Surv(time, status) ~ 1, data = d)
  expect_no_error(martingale_plot(fit0, d$age, smooth = FALSE))
})

test_that("martingale_plot errors when x has the wrong length", {
  d <- na.omit(survival::lung[, c("time", "status", "age")])
  fit0 <- survival::coxph(survival::Surv(time, status) ~ 1, data = d)
  expect_error(martingale_plot(fit0, d$age[-1]), "same length")
})

test_that("martingale_plot rejects input that is not a coxph fit", {
  expect_error(martingale_plot(lm(mpg ~ wt, data = mtcars), mtcars$wt), "coxph")
})
