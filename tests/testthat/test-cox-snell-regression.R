cox_fixture <- function() {
  data.frame(time = c(1, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6),
    status = c(1, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1),
    x = c(-1, 0, 1, -1, 1, 0, -1, 1, 0, -1, 1, 0),
    group = rep(c("a", "b"), 6), row.names = paste0("id", 1:12))
}

independent_nelson_aalen <- function(residuals, status, times) {
  # This fixture has mathematical ties that can differ in the last few bits.
  # Coalesce those near ties as survfit's default timefix does.
  residuals <- round(residuals, 12)
  times <- round(times, 12)
  events <- sort(unique(residuals[status == 1]))
  increments <- vapply(events, function(t) {
    sum(residuals == t & status == 1) / sum(residuals >= t)
  }, numeric(1))
  cumulative <- cumsum(increments)
  vapply(times, function(t) {
    n <- sum(events <= t)
    if (n == 0) 0 else cumulative[n]
  }, numeric(1))
}

test_that("residuals and Nelson-Aalen hazard match independent calculations", {
  dat <- cox_fixture()
  for (ties in c("breslow", "efron", "exact")) {
    fit <- survival::coxph(survival::Surv(time, status) ~ x, data = dat, ties = ties)
    ans <- cox_snell(fit, plot = FALSE)
    expect_equal(ans$residuals, predict(fit, type = "expected"), tolerance = 1e-12)
    expected <- independent_nelson_aalen(ans$residuals, dat$status, ans$plot_data$residual)
    expect_equal(ans$plot_data$cumulative_hazard, expected, tolerance = 1e-12)
    expect_true(all(is.finite(ans$residuals) & ans$residuals >= 0))
  }
  fit <- survival::coxph(survival::Surv(time, status) ~ 1, data = dat, ties = "breslow")
  ans <- cox_snell(fit, plot = FALSE)
  expect_equal(ans$plot_data$cumulative_hazard,
    independent_nelson_aalen(ans$residuals, dat$status, ans$plot_data$residual), tolerance = 1e-12)
})

test_that("missing observations are removed consistently and identifiers retained", {
  dat <- cox_fixture(); dat$x[c(2, 8)] <- NA_real_
  for (action in c("na.omit", "na.exclude")) {
    fit <- survival::coxph(survival::Surv(time, status) ~ x, data = dat,
                           na.action = get(action, mode = "function"))
    ans <- cox_snell(fit, plot = FALSE)
    expected <- predict(fit, type = "expected")
    expected <- expected[!is.na(expected)]
    expect_identical(names(ans$residuals), rownames(stats::model.frame(fit)))
    expect_equal(ans$residuals, expected, tolerance = 1e-12)
  }
})

test_that("stratified and unit-weighted models retain correct residuals", {
  dat <- cox_fixture()
  fit <- survival::coxph(survival::Surv(time, status) ~ x + strata(group), data = dat)
  ans <- cox_snell(fit, plot = FALSE)
  expect_equal(ans$residuals, predict(fit, type = "expected"), tolerance = 1e-12)
  expect_equal(ans$plot_data$cumulative_hazard,
    independent_nelson_aalen(ans$residuals, dat$status, ans$plot_data$residual), tolerance = 1e-12)
  dat$w <- 1
  unit <- survival::coxph(survival::Surv(time, status) ~ x, data = dat, weights = w)
  expect_equal(cox_snell(unit, plot = FALSE)$residuals,
               predict(unit, type = "expected"), tolerance = 1e-12)
  dat$w[1] <- 2
  weighted <- survival::coxph(survival::Surv(time, status) ~ x, data = dat, weights = w)
  expect_error(cox_snell(weighted, plot = FALSE), "unweighted.*unit")
})

test_that("unsupported models are rejected", {
  dat <- cox_fixture()
  no_events <- survival::coxph(survival::Surv(time, rep(0, length(time))) ~ x, data = dat)
  expect_error(cox_snell(no_events, plot = FALSE), "at least one observed event")
  counting <- survival::coxph(survival::Surv(rep(0, length(time)), time, status) ~ x, data = dat)
  expect_error(cox_snell(counting, plot = FALSE), "right-censored")
  expect_error(cox_snell(1, plot = FALSE), "coxph object")
})

test_that("plot uses the returned data and can be suppressed", {
  dat <- cox_fixture()
  fit <- survival::coxph(survival::Surv(time, status) ~ x, data = dat)
  path <- tempfile(fileext = ".pdf")
  grDevices::pdf(path)
  on.exit(grDevices::dev.off(), add = TRUE)
  plotted <- cox_snell(fit, plot = TRUE)
  quiet <- cox_snell(fit, plot = FALSE)
  expect_equal(plotted$plot_data, quiet$plot_data)
  expect_equal(plotted$plot_data$residual, plotted$cumulative_hazard$time)
  expect_equal(plotted$plot_data$cumulative_hazard, plotted$cumulative_hazard$cumhaz)
  expect_s3_class(plotted, "cox_snell")
})
