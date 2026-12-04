test_that("exponential calibration and latent observations are coherent", {
  set.seed(42)
  x <- sim_survival(1000, scale = 2, censoring = 0.3)
  meta <- attr(x, "simulation")
  expect_equal(meta$censor_rate, 0.3 / (2 * 0.7), tolerance = 1e-12)
  expect_equal(x$time, pmin(x$event_time, x$censor_time))
  expect_identical(x$status, as.integer(x$event_time <= x$censor_time))
  expect_equal(meta$realized_censoring, mean(x$status == 0))
  expect_s3_class(survival::Surv(x$time, x$status), "Surv")
  expect_s3_class(survival::survfit(survival::Surv(time, status) ~ 1, data = x), "survfit")
})

test_that("numerical calibration agrees with analytical shape-one results", {
  for (p in c(0.001, 0.1, 0.5, 0.9, 0.999)) {
    q <- exp(CIBsurv:::.weibull_log_censor_rate(1, p))
    expect_equal(q, p / (1 - p), tolerance = 1e-6)
  }
})

test_that("Weibull calibration agrees with an independent censor-time integral", {
  for (shape in c(0.5, 1, 2)) for (p in c(0.1, 0.5, 0.9)) {
    q <- exp(CIBsurv:::.weibull_log_censor_rate(shape, p))
    # Integrate over C / scale, rather than over transformed event times.
    actual <- stats::integrate(function(x) q * exp(-q * x - x^shape),
                               0, Inf, rel.tol = 1e-10)$value
    expect_equal(actual, p, tolerance = 1e-7)
  }
  for (shape in c(0.1, 10)) for (p in c(1e-6, 0.3, 1 - 1e-6)) {
    log_q <- CIBsurv:::.weibull_log_censor_rate(shape, p)
    # Integrate over log of a unit-exponential censoring variable.
    f <- function(z) exp(z - exp(z) - exp(pmin(700, shape * (z - log_q))))
    actual <- stats::integrate(f, -40, log(40), rel.tol = 1e-10,
                               abs.tol = 1e-12, subdivisions = 500L)$value
    expect_equal(actual, p, tolerance = 1e-8)
  }
})

test_that("empirical censoring and event survival agree with their targets", {
  n <- 20000
  for (shape in c(0.5, 1, 2)) {
    set.seed(100 + 10 * shape)
    x <- sim_survival(n, "weibull", scale = 2, shape = shape, censoring = 0.3)
    expect_lt(abs(mean(x$status == 0) - 0.3), 5 * sqrt(0.3 * 0.7 / n))
    true_survival <- exp(-1)
    expect_lt(abs(mean(x$event_time > 2) - true_survival),
              5 * sqrt(true_survival * (1 - true_survival) / n))
  }
  set.seed(123)
  x <- sim_survival(n, "exponential", scale = 2, censoring = 0.3)
  expect_lt(abs(mean(x$status == 0) - 0.3), 5 * sqrt(0.3 * 0.7 / n))
  expect_lt(abs(mean(x$event_time > 2) - exp(-1)),
            5 * sqrt(exp(-1) * (1 - exp(-1)) / n))
})

test_that("simulation is reproducible and supports no censoring", {
  set.seed(23); x <- sim_survival(100, "weibull", shape = 2, censoring = 0.4)
  set.seed(23); y <- sim_survival(100, "weibull", shape = 2, censoring = 0.4)
  expect_identical(x, y)
  for (dist in c("exponential", "weibull")) {
    x <- sim_survival(100, dist, censoring = 0)
    expect_true(all(x$status == 1L))
    expect_true(all(is.infinite(x$censor_time)))
    expect_equal(x$time, x$event_time)
    expect_equal(attr(x, "simulation")$censor_rate, 0)
  }
})

test_that("invalid and numerically unsupported inputs fail clearly", {
  expect_error(sim_survival(0), "n must")
  expect_error(sim_survival(1.5), "n must")
  expect_error(sim_survival(Inf), "n must")
  expect_error(sim_survival(1, "unknown"))
  expect_error(sim_survival(1, scale = 0), "scale")
  expect_error(sim_survival(1, scale = 1e-320), "scale")
  expect_error(sim_survival(1, shape = 2), "shape")
  expect_error(sim_survival(1, "weibull", shape = 0.01), "shape")
  expect_error(sim_survival(1, "weibull", shape = 11), "shape")
  expect_error(sim_survival(1, censoring = 1), "censoring")
  expect_error(sim_survival(1, censoring = NA), "censoring")
  expect_error(sim_survival(1, "weibull", censoring = 1e-8), "censoring")
  expect_error(sim_survival(1, scale = 1e-308, censoring = 0.999), "rate")
})
