scenario <- list(n = 30, distribution = "exponential", scale = 2, censoring = 0.2)
truth <- function(t) exp(-t / 2)

test_that("perfect and zero coverage are correctly summarized", {
  perfect <- function(observed, times, settings) list(lower = rep(0, length(times)), upper = rep(1, length(times)))
  zero <- function(observed, times, settings) list(lower = rep(0, length(times)), upper = rep(0, length(times)))
  a <- evaluate_coverage(scenario, perfect, truth, c(1, 2), repetitions = 4, seed = 1)
  b <- evaluate_coverage(scenario, zero, truth, c(1, 2), repetitions = 4, seed = 1)
  expect_equal(a$summary$conditional, c(1, 1, 1))
  expect_equal(b$summary$conditional, c(0, 0, 0))
  expect_equal(a$summary$mean_width[1:2], c(1, 1))
  expect_equal(a$failures$count, 0)
})

test_that("pointwise and finite joint coverage differ", {
  count <- 0L
  infer <- function(observed, times, settings) {
    count <<- count + 1L
    if (count %% 2 == 0) list(lower = c(0, 0), upper = c(1, 0)) else
      list(lower = c(0, 0), upper = c(0, 1))
  }
  x <- evaluate_coverage(scenario, infer, truth, c(1, 2), repetitions = 4, seed = 2)
  expect_equal(x$summary$conditional, c(0.5, 0.5, 0))
  expect_equal(x$summary$conditional_mcse[1], 0.25)
  z <- qnorm(.975); expected <- (0.5 - z * sqrt(.25 / 4 + z^2 / 64)) / (1 + z^2 / 4) + z^2 / (8 * (1 + z^2 / 4))
  expect_equal(x$summary$conditional_lower[1], expected)
})

test_that("continuous bands use segment endpoints and one-sided limits", {
  make <- function(breaks, lower, upper) {
    force(breaks); force(lower); force(upper)
    function(observed, times, settings) list(lower = rep(0, length(times)), upper = rep(1, length(times)),
      band = list(breaks = breaks, lower = lower, upper = upper))
  }
  # At the two evaluation times these bounds cover, but the upper bound fails at 0.
  a <- evaluate_coverage(scenario, make(0, 0, .8), truth, c(1, 2), 1, band_domain = c(0, 2))
  expect_true(a$replications$joint[1]); expect_false(a$replications$band[1])
  # Before 1 the lower bound fails near 1, even though it covers at the left.
  b <- evaluate_coverage(scenario, make(c(0, 1), c(.8, 0), c(1, 1)), truth, c(0, 2), 1, band_domain = c(0, 2))
  expect_false(b$replications$band[1])
  # A separate singleton at the right endpoint can fail even when the left limit passes.
  c <- evaluate_coverage(scenario, make(c(0, 2), c(0, 0), c(1, 0)), truth, c(0, 2), 1, band_domain = c(0, 2))
  expect_false(c$replications$band[1])
  between <- evaluate_coverage(scenario, make(c(0, 1, 1.5), c(0, 0, 0), c(1, .1, 1)),
                               truth, c(0, 2), 1, band_domain = c(0, 2))
  expect_true(between$replications$joint[1]); expect_false(between$replications$band[1])
  d <- evaluate_coverage(scenario, make(c(0, 1, 2), c(0, .1, 0), c(1, .9, 1)), truth, c(0, 2), 1, band_domain = c(0, 2))
  expect_true(d$replications$band[1]); expect_equal(d$replications$band_width[1], .9)
})

test_that("failures and unsupported results remain visible", {
  count <- 0L
  f <- function(observed, times, settings) {
    count <<- count + 1L
    if (count == 1) stop("failure example")
    if (count == 2) return(list(lower = NA_real_, upper = 1))
    list(lower = 0, upper = 1)
  }
  x <- evaluate_coverage(scenario, f, truth, 1, repetitions = 4, seed = 3)
  expect_equal(x$failures$count, 2)
  expect_equal(x$failures$rate, .5)
  expect_equal(x$failures$mcse, .25)
  expect_match(x$replications$message[1], "inference error")
  expect_match(x$replications$message[2], "unsupported result")
  expect_equal(x$summary$conditional[1], 1)
  expect_equal(x$summary$operational[1], .5)
  expect_equal(x$summary$possible_upper[1], 1)
  expect_equal(x$summary$possible_upper_mcse[1], 0)
  invalid_band <- function(observed, times, settings) list(lower = 0, upper = 1,
    band = list(breaks = c(0, 2, 1), lower = c(0, 0, 0), upper = c(1, 1, 1)))
  y <- evaluate_coverage(scenario, invalid_band, truth, 1, 2, band_domain = c(0, 2))
  expect_equal(y$failures$count, 2)
  expect_true(is.na(y$summary$conditional[1]))
  expect_equal(y$summary$possible_upper[1], 1)
  missing_band <- function(observed, times, settings) list(lower = 0, upper = 1)
  z <- evaluate_coverage(scenario, missing_band, truth, 1, 1, band_domain = c(0, 2))
  expect_match(z$replications$message[1], "unsupported result")
})

test_that("width Monte Carlo uncertainty uses successful replication widths", {
  count <- 0L
  f <- function(observed, times, settings) {
    count <<- count + 1L
    list(lower = 0, upper = if (count %% 2L) 1 else .8)
  }
  x <- evaluate_coverage(scenario, f, truth, 1, repetitions = 4, seed = 5)
  expect_equal(x$summary$mean_width[1], .9)
  se <- sd(c(1, .8, 1, .8)) / 2
  expect_equal(x$summary$width_mcse[1], se)
  expect_equal(x$summary$width_lower[1], .9 - qt(.975, 3) * se)
})

test_that("callback receives only observed data and specified settings", {
  f <- function(observed, times, settings) {
    stopifnot(identical(names(observed), c("time", "status")),
              is.null(attr(observed, "simulation")), identical(settings, list(option = TRUE)))
    list(lower = rep(0, length(times)), upper = rep(1, length(times)))
  }
  x <- evaluate_coverage(scenario, f, truth, c(1, 2), 3, settings = list(option = TRUE), seed = 42)
  expect_equal(x$failures$count, 0)
  y <- evaluate_coverage(scenario, f, truth, c(1, 2), 3, settings = list(option = TRUE), seed = 42)
  expect_identical(x$replications$pointwise, y$replications$pointwise)
  expect_equal(x$summary, y$summary)
})

test_that("bad configuration and invalid truth are rejected", {
  f <- function(observed, times, settings) list(lower = 0, upper = 1)
  expect_error(evaluate_coverage(scenario, f, truth, c(2, 1)), "times")
  expect_error(evaluate_coverage(scenario, f, truth, 1, repetitions = 0), "repetitions")
  expect_error(evaluate_coverage(scenario, f, truth, 1, band_domain = c(2, 2)), "band_domain")
  expect_error(evaluate_coverage(scenario, f, function(t) rep(2, length(t)), 1), "truth")
  expect_error(evaluate_coverage(scenario, f, function(t) t / 10, c(1, 2)), "truth")
  expect_error(evaluate_coverage(list(n = 10, extra = 1), f, truth, 1), "scenario")
})

test_that("a survival::survfit adapter works end to end", {
  adapter <- function(observed, times, settings) {
    fit <- survival::survfit(survival::Surv(time, status) ~ 1, data = observed,
                             conf.type = "log-log")
    s <- summary(fit, times = times, extend = TRUE)
    list(lower = s$lower, upper = s$upper)
  }
  x <- evaluate_coverage(list(n = 150, scale = 2, censoring = .2), adapter,
                         truth, c(.5, 1, 1.5), repetitions = 30, seed = 2026)
  expect_equal(x$failures$count, 0)
  expect_equal(nrow(x$summary), 4)
  expect_true(all(x$summary$conditional >= 0 & x$summary$conditional <= 1))
  expect_true(all(x$summary$mean_width[1:3] > 0))
})
