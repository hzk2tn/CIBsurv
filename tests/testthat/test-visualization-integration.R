viz_null <- function(expr) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  force(expr)
}

test_that("band gaps and estimates use independent, disconnected geometry", {
  time <- 1:5; lower <- c(.1, .2, NA, .3, .4); upper <- c(.5, .6, NA, .7, .8)
  geometry <- .viz_band_geometry(time, lower, upper, TRUE)
  expect_length(geometry, 2)
  expect_equal(range(geometry[[1]]$polygon$x), c(1, 2))
  expect_equal(range(geometry[[2]]$polygon$x), c(4, 5))
  expect_equal(geometry[[1]]$upper$x, c(1, 2, 2))
  expect_equal(geometry[[1]]$upper$y, c(.5, .5, .6))
  estimates <- .viz_estimate_geometry(time, c(.3, .4, .5, NA, .6), TRUE)
  expect_length(estimates, 2)
  expect_equal(range(estimates[[1]]$x), c(1, 3))
  expect_equal(estimates[[2]]$x, 5)
  b <- data.frame(time = time, estimate = c(.3, .4, .5, .6, .7), lower = lower, upper = upper)
  viz_null({
    expect_warning(single <- plot_bands(b), "missing limits create gaps")
    expect_warning(compared <- plot_compare_bands(list(b)), "missing limits create gaps")
  })
  expect_equal(single$estimate, b$estimate)
  expect_equal(compared$estimate, b$estimate)
  expect_true(is.na(single$lower[3]) && is.na(compared$upper[3]))
})

test_that("graphics calls preserve gaps and draw estimates on their own ranges", {
  calls <- new.env(parent = emptyenv()); calls$polygons <- list(); calls$lines <- list()
  local_mocked_bindings(
    polygon = function(x, y, ...) { calls$polygons[[length(calls$polygons) + 1L]] <- list(x = x, y = y) },
    lines = function(x, y, ...) { calls$lines[[length(calls$lines) + 1L]] <- list(x = x, y = y, args = list(...)) },
    .package = "graphics"
  )
  b <- data.frame(time = 1:5, estimate = c(.8,.7,.6,.5,.4),
                  lower = c(.7,.6,NA,.4,.3), upper = c(.9,.8,NA,.6,.5))
  viz_null(suppressWarnings(plot_bands(b, legend = NULL)))
  expect_length(calls$polygons, 2)
  expect_equal(range(calls$polygons[[1]]$x), c(1,2))
  expect_equal(range(calls$polygons[[2]]$x), c(4,5))
  estimate_lines <- Filter(function(x) identical(x$args$lwd, 2), calls$lines)
  expect_length(estimate_lines, 1)
  expect_equal(range(estimate_lines[[1]]$x), c(1,5))

  calls$polygons <- list(); calls$lines <- list()
  viz_null(suppressWarnings(plot_compare_bands(list(b), legend = NULL)))
  expect_length(calls$polygons, 2)
  expect_equal(range(calls$polygons[[1]]$x), c(1,2))
  expect_equal(range(calls$polygons[[2]]$x), c(4,5))
  estimate_lines <- Filter(function(x) identical(x$args$lwd, 2), calls$lines)
  expect_length(estimate_lines, 1)
  expect_equal(range(estimate_lines[[1]]$x), c(1,5))

  calls$polygons <- list(); calls$lines <- list()
  short <- b[1:2, ]; long <- b; long$lower[3] <- .5; long$upper[3] <- .7
  viz_null(plot_compare_bands(list(short, long), legend = NULL))
  estimate_lines <- Filter(function(x) identical(x$args$lwd, 2), calls$lines)
  expect_length(estimate_lines, 2)
  expect_equal(range(estimate_lines[[1]]$x), c(1,2))
  expect_equal(range(estimate_lines[[2]]$x), c(1,5))
})

test_that("difference metadata and explicit overrides select the correct outcome", {
  b <- data.frame(time = 1:3, estimate = c(.4,.5,.6), lower = c(.3,.4,.5),
                  upper = c(.5,.6,.7), group = "fit1 - fit2")
  expect_identical(.viz_outcome(list(b), "auto", b$lower), "difference")
  b$group <- NULL; attr(b, "ci") <- list(groups = c("a", "b"))
  expect_identical(.viz_outcome(list(b), "auto", b$lower), "difference")
  attr(b, "ci") <- NULL
  expect_identical(.viz_outcome(list(b), "difference", b$lower), "difference")
  expect_identical(.viz_outcome(list(b), "survival", b$lower), "survival")
  viz_null({
    expect_no_error(plot_bands(b, outcome = "difference"))
    expect_no_error(plot_compare_bands(list(b), outcome = "difference"))
    expect_error(plot_bands(b, outcome = "other"), "arg")
  })
})

test_that("comparison estimates stay on their own grids and preserve gaps", {
  first <- data.frame(time = c(1,2,3), estimate = c(.8,.7,.6), lower = c(.7,.6,.5), upper = c(.9,.8,.7))
  second <- data.frame(time = c(1,2,3,4,5), estimate = c(.8,.7,.6,.5,.4), lower = c(.7,.6,.5,.4,.3), upper = c(.9,.8,.7,.6,.5))
  expect_true(.pcb_common_estimate(list(first, second)))
  expect_false(.pcb_same_grid(list(first, second)))
  expect_equal(range(.viz_estimate_geometry(second$time, second$estimate, TRUE)[[1]]$x), c(1,5))
  second$estimate[4] <- NA
  paths <- .viz_estimate_geometry(second$time, second$estimate, TRUE)
  expect_length(paths, 2)
  expect_equal(range(paths[[1]]$x), c(1,3))
  expect_equal(paths[[2]]$x, 5)
  viz_null(res <- plot_compare_bands(list(first, second)))
  expect_true(is.na(res$estimate[7]))
  expect_equal(max(res$time[res$band == "Band 2"]), 5)
})

test_that("infinite limits and estimates are rejected", {
  b <- data.frame(time = 1:3, estimate = c(.8,.7,.6), lower = c(.7,.6,.5), upper = c(.9,.8,.7))
  for (field in c("lower", "upper", "estimate")) for (value in c(Inf, -Inf)) {
    x <- b; x[[field]][2] <- value
    viz_null({
      expect_error(plot_bands(x), "infinite limits or estimates")
      expect_error(plot_compare_bands(list(x)), "infinite limits or estimates")
    })
  }
})

test_that("all package interval and band outputs can be displayed", {
  skip_if_not_installed("survival")
  set.seed(583); one <- sim_survival(90, scale = 1, censoring = .2)
  two <- sim_survival(90, scale = 1.5, censoring = .2)
  f1 <- survival::survfit(survival::Surv(time,status) ~ 1, one)
  f2 <- survival::survfit(survival::Surv(time,status) ~ 1, two)
  tt <- c(.25,.5,.75)
  combined <- data.frame(time = c(one$time,two$time), status = c(one$status,two$status), group = rep(c("a","b"), each = 90))
  objects <- list(pointwise = surv_ci(one, times = tt),
    simultaneous = simultaneous_ci(one, times = tt),
    jackknife = jackknife_ci(one, times = tt, n_sim = 100, seed = 3),
    bootstrap = bootstrap_ci(one, times = tt, B = 100, seed = 3),
    difference_ci = surv_diff_ci(combined, times = tt),
    continuous = conf_bands(f1, method = "equal_precision", time_range = range(tt)),
    bootstrap_band = bootstrap_bands(one, times = tt, B = 100, seed = 3),
    difference_band = surv_diff_bands(f1, f2, method = "equal_precision", time_range = range(tt)))
  expect_true(.viz_is_difference(objects$difference_ci))
  expect_true(.viz_is_difference(objects$difference_band))
  for (object in objects) viz_null(expect_no_error(suppressWarnings(plot_bands(object))))
  viz_null({
    expect_no_error(suppressWarnings(plot_compare_bands(objects[c("pointwise","simultaneous","jackknife","bootstrap","continuous","bootstrap_band")])))
    expect_no_error(suppressWarnings(plot_compare_bands(objects[c("difference_ci","difference_band")])))
  })
})
