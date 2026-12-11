# Plot to a null device so tests leave no files behind.
with_null_device <- function(expr) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  force(expr)
}

band_df <- function(time = c(0, 1, 2, 3), estimate = c(1, 0.8, 0.6, 0.4),
                    half_width = 0.1, method = NULL) {
  out <- data.frame(time = time, estimate = estimate,
                    lower = pmax(0, estimate - half_width),
                    upper = pmin(1, estimate + half_width))
  if (!is.null(method)) out$method <- method
  out
}

test_that("plot_compare_bands returns the plotted data invisibly", {
  bands <- list(Narrow = band_df(half_width = 0.05), Wide = band_df(half_width = 0.2))
  with_null_device({
    expect_invisible(plot_compare_bands(bands))
    res <- plot_compare_bands(bands)
  })
  expect_s3_class(res, "data.frame")
  expect_identical(names(res), c("band", "time", "estimate", "lower", "upper", "width"))
  expect_identical(levels(res$band), c("Narrow", "Wide"))
  expect_equal(nrow(res), 8L)
  expect_equal(res$width, res$upper - res$lower)
  mean_width <- tapply(res$width, res$band, mean)
  expect_true(mean_width[["Narrow"]] < mean_width[["Wide"]])
})

test_that("labels come from names, method columns, ci attributes, or defaults", {
  a <- band_df(method = "hall_wellner")
  b <- band_df()
  attr(b, "ci") <- list(method = "bootstrap")
  c <- band_df()
  with_null_device(res <- plot_compare_bands(list(a, b, c)))
  expect_identical(levels(res$band), c("hall_wellner", "bootstrap", "Band 3"))

  with_null_device(res <- plot_compare_bands(list(First = a, b)))
  expect_identical(levels(res$band), c("First", "bootstrap"))

  with_null_device(res <- plot_compare_bands(list(a, b), labels = c("HW", "Boot")))
  expect_identical(levels(res$band), c("HW", "Boot"))

  with_null_device(res <- plot_compare_bands(list(c, c)))
  expect_identical(levels(res$band), c("Band 1", "Band 2"))

  with_null_device(res <- plot_compare_bands(list(a, a)))
  expect_identical(levels(res$band), c("hall_wellner", "hall_wellner 1"))
})

test_that("a stacked data frame is split by its method column", {
  stacked <- rbind(band_df(half_width = 0.1, method = "equal_precision"),
                   band_df(half_width = 0.2, method = "hall_wellner"))
  with_null_device(res <- plot_compare_bands(stacked))
  expect_identical(levels(res$band), c("equal_precision", "hall_wellner"))
  expect_equal(as.vector(table(res$band)), c(4L, 4L))

  single <- band_df(method = "hall_wellner")
  with_null_device(res <- plot_compare_bands(single))
  expect_identical(levels(res$band), "hall_wellner")
})

test_that("results from the package's interval functions can be compared", {
  dat <- data.frame(time = c(1, 2, 2, 3, 4, 5, 6, 7, 8, 9),
                    status = c(1, 1, 0, 1, 0, 1, 1, 0, 1, 0))
  times <- c(1.5, 2.5, 3.5, 5.5)
  bands <- list(pointwise = surv_ci(dat, times = times),
                bonferroni = simultaneous_ci(dat, times = times))
  with_null_device(res <- plot_compare_bands(bands))
  expect_equal(res$lower[res$band == "pointwise"], bands$pointwise$lower)
  expect_equal(res$upper[res$band == "bonferroni"], bands$bonferroni$upper)
  # Bonferroni intervals are at least as wide as pointwise intervals.
  expect_true(all(res$width[res$band == "bonferroni"] >=
                    res$width[res$band == "pointwise"] - 1e-12))
})

test_that("a survfit reference curve is accepted", {
  skip_if_not_installed("survival")
  dat <- data.frame(time = c(1, 2, 2, 3, 4, 5), status = c(1, 1, 0, 1, 0, 1))
  fit <- survival::survfit(survival::Surv(time, status) ~ 1, data = dat)
  with_null_device(expect_no_error(
    plot_compare_bands(list(A = band_df(), B = band_df(half_width = 0.2)), fit = fit)
  ))

  two <- survival::survfit(survival::Surv(time, status) ~ factor(time > 2), data = dat)
  with_null_device(expect_error(plot_compare_bands(band_df(), fit = two),
                                "single survival curve"))
  with_null_device(expect_error(plot_compare_bands(band_df(), fit = dat),
                                "survfit object"))
})

test_that("rows are sorted and missing limits are retained as gaps", {
  b <- band_df()
  b <- b[c(3, 1, 4, 2), ]
  b$lower[2] <- NA
  with_null_device(
    expect_warning(res <- plot_compare_bands(list(b)), "1 row with missing limits create gaps")
  )
  expect_equal(res$time, c(0, 1, 2, 3))
  expect_true(is.na(res$lower[1]))
})

test_that("display options run for bands with and without estimates", {
  no_est <- band_df()[, c("time", "lower", "upper")]
  other <- band_df(estimate = c(0.9, 0.7, 0.5, 0.3))
  with_null_device({
    expect_no_error(plot_compare_bands(list(no_est, band_df())))
    expect_no_error(plot_compare_bands(list(band_df(), other)))
    expect_no_error(plot_compare_bands(list(band_df(), other), fill = FALSE,
                                       step = FALSE, show_estimate = FALSE,
                                       legend = NULL, col = c("red", "blue"),
                                       lty = 2, main = "Custom", las = 1))
    res <- plot_compare_bands(list(no_est))
  })
  expect_true(all(is.na(res$estimate)))
})

test_that("difference bands outside [0, 1] are supported", {
  diff_band <- data.frame(time = c(0, 1, 2), estimate = c(0, -0.1, 0.05),
                          lower = c(-0.3, -0.4, -0.2), upper = c(0.3, 0.2, 0.3))
  with_null_device(res <- plot_compare_bands(list(diff_band)))
  expect_equal(min(res$lower), -0.4)
})

test_that("the step path traces a right-continuous step function", {
  p <- .pcb_path(c(0, 1, 3), c(1, 0.5, 0.2), step = TRUE)
  expect_equal(p$x, c(0, 1, 1, 3, 3))
  expect_equal(p$y, c(1, 1, 0.5, 0.5, 0.2))
  expect_equal(.pcb_path(c(0, 1), c(1, 0.5), step = FALSE), list(x = c(0, 1), y = c(1, 0.5)))
  expect_equal(.pcb_path(2, 0.5, step = TRUE), list(x = 2, y = 0.5))
})

test_that("a common estimate is detected only when the estimates agree", {
  expect_true(.pcb_common_estimate(list(band_df(), band_df(half_width = 0.3))))
  expect_true(.pcb_common_estimate(list(band_df(), band_df()[2:4, ])))
  expect_false(.pcb_common_estimate(list(band_df(), band_df(estimate = c(1, 0.7, 0.6, 0.4)))))
  expect_false(.pcb_common_estimate(list(band_df(time = 0:3), band_df(time = 5:8))))
})

test_that("invalid inputs give clear errors", {
  with_null_device({
    expect_error(plot_compare_bands(list()), "non-empty list")
    expect_error(plot_compare_bands("a"), "non-empty list")
    expect_error(plot_compare_bands(list(band_df(), 1:3)), "must be a data frame")
    expect_error(plot_compare_bands(list(A = band_df()[, c("time", "lower")])),
                 "band \"A\" is missing column: upper")
    bad_time <- band_df()
    bad_time$time[2] <- NA
    expect_error(plot_compare_bands(list(bad_time)), "non-finite times")
    chr <- band_df()
    chr$lower <- as.character(chr$lower)
    expect_error(plot_compare_bands(list(chr)), "column lower of band \"Band 1\" must be numeric")
    crossed <- band_df()
    crossed$lower[2] <- 0.95
    expect_error(plot_compare_bands(list(crossed)), "lower limit above its upper limit")
    empty <- band_df()
    empty$upper <- NA_real_
    expect_no_error(suppressWarnings(plot_compare_bands(list(empty))))
    empty$estimate <- NA_real_
    expect_error(suppressWarnings(plot_compare_bands(list(empty))), "no rows")
    expect_error(plot_compare_bands(list(band_df(), band_df()), labels = "only one"),
                 "2 unique")
    expect_error(plot_compare_bands(list(band_df(), band_df()), labels = c("x", "x")),
                 "unique")
    expect_error(plot_compare_bands(band_df(), alpha = 2), "alpha")
    expect_error(plot_compare_bands(band_df(), fill = NA), "fill must be TRUE or FALSE")
    expect_error(plot_compare_bands(band_df(), step = "yes"), "step must be TRUE or FALSE")
    expect_error(plot_compare_bands(band_df(), legend = 1), "legend must be")
  })
})
