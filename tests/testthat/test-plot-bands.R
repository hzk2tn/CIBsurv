# Plot to a null device so tests leave no files behind.
with_null_device <- function(expr) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  force(expr)
}

band_df <- function(time = c(0, 1, 2, 3), estimate = c(1, 0.8, 0.6, 0.4),
                    half_width = 0.1) {
  data.frame(time = time, estimate = estimate,
             lower = pmax(0, estimate - half_width),
             upper = pmin(1, estimate + half_width))
}

test_that("plot_bands returns the plotted data invisibly", {
  b <- band_df()
  with_null_device({
    expect_invisible(plot_bands(b))
    res <- plot_bands(b)
  })
  expect_s3_class(res, "data.frame")
  expect_identical(names(res), c("group", "time", "estimate", "lower", "upper", "width"))
  expect_identical(levels(res$group), "Band")
  expect_equal(res$time, b$time)
  expect_equal(res$lower, b$lower)
  expect_equal(res$upper, b$upper)
  expect_equal(res$width, b$upper - b$lower)
})

test_that("results from the package's interval functions can be plotted", {
  dat <- data.frame(time = c(1, 2, 2, 3, 4, 5, 6, 7, 8, 9),
                    status = c(1, 1, 0, 1, 0, 1, 1, 0, 1, 0))
  band <- simultaneous_ci(dat, times = c(1.5, 2.5, 3.5, 5.5))
  with_null_device(res <- plot_bands(band))
  expect_equal(res$estimate, band$estimate)
  expect_equal(res$lower, band$lower)
  expect_equal(res$upper, band$upper)
})

test_that("a survfit reference curve with censoring marks is accepted", {
  skip_if_not_installed("survival")
  dat <- data.frame(time = c(1, 2, 2, 3, 4, 5), status = c(1, 1, 0, 1, 0, 1))
  fit <- survival::survfit(survival::Surv(time, status) ~ 1, data = dat)
  with_null_device({
    expect_no_error(plot_bands(band_df(), fit = fit))
    expect_no_error(plot_bands(band_df(), fit = fit, show_censor = FALSE))
  })

  two <- survival::survfit(survival::Surv(time, status) ~ factor(time > 2), data = dat)
  with_null_device({
    expect_error(plot_bands(band_df(), fit = two), "single survival curve")
    expect_error(plot_bands(band_df(), fit = dat), "survfit object")
  })
})

test_that("a group column gives one curve and band per group", {
  grouped <- rbind(cbind(band_df(), group = "Treatment"),
                   cbind(band_df(estimate = c(1, 0.7, 0.5, 0.3)), group = "Control"))
  with_null_device(res <- plot_bands(grouped))
  expect_identical(levels(res$group), c("Treatment", "Control"))
  expect_equal(as.vector(table(res$group)), c(4L, 4L))

  single <- cbind(band_df(), group = "fit1 - fit2")
  with_null_device(res <- plot_bands(single))
  expect_identical(levels(res$group), "fit1 - fit2")

  skip_if_not_installed("survival")
  dat <- data.frame(time = c(1, 2, 3), status = c(1, 1, 1))
  fit <- survival::survfit(survival::Surv(time, status) ~ 1, data = dat)
  with_null_device(expect_error(plot_bands(grouped, fit = fit), "single group"))

  bad <- grouped
  bad$group[2] <- NA
  with_null_device(expect_error(plot_bands(bad), "group column"))
})

test_that("the confidence level and method are read from columns or attributes", {
  b <- band_df()
  expect_identical(.pb_band_info(b), list(conf_level = NULL, method = NULL))
  expect_identical(.pb_band_label(.pb_band_info(b)), "Confidence band")

  b$conf_level <- 0.9
  b$method <- "hall_wellner"
  info <- .pb_band_info(b)
  expect_equal(info$conf_level, 0.9)
  expect_identical(info$method, "hall_wellner")
  expect_identical(.pb_band_label(info), "90% confidence band")

  a <- band_df()
  attr(a, "ci") <- list(conf_level = 0.95, method = "bootstrap")
  info <- .pb_band_info(a)
  expect_equal(info$conf_level, 0.95)
  expect_identical(info$method, "bootstrap")

  with_null_device({
    expect_no_error(plot_bands(b))
    expect_no_error(plot_bands(a, main = "Custom title"))
  })
})

test_that("rows are sorted and missing limits are retained as gaps", {
  b <- band_df()
  b <- b[c(3, 1, 4, 2), ]
  b$upper[1] <- NA
  with_null_device(
    expect_warning(res <- plot_bands(b), "1 row with missing limits create gaps")
  )
  expect_equal(res$time, c(0, 1, 2, 3))
  expect_true(is.na(res$upper[3]))
})

test_that("display options run for bands with and without estimates", {
  no_est <- band_df()[, c("time", "lower", "upper")]
  with_null_device({
    res <- plot_bands(no_est)
    expect_no_error(plot_bands(band_df(), fill = FALSE, step = FALSE,
                               show_estimate = FALSE, legend = NULL,
                               col = "red", alpha = 0.5, las = 1))
    expect_no_error(plot_bands(band_df(), legend = "bottomleft", ylim = c(0.2, 1)))
  })
  expect_true(all(is.na(res$estimate)))
})

test_that("difference bands outside [0, 1] are supported", {
  diff_band <- data.frame(time = c(0, 1, 2), estimate = c(0, -0.1, 0.05),
                          lower = c(-0.3, -0.4, -0.2), upper = c(0.3, 0.2, 0.3),
                          group = "fit1 - fit2")
  with_null_device(res <- plot_bands(diff_band))
  expect_equal(min(res$lower), -0.4)
})

test_that("the step path traces a right-continuous step function", {
  p <- .pb_path(c(0, 1, 3), c(1, 0.5, 0.2), step = TRUE)
  expect_equal(p$x, c(0, 1, 1, 3, 3))
  expect_equal(p$y, c(1, 1, 0.5, 0.5, 0.2))
  expect_equal(.pb_path(c(0, 1), c(1, 0.5), step = FALSE), list(x = c(0, 1), y = c(1, 0.5)))
  expect_equal(.pb_path(2, 0.5, step = TRUE), list(x = 2, y = 0.5))
})

test_that("invalid inputs give clear errors", {
  with_null_device({
    expect_error(plot_bands(list(band_df())), "band must be a data frame")
    expect_error(plot_bands(band_df()[, c("time", "upper")]), "missing column: lower")
    bad_time <- band_df()
    bad_time$time[2] <- Inf
    expect_error(plot_bands(bad_time), "non-finite times")
    chr <- band_df()
    chr$upper <- as.character(chr$upper)
    expect_error(plot_bands(chr), "column upper of band must be numeric")
    crossed <- band_df()
    crossed$upper[3] <- 0.1
    expect_error(plot_bands(crossed), "lower limit above its upper limit")
    empty <- band_df()
    empty$lower <- NA_real_
    expect_no_error(suppressWarnings(plot_bands(empty)))
    empty$estimate <- NA_real_
    expect_error(suppressWarnings(plot_bands(empty)), "no rows")
    expect_error(plot_bands(band_df(), alpha = -1), "alpha")
    expect_error(plot_bands(band_df(), fill = "no"), "fill must be TRUE or FALSE")
    expect_error(plot_bands(band_df(), show_censor = NA), "show_censor must be TRUE or FALSE")
    expect_error(plot_bands(band_df(), legend = c("top", "bottom")), "legend must be")
  })
})
