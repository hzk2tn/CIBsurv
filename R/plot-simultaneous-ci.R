#' Plot confidence intervals at selected times
#'
#' Display estimates as points and confidence limits as vertical error bars.
#' No lines or regions are drawn between evaluation times.
#'
#' @param intervals A data frame with numeric `time`, `estimate`, `lower`, and
#'   `upper` columns, such as output from [surv_ci()], [simultaneous_ci()],
#'   [jackknife_ci()], [bootstrap_ci()], [bootstrap_bands()], or [surv_diff_ci()].
#' @param col Colour for points and error bars.
#' @param pch Plotting symbol for estimates, passed to [graphics::points()].
#' @param cex Size of estimate symbols.
#' @param lwd Width of the error bars.
#' @param xlim,ylim Optional axis limits. Survival plots default to `c(0, 1)`
#'   on the y-axis; difference plots include zero and all finite values.
#' @param xlab,ylab,main Axis labels and title. Defaults use confidence-level
#'   and interval metadata when available, and identify survival differences.
#' @param outcome `"auto"` detects package survival-difference metadata or
#'   negative values; use `"difference"` or `"survival"` for ambiguous data.
#' @param ... Further graphical parameters passed to [graphics::plot()].
#'
#' @return Invisibly, a time-sorted data frame containing `time`, `estimate`,
#'   `lower`, `upper`, and `width` (`upper - lower`), including missing values.
#'
#' @details Missing estimates do not suppress available error bars; a point
#' is drawn whenever the estimate is available. An error bar requires both
#' limits. Rows with missing limits are retained with a warning. Infinite
#' estimates or limits, non-finite times, and lower limits above upper limits
#' are rejected.
#'
#' A `"ci"` attribute supplied by package interval functions identifies
#' pointwise or simultaneous intervals, the nominal confidence level, and
#' the method. Simultaneous coverage is over the selected evaluation times;
#' no continuous-time coverage is implied. Coverage depends on the method and
#' its assumptions, and can be approximate.
#'
#' @examples
#' set.seed(1)
#' dat <- sim_survival(100, scale = 5, censoring = 0.3)
#' ci <- simultaneous_ci(dat, times = c(1, 2, 4, 6))
#' plot_simultaneous_ci(ci)
#' @export
plot_simultaneous_ci <- function(intervals, col = "black", pch = 19, cex = 1,
                                 lwd = 1.5, xlim = NULL, ylim = NULL,
                                 xlab = "Time", ylab = NULL, main = NULL,
                                 outcome = c("auto", "survival", "difference"), ...) {
  if (!is.data.frame(intervals)) stop("intervals must be a data frame", call. = FALSE)
  if ("group" %in% names(intervals) && length(unique(intervals$group)) > 1L)
    stop("intervals must describe a single group", call. = FALSE)
  missing_cols <- setdiff(c("time", "estimate", "lower", "upper"), names(intervals))
  if (length(missing_cols)) stop("intervals is missing columns: ", paste(missing_cols, collapse = ", "), call. = FALSE)
  if (length(col) != 1L || is.na(col)) stop("col must be a single colour", call. = FALSE)
  if (!is.numeric(cex) || length(cex) != 1L || !is.finite(cex) || cex <= 0)
    stop("cex must be a positive finite number", call. = FALSE)
  if (!is.numeric(lwd) || length(lwd) != 1L || !is.finite(lwd) || lwd <= 0)
    stop("lwd must be a positive finite number", call. = FALSE)
  # The shared cleaner retains NA rows, checks numerical inputs and sorts time.
  b <- .pb_clean_band(intervals, "Intervals")
  meta <- attr(intervals, "ci")
  if (!is.list(meta)) meta <- list()
  info_input <- intervals
  attr(info_input, "ci") <- meta
  if (!is.null(meta$conf_level) && (!is.numeric(meta$conf_level) ||
      length(meta$conf_level) != 1L || !is.finite(meta$conf_level))) {
    attr(info_input, "ci")$conf_level <- NULL
  }
  info <- .pb_band_info(info_input)
  values <- c(b$estimate, b$lower, b$upper)
  values <- values[is.finite(values)]
  outcome <- .viz_outcome(list(intervals), outcome, values)
  if (is.null(xlim)) xlim <- range(b$time)
  if (is.null(ylim)) ylim <- if (outcome == "survival") c(0, 1) else range(c(0, values))
  if (is.null(ylab)) ylab <- if (outcome == "difference") "Difference in survival" else "Survival probability"
  if (is.null(main)) {
    kind <- if (identical(meta$interval, "pointwise")) "Pointwise" else if (identical(meta$interval, "simultaneous")) "Simultaneous" else "Confidence"
    level <- if (is.null(info$conf_level)) "" else paste0(format(100 * info$conf_level, trim = TRUE), "% ")
    main <- paste0(level, kind, if (kind == "Confidence") " intervals" else " confidence intervals",
                   if (outcome == "difference") " for survival difference" else "")
  }
  graphics::plot(NA, xlim = xlim, ylim = ylim, xlab = xlab, ylab = ylab, main = main, ...)
  if (!is.null(info$method)) graphics::mtext(info$method, side = 3, line = 0.4, cex = 0.8)
  if (outcome == "difference" && ylim[1] <= 0 && ylim[2] >= 0) graphics::abline(h = 0, col = "grey60", lty = 3)
  has_limits <- !is.na(b$lower) & !is.na(b$upper)
  if (any(has_limits)) graphics::segments(b$time[has_limits], b$lower[has_limits], b$time[has_limits], b$upper[has_limits], col = col, lwd = lwd)
  has_estimate <- !is.na(b$estimate)
  if (any(has_estimate)) graphics::points(b$time[has_estimate], b$estimate[has_estimate], col = col, pch = pch, cex = cex)
  b$width <- b$upper - b$lower
  invisible(b)
}
