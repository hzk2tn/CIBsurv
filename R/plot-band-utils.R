# Shared geometry for both plotting functions. Missing values split paths;
# they are never removed before constructing a line or polygon.
.viz_path <- function(time, value, step) {
  if (!step || length(time) < 2L) return(list(x = time, y = value))
  m <- length(time)
  list(x = rep(time, each = 2L)[-1L], y = rep(value, each = 2L)[-(2L * m)])
}

.viz_runs <- function(valid) {
  i <- which(valid)
  if (!length(i)) return(list())
  unname(split(i, cumsum(c(TRUE, diff(i) != 1L))))
}

.viz_band_geometry <- function(time, lower, upper, step) {
  lapply(.viz_runs(!is.na(lower) & !is.na(upper)), function(i) {
    lo <- .viz_path(time[i], lower[i], step)
    up <- .viz_path(time[i], upper[i], step)
    list(lower = lo, upper = up,
         polygon = list(x = c(up$x, rev(lo$x)), y = c(up$y, rev(lo$y))),
         singleton = length(i) == 1L)
  })
}

.viz_draw_band <- function(geometry, colour, lty, fill, fill_colour) {
  for (g in geometry) {
    if (g$singleton) {
      graphics::segments(g$lower$x, g$lower$y, g$upper$x, g$upper$y, col = colour, lty = lty)
    } else {
      if (fill) graphics::polygon(g$polygon$x, g$polygon$y, col = fill_colour, border = NA)
      graphics::lines(g$upper$x, g$upper$y, col = colour, lty = lty)
      graphics::lines(g$lower$x, g$lower$y, col = colour, lty = lty)
    }
  }
}

.viz_estimate_geometry <- function(time, estimate, step) {
  lapply(.viz_runs(!is.na(estimate)), function(i) .viz_path(time[i], estimate[i], step))
}

.viz_draw_estimate <- function(geometry, colour, lwd = 2) {
  for (path in geometry) {
    if (length(path$x) == 1L) graphics::points(path$x, path$y, col = colour, pch = 16)
    else graphics::lines(path$x, path$y, col = colour, lwd = lwd)
  }
}

# Package difference outputs identify groups in the ci attribute or in the
# group column. Arbitrary data can use the explicit outcome argument.
.viz_is_difference <- function(band) {
  ci <- attr(band, "ci")
  if (!is.list(ci)) ci <- list()
  grouped <- "group" %in% names(band) && any(as.character(band$group) == "fit1 - fit2", na.rm = TRUE)
  method <- if ("method" %in% names(band)) as.character(band$method) else character()
  grouped || !is.null(ci$groups) ||
    any(grepl("^difference", method, ignore.case = TRUE)) ||
    (is.character(ci$method) && length(ci$method) == 1L &&
       !is.na(ci$method) && grepl("^difference", ci$method, ignore.case = TRUE))
}

.viz_outcome <- function(bands, outcome, values) {
  outcome <- match.arg(outcome, c("auto", "survival", "difference"))
  if (outcome == "auto") {
    if (any(vapply(bands, .viz_is_difference, logical(1))) || any(values < 0, na.rm = TRUE))
      "difference" else "survival"
  } else outcome
}
