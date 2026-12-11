#' Compare confidence bands from different methods in one plot
#'
#' Overlay two or more confidence bands (or intervals) for a survival curve,
#' or for a difference between survival curves, so that their location and
#' width can be compared directly. Each band is drawn as a shaded region with
#' its lower and upper limits outlined in a distinct colour and line type.
#'
#' @param bands Either a list of data frames, one per band, or a single data
#'   frame. Each data frame must contain numeric columns `time`, `lower`, and
#'   `upper`, and may contain `estimate`. This is the common output format of
#'   the package's interval and band functions, such as [surv_ci()],
#'   [simultaneous_ci()], [bootstrap_ci()], and [jackknife_ci()], so their
#'   results can be passed in directly. A single data frame whose `method`
#'   column takes more than one value (for example, the result of `rbind()`
#'   on several band data frames) is split into one band per method, in order
#'   of first appearance.
#' @param labels Optional character vector of unique band labels used in the
#'   legend, one per band. If `NULL`, labels are taken, in order of
#'   preference, from the names of `bands`, a constant `method` column, the
#'   `method` entry of a `"ci"` attribute, and finally `"Band 1"`,
#'   `"Band 2"`, and so on.
#' @param fit Optional `survfit` object containing a single survival curve.
#'   When supplied, its Kaplan-Meier estimate is drawn from time zero as the
#'   common reference curve and the bands' own `estimate` columns are not
#'   drawn.
#' @param col Optional vector of colours, one per band (recycled). Defaults to
#'   a colour-blind-friendly Okabe-Ito palette for up to eight bands.
#' @param lty Optional vector of line types for the band limits, one per band
#'   (recycled). Defaults to `1:6`, recycled, so bands remain distinguishable
#'   in greyscale.
#' @param fill Logical; shade the region between each band's limits?
#' @param alpha Opacity of the shading, between 0 and 1.
#' @param step Logical; draw bands and estimates as right-continuous step
#'   functions (the default, matching the Kaplan-Meier estimator)? If `FALSE`,
#'   successive points are joined by straight lines.
#' @param show_estimate Logical; draw the point estimate(s)? If every band
#'   carries the same estimate (as when several methods are applied to one
#'   Kaplan-Meier curve) on the same time grid, it is drawn once in black;
#'   otherwise each estimate is drawn on its own supported time range.
#' @param legend Legend position passed to [graphics::legend()], such as
#'   `"topright"` or `"bottomleft"`, or `NULL` to omit the legend.
#' @param xlim,ylim Optional axis limits. By default `xlim` spans the plotted
#'   times and `ylim` is `c(0, 1)` when every plotted value is a probability,
#'   or the range of the plotted values otherwise (for example, for bands for
#'   a difference between survival curves).
#' @param xlab,ylab,main Axis labels and title. `ylab` defaults to
#'   `"Survival probability"`, or `"Difference in survival"` for a difference.
#' @param outcome `"auto"` (default) detects package difference metadata or
#'   negative values. Use `"difference"` or `"survival"` to override this for
#'   ambiguous user-supplied data.
#' @param ... Further graphical parameters passed to [graphics::plot()] when
#'   the plotting region is set up, such as `las` or `cex.axis`.
#'
#' @return Invisibly, a data frame with one row per plotted point and columns
#'   `band` (a factor whose levels are the band labels, in plotting order),
#'   `time`, `estimate` (`NA` when a band has no estimate), `lower`, `upper`,
#'   and `width` (`upper - lower`). This makes it easy to compare band widths
#'   numerically, for example with
#'   `aggregate(width ~ band, data = result, FUN = mean)`.
#'
#' @details
#' Bands are plotted exactly as supplied: no band is recalculated,
#' interpolated, or extrapolated. Each band is drawn only over its own range
#' of `time` values, so a band constructed over a restricted time range, or
#' only at selected times, appears only there. Comparisons are therefore most
#' meaningful when the bands share a time range and confidence level; the
#' function does not check that they do.
#'
#' With `step = TRUE`, the limits at a given time are held constant until the
#' next time in that band, as for the Kaplan-Meier estimator. For results
#' evaluated only at a few selected times (pointwise or simultaneous
#' intervals at `times`), coverage is assessed only at those times; the
#' step display between them is a visual aid, and [graphics::segments()]-style
#' displays such as `plot_simultaneous_ci()` may be more appropriate.
#' Pointwise intervals, finite-grid simultaneous intervals, and continuous
#' bands have different coverage interpretations; coverage is generally
#' approximate and depends on the inference method.
#'
#' Missing limits create gaps in the corresponding band, with a warning;
#' finite estimates remain visible independently. Missing estimates create
#' gaps in their curves. Rows, including missing values, are returned in time
#' order. Infinite limits or estimates are rejected, as are non-finite times
#' and lower limits above upper limits. Estimates on different grids are drawn
#' separately over their own ranges, without extrapolation.
#'
#' The function uses base graphics and does not change the graphical
#' parameters set by [graphics::par()].
#'
#' @seealso [surv_ci()], [simultaneous_ci()], [bootstrap_ci()],
#'   [jackknife_ci()]
#' @examples
#' set.seed(1)
#' dat <- sim_survival(100, scale = 5, censoring = 0.3)
#' times <- seq(0.5, 8, by = 0.5)
#'
#' bands <- list(
#'   "Pointwise (log-log)" = surv_ci(dat, times = times),
#'   "Bonferroni" = simultaneous_ci(dat, times = times)
#' )
#' fit <- survival::survfit(survival::Surv(time, status) ~ 1, data = dat)
#' widths <- plot_compare_bands(bands, fit = fit, legend = "bottomleft")
#' aggregate(width ~ band, data = widths, FUN = mean)
#' @export
plot_compare_bands <- function(bands, labels = NULL, fit = NULL, col = NULL,
                               lty = NULL, fill = TRUE, alpha = 0.2,
                               step = TRUE, show_estimate = TRUE,
                               legend = "topright", xlim = NULL, ylim = NULL,
                               xlab = "Time", ylab = NULL,
                               main = "Comparison of confidence bands",
                               outcome = c("auto", "survival", "difference"), ...) {
  .pcb_check_flag(fill, "fill")
  .pcb_check_flag(step, "step")
  .pcb_check_flag(show_estimate, "show_estimate")
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha < 0 || alpha > 1) {
    stop("alpha must be a single number between 0 and 1", call. = FALSE)
  }
  if (!is.null(legend) && (!is.character(legend) || length(legend) != 1L)) {
    stop("legend must be a single position such as \"topright\", or NULL", call. = FALSE)
  }

  bands <- .pcb_as_list(bands)
  source_bands <- bands
  k <- length(bands)
  labels <- .pcb_labels(bands, labels)
  bands <- Map(.pcb_clean_band, bands, labels)
  curve <- if (is.null(fit)) NULL else .pcb_fit_curve(fit)

  col <- if (is.null(col)) .pcb_default_colours(k) else rep_len(col, k)
  lty <- if (is.null(lty)) rep_len(1:6, k) else rep_len(lty, k)
  fill_col <- grDevices::adjustcolor(col, alpha.f = alpha)

  # Decide how the estimate(s) are displayed.
  has_estimate <- vapply(bands, function(b) !all(is.na(b$estimate)), logical(1))
  estimate_mode <- if (!show_estimate) {
    "none"
  } else if (!is.null(curve)) {
    "fit"
  } else if (all(has_estimate) && .pcb_same_grid(bands) && .pcb_common_estimate(bands)) {
    "common"
  } else if (any(has_estimate)) {
    "each"
  } else {
    "none"
  }

  # Axis limits and labels.
  all_time <- unlist(lapply(bands, `[[`, "time"))
  all_y <- unlist(lapply(bands, function(b) c(b$lower, b$upper)))
  if (estimate_mode %in% c("common", "each")) {
    all_y <- c(all_y, unlist(lapply(bands, `[[`, "estimate")))
  }
  if (estimate_mode == "fit") {
    all_time <- c(all_time, curve$time)
    all_y <- c(all_y, curve$surv)
  }
  all_y <- all_y[is.finite(all_y)]
  outcome <- .viz_outcome(source_bands, outcome, all_y)
  if (is.null(xlim)) xlim <- range(all_time)
  if (is.null(ylim)) ylim <- if (outcome == "survival") c(0, 1) else range(c(0, all_y))
  if (is.null(ylab)) {
    ylab <- if (outcome == "difference") "Difference in survival" else "Survival probability"
  }

  graphics::plot(NA, xlim = xlim, ylim = ylim, xlab = xlab, ylab = ylab,
                 main = main, ...)
  if (outcome == "difference" && ylim[1] <= 0 && ylim[2] >= 0) {
    graphics::abline(h = 0, col = "grey60", lty = 3)
  }

  # Draw all shaded regions first so that no outline is hidden by a fill.
  if (fill) {
    for (i in seq_len(k)) {
      b <- bands[[i]]
      geometry <- .viz_band_geometry(b$time, b$lower, b$upper, step)
      for (g in geometry) if (!g$singleton) {
        graphics::polygon(g$polygon$x, g$polygon$y, col = fill_col[i], border = NA)
      }
    }
  }
  for (i in seq_len(k)) {
    b <- bands[[i]]
    .viz_draw_band(.viz_band_geometry(b$time, b$lower, b$upper, step),
                   col[i], lty[i], FALSE, fill_col[i])
    if (estimate_mode == "each" && has_estimate[i]) {
      .viz_draw_estimate(.viz_estimate_geometry(b$time, b$estimate, step), col[i])
    }
  }
  if (estimate_mode == "common") {
    .viz_draw_estimate(.viz_estimate_geometry(bands[[1]]$time, bands[[1]]$estimate, step), "black")
  } else if (estimate_mode == "fit") {
    p <- .pcb_path(curve$time, curve$surv, step = TRUE)
    graphics::lines(p$x, p$y, col = "black", lwd = 2)
  }

  if (!is.null(legend)) {
    legend_text <- labels
    legend_col <- col
    legend_lty <- lty
    legend_lwd <- rep(1, k)
    legend_fill <- if (fill) fill_col else NULL
    if (estimate_mode %in% c("common", "fit")) {
      legend_text <- c(legend_text, "Estimate")
      legend_col <- c(legend_col, "black")
      legend_lty <- c(legend_lty, 1)
      legend_lwd <- c(legend_lwd, 2)
      if (fill) legend_fill <- c(legend_fill, NA)
    }
    graphics::legend(legend, legend = legend_text, col = legend_col,
                     lty = legend_lty, lwd = legend_lwd, fill = legend_fill,
                     border = if (fill) NA else NULL, bty = "n")
  }

  out <- do.call(rbind, Map(function(b, label) {
    data.frame(band = label, time = b$time, estimate = b$estimate,
               lower = b$lower, upper = b$upper, width = b$upper - b$lower,
               stringsAsFactors = FALSE)
  }, bands, labels))
  out$band <- factor(out$band, levels = labels)
  rownames(out) <- NULL
  invisible(out)
}

# ---- internal helpers --------------------------------------------------------

.pcb_check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop(sprintf("%s must be TRUE or FALSE", name), call. = FALSE)
  }
  invisible(x)
}

# Normalize `bands` to a list of data frames.
.pcb_as_list <- function(bands) {
  if (is.data.frame(bands)) {
    if ("method" %in% names(bands) && length(unique(bands$method)) > 1L) {
      method <- as.character(bands$method)
      bands <- lapply(split(bands, factor(method, levels = unique(method))),
                      function(b) {
                        rownames(b) <- NULL
                        b
                      })
    } else {
      bands <- list(bands)
    }
  }
  if (!is.list(bands) || length(bands) == 0L) {
    stop("bands must be a data frame or a non-empty list of data frames", call. = FALSE)
  }
  if (!all(vapply(bands, is.data.frame, logical(1)))) {
    stop("every element of bands must be a data frame", call. = FALSE)
  }
  bands
}

.pcb_labels <- function(bands, labels) {
  k <- length(bands)
  if (!is.null(labels)) {
    if (!is.character(labels) || length(labels) != k || anyNA(labels) ||
        any(!nzchar(labels)) || anyDuplicated(labels)) {
      stop(sprintf("labels must be %d unique, non-empty character string%s, one per band",
                   k, if (k == 1L) "" else "s"), call. = FALSE)
    }
    return(labels)
  }
  list_names <- names(bands)
  if (is.null(list_names)) list_names <- rep("", k)
  labels <- vapply(seq_len(k), function(i) {
    b <- bands[[i]]
    if (!is.na(list_names[i]) && nzchar(list_names[i])) return(list_names[i])
    if ("method" %in% names(b)) {
      m <- unique(as.character(b$method))
      if (length(m) == 1L && !is.na(m) && nzchar(m)) return(m)
    }
    m <- attr(b, "ci")$method
    if (is.character(m) && length(m) == 1L && !is.na(m) && nzchar(m)) return(m)
    paste("Band", i)
  }, character(1))
  make.unique(labels, sep = " ")
}

# Validate one band and return its time-sorted, complete rows.
.pcb_clean_band <- function(b, label) {
  missing_cols <- setdiff(c("time", "lower", "upper"), names(b))
  if (length(missing_cols)) {
    stop(sprintf("band \"%s\" is missing column%s: %s", label,
                 if (length(missing_cols) > 1L) "s" else "",
                 paste(missing_cols, collapse = ", ")), call. = FALSE)
  }
  estimate <- if ("estimate" %in% names(b)) b$estimate else rep(NA_real_, nrow(b))
  for (col in list(list(b$time, "time"), list(b$lower, "lower"),
                   list(b$upper, "upper"), list(estimate, "estimate"))) {
    if (!is.numeric(col[[1]]) && !all(is.na(col[[1]]))) {
      stop(sprintf("column %s of band \"%s\" must be numeric", col[[2]], label),
           call. = FALSE)
    }
  }
  if (any(!is.finite(b$time))) {
    stop(sprintf("band \"%s\" has missing or non-finite times", label), call. = FALSE)
  }
  b <- data.frame(time = as.numeric(b$time), estimate = as.numeric(estimate),
                  lower = as.numeric(b$lower), upper = as.numeric(b$upper))
  if (any(is.infinite(b$lower) | is.infinite(b$upper) | is.infinite(b$estimate))) {
    stop(sprintf("band \"%s\" has infinite limits or estimates", label), call. = FALSE)
  }
  incomplete <- is.na(b$lower) | is.na(b$upper)
  if (any(incomplete)) {
    warning(sprintf("%d row%s with missing limits create gaps in band \"%s\"",
                    sum(incomplete), if (sum(incomplete) > 1L) "s" else "", label),
            call. = FALSE)
  }
  if (nrow(b) == 0L || (all(incomplete) && all(is.na(b$estimate)))) {
    stop(sprintf("band \"%s\" has no rows with limits or estimates available", label), call. = FALSE)
  }
  if (any(b$lower > b$upper + sqrt(.Machine$double.eps), na.rm = TRUE)) {
    stop(sprintf("band \"%s\" has a lower limit above its upper limit", label), call. = FALSE)
  }
  b <- b[order(b$time), , drop = FALSE]
  rownames(b) <- NULL
  b
}

.pcb_fit_curve <- function(fit) {
  if (!inherits(fit, "survfit")) {
    stop("fit must be a survfit object or NULL", call. = FALSE)
  }
  if (!is.null(fit$strata) || is.matrix(fit$surv)) {
    stop("fit must contain a single survival curve", call. = FALSE)
  }
  list(time = c(0, fit$time), surv = c(1, fit$surv))
}

.pcb_default_colours <- function(k) {
  if (k <= 8L) {
    unname(grDevices::palette.colors(k + 1L, "Okabe-Ito")[-1L])
  } else {
    grDevices::hcl.colors(k, "Dark 3")
  }
}

# Do all bands carry the same estimate wherever their time ranges overlap?
.pcb_common_estimate <- function(bands) {
  if (length(bands) == 1L) return(TRUE)
  start <- max(vapply(bands, function(b) min(b$time), numeric(1)))
  end <- min(vapply(bands, function(b) max(b$time), numeric(1)))
  if (start > end) return(FALSE)
  grid <- sort(unique(unlist(lapply(bands, `[[`, "time"))))
  grid <- grid[grid >= start & grid <= end]
  values <- lapply(bands, function(b) b$estimate[findInterval(grid, b$time)])
  all(vapply(values[-1], function(v) isTRUE(all.equal(v, values[[1]])), logical(1)))
}

.pcb_same_grid <- function(bands) {
  first <- bands[[1]]
  all(vapply(bands[-1L], function(b) identical(b$time, first$time) &&
               identical(is.na(b$estimate), is.na(first$estimate)), logical(1)))
}

# Coordinates of a right-continuous step function (or a polyline).
.pcb_path <- function(time, value, step) {
  .viz_path(time, value, step)
}
