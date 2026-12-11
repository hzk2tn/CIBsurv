#' Plot survival estimates with confidence bands
#'
#' Draw a survival estimate together with its simultaneous confidence band (or
#' its confidence intervals) as a shaded region. A band containing several
#' groups is drawn with one colour per group.
#'
#' @param band A data frame with numeric columns `time`, `lower`, and `upper`,
#'   and optionally `estimate`. This is the common output format of the
#'   package's interval and band functions, such as [surv_ci()],
#'   [simultaneous_ci()], [bootstrap_ci()], and [jackknife_ci()]. If `band`
#'   has a `group` column taking more than one value, each group is drawn as
#'   a separate curve and band, in order of first appearance.
#' @param fit Optional `survfit` object containing a single survival curve.
#'   When supplied, its Kaplan-Meier estimate is drawn from time zero over the
#'   whole follow-up period instead of the band's `estimate` column, which is
#'   useful when the band covers only part of the follow-up. Not available
#'   when `band` contains several groups.
#' @param col Optional vector of colours, one per group (recycled). Defaults to
#'   black for a single band and a colour-blind-friendly Okabe-Ito palette for
#'   several groups.
#' @param fill Logical; shade the region between the limits?
#' @param alpha Opacity of the shading, between 0 and 1.
#' @param step Logical; draw the band and estimate as right-continuous step
#'   functions (the default, matching the Kaplan-Meier estimator)? If `FALSE`,
#'   successive points are joined by straight lines.
#' @param show_estimate Logical; draw the point estimate?
#' @param show_censor Logical; mark censoring times on the `fit` curve with a
#'   `"+"`? Ignored when `fit` is `NULL`.
#' @param legend Legend position passed to [graphics::legend()], such as
#'   `"topright"` or `"bottomleft"`, or `NULL` to omit the legend.
#' @param xlim,ylim Optional axis limits. By default `xlim` spans the plotted
#'   times and `ylim` is `c(0, 1)` when every plotted value is a probability,
#'   or the range of the plotted values otherwise (for example, for a band for
#'   a difference between survival curves).
#' @param xlab,ylab,main Axis labels and title. `ylab` defaults to
#'   `"Survival probability"`, or `"Difference in survival"` when any plotted
#'   value is negative. `main` defaults to a title naming the confidence level
#'   when it is recorded in `band`, with the method, when recorded, shown
#'   underneath (see Details).
#' @param ... Further graphical parameters passed to [graphics::plot()] when
#'   the plotting region is set up, such as `las` or `cex.axis`.
#'
#' @return Invisibly, a data frame with one row per plotted point and columns
#'   `group` (a factor whose levels are the group labels, in plotting order;
#'   `"Band"` when `band` has no groups), `time`, `estimate` (`NA` when `band`
#'   has no estimate), `lower`, `upper`, and `width` (`upper - lower`).
#'
#' @details
#' The band is plotted exactly as supplied: it is not recalculated,
#' interpolated, or extrapolated, and it is drawn only over its own range of
#' `time` values. With `step = TRUE`, the limits at a given time are held
#' constant until the next time in the band, as for the Kaplan-Meier
#' estimator. For intervals evaluated at only a few selected times, coverage
#' is guaranteed only at those times and the step display between them is a
#' visual aid.
#'
#' The confidence level and method used in the default title and legend are
#' read from `conf_level` and `method` columns when they are constant, or
#' otherwise from the `conf_level` and `method` entries of a `"ci"`
#' attribute.
#'
#' Rows with a missing `lower` or `upper` limit (for example, where an
#' interval function could not produce a valid interval) are removed with a
#' warning. Rows are sorted by time before plotting. An error is raised if a
#' group has no usable rows, contains non-finite times, or has a lower limit
#' above its upper limit.
#'
#' The function uses base graphics and does not change the graphical
#' parameters set by [graphics::par()].
#'
#' @seealso [surv_ci()], [simultaneous_ci()], [bootstrap_ci()],
#'   [jackknife_ci()]
#' @examples
#' set.seed(1)
#' dat <- sim_survival(100, scale = 5, censoring = 0.3)
#' band <- simultaneous_ci(dat, times = seq(0.5, 8, by = 0.5))
#' fit <- survival::survfit(survival::Surv(time, status) ~ 1, data = dat)
#' plot_bands(band, fit = fit)
#'
#' # Several groups in one data frame
#' set.seed(2)
#' other <- sim_survival(100, scale = 8, censoring = 0.3)
#' times <- seq(0.5, 8, by = 0.5)
#' both <- rbind(
#'   cbind(surv_ci(dat, times = times), group = "Scale 5"),
#'   cbind(surv_ci(other, times = times), group = "Scale 8")
#' )
#' plot_bands(both, main = "Pointwise 95% intervals by group")
#' @export
plot_bands <- function(band, fit = NULL, col = NULL, fill = TRUE, alpha = 0.25,
                       step = TRUE, show_estimate = TRUE, show_censor = TRUE,
                       legend = "topright", xlim = NULL, ylim = NULL,
                       xlab = "Time", ylab = NULL, main = NULL, ...) {
  .pb_check_flag(fill, "fill")
  .pb_check_flag(step, "step")
  .pb_check_flag(show_estimate, "show_estimate")
  .pb_check_flag(show_censor, "show_censor")
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha < 0 || alpha > 1) {
    stop("alpha must be a single number between 0 and 1", call. = FALSE)
  }
  if (!is.null(legend) && (!is.character(legend) || length(legend) != 1L)) {
    stop("legend must be a single position such as \"topright\", or NULL", call. = FALSE)
  }
  if (!is.data.frame(band)) {
    stop("band must be a data frame", call. = FALSE)
  }

  info <- .pb_band_info(band)
  groups <- .pb_split_groups(band)
  k <- length(groups)
  labels <- names(groups)
  groups <- Map(.pb_clean_band, groups, labels)
  if (!is.null(fit) && k > 1L) {
    stop("fit can only be supplied for a band with a single group", call. = FALSE)
  }
  curve <- if (is.null(fit)) NULL else .pb_fit_curve(fit)

  default_black <- is.null(col) && k == 1L
  col <- if (!is.null(col)) {
    rep_len(col, k)
  } else if (k == 1L) {
    "black"
  } else if (k <= 8L) {
    unname(grDevices::palette.colors(k + 1L, "Okabe-Ito")[-1L])
  } else {
    grDevices::hcl.colors(k, "Dark 3")
  }
  # A black default curve gets a grey band so the estimate stays visible.
  fill_col <- grDevices::adjustcolor(if (default_black) "grey50" else col,
                                     alpha.f = alpha)

  has_estimate <- vapply(groups, function(g) !all(is.na(g$estimate)), logical(1))
  draw_fit <- show_estimate && !is.null(curve)
  draw_own <- show_estimate & is.null(curve) & has_estimate

  # Axis limits and labels.
  all_time <- unlist(lapply(groups, `[[`, "time"))
  all_y <- unlist(lapply(groups, function(g) c(g$lower, g$upper)))
  for (i in which(draw_own)) all_y <- c(all_y, groups[[i]]$estimate)
  if (draw_fit) {
    all_time <- c(all_time, curve$time)
    all_y <- c(all_y, curve$surv)
  }
  all_y <- all_y[is.finite(all_y)]
  probability_scale <- all(all_y >= 0 & all_y <= 1)
  if (is.null(xlim)) xlim <- range(all_time)
  if (is.null(ylim)) ylim <- if (probability_scale) c(0, 1) else range(all_y)
  if (is.null(ylab)) {
    ylab <- if (any(all_y < 0)) "Difference in survival" else "Survival probability"
  }
  band_label <- .pb_band_label(info)
  default_main <- is.null(main)
  if (default_main) {
    main <- paste(if (any(all_y < 0)) "Survival difference with" else "Survival estimate with",
                  tolower(band_label))
  }

  graphics::plot(NA, xlim = xlim, ylim = ylim, xlab = xlab, ylab = ylab,
                 main = main, ...)
  if (default_main && !is.null(info$method)) {
    graphics::mtext(info$method, side = 3, line = 0.4, cex = 0.8)
  }
  if (!probability_scale && ylim[1] < 0 && ylim[2] > 0) {
    graphics::abline(h = 0, col = "grey60", lty = 3)
  }

  for (i in seq_len(k)) {
    g <- groups[[i]]
    up <- .pb_path(g$time, g$upper, step)
    lo <- .pb_path(g$time, g$lower, step)
    if (fill) {
      graphics::polygon(c(up$x, rev(lo$x)), c(up$y, rev(lo$y)),
                        col = fill_col[i], border = NA)
    }
    graphics::lines(up$x, up$y, col = col[i], lty = 2)
    graphics::lines(lo$x, lo$y, col = col[i], lty = 2)
    if (draw_own[i]) {
      keep <- !is.na(g$estimate)
      p <- .pb_path(g$time[keep], g$estimate[keep], step)
      graphics::lines(p$x, p$y, col = col[i], lwd = 2)
    }
  }
  if (draw_fit) {
    p <- .pb_path(curve$time, curve$surv, step = TRUE)
    graphics::lines(p$x, p$y, col = col[1], lwd = 2)
    if (show_censor && any(curve$censored)) {
      graphics::points(curve$time[curve$censored], curve$surv[curve$censored],
                       pch = 3, col = col[1], cex = 0.7)
    }
  }

  if (!is.null(legend)) {
    if (k == 1L) {
      shown <- show_estimate && (draw_fit || draw_own[1])
      legend_text <- c(if (shown) "Estimate", band_label)
      legend_lty <- c(if (shown) 1, 2)
      legend_lwd <- c(if (shown) 2, 1)
      legend_col <- rep(col[1], length(legend_text))
      legend_fill <- if (fill) c(if (shown) NA, fill_col[1]) else NULL
    } else {
      legend_text <- labels
      legend_lty <- ifelse(draw_own, 1, 2)
      legend_lwd <- ifelse(draw_own, 2, 1)
      legend_col <- col
      legend_fill <- if (fill) fill_col else NULL
    }
    graphics::legend(legend, legend = legend_text, col = legend_col,
                     lty = legend_lty, lwd = legend_lwd, fill = legend_fill,
                     border = if (fill) NA else NULL, bty = "n")
  }

  out <- do.call(rbind, Map(function(g, label) {
    data.frame(group = label, time = g$time, estimate = g$estimate,
               lower = g$lower, upper = g$upper, width = g$upper - g$lower,
               stringsAsFactors = FALSE)
  }, groups, labels))
  out$group <- factor(out$group, levels = labels)
  rownames(out) <- NULL
  invisible(out)
}

# ---- internal helpers --------------------------------------------------------

.pb_check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop(sprintf("%s must be TRUE or FALSE", name), call. = FALSE)
  }
  invisible(x)
}

# Confidence level and method recorded in columns or a "ci" attribute.
.pb_band_info <- function(band) {
  single <- function(x) {
    x <- unique(x)
    if (length(x) == 1L && !is.na(x)) x else NULL
  }
  ci <- attr(band, "ci")
  conf_level <- if ("conf_level" %in% names(band)) single(band$conf_level) else NULL
  if (is.null(conf_level) && is.numeric(ci$conf_level) && length(ci$conf_level) == 1L) {
    conf_level <- ci$conf_level
  }
  if (!is.numeric(conf_level) || conf_level <= 0 || conf_level >= 1) conf_level <- NULL
  method <- if ("method" %in% names(band)) single(as.character(band$method)) else NULL
  if (is.null(method) && is.character(ci$method) && length(ci$method) == 1L &&
      !is.na(ci$method)) {
    method <- ci$method
  }
  if (!is.null(method) && !nzchar(method)) method <- NULL
  list(conf_level = conf_level, method = method)
}

.pb_band_label <- function(info) {
  if (is.null(info$conf_level)) return("Confidence band")
  paste0(format(100 * info$conf_level, trim = TRUE), "% confidence band")
}

.pb_split_groups <- function(band) {
  if ("group" %in% names(band) && length(unique(band$group)) > 1L) {
    if (anyNA(band$group)) {
      stop("the group column of band must not contain missing values", call. = FALSE)
    }
    group <- as.character(band$group)
    split(band, factor(group, levels = unique(group)))
  } else if ("group" %in% names(band) && nrow(band) > 0L && !is.na(band$group[1])) {
    structure(list(band), names = as.character(band$group[1]))
  } else {
    list(Band = band)
  }
}

# Validate one group and return its time-sorted, complete rows.
.pb_clean_band <- function(b, label) {
  missing_cols <- setdiff(c("time", "lower", "upper"), names(b))
  if (length(missing_cols)) {
    stop(sprintf("band is missing column%s: %s",
                 if (length(missing_cols) > 1L) "s" else "",
                 paste(missing_cols, collapse = ", ")), call. = FALSE)
  }
  estimate <- if ("estimate" %in% names(b)) b$estimate else rep(NA_real_, nrow(b))
  for (col in list(list(b$time, "time"), list(b$lower, "lower"),
                   list(b$upper, "upper"), list(estimate, "estimate"))) {
    if (!is.numeric(col[[1]]) && !all(is.na(col[[1]]))) {
      stop(sprintf("column %s of band must be numeric", col[[2]]), call. = FALSE)
    }
  }
  if (any(!is.finite(b$time))) {
    stop(sprintf("group \"%s\" has missing or non-finite times", label), call. = FALSE)
  }
  b <- data.frame(time = as.numeric(b$time), estimate = as.numeric(estimate),
                  lower = as.numeric(b$lower), upper = as.numeric(b$upper))
  incomplete <- is.na(b$lower) | is.na(b$upper)
  if (any(incomplete)) {
    warning(sprintf("removed %d row%s with missing limits from group \"%s\"",
                    sum(incomplete), if (sum(incomplete) > 1L) "s" else "", label),
            call. = FALSE)
    b <- b[!incomplete, , drop = FALSE]
  }
  if (nrow(b) == 0L) {
    stop(sprintf("group \"%s\" has no rows with both limits available", label), call. = FALSE)
  }
  if (any(b$lower > b$upper + sqrt(.Machine$double.eps))) {
    stop(sprintf("group \"%s\" has a lower limit above its upper limit", label), call. = FALSE)
  }
  b <- b[order(b$time), , drop = FALSE]
  rownames(b) <- NULL
  b
}

.pb_fit_curve <- function(fit) {
  if (!inherits(fit, "survfit")) {
    stop("fit must be a survfit object or NULL", call. = FALSE)
  }
  if (!is.null(fit$strata) || is.matrix(fit$surv)) {
    stop("fit must contain a single survival curve", call. = FALSE)
  }
  n_censor <- if (is.null(fit$n.censor)) rep(0, length(fit$time)) else fit$n.censor
  list(time = c(0, fit$time), surv = c(1, fit$surv), censored = c(FALSE, n_censor > 0))
}

# Coordinates of a right-continuous step function (or a polyline).
.pb_path <- function(time, value, step) {
  if (!step || length(time) < 2L) return(list(x = time, y = value))
  m <- length(time)
  list(x = rep(time, each = 2L)[-1L], y = rep(value, each = 2L)[-(2L * m)])
}
