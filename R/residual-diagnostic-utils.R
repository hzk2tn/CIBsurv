.residual_diagnostic_model <- function(fit) {
  if (!inherits(fit, "coxph")) stop("`fit` must be a coxph object.", call. = FALSE)
  if (inherits(fit, "coxphms")) stop("Multistate Cox models are not supported.", call. = FALSE)
  frame <- stats::model.frame(fit)
  response <- stats::model.response(frame)
  if (!inherits(response, "Surv") || !attr(response, "type") %in% c("right", "counting")) {
    stop("`fit` must have a right-censored or counting-process Cox response.", call. = FALSE)
  }
  frame
}

.residual_diagnostic_smooth <- function(smooth) {
  if (!is.logical(smooth) || length(smooth) != 1L || is.na(smooth)) {
    stop("`smooth` must be TRUE or FALSE.", call. = FALSE)
  }
}

.residual_diagnostic_residuals <- function(fit, type, frame) {
  res <- stats::residuals(fit, type = type)
  if (length(res) != nrow(frame) && inherits(fit$na.action, "exclude")) {
    res <- res[-as.integer(fit$na.action)]
  }
  if (!is.numeric(res) || !is.null(dim(res)) || length(res) != nrow(frame)) {
    stop("Could not align residuals with the observations retained in the fit.", call. = FALSE)
  }
  ids <- rownames(frame)
  if (!is.null(names(res)) && !identical(names(res), ids)) {
    stop("Residual identifiers do not match the fitted model observations.", call. = FALSE)
  }
  res
}

.residual_diagnostic_plot <- function(x, y, smooth, xlab, ylab, ...) {
  keep <- is.finite(x) & is.finite(y)
  if (!any(keep)) stop("No finite observation pairs are available to plot.", call. = FALSE)
  if (any(!keep)) warning(sum(!keep), " non-finite observation pair(s) omitted from the plot and smoother.", call. = FALSE)
  graphics::plot(x[keep], y[keep], xlab = xlab, ylab = ylab, ...)
  graphics::abline(h = 0, lty = 2)
  if (smooth) {
    if (sum(keep) < 3L || length(unique(x[keep])) < 2L) {
      warning("LOWESS requires at least three finite pairs and two distinct x values; smoother omitted.", call. = FALSE)
    } else {
      graphics::lines(stats::lowess(x[keep], y[keep]), col = "red", lwd = 2)
    }
  }
}
