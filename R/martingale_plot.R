#' Martingale residual plot for covariate functional form
#'
#' Plots martingale residuals from a Cox model that excludes a covariate
#' against that covariate. A smoother that looks roughly linear suggests the
#' covariate can enter the model linearly; curvature suggests a transformation.
#'
#' @param fit A [survival::coxph()] fit that does NOT include `x`
#'   (a null model, `Surv(time, status) ~ 1`, or one with other covariates).
#' @param x Numeric covariate, same length as the data used in `fit`.
#' @param smooth Logical; add a lowess smoother?
#' @param xlab Label for the x-axis.
#' @param ... Further arguments passed to [graphics::plot()].
#'
#' @return Invisibly, a data frame with columns `x` and `martingale`.
#' @export
martingale_plot <- function(fit, x, smooth = TRUE,
                            xlab = deparse(substitute(x)), ...) {
  if (!inherits(fit, "coxph")) stop("`fit` must be a coxph object.", call. = FALSE)
  res <- stats::residuals(fit, type = "martingale")
  if (length(x) != length(res)) {
    stop("`x` must have the same length as the residuals (", length(res),
         "). Rows dropped for missing data in `fit` must be dropped from `x`.",
         call. = FALSE)
  }

  graphics::plot(x, res, xlab = xlab, ylab = "Martingale residual", ...)
  graphics::abline(h = 0, lty = 2)
  if (smooth) graphics::lines(stats::lowess(x, res), col = "red", lwd = 2)

  invisible(data.frame(x = x, martingale = res))
}
