#' Deviance residual diagnostics for a Cox model
#'
#' Plots deviance residuals from a fitted Cox model against the linear
#' predictor (or observation index) to check for outliers and poor fit.
#'
#' @param fit A fitted model from [survival::coxph()].
#' @param against Either `"linear.predictor"` (default) or `"index"`.
#' @param smooth Logical; add a lowess smoother?
#' @param ... Further arguments passed to [graphics::plot()].
#'
#' @details Deviance residuals are a symmetrised transformation of martingale
#'   residuals and should scatter roughly symmetrically around zero.
#'   Observations with |residual| above about 2-3 deserve a closer look.
#'
#' @return Invisibly, a data frame with columns `x` and `deviance`.
#' @export
deviance_plot <- function(fit, against = c("linear.predictor", "index"),
                          smooth = TRUE, ...) {
  if (!inherits(fit, "coxph")) stop("`fit` must be a coxph object.", call. = FALSE)
  against <- match.arg(against)

  res <- stats::residuals(fit, type = "deviance")
  x <- if (against == "linear.predictor") {
    stats::predict(fit, type = "lp")
  } else {
    seq_along(res)
  }

  graphics::plot(x, res, xlab = against, ylab = "Deviance residual", ...)
  graphics::abline(h = 0, lty = 2)
  if (smooth) graphics::lines(stats::lowess(x, res), col = "red", lwd = 2)

  invisible(data.frame(x = x, deviance = res))
}
