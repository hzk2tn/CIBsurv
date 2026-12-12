#' Deviance residual diagnostics for a Cox model
#'
#' Plots deviance residuals from a fitted Cox model against the linear
#' predictor (or observation index) to check for outliers and poor fit.
#'
#' @param fit A fitted ordinary or counting-process [survival::coxph()] model.
#'   Stratification and observation weights are supported; multistate models
#'   are not supported.
#' @param against Either `"linear.predictor"` (default) or `"index"`.
#' @param smooth Logical; add a lowess smoother?
#' @param xlab,ylab Axis labels.
#' @param ... Further arguments passed to [graphics::plot()].
#'
#' @details Deviance residuals are a symmetrised transformation of martingale
#'   residuals and should scatter roughly symmetrically around zero.
#'   Large residuals may warrant closer inspection, but are not a formal test.
#'   Rows represent observations retained in the fitted model, in model-frame
#'   order, for both `na.omit` and `na.exclude`; counting-process fits have one
#'   row per retained interval. Missing or non-finite pairs are omitted from
#'   the plot and smoother, with a warning, but remain in the returned data.
#'   LOWESS is omitted with a warning when fewer than three finite pairs or
#'   fewer than two distinct x values are available.
#'
#' @return Invisibly, a data frame with columns `x` and `deviance`.
#' @examples
#' fit <- survival::coxph(survival::Surv(time, status == 2) ~ age + sex,
#'                        data = survival::lung)
#' diagnostic <- deviance_plot(fit, smooth = FALSE)
#' head(diagnostic)
#' @export
deviance_plot <- function(fit, against = c("linear.predictor", "index"),
                          smooth = TRUE, xlab = against,
                          ylab = "Deviance residual", ...) {
  frame <- .residual_diagnostic_model(fit)
  .residual_diagnostic_smooth(smooth)
  against <- match.arg(against)

  res <- .residual_diagnostic_residuals(fit, "deviance", frame)
  x <- if (against == "linear.predictor") {
    predicted <- stats::predict(fit, type = "lp")
    if (length(predicted) != nrow(frame) && inherits(fit$na.action, "exclude")) {
      predicted <- predicted[-as.integer(fit$na.action)]
    }
    predicted
  } else {
    seq_along(res)
  }
  if (!is.numeric(x) || length(x) != nrow(frame)) {
    stop("Could not align linear predictors with retained observations.", call. = FALSE)
  }
  .residual_diagnostic_plot(x, res, smooth, xlab, ylab, ...)
  invisible(data.frame(x = x, deviance = res, row.names = rownames(frame)))
}
