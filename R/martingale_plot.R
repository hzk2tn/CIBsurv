#' Martingale residual plot for covariate functional form
#'
#' Plots martingale residuals from a Cox model that excludes a covariate
#' against that covariate. A smoother that looks roughly linear suggests the
#' covariate can enter the model linearly; curvature suggests a transformation.
#'
#' @param fit A [survival::coxph()] fit that does NOT include `x`
#'   (a null model or one with other covariates). Ordinary and counting-process
#'   models, stratification, and weights are supported; multistate models are not.
#' @param x Numeric covariate for the retained model-frame rows, in the same
#'   order. If named, names must match the retained row identifiers exactly.
#' @param smooth Logical; add a lowess smoother?
#' @param xlab,ylab Axis labels.
#' @param ... Further arguments passed to [graphics::plot()].
#'
#' @details Rows correspond to the observations retained in the fitted model
#'   for both `na.omit` and `na.exclude`. Apply the model's subset and missing
#'   data exclusions to `x` first; unnamed vectors cannot be checked for
#'   correct ordering. Counting-process fits return one row per retained
#'   interval. Missing or non-finite pairs are omitted from the plot and
#'   smoother, with a warning, but retained in the returned data. LOWESS is
#'   omitted with a warning when fewer than three finite pairs or fewer than
#'   two distinct x values are available. The smoother is exploratory and
#'   does not by itself prove a particular transformation is appropriate.
#' @return Invisibly, a data frame with columns `x` and `martingale`.
#' @examples
#' d <- survival::lung
#' fit <- survival::coxph(survival::Surv(time, status == 2) ~ 1, data = d)
#' diagnostic <- martingale_plot(fit, d$age, xlab = "Age")
#' head(diagnostic)
#' @export
martingale_plot <- function(fit, x, smooth = TRUE,
                            xlab = deparse(substitute(x)),
                            ylab = "Martingale residual", ...) {
  frame <- .residual_diagnostic_model(fit)
  .residual_diagnostic_smooth(smooth)
  res <- .residual_diagnostic_residuals(fit, "martingale", frame)
  if (!is.numeric(x) || !is.null(dim(x))) stop("`x` must be a numeric vector.", call. = FALSE)
  if (length(x) != length(res)) {
    stop("`x` must have the same length as the residuals (", length(res),
         "). Apply the fit's subset and missing-data exclusions to `x`.",
         call. = FALSE)
  }
  if (!is.null(names(x)) && !identical(names(x), rownames(frame))) {
    stop("`x` names must match retained model observation identifiers in order.", call. = FALSE)
  }
  .residual_diagnostic_plot(x, res, smooth, xlab, ylab, ...)
  invisible(data.frame(x = x, martingale = res, row.names = rownames(frame)))
}
