#' Cox-Snell residual diagnostic plot for a Cox model
#'
#' Calculates Cox-Snell residuals and plots their estimated cumulative
#' hazard against the residuals. A well-fitting model should produce
#' a curve that approximately follows the 45-degree line.
#' Departures can indicate lack of fit, but the plot alone does not identify
#' the cause or prove that a model is correct.
#'
#' @param model A fitted unweighted Cox proportional hazards model from
#'   [survival::coxph()] with an ordinary right-censored response. Stratified
#'   models and explicitly supplied unit weights are supported; non-unit
#'   observation weights are not supported.
#' @param plot Logical. If TRUE (default), produces the diagnostic plot.
#'
#' @return A list containing:
#' \describe{
#'   \item{residuals}{Cox-Snell residuals for observations retained in the
#'     fit, in model-frame order, with identifiers when available. This is the
#'     same convention for models fitted with `na.omit` and `na.exclude`.}
#'   \item{cumulative_hazard}{A `survfit` object estimating the residual
#'     cumulative hazard, accounting for censoring.}
#'   \item{plot_data}{A data frame containing the residual time points and
#'     estimated cumulative hazards used in the plot, including censoring times.}
#' }
#' @examples
#' if (requireNamespace("survival", quietly = TRUE)) {
#'   fit <- survival::coxph(survival::Surv(time, status == 2) ~ age + sex,
#'                          data = survival::lung)
#'   diagnostic <- cox_snell(fit, plot = FALSE)
#'   head(diagnostic$plot_data)
#' }
#' @export
cox_snell <- function(model, plot = TRUE) {
  
  if (!inherits(model, "coxph")) {
    stop("model must be a coxph object.")
  }
  
  frame <- stats::model.frame(model)
  response <- stats::model.response(frame)
  
  if (!inherits(response, "Surv") ||
      attr(response, "type") != "right") {
    stop("model must use a right-censored survival response.")
  }

  weights <- stats::model.weights(frame)
  if ((!is.null(model$weights) && any(model$weights != 1)) ||
      (!is.null(weights) && any(weights != 1))) {
    stop("cox_snell currently supports only unweighted models or unit observation weights.",
         call. = FALSE)
  }
  
  status <- response[, "status"]
  
  if (sum(status == 1, na.rm = TRUE) == 0) {
    stop("The model must contain at least one observed event.")
  }
  
  martingale <- stats::residuals(model, type = "martingale")
  if (length(martingale) != length(status) && inherits(model$na.action, "exclude")) {
    omitted <- as.integer(model$na.action)
    if (length(omitted) && all(omitted >= 1L & omitted <= length(martingale))) {
      martingale <- martingale[-omitted]
    }
  }
  
  if (length(martingale) != length(status)) {
    stop("Could not match model residuals to the model response.")
  }
  
  cs_residuals <- status - martingale
  
  cs_fit <- survival::survfit(
    survival::Surv(cs_residuals, status) ~ 1
  )
  
  plot_data <- data.frame(
    residual = cs_fit$time,
    cumulative_hazard = cs_fit$cumhaz
  )
  
  if (plot) {
    graphics::plot(
      plot_data$residual,
      plot_data$cumulative_hazard,
      type = "s",
      xlab = "Cox-Snell residuals",
      ylab = "Estimated cumulative hazard"
    )
    
    graphics::abline(
      a = 0,
      b = 1,
      col = "red",
      lty = 2
    )
  }
  
  result <- list(
    residuals = cs_residuals,
    cumulative_hazard = cs_fit,
    plot_data = plot_data
  )
  
  class(result) <- "cox_snell"
  
  return(result)
}
