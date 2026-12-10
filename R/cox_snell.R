#' Cox-Snell residual diagnostic plot for a Cox model
#'
#' Calculates Cox-Snell residuals and plots their estimated cumulative
#' hazard against the residuals. A well-fitting model should produce
#' a curve that approximately follows the 45-degree line.
#'
#' @param model A fitted Cox proportional hazards model from [survival::coxph()].
#' @param plot Logical. If TRUE (default), produces the diagnostic plot.
#'
#' @return A list containing:
#' \describe{
#'   \item{residuals}{The Cox-Snell residuals.}
#'   \item{cumulative_hazard}{The fitted cumulative hazard object.}
#'   \item{plot_data}{A data frame of residuals and estimated cumulative hazard.}
#' }
#' @export
cox_snell <- function(model, plot = TRUE) {
  
  if (!inherits(model, "coxph")) {
    stop("model must be a coxph object.")
  }
  
  response <- stats::model.response(stats::model.frame(model))
  
  if (!inherits(response, "Surv") ||
      attr(response, "type") != "right") {
    stop("model must use a right-censored survival response.")
  }
  
  status <- response[, "status"]
  
  if (sum(status == 1, na.rm = TRUE) == 0) {
    stop("The model must contain at least one observed event.")
  }
  
  martingale <- stats::residuals(model, type = "martingale")
  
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