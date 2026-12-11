.band_difference <- function(b1, b2, method, transform,
                             conf_level, component_level) {
  
  time <- sort(unique(c(b1$time, b2$time)))
  i <- findInterval(time, b1$time)
  j <- findInterval(time, b2$time)
  
  data.frame(
    time = time,
    estimate = b1$estimate[i] - b2$estimate[j],
    lower = pmax(-1, b1$lower[i] - b2$upper[j]),
    upper = pmin(1, b1$upper[i] - b2$lower[j]),
    method = method,
    conf_level = conf_level,
    transform = transform,
    group = "fit1 - fit2",
    component_conf_level = component_level,
    adjustment = "bonferroni"
  )
}

#' Simultaneous confidence bands for survival differences
#'
#' Construct simultaneous confidence bands for the difference
#' between two Kaplan-Meier survival functions using
#' Bonferroni-adjusted component confidence bands.
#'
#' @param fit1,fit2 survfit objects, each containing a single,
#'   unweighted, right-censored Kaplan-Meier survival curve.
#' @param method Method used to construct the component bands:
#'   `"hall_wellner"` or `"equal_precision"`.
#' @param transform Transformation applied to the component
#'   survival bands: `"log_log"`, `"linear"`, or `"arcsine"`.
#' @param conf_level Desired nominal simultaneous confidence
#'   level for the difference band.
#' @param time_range Numeric vector of length two specifying
#'   the common interval over which the bands are constructed.
#'   If NULL, the intersection of the default supported
#'   intervals of both curves is used.
#'
#' @return A data frame containing time, estimate, lower, upper,
#'   method, conf_level, transform, group, component_conf_level,
#'   and adjustment. The estimate represents the first survival
#'   curve minus the second survival curve.
#'
#' @details
#' For a desired confidence level of 1 - alpha, each component
#' survival band is constructed at confidence level
#' 1 - alpha / 2.
#'
#' The difference band is formed by subtracting the upper bound
#' of the second component band from the lower bound of the
#' first, and the lower bound of the second component band from
#' the upper bound of the first.
#'
#' Both component bands are evaluated over a common time
#' interval. Their time grids are combined, and the corresponding
#' step-function estimates and limits are aligned.
#'
#' This is a conservative Bonferroni construction rather than
#' a direct two-sample Hall-Wellner or equal-precision band.
#' The nominal coverage is subject to the asymptotic validity
#' and numerical accuracy of the component bands.
#' Since the component calibration supports levels through 0.999, the
#' difference-band confidence level cannot exceed 0.998.
#'
#' The transformation is applied to each component survival
#' band, not directly to the difference.
#'
#' See [conf_bands()] for assumptions and supported model types.
#'
#' @seealso [conf_bands()]
#' @examples
#' fit1 <- survival::survfit(
#'   survival::Surv(time, status) ~ 1,
#'   data = subset(survival::lung, sex == 1)
#' )
#' fit2 <- survival::survfit(
#'   survival::Surv(time, status) ~ 1,
#'   data = subset(survival::lung, sex == 2)
#' )
#' surv_diff_bands(fit1, fit2,
#'                 method = "equal_precision",
#'                 time_range = c(100, 500))
#' @export
surv_diff_bands <- function(fit1, fit2,
                            method = c("hall_wellner", "equal_precision"),
                            transform = c("log_log", "linear", "arcsine"),
                            conf_level = 0.95, time_range = NULL) {
  
  method <- match.arg(method)
  transform <- match.arg(transform)
  
  .band_check_level(conf_level)
  
  time_range <- .band_range(list(.band_curve(fit1), .band_curve(fit2)), time_range)
  
  component_level <- 1 - (1 - conf_level) / 2
  
  b1 <- conf_bands(fit1, method = method, transform = transform, 
                   conf_level = component_level, time_range = time_range)
  
  b2 <- conf_bands(fit2, method = method, transform = transform,
                   conf_level = component_level, time_range = time_range)
  
  .band_difference(b1, b2, method, transform, conf_level, component_level)
}
