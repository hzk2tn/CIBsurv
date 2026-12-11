.band_transform <- function(s, w, transform) {
  
  if (transform == "linear") {
    
    lower <- s - w
    upper <- s + w
    
  } else if (transform == "log_log") {
    
    g <- log(-log(s))
    delta <- w / (s * abs(log(s)))
    lower <- exp(-exp(g + delta))
    upper <- exp(-exp(g - delta))
    
  } else if (transform == "arcsine") {
    
    g <- asin(sqrt(s))
    delta <- w / (2 * sqrt(s * (1 - s)))
    lower <- sin(pmax(0, g - delta))^2
    upper <- sin(pmin(pi / 2, g + delta))^2
    
  } else {
    stop("Unknown transformation.")
  }
  
  data.frame(
    lower = pmax(0, lower),
    upper = pmin(1, upper)
  )
}

# check whether the confidence level is valid
.band_check_level <- function(conf_level) {
  
  if (!is.numeric(conf_level) || length(conf_level) != 1 ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    
    stop("conf_level must be a single number between 0 and 1.")
  }
  
  invisible(NULL)
}

# extract information from a fitted Kaplan-Meier survival curve
.band_curve <- function(fit) {
  
  if (!inherits(fit, "survfit")) {
    stop("fit must be a survfit object.")
  }
  
  if (!identical(fit$type, "right") || inherits(fit, "survfitcox") ||
      inherits(fit, "survfitms") || is.matrix(fit$surv)) {
    
    stop("Only ordinary right-censored Kaplan-Meier curves are supported.")
  }
  
  if (length(fit$n) != 1) {
    stop("fit must contain a single survival curve.")
  }
  
  if (!is.null(fit$call$weights) || !is.null(fit$call$cluster) || isTRUE(fit$call$robust)) {
    
    stop("Weighted or clustered survival fits are not supported.")
  }
  
  time <- fit$time
  estimate <- fit$surv
  n <- fit$n
  n_risk <- fit$n.risk
  n_event <- fit$n.event
  
  if (!any(n_event > 0)) {
    stop("At least one observed event is required.")
  }
  
  km <- cumprod(1 - n_event / n_risk)
  
  if (!isTRUE(all.equal(estimate, km))) {
    stop("The survival estimate must use the Kaplan-Meier method.")
  }
  
  greenwood <- numeric(length(time))
  
  event <- n_event > 0
  
  # greenwood variance
  greenwood[event] <- n_event[event] / (n_risk[event] * (n_risk[event] - n_event[event]))
  
  sigma <- sqrt(cumsum(greenwood))
  
  list(time = time, estimate = estimate, sigma = sigma, n = n)
}

# determine and validate the confidence band time range
.band_range <- function(curves, time_range = NULL) {
  
  # identify the supported range for each curve
  valid_ranges <- lapply(curves, function(curve) {
    
    valid <- curve$estimate > 0 & curve$estimate < 1 & 
      is.finite(curve$sigma) & curve$sigma > 0
    
    if (!any(valid)) {
      stop("No valid time range is available for confidence bands.")
    }
    
    range(curve$time[valid])
  })
  
  # default to the common supported range
  if (is.null(time_range)) {
    
    lower <- max(sapply(valid_ranges, function(x) x[1]))
    upper <- min(sapply(valid_ranges, function(x) x[2]))
    
    time_range <- c(lower, upper)
  }
  
  # check the format of time_range
  if (!is.numeric(time_range) || length(time_range) != 2 || any(!is.finite(time_range))) {
    
    stop("time_range must contain two finite numeric endpoints.")
  }
  
  if (time_range[1] < 0 || time_range[1] >= time_range[2]) {
    
    stop("time_range must contain increasing, nonnegative endpoints.")
  }
  
  # check that the range is supported by every curve
  for (curve in curves) {
    
    if (time_range[2] > max(curve$time)) {
      
      stop("time_range extends beyond observed follow-up.")
    }
    
    grid <- .band_grid(curve, time_range)
    
    idx <- findInterval(grid, curve$time)
    
    if (any(idx == 0)) {
      
      stop("time_range starts before the first recorded time.")
    }
    
    s <- curve$estimate[idx]
    sigma <- curve$sigma[idx]
    
    if (any(s <= 0 | s >= 1 | !is.finite(sigma) | sigma <= 0)) {
      
      stop("time_range must have nondegenerate survival estimates.")
    }
  }
  
  time_range
}

# construct the time grid for confidence bands
.band_grid <- function(curve, time_range) {
  
  # select recorded times strictly inside the range
  inside <- curve$time[curve$time > time_range[1] & curve$time < time_range[2]]
  
  # include both endpoints
  grid <- sort(unique(c(time_range[1], inside, time_range[2])))
  grid
}

# calculate and transform confidence band limits
.band_compute <- function(curve, method, transform, conf_level, time_range, width_fun) {
  
  # construct the time grid
  time <- .band_grid(curve, time_range)
  
  # match the time grid to the survival curve
  idx <- findInterval(time, curve$time)
  
  # extract the corresponding survival estimates
  s <- curve$estimate[idx]
  sigma <- curve$sigma[idx]
  
  # calculate the un-transformed band half-widths
  w <- width_fun(s = s, sigma = sigma, n = curve$n, conf_level = conf_level)
  
  # check that the band calculation returned valid widths
  if (!is.numeric(w) || length(w) != length(s) || any(!is.finite(w)) || any(w < 0)) {
    
    stop("The band method returned invalid half-widths.")
  }
  
  # apply the selected transformation
  bounds <- .band_transform(s, w, transform)
  
  # return the results in a standardized format
  data.frame(
    time = time,
    estimate = s,
    lower = bounds$lower,
    upper = bounds$upper,
    method = method,
    conf_level = conf_level,
    transform = transform
  )
}

#' Simultaneous confidence bands for a survival curve
#'
#' Construct simultaneous confidence bands for a Kaplan-Meier
#' survival estimate using the Hall-Wellner or equal-precision
#' method.
#'
#' @param fit A survfit object containing a single, unweighted,
#'   right-censored Kaplan-Meier survival curve.
#' @param method Confidence band method: `"hall_wellner"` or
#'   `"equal_precision"`.
#' @param transform Transformation used to construct the band:
#'   `"log_log"` (default), `"linear"`, or `"arcsine"`.
#' @param conf_level Desired simultaneous confidence level,
#'   strictly between zero and one.
#' @param time_range Numeric vector of length two specifying
#'   the interval over which the confidence band is constructed.
#'   If NULL, the range of recorded times with nondegenerate
#'   survival estimates and positive finite Greenwood standard
#'   errors is used.
#'
#' @return A data frame containing the following columns:
#'   \describe{
#'     \item{time}{Evaluation time.}
#'     \item{estimate}{Kaplan-Meier survival estimate.}
#'     \item{lower}{Lower confidence band limit.}
#'     \item{upper}{Upper confidence band limit.}
#'     \item{method}{Confidence band method.}
#'     \item{conf_level}{Nominal confidence level.}
#'     \item{transform}{Transformation used.}
#'   }
#'
#' @details
#' Confidence bands are constructed over the specified time
#' interval using Greenwood variance estimates. The requested
#' endpoints are included, and survival estimates between
#' recorded times are evaluated as right-continuous step
#' functions.
#'
#' The current implementation requires survival estimates
#' strictly between zero and one and positive finite Greenwood
#' standard errors throughout the requested interval.
#'
#' Weighted, clustered, left-truncated, competing-risk, and
#' regression-based survival fits are not supported.
#'
#' The methods assume independent subjects and independent
#' right censoring. Coverage is asymptotic. Restricted-interval critical values
#' are computed from Brownian-bridge laws by numerical quadrature or a
#' finite-difference calculation. Calibration supports confidence levels from
#' 0.01 through 0.999; equal-precision logit Greenwood spans above 20 are not
#' supported. The routines target an empirical absolute critical-value accuracy
#' of 0.0002 using refinement checks and reject unresolved cases, including
#' some very narrow intervals. Refinement is not a rigorous error bound.
#'
#' @references
#' Hall, W. J. and Wellner, J. A. (1980).
#' Confidence bands for a survival curve from censored data.
#' Biometrika, 67(1), 133--143.
#'
#' Nair, V. N. (1984).
#' Confidence bands for survival functions with censored data:
#' a comparative study. Technometrics, 26(3), 265--275.
#'
#' @seealso [surv_diff_bands()]
#' @examples
#' fit <- survival::survfit(
#'   survival::Surv(time, status) ~ 1,
#'   data = survival::lung
#' )
#' conf_bands(fit, method = "equal_precision",
#'            time_range = c(100, 500))
#' @export
conf_bands <- function(fit, method = c("hall_wellner", "equal_precision"), 
                       transform = c("log_log", "linear", "arcsine"), 
                       conf_level = 0.95, time_range = NULL) {
  
  method <- match.arg(method)
  transform <- match.arg(transform)
  .band_check_level(conf_level)
  
  curve <- .band_curve(fit)
  
  time_range <- .band_range(list(curve), time_range)
  
  width_fun <- switch(method, hall_wellner = hall_wellner, equal_precision = equal_precision)
  
  .band_compute(curve, method, transform, conf_level, time_range, width_fun)
}
