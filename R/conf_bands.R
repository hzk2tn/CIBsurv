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