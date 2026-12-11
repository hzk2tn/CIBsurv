#' Create Hall-Wellner confidence bands
#'
#' Compute the Hall-Wellner half-width on the survival-probability scale.
#' The critical value is computed for the Greenwood time interval covered by
#' the band, matching the restricted-interval Hall-Wellner definition. For a
#' restricted interval it is numerically evaluated using a reflected killed
#' Brownian transition density and conditional quadrature. The refinement
#' check is not a rigorous numerical error bound.
#'
#' @param s Survival probability estimates strictly between zero and one.
#' @param sigma Greenwood standard errors of the log survival estimates.
#' @param n Positive sample size.
#' @param conf_level Confidence level between zero and one.
#' @return A numeric vector of half-widths on the survival-probability scale.
#' @references Hall, W. J. and Wellner, J. A. (1980). Confidence bands for a
#'   survival curve from censored data. Biometrika, 67(1), 133--143.
#' @keywords internal
hall_wellner <- function(s, sigma, n, conf_level) {
  .band_validate_inputs(s, sigma, n, conf_level)

  clock <- .band_greenwood_clock(sigma, n)
  a_range <- range(clock$a)
  critical <- .band_hw_quantile(a_range[1], a_range[2], conf_level)
  width <- critical * s * (1 + clock$variance) / sqrt(n)
  if (any(!is.finite(width))) {
    stop("the calculated Hall-Wellner widths are not finite.", call. = FALSE)
  }
  width
}

.band_validate_inputs <- function(s, sigma, n, conf_level) {
  if (!is.numeric(s) || !length(s) || any(!is.finite(s)) || any(s <= 0 | s >= 1)) {
    stop("s must contain finite survival probabilities strictly between 0 and 1.", call. = FALSE)
  }
  if (!is.numeric(sigma) || length(sigma) != length(s) ||
      any(!is.finite(sigma)) || any(sigma <= 0)) {
    stop("sigma must contain positive finite values matching s.", call. = FALSE)
  }
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n <= 0) {
    stop("n must be a single positive finite number.", call. = FALSE)
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    stop("conf_level must be a single number between 0 and 1.", call. = FALSE)
  }
  invisible(NULL)
}

.band_greenwood_clock <- function(sigma, n) {
  variance <- n * sigma^2
  a <- variance / (1 + variance)
  if (any(!is.finite(variance)) || any(variance <= 0) ||
      any(!is.finite(a)) || any(a <= 0 | a >= 1)) {
    stop("n and sigma must yield finite, nondegenerate Greenwood time values.", call. = FALSE)
  }
  list(variance = variance, a = a)
}

# Two-sided Kolmogorov distribution for sup |B(u)|, B a standard Brownian
# bridge. Inverting the convergent alternating series allows any confidence
# level, instead of only the 90%, 95%, and 99% values commonly tabulated.
.band_kolmogorov_cdf <- function(x) {
  if (x <= 0) return(0)

  k <- seq_len(ceiling(8 / x))
  terms <- exp(-2 * k^2 * x^2)
  value <- 1 - 2 * sum((-1)^(k - 1) * terms)
  max(0, min(1, value))
}

.band_kolmogorov_quantile <- function(conf_level) {
  stats::uniroot(
    function(x) .band_kolmogorov_cdf(x) - conf_level,
    interval = c(1e-5, 8), tol = 1e-10
  )$root
}

# The survival probability is calculated from the exact reflected, killed
# Brownian transition density and conditional endpoint quadrature.
.band_hw_survival <- function(bound, a_lower, a_upper, nodes = 81L, steps = NULL) {
  if (!is.numeric(nodes) || length(nodes) != 1L || !is.finite(nodes) ||
      nodes < 3 || nodes != floor(nodes)) stop("nodes must be an integer of at least 3.")
  if (!is.null(steps) && (!is.numeric(steps) || length(steps) != 1L ||
      !is.finite(steps) || steps < 1 || steps != floor(steps))) stop("steps must be a positive integer.")
  if (a_lower == 0 && a_upper == 1) return(.band_kolmogorov_cdf(bound))
  if (a_lower == a_upper) {
    if (a_lower %in% c(0, 1)) return(1)
    return(2 * stats::pnorm(bound / sqrt(a_lower * (1 - a_lower))) - 1)
  }
  if (a_lower > 1 - a_upper) {
    old <- a_lower; a_lower <- 1 - a_upper; a_upper <- 1 - old
  }
  .band_hw_conditional_probability(bound, a_lower, a_upper, as.integer(nodes))
}

.band_hw_quantile <- function(a_lower, a_upper, conf_level, nodes = NULL, steps = NULL) {
  if (!is.null(nodes) || !is.null(steps)) {
    stop("manual grid settings are not supported for convergence-checked critical values.")
  }
  if (!is.finite(a_lower) || !is.finite(a_upper) ||
      a_lower < 0 || a_upper > 1 || a_lower > a_upper) {
    stop("the Hall-Wellner time range must lie in [0, 1].")
  }
  .band_numerical_level(conf_level)
  if (a_lower == 0 && a_upper == 1) return(.band_kolmogorov_quantile(conf_level))
  if (a_lower == a_upper) {
    if (a_lower %in% c(0, 1)) return(0)
    return(sqrt(a_lower * (1 - a_lower)) * stats::qnorm((1 + conf_level) / 2))
  }
  if (a_lower > 1 - a_upper) {
    old <- a_lower; a_lower <- 1 - a_upper; a_upper <- 1 - old
  }
  dt <- a_upper - a_lower
  point <- stats::qnorm((1 + conf_level) / 2) *
    sqrt(max(a_lower * (1 - a_lower), a_upper * (1 - a_upper)))
  # The bridge conditional on B(a) is a scaled time-changed Brownian motion.
  # A reflection bound brackets very short intervals around the point limit.
  eps <- 4 * stats::pnorm(-7)
  if (a_upper < 1 && conf_level + eps < 1) {
    upper <- stats::qnorm((1 + conf_level + eps) / 2) * sqrt(a_lower * (1 - a_lower)) +
      7 * sqrt(dt * (1 - a_lower) / (1 - a_upper))
    if (upper >= point && upper - point <= 2 * .band_accuracy) return((point + upper) / 2)
  }
  if (dt < 1e-12) stop("Hall-Wellner interval is too narrow for reliable numerical calibration.")
  solve <- function(n) {
    f <- function(x) .band_hw_conditional_probability(x, a_lower, a_upper, n) - conf_level
    lo <- max(1e-8, point * .99); hi <- max(2 * lo, 1e-6)
    while (f(hi) < 0 && hi < 4) hi <- hi * 1.5
    stats::uniroot(f, c(lo, hi), tol = 2e-6)$root
  }
  required <- ceiling(sqrt(8 * max(point, 1e-6) / sqrt(dt)))
  grids <- c(40L, 80L, 160L, 320L, 640L)
  if (required > max(grids)) stop("Hall-Wellner interval is too narrow for reliable numerical calibration.", call. = FALSE)
  previous <- NULL
  for (n in grids) {
    current <- tryCatch(solve(n), error = function(e) NA_real_)
    if (!is.null(previous) && n >= required && is.finite(current) && is.finite(previous) &&
        abs(current - previous) <= .band_accuracy / 2) return(current)
    previous <- current
  }
  stop("Hall-Wellner critical value did not converge to the numerical accuracy target; choose a less extreme interval.", call. = FALSE)
}
