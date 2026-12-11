#' Create equal-precision confidence bands
#'
#' Compute the equal-precision half-width on the survival-probability scale.
#' The critical value is calculated for the observed Greenwood time interval,
#' and is numerically approximated so confidence levels need not be restricted
#' to published tables. A killed Ornstein-Uhlenbeck finite-difference
#' calculation is checked by grid refinement; this is not a rigorous
#' numerical error bound.
#'
#' @param s Survival probability estimates strictly between zero and one.
#' @param sigma Greenwood standard errors of the log survival estimates.
#' @param n Positive sample size.
#' @param conf_level Confidence level between zero and one.
#' @return A numeric vector of half-widths on the survival-probability scale.
#' @references Nair, V. N. (1984). Confidence bands for survival functions
#'   with censored data: a comparative study. Technometrics, 26(3), 265--275.
#' @keywords internal
equal_precision <- function(s, sigma, n, conf_level) {
  .band_validate_inputs(s, sigma, n, conf_level)

  clock <- .band_greenwood_clock(sigma, n)
  a_range <- range(clock$a)
  critical <- .band_ep_quantile(a_range[1], a_range[2], conf_level)

  width <- critical * s * sigma
  if (any(!is.finite(width))) {
    stop("the calculated equal-precision widths are not finite.", call. = FALSE)
  }
  width
}

# The standardized Brownian bridge becomes a stationary OU process on the
# logit time scale. Its exit probability is evaluated using the killed OU
# generator and convergence-checked grid refinement.
.band_ep_survival <- function(bound, span, nodes = 81L, steps = NULL) {
  if (!is.numeric(nodes) || length(nodes) != 1L || !is.finite(nodes) ||
      nodes < 3 || nodes != floor(nodes)) stop("nodes must be an integer of at least 3.")
  if (!is.null(steps) && (!is.numeric(steps) || length(steps) != 1L ||
      !is.finite(steps) || steps < 1 || steps != floor(steps))) stop("steps must be a positive integer.")
  if (span == 0) return(2 * stats::pnorm(bound) - 1)
  .band_ou_probability(bound, span, as.integer(nodes))
}

.band_ep_quantile <- function(a_lower, a_upper, conf_level, nodes = NULL, steps = NULL) {
  if (!is.null(nodes) || !is.null(steps)) {
    stop("manual grid settings are not supported for convergence-checked critical values.")
  }
  if (!is.finite(a_lower) || !is.finite(a_upper) ||
      a_lower <= 0 || a_upper >= 1 || a_lower > a_upper) {
    stop("the equal-precision time range must lie strictly inside (0, 1).")
  }
  .band_numerical_level(conf_level)
  span <- stats::qlogis(a_upper) - stats::qlogis(a_lower)
  if (!is.finite(span) || span > 20) stop("equal-precision Greenwood span exceeds the validated numerical range (20).")
  point <- stats::qnorm((1 + conf_level) / 2)
  if (span == 0) return(point)
  # OU_t = exp(-t/2) (OU_0 + W(exp(t)-1)); reflection bounds
  # provide a small-interval bracket without a spatial-grid approximation.
  eps <- 4 * stats::pnorm(-7)
  if (conf_level + eps < 1 && span < 1) {
    upper <- stats::qnorm((1 + conf_level + eps) / 2) + 7 * sqrt(expm1(span))
    if (upper - point <= 2 * .band_accuracy) return((upper + point) / 2)
  }
  solve <- function(n) {
    stats::uniroot(function(x) .band_ou_probability(x, span, n) - conf_level,
                   c(max(1e-5, point * .9), 8), tol = 2e-6)$root
  }
  # Second-order extrapolation is itself checked on successive grids.
  q1 <- solve(60L); q2 <- solve(120L); q3 <- solve(240L)
  e1 <- q2 + (q2 - q1) / 3; e2 <- q3 + (q3 - q2) / 3
  if (abs(e2 - e1) <= .band_accuracy / 2) return(e2)
  q4 <- solve(480L); e3 <- q4 + (q4 - q3) / 3
  if (abs(e3 - e2) <= .band_accuracy / 2) return(e3)
  q5 <- solve(960L); e4 <- q5 + (q5 - q4) / 3
  if (abs(e4 - e3) <= .band_accuracy / 2) return(e4)
  stop("equal-precision critical value did not converge to the numerical accuracy target; choose a less narrow or less extreme interval.", call. = FALSE)
}
