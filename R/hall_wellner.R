#' Create Hall-Wellner confidence bands
#'
#' Compute the Hall-Wellner half-width on the survival-probability scale.
#' The critical value is computed for the Greenwood time interval covered by
#' the band, matching the restricted-interval Hall-Wellner definition. For a
#' restricted interval it is numerically approximated by deterministic
#' Markov-chain quadrature; the approximation has no rigorous error bound.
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

  a <- n * sigma^2 / (1 + n * sigma^2)
  a_range <- range(a)
  critical <- .band_hw_quantile(a_range[1], a_range[2], conf_level)
  critical * s * (1 + n * sigma^2) / sqrt(n)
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

# CDF of sup |B(u)| on a restricted interval [a_lower, a_upper]. The process
# is Markov between grid points; a Brownian-bridge crossing correction reduces
# the discretization error from monitoring only those grid points.
.band_hw_survival <- function(bound, a_lower, a_upper, nodes = 81L) {
  if (a_lower == 0 && a_upper == 1) return(.band_kolmogorov_cdf(bound))
  if (a_lower == a_upper && a_lower %in% c(0, 1)) return(1)

  # The fitted-curve path supplies strict interior endpoints. Clipping here
  # also lets direct use cover an interval that starts at 0 or ends at 1.
  a_lower <- max(a_lower, 1e-10)
  a_upper <- min(a_upper, 1 - 1e-10)
  logit_lower <- stats::qlogis(a_lower)
  logit_upper <- stats::qlogis(a_upper)
  span <- logit_upper - logit_lower
  if (span <= 1e-10) {
    variance <- a_lower * (1 - a_lower)
    return(2 * stats::pnorm(bound / sqrt(variance)) - 1)
  }

  steps <- as.integer(max(40, min(600, ceiling(span * 40))))
  u <- stats::plogis(seq(logit_lower, logit_upper, length.out = steps + 1L))
  x <- seq(-bound, bound, length.out = nodes)
  edges <- c(-bound, (x[-1] + x[-nodes]) / 2, bound)
  initial_sd <- sqrt(a_lower * (1 - a_lower))
  mass <- diff(stats::pnorm(edges / initial_sd))

  for (k in seq_len(steps)) {
    left <- u[k]
    right <- u[k + 1L]
    du <- right - left
    rho <- (1 - right) / (1 - left)
    sd_step <- sqrt(du * (1 - right) / (1 - left))

    transition <- matrix(0, nrow = nodes, ncol = nodes)
    for (i in seq_len(nodes)) {
      mean_i <- rho * x[i]
      probability <- diff(stats::pnorm((edges - mean_i) / sd_step))
      stay <- 1 - exp(-2 * (bound - x[i]) * (bound - x) / du) -
        exp(-2 * (bound + x[i]) * (bound + x) / du)
      transition[i, ] <- probability * pmax(0, stay)
    }
    mass <- drop(mass %*% transition)
  }

  max(0, min(1, sum(mass)))
}

.band_hw_quantile <- function(a_lower, a_upper, conf_level) {
  if (!is.finite(a_lower) || !is.finite(a_upper) ||
      a_lower < 0 || a_upper > 1 || a_lower > a_upper) {
    stop("the Hall-Wellner time range must lie in [0, 1].", call. = FALSE)
  }
  if (a_lower == 0 && a_upper == 1) {
    return(.band_kolmogorov_quantile(conf_level))
  }
  if (a_lower == a_upper) {
    if (a_lower %in% c(0, 1)) return(0)
    return(sqrt(a_lower * (1 - a_lower)) * stats::qnorm((1 + conf_level) / 2))
  }

  objective <- function(bound) {
    .band_hw_survival(bound, a_lower, a_upper) - conf_level
  }
  stats::uniroot(objective, interval = c(1e-5, 8), tol = 2e-5)$root
}
