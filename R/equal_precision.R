#' Create equal-precision confidence bands
#'
#' Compute the equal-precision half-width on the survival-probability scale.
#' The critical value is calculated for the observed Greenwood time interval,
#' and is numerically approximated so confidence levels need not be restricted
#' to published tables. The deterministic Markov-chain quadrature has no
#' rigorous numerical error bound.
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

# On logit(a), B(a) / sqrt(a(1-a)) is a stationary Ornstein-Uhlenbeck
# process with correlation exp(-|delta|/2). Approximate its continuous-time
# boundary-crossing probability by a deterministic Markov-chain quadrature.
# The discretization is intentionally internal and deterministic; it avoids
# restricting users to the confidence levels and endpoint grids in EP tables.
.band_ep_survival <- function(bound, span, nodes = 81L, steps = NULL) {
  if (!is.numeric(nodes) || length(nodes) != 1L || !is.finite(nodes) ||
      nodes < 3 || nodes != floor(nodes)) {
    stop("nodes must be an integer of at least 3.", call. = FALSE)
  }
  if (!is.null(steps) && (!is.numeric(steps) || length(steps) != 1L ||
      !is.finite(steps) || steps < 1 || steps != floor(steps))) {
    stop("steps must be a positive integer.", call. = FALSE)
  }
  if (span <= 1e-10) {
    return(2 * stats::pnorm(bound) - 1)
  }

  if (is.null(steps)) steps <- max(40, min(600, ceiling(span * 40)))
  steps <- as.integer(steps)
  dt <- span / steps
  rho <- exp(-dt / 2)
  sd_step <- sqrt(-expm1(-dt))

  x <- seq(-bound, bound, length.out = nodes)
  edges <- c(-bound, (x[-1] + x[-nodes]) / 2, bound)
  initial <- diff(stats::pnorm(edges))

  transition <- matrix(0, nrow = nodes, ncol = nodes)
  for (i in seq_len(nodes)) {
    mean_i <- rho * x[i]
    probability <- diff(stats::pnorm((edges - mean_i) / sd_step))

    # A bridge correction accounts approximately for excursions across either
    # boundary between adjacent grid points, which point-only monitoring misses.
    stay <- 1 - exp(-2 * (bound - x[i]) * (bound - x) / sd_step^2) -
      exp(-2 * (bound + x[i]) * (bound + x) / sd_step^2)
    transition[i, ] <- probability * pmax(0, stay)
  }

  mass <- initial
  for (i in seq_len(steps)) mass <- drop(mass %*% transition)
  max(0, min(1, sum(mass)))
}

.band_ep_quantile <- function(a_lower, a_upper, conf_level, nodes = 81L, steps = NULL) {
  if (!is.finite(a_lower) || !is.finite(a_upper) ||
      a_lower <= 0 || a_upper >= 1 || a_lower > a_upper) {
    stop("the equal-precision time range must lie strictly inside (0, 1).", call. = FALSE)
  }

  span <- stats::qlogis(a_upper) - stats::qlogis(a_lower)
  if (span <= 1e-10) return(stats::qnorm((1 + conf_level) / 2))

  objective <- function(bound) {
    .band_ep_survival(bound, span, nodes = nodes, steps = steps) - conf_level
  }
  stats::uniroot(objective, interval = c(1e-5, 12), tol = 2e-5)$root
}
