#' Simulate independently right-censored survival data
#'
#' Generate independent event times and independent exponential censoring
#' times. The censoring target is a population probability, not a fixed sample
#' fraction. Use `set.seed()` before calling this function for reproducibility;
#' the function advances the caller's random-number stream.
#'
#' @param n Positive integer sample size.
#' @param distribution Event-time distribution: `"exponential"` or `"weibull"`.
#' @param scale Positive, finite event-time scale. The exponential rate is
#'   `1 / scale`; Weibull survival is `exp(-(t / scale)^shape)`.
#' @param shape Weibull shape in `[0.1, 10]`. Values below, equal to, and above
#'   one give decreasing, constant, and increasing hazards. Must be 1 for the
#'   exponential distribution.
#' @param censoring Expected censoring proportion. Use 0 for no censoring.
#'   Otherwise, for Weibull, it must lie in `[1e-6, 1 - 1e-6]`; for the
#'   exponential distribution it must be strictly less than 1.
#'
#' @return A data frame with `time` (observed time), `status` (1 for event,
#'   0 for censoring), `event_time`, and `censor_time` (infinite when censoring
#'   is disabled). The `simulation` attribute records the distribution, scale,
#'   shape, target and realized censoring proportions, and censoring rate.
#'   The true survival function is `exp(-t / scale)` for exponential events and
#'   `exp(-(t / scale)^shape)` for Weibull events, for `t >= 0`.
#'
#' @details For exponential events with rate `1 / scale`, the censoring rate
#'   is `censoring / (scale * (1 - censoring))`. For Weibull events, the
#'   dimensionless censoring rate is found by numerical integration and root
#'   finding. Extreme parameter combinations that cannot be represented or
#'   calibrated reliably are rejected. The event and censoring distributions
#'   are independent and there are no covariates or administrative censoring.
#'
#' @examples
#' set.seed(17)
#' dat <- sim_survival(100, distribution = "weibull", scale = 2,
#'                     shape = 1.5, censoring = 0.3)
#' if (requireNamespace("survival", quietly = TRUE)) {
#'   fit <- survival::survfit(survival::Surv(time, status) ~ 1, data = dat)
#' }
#' @export
sim_survival <- function(n, distribution = c("exponential", "weibull"),
                         scale = 1, shape = 1, censoring = 0) {
  scalar <- function(x) is.numeric(x) && length(x) == 1L && !is.na(x) && is.finite(x)
  if (!scalar(n) || n < 1 || n != floor(n) || n > .Machine$integer.max) {
    stop("n must be a positive integer within R's integer range", call. = FALSE)
  }
  distribution <- match.arg(distribution)
  if (!scalar(scale) || scale <= 0) stop("scale must be positive and finite", call. = FALSE)
  if (!scalar(shape) || shape < 0.1 || shape > 10) {
    stop("shape must be finite and between 0.1 and 10", call. = FALSE)
  }
  if (distribution == "exponential" && shape != 1) {
    stop("shape must be 1 for exponential events", call. = FALSE)
  }
  if (!scalar(censoring) || censoring < 0 || censoring >= 1) {
    stop("censoring must be finite and in [0, 1)", call. = FALSE)
  }
  if (distribution == "weibull" && censoring > 0 &&
      (censoring < 1e-6 || censoring > 1 - 1e-6)) {
    stop("nonzero Weibull censoring must be between 1e-6 and 1 - 1e-6", call. = FALSE)
  }
  if (!is.finite(1 / scale) || 1 / scale == 0) {
    stop("scale is outside the numerically supported range", call. = FALSE)
  }
  censor_rate <- 0
  if (censoring > 0) {
    log_q <- if (distribution == "exponential") {
      log(censoring) - log1p(-censoring)
    } else {
      .weibull_log_censor_rate(shape, censoring)
    }
    censor_rate <- exp(log_q - log(scale))
    if (!is.finite(censor_rate) || censor_rate <= 0) {
      stop("censoring rate is outside the numerically supported range", call. = FALSE)
    }
  }
  event_time <- if (distribution == "exponential") {
    stats::rexp(n, rate = 1 / scale)
  } else {
    stats::rweibull(n, shape = shape, scale = scale)
  }
  censor_time <- if (censoring == 0) rep(Inf, n) else stats::rexp(n, rate = censor_rate)
  if (any(!is.finite(event_time) | event_time <= 0) ||
      (censoring > 0 && any(!is.finite(censor_time) | censor_time <= 0))) {
    stop("simulated times exceeded numerical range; adjust parameters", call. = FALSE)
  }
  status <- as.integer(event_time <= censor_time)
  result <- data.frame(time = pmin(event_time, censor_time), status = status,
                       event_time = event_time, censor_time = censor_time)
  attr(result, "simulation") <- list(distribution = distribution, scale = scale,
    shape = shape, target_censoring = censoring,
    realized_censoring = mean(status == 0L), censor_rate = censor_rate)
  result
}

# Integrate over log(Z), where Z = (T / scale)^shape ~ Exp(1).
.weibull_censor_probability <- function(log_q, shape) {
  integrand <- function(z) {
    log_hazard <- pmax(-745, pmin(700, log_q + z / shape))
    exp(z - exp(z)) * (-expm1(-exp(log_hazard)))
  }
  stats::integrate(integrand, lower = -35, upper = log(40),
                   subdivisions = 500L, rel.tol = 1e-10,
                   abs.tol = 1e-11, stop.on.error = TRUE)$value
}

.weibull_log_censor_rate <- function(shape, target) {
  objective <- function(log_q) .weibull_censor_probability(log_q, shape) - target
  bounds <- c(-700, 700)
  if (objective(bounds[1]) >= 0 || objective(bounds[2]) <= 0) {
    stop("cannot bracket censoring calibration for these parameters", call. = FALSE)
  }
  root <- stats::uniroot(objective, interval = bounds, tol = 1e-10)$root
  if (abs(objective(root)) > 1e-8) {
    stop("censoring calibration did not reach the required accuracy", call. = FALSE)
  }
  root
}
