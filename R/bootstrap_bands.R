#' Simultaneous bootstrap confidence band for a survival curve
#'
#' Compute Kaplan-Meier estimates and a simultaneous max-t bootstrap band at
#' selected times. The calculations use the same nonparametric subject
#' bootstrap and output format as [bootstrap_ci()].
#'
#' @param time Numeric vector of observed times, or a data frame containing
#'   `time` and `status` columns.
#' @param status Event indicator, 1 (or `TRUE`) for an event and 0 (or
#'   `FALSE`) for right censoring. Leave `NULL` when `time` is a data frame.
#' @param times Strictly increasing, finite, nonnegative evaluation times.
#'   Simultaneous coverage applies over this finite grid.
#' @param conf_level Confidence level, strictly between zero and one.
#' @param conf_type Scale used to construct the limits: `"log-log"` (default),
#'   `"log"`, or `"plain"`.
#' @param B Number of bootstrap resamples (at least 10; 1,000 or more is
#'   recommended).
#' @param seed Optional nonnegative integer seed. When supplied, the caller's
#'   random-number state is restored after the calculation. When `NULL`, the
#'   current RNG stream is used, so `set.seed()` before the call is reproducible.
#'   A supplied seed is not supported with the Box-Muller normal generator,
#'   whose cached state cannot be restored in R.
#'
#' @return A data frame with `time`, `estimate`, `lower`, `upper`, and
#'   `std_error` columns, plus a `"ci"` attribute with the method, simultaneous
#'   interval type, confidence level, scale, critical value, bootstrap count,
#'   and sample information.
#'
#' @details This is a band over the requested evaluation times, not a guarantee
#'   of coverage between them. The underlying subject-level bootstrap assumes
#'   independent subjects and independent right censoring. See [bootstrap_ci()]
#'   for details on zero-variability times, survival limits at zero, and times
#'   outside the observed follow-up range.
#'
#' @references Efron, B. (1981). Censored data and the bootstrap. Journal of
#'   the American Statistical Association, 76(374), 312--319.
#' @keywords survival
#' @examples
#' dat <- data.frame(time = c(1, 2, 2, 3, 4), status = c(1, 1, 0, 1, 0))
#' bootstrap_bands(dat, times = c(1, 2, 3), B = 200, seed = 1)
#' @export
bootstrap_bands <- function(time, status = NULL, times, conf_level = 0.95,
                            conf_type = c("log-log", "log", "plain"),
                            B = 1000, seed = NULL) {
  if (missing(times)) stop("times must be supplied", call. = FALSE)
  result <- bootstrap_ci(time = time, status = status, times = times,
                         conf_level = conf_level, conf_type = conf_type,
                         B = B, seed = seed)
  info <- attr(result, "ci")
  info$method <- "Kaplan-Meier with nonparametric max-t bootstrap band"
  attr(result, "ci") <- info
  result
}
