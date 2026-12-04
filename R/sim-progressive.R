#' Simulate a progressive Type II experiment
#'
#' @param plan A [progressive_plan()] or its withdrawal vector.
#' @param quantile Function mapping uniform probabilities to iid continuous,
#'   positive, finite lifetimes; defaults to the unit exponential quantile.
#' @return A data frame in original subject order with `time` and `status`
#'   (1 for failure and 0 for withdrawal), and a `plan` attribute. At each
#'   failure, withdrawals are sampled uniformly from the remaining subjects.
#' @details Use `set.seed()` for reproducibility. The quantile function must
#'   represent a continuous distribution; ties and nonpositive or nonfinite
#'   simulated lifetimes are rejected. Latent lifetimes are not returned.
#' @examples
#' set.seed(11)
#' sim_progressive(c(2, 0, 1))
#' @export
sim_progressive <- function(plan, quantile = stats::qexp) {
  plan <- .as_progressive_plan(plan)
  if (!is.function(quantile)) stop('quantile must be a function', call. = FALSE)
  t <- quantile(stats::runif(plan$n))
  if (!is.numeric(t) || length(t) != plan$n || any(!is.finite(t)) || any(t <= 0) || anyDuplicated(t))
    stop('quantile must produce distinct positive finite lifetimes', call. = FALSE)
  alive <- seq_len(plan$n); observed <- numeric(plan$n); status <- integer(plan$n)
  for (i in seq_len(plan$m)) {
    failed <- alive[which.min(t[alive])]
    observed[failed] <- t[failed]; status[failed] <- 1L
    alive <- alive[alive != failed]
    if (plan$removals[i] > 0) {
      picked <- sample.int(length(alive), plan$removals[i])
      removed <- alive[picked]
      observed[removed] <- t[failed]
      alive <- alive[-picked]
    }
  }
  result <- data.frame(time = observed, status = status)
  attr(result, 'plan') <- plan
  result
}
