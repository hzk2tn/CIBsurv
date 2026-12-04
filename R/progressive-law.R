#' Specify a progressive Type II withdrawal plan
#'
#' @param removals Nonnegative integer numbers withdrawn immediately after each
#'   observed failure, including the terminal withdrawal. The initial sample
#'   size is `length(removals) + sum(removals)`.
#' @return A `progressive_plan` containing the schedule, sample size, number of
#'   failures, and pre-failure risk set sizes.
#' @details Withdrawals are prespecified and selected uniformly among survivors,
#'   independently of their remaining lifetimes. Lifetimes are iid and continuous.
#'   Adaptive, informative, and competing-risk withdrawal plans are unsupported.
#'   Distribution calculations support at most 32 failures and 10,000 subjects.
#'   This implementation was adapted from the private CIBsurv-Lab work at
#'   commit `16031607823226435dbabc4676b8c8a74685454f`; its development and
#'   associated derivations and code were AI-assisted and warrant independent
#'   human review. See `docs/PROGRESSIVE_TYPE_II.md` in the source repository.
#' @examples
#' p <- progressive_plan(c(2, 0, 1))
#' p$risk
#' @export
progressive_plan <- function(removals) {
  if (!is.numeric(removals) || !length(removals) || any(!is.finite(removals)) ||
      any(removals < 0 | removals != floor(removals)) || sum(removals) + length(removals) > 10000 ||
      length(removals) > 32L) {
    stop('removals must be nonnegative integers, with at most 32 failures and 10000 subjects', call. = FALSE)
  }
  r <- as.integer(removals)
  structure(list(removals = r, n = as.integer(length(r) + sum(r)),
                 m = length(r), risk = rev(cumsum(rev(r + 1L)))),
            class = 'progressive_plan')
}

.as_progressive_plan <- function(plan) {
  if (inherits(plan, 'progressive_plan')) {
    if (!is.list(plan) || is.null(plan$removals)) stop('invalid progressive plan', call. = FALSE)
    plan <- plan$removals
  }
  progressive_plan(plan)
}

.progressive_transition <- function(risk, delta) {
  m <- length(risk)
  if (delta == 0) return(diag(m + 1L))
  q <- matrix(0, m + 1L, m + 1L)
  idx <- seq_len(m)
  q[cbind(idx, idx)] <- -risk
  q[cbind(idx, idx + 1L)] <- risk
  z <- expm::expm(q * delta)
  if (any(!is.finite(z)) || min(z) < -1e-9 || max(abs(rowSums(z) - 1)) > 1e-8)
    stop('transition calculation was numerically unstable for this plan', call. = FALSE)
  z[z < 0] <- 0
  z
}

.progressive_marginal <- function(u, rank, plan) {
  if (u <= 0) return(0)
  if (u >= 1) return(1)
  state <- .progressive_transition(plan$risk, -log1p(-u))[1L, ]
  max(0, min(1, sum(state[seq.int(rank + 1L, plan$m + 1L)])))
}

#' Distribution of progressive failure ranks
#'
#' Evaluate or invert the marginal law of `F(X[rank])` under a known plan.
#' @param x Numeric vector of probability-scale thresholds in `[0, 1]`.
#' @param p Numeric vector of probabilities in `[0, 1]`.
#' @param rank Failure index, between 1 and the number of failures.
#' @param plan A [progressive_plan()] or its removal vector.
#' @return Numeric vector of probabilities or quantiles.
#' @details The continuous iid model and noninformative fixed withdrawals imply
#'   independent cumulative-hazard spacings `Exp(risk[i])`. A finite-state
#'   pure-birth transition matrix evaluates the exact law in floating point;
#'   these are numerical probabilities, not exact-arithmetic certificates.
#'   Plans are limited to 32 failures and 10,000 subjects. Extreme quantiles
#'   closer than 1e-10 to 0 or 1 are unsupported except the endpoints
#'   themselves; calculations outside the representable hazard range fail.
#'   Numerical checks detect gross transition-matrix instability but do not
#'   establish a rigorous error bound for all plans within these limits.
#' @references Balakrishnan and Aggarwala (2000), Progressive Censoring:
#'   Theory, Methods, and Applications. Birkhauser.
#' @examples
#' p <- progressive_plan(c(1, 0, 2))
#' q <- qprogressive(0.5, 2, p)
#' pprogressive(q, 2, p)
#' @export
pprogressive <- function(x, rank, plan) {
  plan <- .as_progressive_plan(plan)
  if (length(rank) != 1L || !is.numeric(rank) || !is.finite(rank) || rank != floor(rank) || rank < 1 || rank > plan$m)
    stop('rank must be an integer within the plan', call. = FALSE)
  if (!is.numeric(x) || any(!is.finite(x)) || any(x < 0 | x > 1))
    stop('x must contain finite values in [0, 1]', call. = FALSE)
  vapply(x, .progressive_marginal, numeric(1), rank = rank, plan = plan)
}

#' @rdname pprogressive
#' @export
qprogressive <- function(p, rank, plan) {
  plan <- .as_progressive_plan(plan)
  if (!is.numeric(p) || any(!is.finite(p)) || any(p < 0 | p > 1) || any(p > 0 & p < 1e-10) || any(p < 1 & p > 1 - 1e-10))
    stop('p must be in [0, 1]; non-endpoint probabilities must be at least 1e-10 from the endpoints', call. = FALSE)
  # Validate rank even for endpoint-only input.
  pprogressive(numeric(), rank, plan)
  vapply(p, function(prob) {
    if (prob == 0 || prob == 1) return(prob)
    # The first failure has an analytic beta(1, risk[1]) quantile.
    if (rank == 1L) return(-expm1(log1p(-prob) / plan$risk[1L]))
    # In the upper tail, sum the pre-failure states directly instead of
    # subtracting a CDF close to one; work on the hazard scale throughout.
    f <- function(h) {
      state <- .progressive_transition(plan$risk, h)[1L, ]
      if (prob > 0.5) {
        (1 - prob) - sum(state[seq_len(rank)])
      } else {
        sum(state[seq.int(rank + 1L, plan$m + 1L)]) - prob
      }
    }
    hi <- 1
    while (f(hi) < 0 && hi < 32) hi <- hi * 2
    if (f(hi) < 0) stop('quantile exceeds numerical range', call. = FALSE)
    if (f(exp(-40)) > 0) stop('quantile is below the supported numerical range', call. = FALSE)
    h <- exp(stats::uniroot(function(z) f(exp(z)), c(-40, log(hi)), tol = 1e-10)$root)
    -expm1(-h)
  }, numeric(1))
}

#' Joint rank rectangle probability
#'
#' @param lower,upper Numeric probability-scale endpoints, one per failure.
#' @param plan A [progressive_plan()] or its removal vector.
#' @return A floating-point probability under the exact finite-sample law.
#' @details Computes `P(lower[i] <= F(X[i]) <= upper[i], for all i)`.
#'   The endpoint vectors need not be ordered. Equal endpoints yield zero mass.
#'   Matrix exponential error is not a rigorous error bound or a certificate.
#' @examples
#' progressive_rectangle(c(0, 0), c(0.5, 0.75), c(0, 0))
#' @export
progressive_rectangle <- function(lower, upper, plan) {
  plan <- .as_progressive_plan(plan); m <- plan$m
  if (!is.numeric(lower) || !is.numeric(upper) || length(lower) != m || length(upper) != m ||
      any(!is.finite(lower)) || any(!is.finite(upper)) || any(lower < 0 | upper > 1 | lower > upper))
    stop('lower and upper must be finite ordered pairs in [0, 1], one per failure', call. = FALSE)
  if (any(lower == upper)) return(0)
  event_u <- sort(unique(c(lower[lower > 0], upper[upper < 1])))
  if (any(event_u >= 1)) return(0)
  state <- c(1, rep(0, m)); previous <- 0
  for (u in event_u) {
    h <- -log1p(-u)
    state <- as.vector(state %*% .progressive_transition(plan$risk, h - previous))
    for (i in which(lower == u)) state[(i + 1L):(m + 1L)] <- 0
    for (i in which(upper == u)) state[seq_len(i)] <- 0
    previous <- h
    if (sum(state) == 0) return(0)
  }
  ans <- sum(state)
  if (!is.finite(ans) || ans < -1e-9 || ans > 1 + 1e-8)
    stop('rectangle calculation was numerically unstable', call. = FALSE)
  max(0, min(1, ans))
}
