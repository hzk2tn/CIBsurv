# Numerical primitives for the limiting Brownian-bridge laws. The target is
# an empirical absolute critical-value accuracy of 2e-4, checked by refinement;
# the refinement check is not a rigorous bound on the discretization error.
.band_accuracy <- 2e-4

.band_gauss_legendre <- local({
  cache <- new.env(parent = emptyenv())
  function(n) {
    key <- as.character(n)
    if (exists(key, cache, inherits = FALSE)) return(get(key, cache))
    i <- seq_len(n - 1L)
    off <- i / sqrt(4 * i^2 - 1)
    m <- matrix(0, n, n)
    m[cbind(i, i + 1L)] <- m[cbind(i + 1L, i)] <- off
    e <- eigen(m, symmetric = TRUE)
    ord <- order(e$values)
    result <- list(x = e$values[ord], w = 2 * e$vectors[1L, ord]^2)
    assign(key, result, cache)
    result
  }
})

.band_numerical_level <- function(conf_level) {
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      !is.finite(conf_level) || conf_level < .01 || conf_level > .999) {
    stop("numerical band calibration supports confidence levels from 0.01 to 0.999.",
         call. = FALSE)
  }
}

# Reflection-principle killed transition density, divided by its unrestricted
# Brownian transition density. Conditional normal quadrature follows the
# increasingly narrow endpoint distribution as the time interval shrinks.
.band_hw_conditional_probability <- function(bound, a, b, nodes) {
  gl <- .band_gauss_legendre(nodes)
  dt <- b - a
  # A zero-endpoint Brownian bridge maximizes confinement among bridges with
  # fixed endpoints. Its two-sided Kolmogorov CDF is below 1e-50 here.
  if (bound / sqrt(dt) < .1) return(0)
  rho <- (1 - b) / (1 - a)
  sd_cond <- sqrt(dt * (1 - b) / (1 - a))
  if (a == 0) {
    x <- 0; wx <- 1
  } else {
    sd_start <- sqrt(a * (1 - a))
    lo <- stats::pnorm(-bound, sd = sd_start)
    hi <- stats::pnorm(bound, sd = sd_start)
    x <- stats::qnorm(lo + (hi - lo) * (gl$x + 1) / 2, sd = sd_start)
    wx <- gl$w * (hi - lo) / 2
  }
  if (b == 1) {
    y <- matrix(0, length(x), 1L)
    wy <- matrix(1, length(x), 1L)
  } else {
    lo <- stats::pnorm((-bound - rho * x) / sd_cond)
    hi <- stats::pnorm((bound - rho * x) / sd_cond)
    probability <- outer(lo, rep(1, nodes)) + outer(hi - lo, (gl$x + 1) / 2)
    if (any(probability <= 0 | probability >= 1)) stop("conditional quadrature exceeded numerical range.")
    y <- rho * x + sd_cond * stats::qnorm(probability)
    wy <- outer(hi - lo, gl$w / 2)
  }
  delta <- y - x
  both <- y + x
  ratio <- matrix(0, nrow(y), ncol(y))
  kmax <- max(2L, ceiling((8 * sqrt(dt) + 2 * bound) / (4 * bound)))
  if (kmax > 40L) stop("reflection series exceeds the supported numerical range.")
  for (k in (-kmax):kmax) {
    ratio <- ratio + exp(-((delta + 4 * k * bound)^2 - delta^2) / (2 * dt)) -
      exp(-((both + (4 * k + 2) * bound)^2 - delta^2) / (2 * dt))
  }
  value <- sum(wx * rowSums(wy * ratio))
  if (!is.finite(value) || value < -1e-8 || value > 1 + 1e-8) {
    stop("Hall-Wellner quadrature was numerically unstable.")
  }
  max(0, min(1, value))
}

# OU survival by a centered finite-difference approximation of the killed
# symmetric generator after conjugating by the stationary normal density.
.band_ou_probability <- function(bound, span, nodes) {
  dx <- 2 * bound / (nodes + 1L)
  x <- seq(-bound + dx, bound - dx, length.out = nodes)
  h <- diag(-1 / dx^2 + .25 - x^2 / 8, nodes)
  i <- seq_len(nodes - 1L)
  h[cbind(i, i + 1L)] <- h[cbind(i + 1L, i)] <- 1 / (2 * dx^2)
  e <- eigen(h, symmetric = TRUE)
  v <- sqrt(stats::dnorm(x))
  coefficients <- drop(crossprod(e$vectors, v))
  result <- sum(coefficients^2 * exp(e$values * span)) * dx
  # Finite differences can overshoot one slightly far beyond the root; this
  # does not fix a critical value and refinement still checks the root itself.
  if (!is.finite(result) || result < -1e-8 || result > 1.01) {
    stop("equal-precision finite-difference calculation was numerically unstable.")
  }
  max(0, min(1, result))
}
