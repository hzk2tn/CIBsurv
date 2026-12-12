# Internal helpers shared by surv_ci(), simultaneous_ci(), jackknife_ci(),
# bootstrap_ci() and surv_diff_ci(). Nothing in this file is exported.

# ---- input validation --------------------------------------------------------

# Accepts either (time, status) vectors or a data frame with columns `time`
# and `status` passed as `time` (the format sim_survival() returns and that
# evaluate_coverage() hands to its inference callback).
.surv_data <- function(time, status) {
  if (is.data.frame(time)) {
    if (!is.null(status)) {
      stop("supply status either inside the data frame or as a vector, not both", call. = FALSE)
    }
    if (!all(c("time", "status") %in% names(time))) {
      stop("a data frame passed as time must have columns time and status", call. = FALSE)
    }
    status <- time$status
    time <- time$time
  }
  if (is.null(status)) stop("status must be supplied", call. = FALSE)
  if (is.logical(status)) status <- as.numeric(status)
  if (!is.numeric(time) || length(time) < 1L || any(!is.finite(time)) || any(time < 0)) {
    stop("time must be a non-empty numeric vector of finite, nonnegative values", call. = FALSE)
  }
  if (!is.numeric(status) || length(status) != length(time) || anyNA(status) ||
      !all(status %in% c(0, 1))) {
    stop("status must be a 0/1 (or logical) vector the same length as time", call. = FALSE)
  }
  list(time = as.numeric(time), status = as.numeric(status))
}

.check_times <- function(times) {
  if (!is.numeric(times) || length(times) < 1L || any(!is.finite(times)) ||
      any(times < 0) || is.unsorted(times, strictly = TRUE)) {
    stop("times must be a non-empty, strictly increasing numeric vector of finite, nonnegative values",
         call. = FALSE)
  }
  as.numeric(times)
}

.check_conf_level <- function(conf_level) {
  if (!is.numeric(conf_level) || length(conf_level) != 1L || is.na(conf_level) ||
      conf_level <= 0 || conf_level >= 1) {
    stop("conf_level must be a single number strictly between 0 and 1", call. = FALSE)
  }
  conf_level
}

.check_count <- function(x, name, min) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < min ||
      x > .Machine$integer.max || x != floor(x)) {
    stop(sprintf("%s must be a single integer between %d and %d", name,
                 as.integer(min), .Machine$integer.max), call. = FALSE)
  }
  as.integer(x)
}

.check_seed <- function(seed) {
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
                         seed < 0 || seed != floor(seed) || seed > .Machine$integer.max)) {
    stop("seed must be NULL or a single nonnegative integer", call. = FALSE)
  }
  invisible(seed)
}

# ---- Kaplan-Meier ------------------------------------------------------------

# Kaplan-Meier estimate and Greenwood sum (variance of log S) at `times`.
# Beyond the largest observed time the last value is carried forward; the
# `out_of_range` flag lets callers decide what to do there.
.km_eval <- function(time, status, times) {
  n <- length(time)
  event_times <- sort(unique(time[status == 1]))
  if (length(event_times) == 0L) {
    surv <- rep(1, length(times))
    var_log <- rep(0, length(times))
  } else {
    # number at risk = number of observations with time >= t
    n_risk <- n - findInterval(event_times, sort(time), left.open = TRUE)
    n_event <- tabulate(match(time[status == 1], event_times), nbins = length(event_times))
    s <- cumprod(1 - n_event / n_risk)
    greenwood <- cumsum(n_event / (n_risk * (n_risk - n_event)))  # Inf once S reaches 0
    idx <- findInterval(times, event_times)
    surv <- ifelse(idx == 0L, 1, s[pmax(idx, 1L)])
    var_log <- ifelse(idx == 0L, 0, greenwood[pmax(idx, 1L)])
  }
  list(surv = surv, var_log = var_log, out_of_range = times > max(time))
}

# Kaplan-Meier point estimate with Greenwood standard error on the S scale.
# The estimate is NA beyond the largest observation when S has not reached 0
# (the curve is undefined there).
.km_point <- function(time, status, times) {
  km <- .km_eval(time, status, times)
  undefined <- km$out_of_range & km$surv > 0
  estimate <- km$surv
  estimate[undefined] <- NA_real_
  var_log <- km$var_log
  var_log[undefined] <- NA_real_
  se <- estimate * sqrt(var_log)
  se[!is.finite(se)] <- NA_real_
  list(estimate = estimate, se = se, var_log = var_log)
}

# ---- interval construction ---------------------------------------------------

.g_fun <- function(s, conf_type) {
  switch(conf_type, plain = s, log = log(s), "log-log" = log(-log(s)))
}

.g_inv <- function(y, conf_type) {
  switch(conf_type, plain = y, log = exp(y), "log-log" = exp(-exp(y)))
}

.g_deriv <- function(s, conf_type) {
  switch(conf_type, plain = rep(1, length(s)), log = 1 / s, "log-log" = 1 / (s * log(s)))
}

.in_domain <- function(estimate, conf_type) {
  ok <- !is.na(estimate)
  switch(conf_type,
         plain = ok,
         log = ok & estimate > 0,
         "log-log" = ok & estimate > 0 & estimate < 1)
}

# Builds estimate +/- crit * se on the conf_type scale (delta method) and maps
# back. `se` is on the original scale. Zero-SE points get a zero-width
# interval; points with no usable SE or outside the scale's domain get NA.
.ci_bounds <- function(estimate, se, crit, conf_type, limits = c(0, 1)) {
  k <- length(estimate)
  crit <- rep_len(crit, k)
  lower <- upper <- rep(NA_real_, k)
  ok <- is.finite(estimate) & is.finite(se) & !is.na(crit)
  flat <- ok & se == 0
  lower[flat] <- estimate[flat]
  upper[flat] <- estimate[flat]
  inner <- ok & se > 0 & .in_domain(estimate, conf_type)
  if (any(inner)) {
    s <- estimate[inner]
    g <- .g_fun(s, conf_type)
    se_g <- se[inner] * abs(.g_deriv(s, conf_type))
    a <- .g_inv(g - crit[inner] * se_g, conf_type)
    b <- .g_inv(g + crit[inner] * se_g, conf_type)
    lower[inner] <- pmax(pmin(a, b), limits[1])
    upper[inner] <- pmin(pmax(a, b), limits[2])
  }
  list(lower = lower, upper = upper)
}

# ---- critical values ---------------------------------------------------------

# k is the number of requested times (used by Bonferroni and Sidak).
# `cov` is only needed for "maxt".
.joint_critical <- function(method, conf_level, k, cov = NULL, n_sim = 10000L, seed = NULL) {
  alpha <- 1 - conf_level
  switch(method,
         none = stats::qnorm(1 - alpha / 2),
         bonferroni = stats::qnorm(1 - alpha / (2 * k)),
         sidak = stats::qnorm((1 + conf_level^(1 / k)) / 2),
         maxt = .with_seed(seed, .maxt_critical(cov, conf_level, n_sim)))
}

# Monte Carlo quantile of max |Z_j| for Z ~ N(0, R), R = cov2cor(cov).
.maxt_critical <- function(cov, conf_level, n_sim) {
  if (is.null(cov) || nrow(cov) <= 1L) return(stats::qnorm(1 - (1 - conf_level) / 2))
  k <- nrow(cov)
  corr <- stats::cov2cor(cov)
  e <- eigen(corr, symmetric = TRUE)
  root <- e$vectors %*% diag(sqrt(pmax(e$values, 0)), k) %*% t(e$vectors)
  z <- matrix(stats::rnorm(n_sim * k), nrow = n_sim, ncol = k) %*% root
  stats::quantile(apply(abs(z), 1L, max), probs = conf_level, names = FALSE)
}

# Evaluates `expr` with set.seed(seed) and restores the caller's RNG state.
# With seed = NULL the caller's RNG stream is used as is.
.with_seed <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  .check_restorable_rng()
  env <- globalenv()
  had_seed <- exists(".Random.seed", envir = env, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = env, inherits = FALSE)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = env)
    } else if (exists(".Random.seed", envir = env, inherits = FALSE)) {
      rm(".Random.seed", envir = env)
    }
  })
  set.seed(seed)
  expr
}

# R's Box-Muller generator keeps a cached normal outside .Random.seed. Calling
# set.seed() or switching RNGkind() loses that cache and cannot be undone.
.check_restorable_rng <- function() {
  if (identical(RNGkind()[2L], "Box-Muller")) {
    stop("the caller's Box-Muller normal RNG state cannot be preserved; change normal.kind or use seed = NULL where supported", call. = FALSE)
  }
  invisible(NULL)
}

# ---- output ------------------------------------------------------------------

.ci_result <- function(times, estimate, lower, upper, info, ...) {
  out <- data.frame(time = times, estimate = estimate, lower = lower, upper = upper, ...)
  attr(out, "ci") <- info
  out
}

.warn_missing_intervals <- function(times, lower) {
  bad <- is.na(lower)
  if (any(bad)) {
    warning(sprintf(
      "no valid interval at time(s) %s; NA returned. This happens beyond the largest observed time, where the estimate is 0, or where the conf_type scale is undefined.",
      paste(signif(times[bad], 6), collapse = ", ")
    ), call. = FALSE)
  }
  invisible(NULL)
}
