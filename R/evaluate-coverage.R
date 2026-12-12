#' Evaluate survival inference by Monte Carlo simulation
#'
#' Repeatedly simulate a scenario with [sim_survival()] and evaluate a supplied
#' inference callback against a known survival function. The callback receives a
#' fresh data frame containing only `time` and `status`, the requested `times`,
#' and `settings`; it is never passed latent times or simulation parameters.
#' The callback and settings must not themselves capture or disclose the truth.
#'
#' @param scenario Named list of arguments to [sim_survival()].
#' @param inference Function called as `inference(observed, times, settings)`.
#'   It returns a list with numeric `lower` and `upper` vectors, one per time.
#'   When `band_domain` is supplied, it must also return `band`, a list with
#'   `breaks`, `lower`, and `upper` vectors of equal length. Breaks start at the
#'   domain's left endpoint and increase strictly. Each bound applies from its
#'   breakpoint up to but excluding the next; the final bound includes the
#'   domain's right endpoint. A last breakpoint at that endpoint describes a
#'   separate singleton value there. To report an unsupported evaluation, return
#'   `list(unsupported = "reason")`; it is tracked separately from errors.
#' @param truth Optional vectorized function giving the true survival function.
#'   By default it is derived from `scenario`. A supplied function is checked
#'   against the scenario truth at all evaluation times and band boundaries;
#'   disagreement stops the evaluation. Its global agreement remains the
#'   caller's responsibility.
#' @param times Strictly increasing finite nonnegative times for pointwise and
#'   finite-time joint coverage.
#' @param repetitions Positive integer number of independent replications.
#' @param replication_ids Optional unique positive integer identifiers, one per
#'   replication, up to 1000000. Defaults to `seq_len(repetitions)`. Reusing the
#'   same seed, scenario and identifiers reproduces datasets in any order or shard.
#' @param settings List of explicitly authorized arguments passed unchanged to
#'   the inference callback; do not put simulation truth or latent data here.
#' @param band_domain Optional finite nonnegative vector `c(left, right)` with
#'   `left < right`, for continuous-domain step-band evaluation.
#' @param seed Optional nonnegative integer master seed. If omitted, one seed is
#'   drawn from the caller's RNG and returned. Simulation and inference use
#'   distinct L'Ecuyer-CMRG streams per replication. With an explicit seed the
#'   caller's RNG state is restored on return.
#'   The caller's Box-Muller normal generator is not supported, because its
#'   cached state cannot be restored when switching RNG kinds in R.
#' @param mc_confidence Confidence level for Monte Carlo uncertainty intervals,
#'   distinct from the inference method's nominal level, which can be supplied
#'   as `settings$conf_level` and is passed to the callback unchanged.
#'
#' @return A list containing `summary` (one row per pointwise time and rows for
#'   finite-time joint and, if requested, continuous band coverage), `failures`
#'   (failure rate and Wilson interval), and `replications` (success, failure
#'   message, warnings, stream identifiers, inference time, coverage indicators,
#'   and widths for each run). `rng` records the master seed and RNG scheme.
#'   Conditional coverage and widths use successful replications. Operational
#'   coverage counts failures as noncoverage; `possible_upper` instead counts
#'   every failure as covered, giving bounds when failure outcomes are unknown.
#'   `possible_upper` bounds unconditional coverage when failed outcomes are
#'   unknown; its Monte Carlo standard error and Wilson interval are also given.
#'   Coverage intervals are Wilson binomial intervals. Width uncertainty uses
#'   a t interval and the sample standard error of successful widths.
#'
#' @details On each half-open step segment `[a,b)`, a continuous nonincreasing
#'   survival function is covered throughout exactly when its value at `a` is
#'   no larger than the upper bound and its left limit at `b` is no smaller than
#'   the lower bound. Continuity makes that limit `truth(b)`. The right endpoint
#'   is also checked against the bound active at that endpoint. These checks
#'   include one-sided limits and do not approximate coverage on a coarse grid.
#'   The time-averaged band width integrates each step width over its segment;
#'   the value at a singleton endpoint contributes zero width to the integral.
#'   Callback errors and malformed or unsupported results count as failures and
#'   are recorded rather than silently removed. Scenario or invalid truth errors
#'   stop the evaluation. When a band is requested, an invalid or missing band
#'   makes the entire replication unsuccessful, including pointwise results.
#'   Callbacks run in the same R process and are not a security sandbox; callers
#'   must use trusted callbacks that do not capture or inspect simulation truth.
#'
#' @examples
#' callback <- function(observed, times, settings) {
#'   list(lower = rep(0, length(times)), upper = rep(1, length(times)))
#' }
#' out <- evaluate_coverage(list(n = 20, scale = 2), callback,
#'   truth = function(t) exp(-t / 2), times = c(1, 2), repetitions = 5, seed = 1)
#' out$summary
#' @export
evaluate_coverage <- function(scenario, inference, truth = NULL, times, repetitions = 100,
                              settings = list(), band_domain = NULL, seed = NULL,
                              mc_confidence = 0.95, replication_ids = NULL) {
  if (!is.list(scenario) || is.null(names(scenario)) || anyDuplicated(names(scenario)) ||
      any(!names(scenario) %in% c("n", "distribution", "scale", "shape", "censoring"))) {
    stop("scenario must be a named list of sim_survival arguments", call. = FALSE)
  }
  if (!is.function(inference) || (!is.null(truth) && !is.function(truth))) stop("inference and truth must be functions", call. = FALSE)
  if (!is.list(settings)) stop("settings must be a list", call. = FALSE)
  if (!is.numeric(times) || !length(times) || any(!is.finite(times)) ||
      any(times < 0) || is.unsorted(times, strictly = TRUE)) {
    stop("times must be finite, nonnegative, and strictly increasing", call. = FALSE)
  }
  if (length(repetitions) != 1 || !is.numeric(repetitions) || !is.finite(repetitions) ||
      repetitions < 1 || repetitions != floor(repetitions) || repetitions > .Machine$integer.max) {
    stop("repetitions must be a positive integer", call. = FALSE)
  }
  if (is.null(replication_ids)) replication_ids <- seq_len(repetitions)
  if (!is.numeric(replication_ids) || length(replication_ids) != repetitions ||
      any(!is.finite(replication_ids)) || any(replication_ids < 1 | replication_ids > 1e6) ||
      any(replication_ids != floor(replication_ids)) || anyDuplicated(replication_ids)) {
    stop("replication_ids must be unique positive integers up to 1000000", call. = FALSE)
  }
  if (!is.null(seed) && (length(seed) != 1 || !is.numeric(seed) || !is.finite(seed) ||
      seed < 0 || seed != floor(seed) || seed > .Machine$integer.max)) {
    stop("seed must be a nonnegative integer", call. = FALSE)
  }
  if (length(mc_confidence) != 1 || !is.numeric(mc_confidence) || !is.finite(mc_confidence) ||
      mc_confidence <= 0 || mc_confidence >= 1) stop("mc_confidence must be in (0, 1)", call. = FALSE)
  nominal <- settings$conf_level
  if (!is.null(nominal) && (length(nominal) != 1 || !is.numeric(nominal) ||
      !is.finite(nominal) || nominal <= 0 || nominal >= 1)) {
    stop("settings$conf_level must be in (0, 1)", call. = FALSE)
  }
  if (!is.null(band_domain) && (!is.numeric(band_domain) || length(band_domain) != 2 ||
      any(!is.finite(band_domain)) || band_domain[1] < 0 || band_domain[1] >= band_domain[2])) {
    stop("band_domain must be two increasing finite nonnegative endpoints", call. = FALSE)
  }
  truth <- .coverage_scenario_truth(scenario, truth)
  truth_values <- .coverage_truth(truth, times)
  if (!is.null(band_domain)) .coverage_truth(truth, band_domain)
  .check_restorable_rng()
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  RNGkind("L'Ecuyer-CMRG", normal.kind = "Inversion", sample.kind = "Rejection")
  set.seed(seed)
  stream <- get(".Random.seed", envir = .GlobalEnv)
  streams <- vector("list", repetitions)
  ids_order <- order(replication_ids)
  cursor <- 1L
  for (j in seq_len(max(replication_ids))) {
    if (j == replication_ids[ids_order[cursor]]) {
      streams[[ids_order[cursor]]] <- stream
      cursor <- cursor + 1L
      if (cursor > repetitions) break
    }
    stream <- parallel::nextRNGStream(stream)
  }
  m <- length(times)
  hits <- matrix(NA, repetitions, m)
  widths <- matrix(NA_real_, repetitions, m)
  joint <- band_hit <- rep(NA, repetitions)
  band_width <- rep(NA_real_, repetitions)
  elapsed <- rep(NA_real_, repetitions)
  messages <- rep(NA_character_, repetitions)
  warnings <- vector("list", repetitions)
  for (i in seq_len(repetitions)) {
    stream <- streams[[i]]
    assign(".Random.seed", stream, envir = .GlobalEnv)
    generated <- do.call(sim_survival, scenario)
    observed <- data.frame(time = generated$time, status = generated$status)
    rm(generated)
    assign(".Random.seed", parallel::nextRNGSubStream(stream), envir = .GlobalEnv)
    start <- proc.time()[["elapsed"]]
    answer <- tryCatch(withCallingHandlers(inference(observed, times, settings), warning = function(w) {
      warnings[[i]] <<- c(warnings[[i]], conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = identity)
    elapsed[i] <- proc.time()[["elapsed"]] - start
    if (inherits(answer, "error")) {
      messages[i] <- paste0("inference error: ", conditionMessage(answer)); next
    }
    if (is.list(answer) && is.character(answer$unsupported) &&
        length(answer$unsupported) == 1L && !is.na(answer$unsupported) && nzchar(answer$unsupported)) {
      messages[i] <- paste0("unsupported evaluation: ", answer$unsupported); next
    }
    validated <- tryCatch(.coverage_validate_result(answer, m, band_domain), error = identity)
    if (inherits(validated, "error")) {
      messages[i] <- paste0("unsupported result: ", conditionMessage(validated)); next
    }
    if (!is.null(band_domain)) {
      band_result <- .coverage_band(validated$band, band_domain, truth)
      band_hit[i] <- band_result$covered
      band_width[i] <- band_result$width
    }
    hits[i, ] <- validated$lower <= truth_values & truth_values <= validated$upper
    widths[i, ] <- validated$upper - validated$lower
    joint[i] <- all(hits[i, ])
  }
  ok <- is.na(messages)
  rows <- lapply(seq_len(m), function(j) .coverage_summary("pointwise", times[j], hits[, j], widths[, j], ok, mc_confidence))
  rows[[length(rows) + 1L]] <- .coverage_summary("joint", NA_real_, joint, rep(NA_real_, repetitions), ok, mc_confidence)
  if (!is.null(band_domain)) rows[[length(rows) + 1L]] <- .coverage_summary("band", NA_real_, band_hit, band_width, ok, mc_confidence)
  fail_ci <- .coverage_wilson(sum(!ok), repetitions, mc_confidence)
  list(summary = do.call(rbind, rows),
       rng = list(master_seed = seed, scheme = "L'Ecuyer-CMRG", normal_kind = "Inversion",
                  sample_kind = "Rejection", mc_confidence = mc_confidence,
                  nominal_confidence = nominal),
       failures = list(count = sum(!ok), total = repetitions, rate = mean(!ok),
                       mcse = sqrt(mean(!ok) * mean(ok) / repetitions),
                       interval = fail_ci, warning_count = sum(lengths(warnings) > 0),
                       mean_inference_seconds = mean(elapsed)),
       replications = list(id = replication_ids, simulation_stream = streams,
                           success = ok, status = ifelse(!ok, ifelse(grepl("^unsupported", messages), "unsupported", "error"),
                                                        ifelse(lengths(warnings) > 0, "warning", "success")),
                           message = messages, warnings = warnings, inference_seconds = elapsed,
                           pointwise = hits, joint = joint, band = band_hit,
                           pointwise_width = widths, band_width = band_width))
}

.coverage_truth <- function(truth, times) {
  values <- truth(times)
  if (!is.numeric(values) || length(values) != length(times) || any(!is.finite(values)) ||
      any(values < 0 | values > 1) || (length(values) > 1 && any(diff(values) > 1e-12))) {
    stop("truth must return finite, nonincreasing probabilities for ordered times", call. = FALSE)
  }
  values
}

.coverage_scenario_truth <- function(scenario, custom) {
  force(custom)
  distribution <- if (is.null(scenario$distribution)) "exponential" else
    match.arg(scenario$distribution, c("exponential", "weibull"))
  scale <- if (is.null(scenario$scale)) 1 else scenario$scale
  shape <- if (distribution == "exponential" || is.null(scenario$shape)) 1 else scenario$shape
  if (!is.numeric(scale) || length(scale) != 1 || !is.finite(scale) || scale <= 0 ||
      !is.numeric(shape) || length(shape) != 1 || !is.finite(shape) || shape <= 0) {
    stop("invalid scenario parameters for truth", call. = FALSE)
  }
  function(times) {
    expected <- exp(-(times / scale)^shape)
    if (!is.null(custom)) {
      supplied <- .coverage_truth(custom, times)
      if (any(abs(supplied - expected) > 1e-10)) {
        stop("custom truth disagrees with scenario at evaluated times", call. = FALSE)
      }
    }
    expected
  }
}

.coverage_validate_result <- function(x, n, domain) {
  valid_bounds <- function(lower, upper, n) {
    is.numeric(lower) && is.numeric(upper) && length(lower) == n && length(upper) == n &&
      all(is.finite(lower)) && all(is.finite(upper)) &&
      all(lower >= 0 & upper <= 1 & lower <= upper)
  }
  if (!is.list(x) || !valid_bounds(x$lower, x$upper, n)) stop("invalid pointwise bounds")
  if (!is.null(domain)) {
    b <- x$band
    if (!is.list(b) || !is.numeric(b$breaks) || !length(b$breaks) ||
        any(!is.finite(b$breaks)) || b$breaks[1] != domain[1] ||
        any(b$breaks > domain[2]) || is.unsorted(b$breaks, strictly = TRUE) ||
        !valid_bounds(b$lower, b$upper, length(b$breaks))) stop("invalid or unsupported step band")
  }
  x
}

.coverage_band <- function(b, domain, truth) {
  edges <- c(b$breaks, domain[2])
  vals <- .coverage_truth(truth, edges)
  n <- length(b$breaks)
  covered <- all(b$upper >= vals[seq_len(n)] & b$lower <= vals[seq_len(n) + 1L])
  width <- sum((b$upper - b$lower) * diff(edges)) / diff(domain)
  list(covered = covered, width = width)
}

.coverage_wilson <- function(hits, n, confidence) {
  if (n == 0) return(c(lower = NA_real_, upper = NA_real_))
  z <- stats::qnorm((1 + confidence) / 2)
  p <- hits / n
  center <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  c(lower = max(0, center - half), upper = min(1, center + half))
}

.coverage_summary <- function(metric, time, hits, widths, ok, confidence) {
  n <- length(ok); ns <- sum(ok); k <- sum(hits[ok]); p <- if (ns) k / ns else NA_real_
  ci <- .coverage_wilson(k, ns, confidence); op <- .coverage_wilson(k, n, confidence)
  upper_hits <- k + n - ns
  upper_ci <- .coverage_wilson(upper_hits, n, confidence)
  w <- widths[ok]; w <- w[is.finite(w)]
  avg <- if (length(w)) mean(w) else NA_real_
  se <- if (length(w) > 1) stats::sd(w) / sqrt(length(w)) else NA_real_
  margin <- if (length(w) > 1) stats::qt((1 + confidence) / 2, length(w) - 1) * se else NA_real_
  data.frame(metric = metric, time = time, successful = ns, total = n, covered = k,
    conditional = p, conditional_mcse = if (ns) sqrt(p * (1 - p) / ns) else NA_real_,
    conditional_lower = ci[1], conditional_upper = ci[2],
    operational = k / n, operational_mcse = sqrt((k / n) * (1 - k / n) / n),
    operational_lower = op[1], operational_upper = op[2], possible_upper = upper_hits / n,
    possible_upper_mcse = sqrt((upper_hits / n) * (1 - upper_hits / n) / n),
    possible_upper_lower = upper_ci[1], possible_upper_upper = upper_ci[2],
    mean_width = avg, width_mcse = se, width_lower = avg - margin, width_upper = avg + margin,
    row.names = NULL)
}
