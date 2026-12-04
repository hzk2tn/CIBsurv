# Run from the repository root with Rscript validation/coverage-study.R.
# This reference adapter is for validation, not a package inference method.
devtools::load_all(quiet = TRUE)
adapter <- function(observed, times, settings) {
  if (any(times > max(observed$time))) return(list(unsupported = "beyond observed follow-up"))
  fit <- survival::survfit(survival::Surv(time, status) ~ 1,
                           data = observed, conf.type = "log-log")
  s <- summary(fit, times = times, extend = FALSE)
  list(lower = s$lower, upper = s$upper)
}
result <- evaluate_coverage(
  scenario = list(n = 150, distribution = "exponential", scale = 2, censoring = .2),
  inference = adapter, truth = function(t) exp(-t / 2),
  times = c(.5, 1, 1.5), repetitions = 500, seed = 2026)
print(result$summary)
print(result$failures)
