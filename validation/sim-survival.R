# Run from the repository root: Rscript validation/sim-survival.R
# Requires devtools; this is a separate, larger deterministic validation.
devtools::load_all(quiet = TRUE)
calibrate <- getFromNamespace(".weibull_log_censor_rate", "CIBsurv")
for (shape in c(0.1, 0.5, 1, 2, 10)) {
  for (p in c(1e-6, 0.01, 0.3, 0.9, 1 - 1e-6)) {
    log_q <- calibrate(shape, p)
    # Independent integral over the logarithm of a unit exponential censoring time.
    f <- function(z) exp(z - exp(z) - exp(pmin(700, shape * (z - log_q))))
    estimate <- integrate(f, -40, log(40), rel.tol = 1e-10,
                          abs.tol = 1e-12, subdivisions = 500L)$value
    cat("calibration", shape, p, "error", estimate - p, "\n")
    stopifnot(abs(estimate - p) < 1e-8)
  }
}
n <- 200000
for (i in seq_along(c(0.5, 1, 2))) {
  shape <- c(0.5, 1, 2)[i]
  set.seed(3100 + i)
  x <- sim_survival(n, "weibull", scale = 2, shape = shape, censoring = 0.3)
  for (t in c(1, 2, 4)) {
    s <- exp(-(t / 2)^shape)
    z <- (mean(x$event_time > t) - s) / sqrt(s * (1 - s) / n)
    cat("weibull", shape, "time", t, "survival z", z, "\n")
    stopifnot(abs(z) < 5)
  }
  z <- (mean(x$status == 0) - 0.3) / sqrt(0.3 * 0.7 / n)
  cat("weibull", shape, "censoring", mean(x$status == 0), "z", z, "\n")
  stopifnot(abs(z) < 5)
}
set.seed(4220)
x <- sim_survival(n, "exponential", scale = 2, censoring = 0.3)
zc <- (mean(x$status == 0) - 0.3) / sqrt(0.3 * 0.7 / n)
s <- exp(-1)
zs <- (mean(x$event_time > 2) - s) / sqrt(s * (1 - s) / n)
cat("exponential", "censoring", mean(x$status == 0), "z", zc,
    "survival at 2", mean(x$event_time > 2), "z", zs, "\n")
stopifnot(abs(zc) < 5, abs(zs) < 5)
