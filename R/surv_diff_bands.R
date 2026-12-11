.band_difference <- function(b1, b2, method, transform,
                             conf_level, component_level) {
  
  time <- sort(unique(c(b1$time, b2$time)))
  i <- findInterval(time, b1$time)
  j <- findInterval(time, b2$time)
  
  data.frame(
    time = time,
    estimate = b1$estimate[i] - b2$estimate[j],
    lower = pmax(-1, b1$lower[i] - b2$upper[j]),
    upper = pmin(1, b1$upper[i] - b2$lower[j]),
    method = method,
    conf_level = conf_level,
    transform = transform,
    group = "fit1 - fit2",
    component_conf_level = component_level,
    adjustment = "bonferroni"
  )
}

surv_diff_bands <- function(fit1, fit2,
                            method = c("hall_wellner", "equal_precision"),
                            transform = c("log_log", "linear", "arcsine"),
                            conf_level = 0.95, time_range = NULL) {
  
  method <- match.arg(method)
  transform <- match.arg(transform)
  
  .band_check_level(conf_level)
  
  time_range <- .band_range(list(.band_curve(fit1), .band_curve(fit2)), time_range)
  
  component_level <- 1 - (1 - conf_level) / 2
  
  b1 <- conf_bands(fit1, method = method, transform = transform, 
                   conf_level = component_level, time_range = time_range)
  
  b2 <- conf_bands(fit2, method = method, transform = transform,
                   conf_level = component_level, time_range = time_range)
  
  .band_difference(b1, b2, method, transform, conf_level, component_level)
}