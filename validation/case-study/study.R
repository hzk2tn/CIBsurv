# Case study adapters. Run from the repository root with pkgload installed.
methods <- c('pointwise', 'bootstrap_maxt', 'hall_wellner', 'equal_precision')
times <- c(.5, 1, 1.5)
domain <- c(.5, 1.5)
master_seed <- 543019L

adapter <- function(observed, times, settings) {
  m <- settings$method
  if (m == 'pointwise') x <- surv_ci(observed, times=times, conf_type='log-log')
  else if (m == 'bootstrap_maxt') {
    x <- bootstrap_ci(observed, times=times, conf_type='log-log', B=1000)
  } else {
    fit <- survival::survfit(survival::Surv(time, status) ~ 1, data=observed)
    b <- conf_bands(fit, method=m, transform='log_log', time_range=domain)
    idx <- findInterval(times, b$time)
    x <- b[idx, ]
    return(list(lower=x$lower, upper=x$upper,
      band=list(breaks=b$time, lower=b$lower, upper=b$upper)))
  }
  list(lower=x$lower, upper=x$upper)
}

run_shard <- function(job, output) {
  file <- file.path(output, sprintf('n%d_c%02d_%s_%04d.rds', job$n, round(job$censoring*100), job$method, min(job$ids)))
  if (file.exists(file)) return(file)
  out <- evaluate_coverage(list(n=job$n, distribution='exponential', scale=2, censoring=job$censoring),
    adapter, times=times, repetitions=length(job$ids), replication_ids=job$ids,
    settings=list(method=job$method, conf_level=.95),
    band_domain=if (job$method %in% c('hall_wellner','equal_precision')) domain else NULL,
    seed=master_seed)
  temp <- paste0(file, '.tmp'); saveRDS(list(job=job, result=out), temp)
  if (!file.rename(temp, file)) stop('Could not finalize shard')
  file
}
