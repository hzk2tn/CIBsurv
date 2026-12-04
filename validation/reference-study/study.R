# Reference-study infrastructure; not an exported CIBsurv inference method.

reference_adapter <- function(method) {
  force(method)
  function(observed, times, settings) {
    domain <- settings$band_domain
    if (any(times > max(observed$time)) ||
        (!is.null(domain) && domain[2] > max(observed$time))) {
      return(list(unsupported = "requested time exceeds observed follow-up"))
    }
    fit <- survival::survfit(survival::Surv(time, status) ~ 1, data = observed,
                             conf.int = settings$conf_level,
                             conf.type = if (method == "km-log") "log" else "log-log")
    if (method %in% c("km-log", "km-loglog")) {
      s <- summary(fit, times = times, extend = FALSE)
      if (length(s$lower) != length(times)) return(list(unsupported = "missing pointwise limits"))
      return(list(lower = s$lower, upper = s$upper))
    }
    if (!requireNamespace("km.ci", quietly = TRUE)) stop("km.ci is not installed")
    if (utils::packageVersion("km.ci") != package_version("0.5-6")) {
      return(list(unsupported = "km.ci version has not been qualified for this adapter"))
    }
    if (method == "kmci-logep" && settings$conf_level == .99) {
      return(list(unsupported = "km.ci 0.5-6 lacks critical.value.nair.99"))
    }
    if (!method %in% c("kmci-loghall", "kmci-logep")) stop("unknown reference method")
    band <- km.ci::km.ci(fit, conf.level = settings$conf_level,
                          tl = domain[1], tu = domain[2],
                          method = if (method == "kmci-loghall") "loghall" else "logep")
    if (!length(band$time) || any(!is.finite(band$time)) ||
        is.unsorted(band$time, strictly = TRUE)) {
      return(list(unsupported = "invalid band time grid"))
    }
    breaks <- c(domain[1], band$time[band$time > domain[1] & band$time <= domain[2]])
    indices <- findInterval(breaks, band$time)
    at_times <- findInterval(times, band$time)
    if (any(indices == 0) || any(at_times == 0) ||
        any(!is.finite(band$lower[indices])) || any(!is.finite(band$upper[indices]))) {
      return(list(unsupported = "reference band does not support the requested domain"))
    }
    list(lower = band$lower[at_times], upper = band$upper[at_times],
         band = list(breaks = breaks, lower = band$lower[indices], upper = band$upper[indices]))
  }
}

reference_design <- function() {
  expand.grid(n = c(50L, 100L, 250L, 500L), censoring = c(0, .2, .4, .6),
              shape = c(.5, 1, 2), conf_level = c(.90, .95, .99),
              KEEP.OUT.ATTRS = FALSE)
}

scenario_seed <- function(n, censoring, shape, master_seed) {
  id <- match(n, c(50L, 100L, 250L, 500L)) +
    4L * (match(censoring, c(0, .2, .4, .6)) - 1L) +
    16L * (match(shape, c(.5, 1, 2)) - 1L)
  if (is.na(id)) stop("scenario not in the prespecified design")
  as.integer(master_seed + id)
}

run_reference_study <- function(output_dir, design = reference_design(),
                                methods = c("km-log", "km-loglog", "kmci-loghall", "kmci-logep"),
                                repetitions = 2000L, chunk_size = 250L, master_seed = 20261204L) {
  stopifnot(repetitions >= 1, repetitions == as.integer(repetitions), chunk_size >= 1,
            chunk_size == as.integer(chunk_size), master_seed >= 0, master_seed < .Machine$integer.max - 48)
  required <- c("n", "censoring", "shape", "conf_level")
  if (!is.data.frame(design) || !all(required %in% names(design)) || anyDuplicated(design[required])) stop("invalid or duplicate design")
  if (any(!methods %in% c("km-log", "km-loglog", "kmci-loghall", "kmci-logep")) || anyDuplicated(methods)) stop("invalid methods")
  if (!requireNamespace("survival", quietly = TRUE) || !requireNamespace("km.ci", quietly = TRUE)) stop("install survival and km.ci")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  times <- c(.5, 1, 1.5); domain <- c(.5, 1.5)
  versions <- list(R = as.character(getRversion()), platform = R.version$platform,
                   survival = as.character(utils::packageVersion("survival")),
                   kmci = as.character(utils::packageVersion("km.ci")))
  files <- c("R/sim-survival.R", "R/evaluate-coverage.R", "validation/reference-study/study.R")
  hashes <- unname(tools::md5sum(files))
  if (anyNA(hashes)) stop("run from repository root so source versions can be verified")
  chunks <- split(seq_len(repetitions), ceiling(seq_len(repetitions) / chunk_size))
  outputs <- character()
  for (i in seq_len(nrow(design))) {
    d <- design[i, , drop = FALSE]
    seed <- scenario_seed(d$n, d$censoring, d$shape, master_seed)
    scenario <- list(n = d$n, distribution = "weibull", scale = 2, shape = d$shape, censoring = d$censoring)
    for (method in methods) for (ids in chunks) {
      band <- startsWith(method, "kmci-")
      meta <- list(schema = 1L, scenario = scenario, nominal = d$conf_level, method = method,
                   times = times, domain = if (band) domain else NULL, seed = seed, ids = ids,
                   versions = versions, code_hashes = hashes)
      filename <- sprintf("n%d_c%03d_s%03d_l%03d_%s_%06d-%06d.rds", d$n,
                          round(100 * d$censoring), round(100 * d$shape),
                          round(100 * d$conf_level), method, min(ids), max(ids))
      path <- file.path(output_dir, filename)
      if (file.exists(path)) {
        old <- readRDS(path)
        if (!identical(old$meta, meta)) stop("existing shard metadata differs: ", path)
      } else {
        result <- evaluate_coverage(scenario, reference_adapter(method), times = times,
          repetitions = length(ids), replication_ids = ids, seed = seed,
          settings = list(conf_level = d$conf_level, band_domain = if (band) domain else NULL),
          band_domain = if (band) domain else NULL)
        result$replications$simulation_stream <- NULL
        tmp <- tempfile(pattern = ".shard-", tmpdir = output_dir)
        saveRDS(list(meta = meta, result = result), tmp, compress = TRUE)
        if (!file.rename(tmp, path)) stop("failed to publish shard: ", path)
      }
      outputs <- c(outputs, path)
    }
  }
  invisible(outputs)
}

combine_reference_shards <- function(paths) {
  if (!length(paths)) stop("no shards provided")
  shards <- lapply(paths, readRDS)
  shards <- shards[order(vapply(shards, function(x) min(x$meta$ids), numeric(1)))]
  template <- shards[[1]]$meta
  keys <- setdiff(names(template), "ids")
  if (any(!vapply(shards, function(x) identical(x$meta[keys], template[keys]), logical(1)))) {
    stop("cannot combine shards with different method or scenario metadata")
  }
  ids <- unlist(lapply(shards, function(x) x$meta$ids), use.names = FALSE)
  if (anyDuplicated(ids)) stop("duplicate replication identifiers")
  template$ids <- ids
  reps <- lapply(shards, function(x) x$result$replications)
  list(meta = template, result = list(replications = list(
    success = unlist(lapply(reps, `[[`, "success"), use.names = FALSE),
    pointwise = do.call(rbind, lapply(reps, `[[`, "pointwise")),
    pointwise_width = do.call(rbind, lapply(reps, `[[`, "pointwise_width")),
    joint = unlist(lapply(reps, `[[`, "joint"), use.names = FALSE),
    band = unlist(lapply(reps, `[[`, "band"), use.names = FALSE),
    band_width = unlist(lapply(reps, `[[`, "band_width"), use.names = FALSE))))
}

paired_difference <- function(a, b, metric = c("pointwise", "joint", "band", "pointwise_width", "band_width"), time_index = 1L) {
  metric <- match.arg(metric)
  if (!identical(a$meta$scenario, b$meta$scenario) || !identical(a$meta$seed, b$meta$seed) ||
      !identical(a$meta$ids, b$meta$ids) || !identical(a$meta$nominal, b$meta$nominal) ||
      !identical(a$meta$times, b$meta$times) || !identical(a$meta$versions, b$meta$versions) ||
      !identical(a$meta$code_hashes, b$meta$code_hashes)) stop("shards are not paired")
  if (metric %in% c("band", "band_width") &&
      (is.null(a$meta$domain) || !identical(a$meta$domain, b$meta$domain))) stop("both methods must provide bands over the same domain")
  av <- a$result$replications[[metric]]; bv <- b$result$replications[[metric]]
  if (metric %in% c("pointwise", "pointwise_width")) {
    if (length(time_index) != 1 || !is.numeric(time_index) || !is.finite(time_index) ||
        time_index != floor(time_index) || time_index < 1 || time_index > length(a$meta$times)) stop("invalid time_index")
    av <- av[, time_index]; bv <- bv[, time_index]
  }
  keep <- a$result$replications$success & b$result$replications$success & !is.na(av) & !is.na(bv)
  x <- as.numeric(av[keep]) - as.numeric(bv[keep])
  estimate <- if (length(x)) mean(x) else NA_real_
  se <- if (length(x) > 1) stats::sd(x) / sqrt(length(x)) else NA_real_
  margin <- if (length(x) > 1) stats::qt(.975, length(x) - 1) * se else NA_real_
  list(metric = metric, paired_success = length(x), omitted = length(keep) - length(x),
       difference = estimate, mcse = se, lower = estimate - margin, upper = estimate + margin)
}
