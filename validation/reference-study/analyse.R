# Run after all expected shards have completed. Outputs are derived artifacts.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(2L, 3L) || (length(args) == 3L && args[3] != "pilot")) {
  stop("usage: analyse.R <study-directory> <results-directory> [pilot]")
}
pilot <- length(args) == 3L
devtools::load_all(quiet = TRUE)
source("validation/reference-study/study.R")
if (!requireNamespace("ggplot2", quietly = TRUE)) stop("install ggplot2")
dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
paths <- list.files(args[1], pattern = "[.]rds$", full.names = TRUE, recursive = TRUE)
expected_shards <- if (pilot) 64L else 4608L
expected_reps <- if (pilot) 20L else 2000L
if (length(paths) != expected_shards) stop("unexpected number of complete study shards")
source_hashes <- unname(tools::md5sum(c("R/sim-survival.R", "R/evaluate-coverage.R",
                                        "validation/reference-study/study.R")))
versions <- list(R = as.character(getRversion()), platform = R.version$platform,
                 survival = as.character(utils::packageVersion("survival")),
                 kmci = as.character(utils::packageVersion("km.ci")))
index <- do.call(rbind, lapply(paths, function(path) {
  x <- readRDS(path); m <- x$meta
  if (!identical(m$code_hashes, source_hashes) || !identical(m$versions, versions)) {
    stop("shard source or software versions differ from this analysis: ", path)
  }
  data.frame(path = path, n = m$scenario$n, censoring = m$scenario$censoring,
             shape = m$scenario$shape, nominal = m$nominal, method = m$method)
}))
design <- if (pilot) expand.grid(n = c(50L, 500L), censoring = c(0, .6), shape = c(.5, 2),
  conf_level = c(.95, .99), KEEP.OUT.ATTRS = FALSE) else reference_design()
methods <- c("km-log", "km-loglog", "kmci-loghall", "kmci-logep")
summaries <- pairs <- failures <- list(); si <- pi <- fi <- 0L
summarise <- getFromNamespace(".coverage_summary", "CIBsurv")
for (i in seq_len(nrow(design))) {
  d <- design[i, , drop = FALSE]
  groups <- list()
  for (method in methods) {
    select <- index$n == d$n & index$censoring == d$censoring & index$shape == d$shape &
      index$nominal == d$conf_level & index$method == method
    files <- index$path[select]
    if (length(files) != if (pilot) 1L else 8L) stop("missing or extra shards for scenario/method")
    x <- combine_reference_shards(files)
    if (!identical(as.integer(x$meta$ids), seq_len(expected_reps))) stop("incomplete or reordered replication IDs")
    raw <- lapply(files, readRDS)
    statuses <- unlist(lapply(raw, function(z) z$result$replications$status), use.names = FALSE)
    messages <- unlist(lapply(raw, function(z) z$result$replications$message), use.names = FALSE)
    warn <- unlist(lapply(raw, function(z) z$result$replications$warnings), use.names = FALSE)
    elapsed <- unlist(lapply(raw, function(z) z$result$replications$inference_seconds), use.names = FALSE)
    groups[[method]] <- x
    r <- x$result$replications
    for (j in seq_along(x$meta$times)) {
      si <- si + 1L
      summaries[[si]] <- cbind(d, method = method,
        summarise("pointwise", x$meta$times[j], r$pointwise[, j], r$pointwise_width[, j], r$success, .95),
        errors = sum(statuses == "error"), unsupported = sum(statuses == "unsupported"),
        warning_messages = length(warn), mean_inference_seconds = mean(elapsed))
    }
    for (metric in c("joint", if (!is.null(x$meta$domain)) "band")) {
      si <- si + 1L
      widths <- if (metric == "band") r$band_width else rep(NA_real_, length(r$success))
      summaries[[si]] <- cbind(d, method = method,
        summarise(metric, NA_real_, r[[metric]], widths, r$success, .95),
        errors = sum(statuses == "error"), unsupported = sum(statuses == "unsupported"),
        warning_messages = length(warn), mean_inference_seconds = mean(elapsed))
    }
    if (any(!is.na(messages))) {
      tab <- table(messages[!is.na(messages)])
      for (j in seq_along(tab)) {
        fi <- fi + 1L
        failures[[fi]] <- cbind(d, method = method, message = names(tab)[j], count = as.integer(tab[j]))
      }
    }
  }
  combinations <- combn(methods, 2, simplify = FALSE)
  for (m in combinations) {
    x <- groups[[m[1]]]; y <- groups[[m[2]]]
    metrics <- c("pointwise", "pointwise_width", "joint")
    if (!is.null(x$meta$domain) && !is.null(y$meta$domain)) metrics <- c(metrics, "band", "band_width")
    for (metric in metrics) for (j in if (startsWith(metric, "pointwise")) seq_along(x$meta$times) else 1L) {
      p <- paired_difference(x, y, metric, j)
      pi <- pi + 1L
      pairs[[pi]] <- cbind(d, method_a = m[1], method_b = m[2], metric = metric,
        time = if (startsWith(metric, "pointwise")) x$meta$times[j] else NA_real_,
        paired_success = p$paired_success, omitted = p$omitted, difference = p$difference,
        mcse = p$mcse, lower = p$lower, upper = p$upper)
    }
  }
  cat("Summarised", i, "of", nrow(design), "scenario/level combinations\n")
}
summary <- do.call(rbind, summaries); paired <- do.call(rbind, pairs)
failure_table <- if (length(failures)) do.call(rbind, failures) else data.frame()
write.csv(summary, file.path(args[2], "coverage-summary.csv"), row.names = FALSE, na = "")
write.csv(paired, file.path(args[2], "paired-differences.csv"), row.names = FALSE, na = "")
write.csv(failure_table, file.path(args[2], "failure-reasons.csv"), row.names = FALSE, na = "")
root <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
index$path <- substring(vapply(index$path, normalizePath, character(1), winslash = "/", mustWork = TRUE), nchar(root) + 2L)
write.csv(index, file.path(args[2], "shard-index.csv"), row.names = FALSE, na = "")
writeLines(sub("[[:space:]]+$", "", capture.output(sessionInfo())),
           con = file.path(args[2], "analysis-session.txt"))
library(ggplot2)
method_labels <- c("km-log" = "KM log (pointwise)", "km-loglog" = "KM log-log (pointwise)",
                   "kmci-loghall" = "Log Hall–Wellner band", "kmci-logep" = "Log equal-precision band")
method_colours <- c("km-log" = "#D55E00", "km-loglog" = "#0072B2",
                    "kmci-loghall" = "#CC79A7", "kmci-logep" = "#009E73")
focus_censor <- if (pilot) .6 else .4
pdat <- subset(summary, conf_level == .95 & censoring == focus_censor & metric == "pointwise" & time == 1)
pdat$n <- factor(pdat$n); pdat$shape <- factor(pdat$shape)
pointwise_floor <- max(0, floor(min(pdat$conditional_lower, na.rm = TRUE) * 20) / 20)
p <- ggplot(pdat, aes(n, conditional, colour = method, group = method)) +
  geom_hline(yintercept = .95, linetype = 2, colour = "grey40") +
  geom_errorbar(aes(ymin = conditional_lower, ymax = conditional_upper), width = .12,
                position = position_dodge(width = .35)) +
  geom_point(position = position_dodge(width = .35)) +
  facet_wrap(~shape, labeller = label_both) + coord_cartesian(ylim = c(pointwise_floor, 1)) +
  scale_colour_manual(values = method_colours, labels = method_labels) +
  labs(title = "Pointwise coverage at time 1", subtitle = sprintf("95%% nominal; %g%% expected censoring; Wilson intervals; conditional on success; y-axis starts at %.2f", 100 * focus_censor, pointwise_floor),
       x = "Sample size", y = "Empirical coverage", colour = "Reference method") + theme_minimal(base_size = 11)
ggsave(file.path(args[2], "pointwise-coverage.png"), p, width = 10, height = 5, dpi = 180)

bdat <- subset(summary, conf_level == .95 & censoring == focus_censor & metric == "band")
bdat$n <- factor(bdat$n); bdat$shape <- factor(bdat$shape)
band_floor <- max(0, floor(min(bdat$conditional_lower, na.rm = TRUE) * 20) / 20)
p <- ggplot(bdat, aes(n, conditional, colour = method, group = method)) +
  geom_hline(yintercept = .95, linetype = 2, colour = "grey40") +
  geom_errorbar(aes(ymin = conditional_lower, ymax = conditional_upper), width = .12,
                position = position_dodge(width = .3)) + geom_point(position = position_dodge(width = .3)) +
  facet_wrap(~shape, labeller = label_both) + coord_cartesian(ylim = c(band_floor, 1)) +
  scale_colour_manual(values = method_colours, labels = method_labels) +
  labs(title = "Continuous-domain band coverage", subtitle = sprintf("95%% nominal; domain [0.5, 1.5]; %g%% expected censoring; conditional on success; y-axis starts at %.2f", 100 * focus_censor, band_floor),
       x = "Sample size", y = "Empirical coverage", colour = "Reference method") + theme_minimal(base_size = 11)
ggsave(file.path(args[2], "band-coverage.png"), p, width = 10, height = 5, dpi = 180)

fdat <- subset(summary, conf_level == .99 & metric == "joint" & shape == .5)
fdat$n <- factor(fdat$n); fdat$censoring <- factor(fdat$censoring)
p <- ggplot(fdat, aes(n, censoring, fill = 1 - successful / total)) + geom_tile(colour = "white") +
  facet_wrap(~method, labeller = as_labeller(method_labels)) + scale_fill_viridis_c(limits = c(0, 1), name = "Failure or\nunsupported") +
  labs(title = "Unavailable inference results", subtitle = "99% nominal; Weibull shape 0.5; includes explicitly unsupported cases",
       x = "Sample size", y = "Expected censoring") + theme_minimal(base_size = 11)
ggsave(file.path(args[2], "failure-rates.png"), p, width = 10, height = 5, dpi = 180)

pdat <- subset(paired, conf_level == .95 & censoring == focus_censor & metric == "pointwise" & time == 1 &
                 method_a == "km-log" & method_b == "km-loglog")
pdat$n <- factor(pdat$n); pdat$shape <- factor(pdat$shape)
p <- ggplot(pdat, aes(n, difference)) + geom_hline(yintercept = 0, linetype = 2) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = .15) + geom_point() +
  facet_wrap(~shape, labeller = label_both) +
  labs(title = "Paired pointwise coverage difference", subtitle = sprintf("log minus log-log; time 1; 95%% nominal; %g%% expected censoring; both methods successful", 100 * focus_censor),
       x = "Sample size", y = "Coverage difference (95% t interval)") + theme_minimal(base_size = 11)
ggsave(file.path(args[2], "paired-difference.png"), p, width = 10, height = 5, dpi = 180)
cat("Analysis complete:", nrow(summary), "summary rows and", nrow(paired), "paired comparisons\n")
