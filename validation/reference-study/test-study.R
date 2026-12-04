# Run from the repository root: Rscript validation/reference-study/test-study.R
devtools::load_all(quiet = TRUE)
source("validation/reference-study/study.R")
library(testthat)

test_that("reference adapters return documented finite steps", {
  set.seed(77)
  event <- rweibull(100, 1.5, scale = 2); censor <- rexp(100, .3)
  observed <- data.frame(time = pmin(event, censor), status = as.integer(event <= censor))
  settings <- list(conf_level = .95, band_domain = c(.5, 1.5))
  for (method in c("km-log", "km-loglog", "kmci-loghall", "kmci-logep")) {
    result <- reference_adapter(method)(observed, c(.5, 1, 1.5), settings)
    expect_true(is.numeric(result$lower) && length(result$lower) == 3)
    expect_true(all(is.finite(result$lower)))
    if (startsWith(method, "kmci-")) {
      expect_equal(result$band$breaks[1], .5)
      expect_true(all(is.finite(result$band$upper)))
      idx <- findInterval(c(.5, 1, 1.5), result$band$breaks)
      expect_equal(result$lower, result$band$lower[idx])
      fit <- survival::survfit(survival::Surv(time, status) ~ 1, data = observed,
                               conf.int = .95, conf.type = "log-log")
      raw <- km.ci::km.ci(fit, conf.level = .95, tl = .5, tu = 1.5,
                          method = if (method == "kmci-loghall") "loghall" else "logep")
      raw_idx <- findInterval(result$band$breaks, raw$time)
      expect_equal(result$band$lower, raw$lower[raw_idx])
      expect_equal(result$band$upper, raw$upper[raw_idx])
    } else {
      fit <- survival::survfit(survival::Surv(time, status) ~ 1, data = observed,
        conf.int = .95, conf.type = if (method == "km-log") "log" else "log-log")
      raw <- summary(fit, times = c(.5, 1, 1.5), extend = FALSE)
      expect_equal(result$lower, raw$lower)
      expect_equal(result$upper, raw$upper)
    }
  }
  settings$conf_level <- .99
  expect_match(reference_adapter("kmci-logep")(observed, 1, settings)$unsupported, "nair.99")
  expect_match(reference_adapter("km-log")(observed, max(observed$time) + 1, settings)$unsupported, "follow-up")
})

test_that("shards resume and paired comparisons reject mismatches", {
  dir <- tempfile("reference-study-"); dir.create(dir)
  design <- data.frame(n = 50L, censoring = 0, shape = .5, conf_level = .95)
  paths <- run_reference_study(dir, design, methods = c("km-log", "km-loglog"), repetitions = 4, chunk_size = 4)
  before <- lapply(paths, readRDS)
  expect_identical(paths, run_reference_study(dir, design, methods = c("km-log", "km-loglog"), repetitions = 4, chunk_size = 4))
  expect_identical(before, lapply(paths, readRDS))
  p <- paired_difference(before[[1]], before[[2]], "pointwise", time_index = 2)
  expect_equal(p$paired_success + p$omitted, 4)
  changed <- before[[2]]; changed$meta$seed <- changed$meta$seed + 1
  expect_error(paired_difference(before[[1]], changed), "not paired")
})

test_that("multi-chunk results can be paired without duplication", {
  dir <- tempfile("reference-chunks-"); dir.create(dir)
  design <- data.frame(n = 50L, censoring = 0, shape = 2, conf_level = .95)
  paths <- run_reference_study(dir, design, methods = c("km-log", "km-loglog"), repetitions = 4, chunk_size = 2)
  a <- combine_reference_shards(paths[grepl("_km-log_", paths)])
  b <- combine_reference_shards(paths[grepl("_km-loglog_", paths)])
  expect_equal(a$meta$ids, 1:4)
  expect_equal(paired_difference(a, b, "joint")$paired_success, 4)
  expect_equal(paired_difference(a, b, "pointwise_width", 2)$paired_success, 4)
  expect_error(combine_reference_shards(rep(paths[1], 2)), "duplicate")
})
