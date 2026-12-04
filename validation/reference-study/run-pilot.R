args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("usage: Rscript validation/reference-study/run-pilot.R <output-directory>")
devtools::load_all(quiet = TRUE)
source("validation/reference-study/study.R")
design <- expand.grid(n = c(50L, 500L), censoring = c(0, .6), shape = c(.5, 2),
                      conf_level = c(.95, .99), KEEP.OUT.ATTRS = FALSE)
gc(reset = TRUE)
start <- proc.time()[["elapsed"]]
files <- run_reference_study(args[1], design = design, repetitions = 20, chunk_size = 20)
elapsed <- proc.time()[["elapsed"]] - start
first <- lapply(files, readRDS)
resume_start <- proc.time()[["elapsed"]]
again <- run_reference_study(args[1], design = design, repetitions = 20, chunk_size = 20)
stopifnot(identical(files, again), identical(first, lapply(again, readRDS)))
resume <- proc.time()[["elapsed"]] - resume_start
statuses <- unlist(lapply(first, function(x) x$result$replications$status))
cat("pilot wall seconds:", elapsed, "resume seconds:", resume, "\n")
cat("shards:", length(files), "method evaluations:", length(statuses),
    "compressed bytes:", sum(file.info(files)$size), "\n")
print(table(statuses))
print(gc())
if (requireNamespace("ps", quietly = TRUE)) print(ps::ps_memory_info())
chosen <- first[vapply(first, function(x) x$meta$scenario$n == 50 &&
  x$meta$scenario$censoring == 0 && x$meta$scenario$shape == .5 &&
  x$meta$nominal == .95 && x$meta$method %in% c("km-log", "km-loglog"), logical(1))]
stopifnot(length(chosen) == 2)
print(paired_difference(chosen[[1]], chosen[[2]], "pointwise", time_index = 2))
