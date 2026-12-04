# Run one disjoint partition of the prespecified full design.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) stop("usage: run-worker.R output-directory worker-index worker-count pilot|full")
index <- as.integer(args[2]); count <- as.integer(args[3])
if (is.na(index) || is.na(count) || count < 1 || index < 1 || index > count) stop("invalid worker partition")
devtools::load_all(quiet = TRUE)
source("validation/reference-study/study.R")
if (!args[4] %in% c("pilot", "full")) stop("invalid worker mode")
design <- if (args[4] == "full") reference_design() else
  expand.grid(n = c(50L, 500L), censoring = c(0, .6), shape = c(.5, 2),
              conf_level = c(.95, .99), KEEP.OUT.ATTRS = FALSE)
part <- design[(seq_len(nrow(design)) - 1L) %% count == index - 1L, , drop = FALSE]
cat("Worker", index, "of", count, "scenarios:", nrow(part), "\n")
paths <- run_reference_study(args[1], design = part,
  repetitions = if (args[4] == "full") 2000L else 20L,
  chunk_size = if (args[4] == "full") 250L else 20L)
cat("Completed", length(paths), "shards\n")
