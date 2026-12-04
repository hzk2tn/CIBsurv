# End-to-end pilot test of aggregation and figure generation; uses temporary files.
devtools::load_all(quiet = TRUE)
source("validation/reference-study/study.R")
design <- expand.grid(n = c(50L, 500L), censoring = c(0, .6), shape = c(.5, 2),
                      conf_level = c(.95, .99), KEEP.OUT.ATTRS = FALSE)
study <- tempfile("study-analysis-"); results <- tempfile("study-results-")
paths <- run_reference_study(study, design = design, repetitions = 20L, chunk_size = 20L)
status <- system2(file.path(R.home("bin"), "Rscript"),
                  c("validation/reference-study/analyse.R", shQuote(study), shQuote(results), "pilot"))
stopifnot(status == 0L)
summary <- read.csv(file.path(results, "coverage-summary.csv"))
paired <- read.csv(file.path(results, "paired-differences.csv"))
stopifnot(nrow(summary) == 288L, nrow(paired) == 704L,
          all(file.exists(file.path(results, c("pointwise-coverage.png", "band-coverage.png",
                                               "failure-rates.png", "paired-difference.png")))))
example <- readRDS(paths[1]); rep <- example$result$replications
row <- subset(summary, n == example$meta$scenario$n & censoring == example$meta$scenario$censoring &
                shape == example$meta$scenario$shape & conf_level == example$meta$nominal &
                method == example$meta$method & metric == "pointwise" & time == 1)
stopifnot(nrow(row) == 1L, row$successful == sum(rep$success),
          row$covered == sum(rep$pointwise[rep$success, 2]))
bad <- readRDS(paths[1]); bad$meta$code_hashes[1] <- "mismatched-source"; saveRDS(bad, paths[1])
status <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
  c("validation/reference-study/analyse.R", shQuote(study), shQuote(tempfile()), "pilot"),
  stdout = FALSE, stderr = FALSE))
stopifnot(status != 0L)
cat("Pilot aggregation and figures verified against replication-level results.\n")
