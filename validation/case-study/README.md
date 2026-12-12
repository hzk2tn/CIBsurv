# Empirical coverage case study

This study evaluates the integrated CIBsurv methods from main at commit `147a75068cfcfa070330473fcddfb1c32d02fc8a`. It is a simulation illustration, not evidence of performance for every survival distribution or dependent censoring process. See [RESULTS.md](RESULTS.md), [slide text](SLIDES.md), and the [results and figures](results/).

## Protocol

Nine scenarios cross n = 50, 100 and 500 with expected censoring probabilities 0.10, 0.30 and 0.50. Independent exponential event times have scale 2 and independent exponential censoring times are calibrated by `sim_survival()`. Actual censoring varies by sample. Survival truth is exp(-t/2). All methods have nominal 95% coverage and use log-log limits. The three evaluation times are 0.5, 1 and 1.5. Hall-Wellner and equal-precision bands use the continuous domain [0.5, 1.5].

The planned target is 1,000 independent, paired datasets per scenario. Shards are scheduled across all nine scenarios and methods at each replication batch before the next batch. `evaluate_coverage()` uses the same master seed 543019 and replication ID for every method, giving identical simulated datasets. The same streams are also reused across scenarios, so scenario results may be correlated; Monte Carlo intervals here describe individual scenarios rather than assuming independent scenario contrasts. Inference uses separate, deterministic substreams. The nonparametric bootstrap max-t uses 1,000 subject resamples. `bootstrap_bands()` delegates to `bootstrap_ci()`, so it is not rerun or counted as a distinct method. Bootstrap targets simultaneous coverage only at the three selected times. Pointwise intervals target coverage separately at each time. Continuous bands have a stronger, different target.

The evaluation records one complete/incomplete status per method and dataset: if any requested limit is invalid or a requested band is unsupported, the entire method evaluation is incomplete. Conditional coverage and width use complete evaluations; operational coverage counts incomplete evaluations as not covered, and `possible_upper` counts them as covered. Neither resolves what an unavailable interval would have covered. Wilson intervals quantify Monte Carlo uncertainty for coverage; t intervals quantify simulation uncertainty for mean width. Average continuous-band width is integrated over time. Pointwise and selected-time joint width in `summary.csv` are reported at each selected time (joint width is not defined). A warning with valid limits is retained as a successful evaluation and recorded separately.

Continuous coverage is checked exactly for a monotone continuous truth against each right-continuous step segment, including one-sided limits and the endpoint, not just on a coarse grid. Method comparisons on differing success sets can be misleading: `paired.csv` gives coverage differences on common complete replications and omitted counts. Such conditioning can itself select atypical data. The uncertainty intervals are Monte Carlo intervals, not confidence intervals for the true survival curve, and descriptive comparisons are not multiplicity-adjusted.

## Reproduction

Run from the repository root with R, package dependencies and `pkgload`, `digest`, `ggplot2`, `patchwork`, `svglite`, and `testthat` installed. Use an empty output directory outside the repository; keep it for resumability and custody. The output directory must be dedicated to one run with the same code, seed, settings, replication count, and chunk size: existing shards are reused, not revalidated before resumption. Avoid concurrent writers. Shards are committed with a temporary file then rename. A different chunk size can overlap existing shards; analysis rejects duplicated IDs.

```sh
Rscript validation/case-study/test-study.R
Rscript validation/case-study/run.R /path/to/external-shards 1000 8 25
Rscript validation/case-study/analyse.R /path/to/external-shards validation/case-study/results
Rscript validation/case-study/verify-results.R /path/to/external-shards validation/case-study/results
Rscript validation/case-study/figures.R /path/to/external-shards validation/case-study/results
```

On Windows, use a valid UTF-8 R locale and a writable user library. Each shard includes replication-level success, messages, warnings, timings, coverage, widths and RNG streams; `replication-records.csv.gz` consolidates records externally. The committed shard SHA-256 manifest identifies the external raw files. `analyse.R` verifies complete balanced IDs and rejects duplicates before publication. The example is selected without looking at coverage: among n=100, 30%-target-censoring datasets for which all four methods are available, choose observed censoring closest to 30%, breaking ties by smallest ID. It is not an average or a random draw from all simulations.

Existing [reference-package study](../reference-study/RESULTS.md) uses `survival` and `km.ci` implementations, not the CIBsurv methods evaluated here. Its previously reported results provide independent implementation context, not direct validation or a paired comparison with this study.
