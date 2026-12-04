# Reference simulation study plan

This is study infrastructure, not a replacement for the group's inference functions. `study.R` uses `evaluate_coverage()`; `run-pilot.R` is a bounded demonstration, and the full reference study has been authorized separately.

The completed study, limitations, and links to figures and compact result tables are in [RESULTS.md](RESULTS.md). Raw replication shards are retained separately and are identified by the included SHA-256 manifest.

## Prespecified design

Use Weibull event times with scale 2 and shapes 0.5, 1, and 2; independent exponential censoring with expected proportions 0, 0.2, 0.4, and 0.6; sample sizes 50, 100, 250, and 500; and nominal levels 0.90, 0.95, and 0.99. The target is 2,000 replications per combination: 48 data-generating scenarios, 144 scenario/level combinations, and up to 1,152,000 method evaluations for four methods.

Fix pointwise times at 0.5, 1, and 1.5, and the continuous band domain at [0.5, 1.5], in the units of scale 2. These times are specified before comparative results. They span early-to-moderate follow-up rather than the unstable far tail: under the proposed shapes, true survival at these times ranges approximately from 0.42 to 0.94. They are not selected adaptively from observed event times. A method is unsupported for a replicate if the requested time or domain extends beyond observed follow-up; this is recorded, never silently extrapolated.

## References and interpretation

- `survival::survfit` log and log-log Greenwood pointwise intervals are available in the standard survival package. They are pointwise intervals, not simultaneous bands. Both joint finite-time coverage and per-time coverage are evaluated.
- `km.ci` 0.5-6 provides log Hall–Wellner (`loghall`) and log equal-precision (`logep`) bands for an unstratified Kaplan–Meier fit with independent censoring. Its printed documentation lists 90%, 95%, and 99% tables. A local smoke test found `logep` at 99% fails with missing `critical.value.nair.99`; the adapter explicitly marks that combination unsupported for this version. It is not treated as zero coverage or silently replaced by another critical value.
- Bands are assessed only when the reference returns finite, ordered probabilities on the entire prespecified domain, with an available value at its left boundary and observed follow-up through the right boundary. Returned right-continuous steps are mapped onto the evaluation contract. Non-finite or invalid outputs and numerical warnings are recorded by the framework. No coarse grid is used for band coverage.

Sources: [survival reference manual](https://cran.r-project.org/web/packages/survival/refman/survival.html); [km.ci reference manual](https://cran.r-project.org/web/packages/km.ci/refman/km.ci.html). Availability and numeric conventions should be revalidated if package versions change.

## Pairing, summaries, and restart

For each data-generating scenario, a stable scenario seed and replication ID select an L'Ecuyer simulation stream. Different methods and nominal levels rerun the same data stream and use separate inference substreams. `evaluate_coverage()` records success, warnings, errors, unsupported results, widths, times, and coverage. Use `combine_reference_shards()` to combine chunks for each method and `paired_difference()` to compute pointwise, joint, band, or width differences with a t interval and a separate omitted count. Complete-case results are conditional on both methods succeeding and do not resolve bias from differential failure.

Each method/scenario/level/ID chunk is stored as an individually compressed RDS shard, written through a temporary file and renamed. Resume verifies exact scenario, IDs, versions, seed, and study/package source hashes before accepting an existing shard; mismatches stop rather than overwrite it. Run one writer per output directory; simultaneous writers and automatic cluster orchestration are not implemented. Preserve all shards and keep pilot and full-study directories separate.

## Run the pilot

From the repository root, with development dependencies, `survival`, `km.ci`, and optionally `ps` installed:

```sh
Rscript validation/reference-study/run-pilot.R <new-output-directory>
```

The pilot uses 20 replications for each combination of n = 50 or 500, censoring = 0 or 0.6, shape = 0.5 or 2, and nominal level 0.95 or 0.99. It records wall time, available process peak memory and R heap peak, shard size, outcomes and paired comparisons; it repeats the same run to validate resume. This is a runtime and integration pilot, not evidence for ranking methods.

## Run the authorized full study locally on Windows

From the repository root, use a separate output directory and the qualified standalone R environment:

```powershell
& .\validation\reference-study\run-local.ps1 -OutputDirectory <study-directory> -Workers 4 -WallMinutes 120 -MemoryBytes 4294967296
```

The supervisor partitions scenarios across up to four workers, limits each worker to one logical processor, configures numerical-library threads to one, and uses a Windows job object to limit combined committed worker memory and terminate owned workers if the supervisor exits. It stops after two hours or on a worker failure, leaving completed shards for a validated resume. Reuse the same worker count and output directory when resuming. Do not run two supervisors against the same output directory. After all 4,608 shards complete, run:

```sh
Rscript validation/reference-study/analyse.R <study-directory> <results-directory>
```

The analysis requires `ggplot2` and writes compact summaries, paired comparisons, failure reasons, provenance and figures. It verifies the full shard count and replication IDs before reporting.
