# CRAN release readiness: 0.1.0

Status: **in preparation; not yet approved for CRAN submission**. This document records evidence and unresolved work, not an assertion of CRAN acceptance. The release branch starts from official main commit `4e351ced43567a1436a9b2f408d3d21f91c31fe5`.

## Policy and naming

Reviewed the [CRAN Repository Policy](https://cran.r-project.org/web/packages/policies.html) and [submission checklist](https://cran.r-project.org/web/packages/submission_checklist.html), including name uniqueness, source provenance, maintainer responsibility, execution time, portability, and R-devel checks. On 2026-12-12, `pak::pkg_name_check("CIBsurv")` reported no case-insensitive conflict in its CRAN current/archive or Bioconductor name checks. This is a time-sensitive check and does not reserve the name.

## Authorship and provenance

The nine existing authors and the single designated maintainer remain unchanged. GPL-3 is retained. Repository history contains contributor PRs and the prior confirmed author roster; this is not, by itself, evidence that every author has agreed to an initial CRAN submission. The maintainer must establish contributor agreement and confirm the right to distribute all components under the stated license before submission. No agreement is asserted by this document.

The fixed progressive Type II code and selected tests are documented as adapted from the private GPL-3 CIBsurv-Lab work at commit `16031607823226435dbabc4676b8c8a74685454f`, based on the CIBsurv codebase. The existing documentation discloses AI assistance and calls for independent human review. This disclosure has been retained. A targeted source and documentation search found no other explicit copied-code attribution, but cannot establish the provenance of every line; contributors must identify any omitted third-party code or notices.

## Validation and runtime

Baseline on official main, Windows R 4.6.1, `R CMD check --as-cran --no-manual`: 0 errors, 0 warnings and 2 notes (new development version; Pandoc unavailable). The tests took 80 seconds and the slowest example took 1.53 seconds on that host. These are baseline measurements, not 0.1.0 release checks. Current R release is 4.6.2, so release and R-devel results require separate validation. No broad suppression or deletion of numerical calibration tests has been made.

The package excludes GitHub workflows, validation studies, project documentation and development artifacts from the built source package using `.Rbuildignore`; all remain in the repository. The release build and final checks must be inspected and recorded below before submission. See `cran-comments.md` for release check results.
