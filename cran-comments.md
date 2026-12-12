## CIBsurv 0.1.0: initial submission preparation

This is a proposed first submission. The user confirmed on 2026-12-12 that the maintainer has all nine authors? agreement for GPL-3 distribution and contributor agreement for the 0.1.0 CRAN release. Final-head and external checks must be verified before submission.

* Ubuntu x86-64, R 4.6.2: `R CMD check --as-cran` on the release candidate source archive, 0 errors, 0 warnings and 1 note. The note identifies the package as a new submission and gives the maintainer. PDF and HTML manual checks passed, with Pandoc and HTML Tidy available.
* Windows x86-64, R 4.6.1: the updated source passed `R CMD check --as-cran`, with 0 errors, 0 warnings and the same new-submission note. PDF and HTML manual checks passed. Compared with the Ubuntu archive checked at that point, all 78 package file contents agree after normalizing line endings, except R's generated `Packaged` timestamp and builder name in DESCRIPTION. The README was clarified subsequently.
* GitHub Actions on Windows, macOS and Ubuntu: R 4.6.2 and R-devel (2026-12-11 r91059), `--as-cran --no-manual`, all six jobs completed with status OK on commit `587a8bd`. The action disabled its CRAN incoming checks. The full Ubuntu source-archive check above had incoming checks enabled.
* Windows R-devel Win-builder: the source archive with the corrected code and earlier README was uploaded; the service acknowledged receipt and its emailed results are pending. The later final-candidate upload was denied because the same filename was still queued. No final-archive Win-builder result is claimed.

The original local check attempt failed to build the PDF manual because the host TeX installation lacked Courier metrics and `makeindex`. Supplying these in an isolated check toolchain resolved the environment failure; the unsuccessful logs are retained. The earlier Ubuntu source job lacked Pandoc and HTML Tidy, resulting in two additional tool-availability notes; both tools were installed for the current-R release source check.

An earlier Win-builder R-devel run (2026-12-10 r91053) completed with 0 errors, 0 warnings and 1 incoming NOTE: a new submission and a possible spelling issue for Wellner, the correct surname of a cited author. The later uploaded archive has not yet yielded a report.
