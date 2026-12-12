## CIBsurv 0.1.0: initial submission preparation

This is a proposed first submission. Cross-platform and external checks are pending; this file will be updated with actual results before submission. The maintainer must confirm contributor agreement and source provenance before making the required CRAN warranties.

* Windows x86-64, R 4.6.1: `R CMD check --as-cran` on the 0.1.0 source tarball, 0 errors, 0 warnings, 1 note. The note identifies the package as a new submission and gives the maintainer. PDF and HTML manual checks passed.
* Windows R-devel Win-builder: upload acknowledged; results pending.

The original local check attempt failed to build the PDF manual because the host TeX installation lacked Courier metrics and `makeindex`. Supplying these in an isolated check toolchain resolved the environment failure; the unsuccessful logs are retained. The Windows R 4.6.1 baseline check of the earlier development version produced no errors or warnings, with notes for its development version number and unavailable Pandoc.
