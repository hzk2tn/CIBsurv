## CIBsurv 0.1.0: initial submission preparation

This is a proposed first submission. Cross-platform and external checks are pending; this file will be updated with actual results before submission. The maintainer must confirm contributor agreement and source provenance before making the required CRAN warranties.

* A superseded 0.1.0 candidate passed Windows x86-64, R 4.6.1, `R CMD check --as-cran` with 0 errors, 0 warnings and 1 note identifying the package as a new submission. PDF and HTML manual checks passed. The final candidate still requires a fresh check after the RNG correction.
* Windows R-devel Win-builder: a superseded candidate's upload was acknowledged; the final candidate must be checked separately.

The original local check attempt failed to build the PDF manual because the host TeX installation lacked Courier metrics and `makeindex`. Supplying these in an isolated check toolchain resolved the environment failure; the unsuccessful logs are retained. The Windows R 4.6.1 baseline check of the earlier development version produced no errors or warnings, with notes for its development version number and unavailable Pandoc.
