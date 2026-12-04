# CIBsurv

CIBsurv is a collaborative R package project for confidence intervals and simultaneous confidence bands in survival analysis. The package is in early development and currently contains infrastructure only; statistical functions are being developed by their owners. Authorship and licensing are pending group confirmation, so it is not release-ready.

## Installation and development

After the foundation is merged, install from GitHub with `remotes::install_github("hzk2tn/CIBsurv")` (install `remotes` first), then run `library(CIBsurv)`. Until then, a contributor can clone the foundation branch as described in [CONTRIBUTING.md](CONTRIBUTING.md).

From the repository root in R, use `devtools::load_all()` to load the local package, `devtools::test()` to run tests, and `devtools::check(document = FALSE, args = "--no-manual")` to run package checks. See [CONTRIBUTING.md](CONTRIBUTING.md) for setup and [docs/API.md](docs/API.md) for proposed interfaces.

## License status

The group has not selected a license. [OIsurv 0.2](https://raw.githubusercontent.com/cran/OIsurv/master/DESCRIPTION) declares `GPL (>= 2)`. A possible choice is GPL-3, which is compatible with OIsurv's stated terms; the group must confirm the license and applicable attribution and distribution obligations before reuse. No OIsurv code is included in this foundation.
