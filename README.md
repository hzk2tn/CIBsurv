# CIBsurv

CIBsurv is a collaborative R package project for confidence intervals and simultaneous confidence bands in survival analysis. The package is in early development and currently contains infrastructure only; statistical functions are being developed by their owners. It is not yet release-ready. All ten group members are intended to receive formal authorship; remaining authors will be added when their full names are confirmed.

## Installation and development

After the foundation is merged, install from GitHub with `remotes::install_github("hzk2tn/CIBsurv")` (install `remotes` first), then run `library(CIBsurv)`. Until then, a contributor can clone the foundation branch as described in [CONTRIBUTING.md](CONTRIBUTING.md).

From the repository root in R, use `devtools::load_all()` to load the local package, `devtools::test()` to run tests, and `devtools::check(document = FALSE, args = "--no-manual")` to run package checks. See [CONTRIBUTING.md](CONTRIBUTING.md) for setup and [docs/API.md](docs/API.md) for proposed interfaces.

## License

CIBsurv is licensed under GPL-3. [OIsurv 0.2](https://raw.githubusercontent.com/cran/OIsurv/master/DESCRIPTION) declares `GPL (>= 2)`, which permits GPL-3. No OIsurv code is included in this foundation; any future reuse must preserve applicable notices and meet its license obligations.
