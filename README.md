# CIBsurv

**Confidence Intervals and Bands for Survival Analysis**

CIBsurv is an open-source R package for constructing, visualizing, and evaluating confidence intervals and simultaneous confidence bands for survival functions.

An ordinary 95% confidence interval describes uncertainty in an estimated survival probability at a particular time. Simultaneous confidence intervals and bands extend this idea by accounting for uncertainty across multiple time points or an entire time interval.

CIBsurv brings these methods together in a single package designed to complement R's existing `survival` package.

## Features

The package is being developed around four areas:

| Area | Methods and functionality |
|---|---|
| Confidence intervals | Pointwise and simultaneous intervals, bootstrap and jackknife methods, and comparisons between survival curves |
| Confidence bands | Hall–Wellner, equal precision, and bootstrap confidence bands |
| Visualization and diagnostics | Survival curve plots, comparisons of inference methods, and residual diagnostics |
| Simulation | Survival data generation and empirical evaluation of coverage, precision, and statistical performance |

## Installation

Install the development version directly from GitHub:

```r
install.packages("remotes")
remotes::install_github("hzk2tn/CIBsurv")
```

Load the package:

```r
library(CIBsurv)
```

**Development status:** CIBsurv is under active development. Statistical methods and examples will become available as their implementations are completed.

### Progressive Type II censoring

For a fixed, noninformative withdrawal schedule and iid continuous lifetimes:

```r
plan <- progressive_plan(c(2, 0, 1))
set.seed(17)
observed <- sim_progressive(plan)
median_second_rank <- qprogressive(0.5, rank = 2, plan = plan)
pprogressive(median_second_rank, rank = 2, plan = plan)
```

The returned `observed` data use `status = 1` for failure and `0` for
withdrawal. Rank probabilities numerically evaluate the exact finite-sample
law; they are not exact-arithmetic certificates. See
[the method notes](docs/PROGRESSIVE_TYPE_II.md) for assumptions, dependency
and numerical limits, and development attribution.

## Contributing

CIBsurv is a collaborative academic project developed for STAT 5430 at the University of Virginia.

- [GitHub Issues](https://github.com/hzk2tn/CIBsurv/issues) — Planned functions, assignments, and development progress.
- [Contribution Guide](https://github.com/hzk2tn/CIBsurv/blob/main/CONTRIBUTING.md) — How to develop, test, document, and submit code.
- [API Guide](https://github.com/hzk2tn/CIBsurv/blob/main/docs/API.md) — Conventions for making our functions work together.

## Authors

- Jameson (Max) Clements
- Isabel Lloyd
- Zoe Borja
- Brenna Peterman
- Jill Eberhart
- Kami Meier
- Siwen Liao
- Wesley Booth
- George Li

## License

CIBsurv is free and open-source software distributed under the GNU General Public License, version 3 (GPL-3).
