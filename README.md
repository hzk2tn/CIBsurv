# CIBsurv

CIBsurv provides confidence intervals and bands for right-censored survival data, together with visualization, simulation, and selected Cox-model diagnostics. An interval at one time, simultaneous intervals at selected times, and a band over a continuous interval answer different coverage questions.

## Methods

* Kaplan-Meier pointwise Greenwood intervals and simultaneous Bonferroni, Sidak and Greenwood max-t intervals at selected times.
* Jackknife and nonparametric bootstrap max-t intervals at selected times.
* Hall-Wellner and equal-precision bands over a specified continuous interval, and Bonferroni-based bands for differences between two curves.
* Plotting functions for intervals and bands; Cox-Snell, martingale and deviance residual diagnostics; simulation and empirical coverage evaluation; and fixed progressive Type II censoring calculations.

Methods have different assumptions and supported data types. In particular, the bootstrap band is simultaneous over the requested finite set of times, not a continuous-time band. The continuous bands require nondegenerate estimates throughout the domain; their numerical calibration has documented limits and a refinement check, not a rigorous error bound. See `?conf_bands`, `?bootstrap_bands` and the individual function documentation.

## Installation

The 0.1.0 release is being prepared for CRAN and has not yet been accepted. Install the development version from GitHub:

```r
install.packages("remotes")
remotes::install_github("hzk2tn/CIBsurv")
```

After CRAN acceptance, `install.packages("CIBsurv")` will install the published version.

## Example

```r
library(CIBsurv)

set.seed(17)
observed <- sim_survival(100, scale = 2, censoring = 0.3)
times <- c(0.5, 1, 1.5)

# Each interval addresses uncertainty at one time.
pointwise <- surv_ci(observed, times = times, conf_type = "log-log")
pointwise

# These intervals address the three requested times jointly.
joint <- simultaneous_ci(observed, times = times, method = "bonferroni")
plot_simultaneous_ci(joint)

# The band addresses the whole specified interval, when supported.
fit <- survival::survfit(survival::Surv(time, status) ~ 1, data = observed)
band <- conf_bands(fit, method = "hall_wellner", time_range = c(0.5, 1.5))
plot_bands(band, fit = fit)
```

The [empirical coverage case study](https://github.com/hzk2tn/CIBsurv/tree/main/validation/case-study) compares methods using paired simulated datasets and distinguishes individual-time, selected-time joint and continuous coverage. Its assumptions and Monte Carlo uncertainty are reported with the results. The [progressive censoring guide](https://github.com/hzk2tn/CIBsurv/blob/main/docs/PROGRESSIVE_TYPE_II.md) describes its assumptions and numerical limitations.

## Authors and license

Jameson (Max) Clements (maintainer), Isabel Lloyd, Zoe Borja, Brenna Peterman, Jill Eberhart, Kami Meier, Siwen Liao, Wesley Booth, and George Li. Distributed under GPL-3. See [CONTRIBUTING.md](https://github.com/hzk2tn/CIBsurv/blob/main/CONTRIBUTING.md) for the contributor workflow.
