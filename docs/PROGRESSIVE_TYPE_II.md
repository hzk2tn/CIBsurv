# Progressive Type II Censoring

## Overview

Lifetime experiments investigate how long mechanical components, products, or other subjects survive before experiencing an event of interest. Observing every subject until failure may be expensive or impractical.

Progressive Type II censoring allows researchers to specify the number of failures they intend to observe and the number of surviving subjects they will withdraw after each failure.

The timing of these withdrawals affects which portions of the underlying lifetime distribution are observed. Two experiments with identical sample sizes and numbers of observed failures can therefore provide different statistical information.

CIBsurv provides tools to specify these experiments, simulate their outcomes, and calculate the marginal and joint probability distributions of observed failure ranks. These distributions provide a foundation for constructing distribution-free confidence intervals and simultaneous confidence bands.

## 1. Designing a lifetime experiment

Suppose an engineer begins a reliability experiment with 12 components and intends to observe four failures.

Consider two possible withdrawal schedules:

- **Ordinary Type II censoring:** Keep all surviving components under observation until the fourth failure.
- **Progressive Type II censoring:** Withdraw two surviving components immediately after each observed failure.

| Observed failure | Ordinary: at risk | Ordinary: withdrawn | Progressive: at risk | Progressive: withdrawn |
|---|---:|---:|---:|---:|
| 1 | 12 | 0 | 12 | 2 |
| 2 | 11 | 0 | 9 | 2 |
| 3 | 10 | 0 | 6 | 2 |
| 4 | 9 | 8 | 3 | 2 |

Both experiments begin with 12 components, observe four failures, and withdraw eight surviving components. However, they differ in when those withdrawals occur.

We can represent these experiments using `progressive_plan()`:

```r
library(CIBsurv)

ordinary <- progressive_plan(c(0, 0, 0, 8))
progressive <- progressive_plan(c(2, 2, 2, 2))

ordinary$risk
# [1] 12 11 10  9

progressive$risk
# [1] 12  9  6  3
```

Each entry in the withdrawal vector specifies the number of surviving subjects removed immediately after the corresponding failure. The vector length determines the number of observed failures, and the initial cohort size equals the number of failures plus the total number of withdrawals.

### Why does the withdrawal schedule matter?

Let $`F(t)`$ denote the underlying cumulative lifetime distribution, and let $`X_i`$ denote the time of the $`i`$th observed failure.

The quantity $`F(X_i)`$ represents the population lifetime percentile reached by that failure. For example, if $`F(X_i)=0.40`$, approximately 40% of the underlying population would fail before that time.

The expected failure percentiles under our two experimental designs are:

| Observed failure | Ordinary censoring | Progressive censoring |
|---|---:|---:|
| 1 | 7.69% | 7.69% |
| 2 | 15.38% | 16.92% |
| 3 | 23.08% | 28.79% |
| 4 | 30.77% | 46.59% |

![Line chart showing expected failure percentiles for ordinary and progressive Type II censoring across four observed failures. Both begin at 7.69 percent; the ordinary plan reaches 30.77 percent and the progressive plan reaches 46.59 percent at the fourth failure.](figures/expected-failure-percentiles.png)

*Expected population percentiles are calculated from the risk sets using the formula in Section 5. Points show expectations, not observed failure times or confidence intervals.*

Although both experiments observe the same number of failures, the progressive design tends to reach further into the underlying lifetime distribution.

This does not necessarily make it a better experimental design. With fewer components remaining under observation, subsequent failures may take longer to occur. The preferred schedule depends on the statistical objectives and practical constraints of the experiment.

## 2. Simulating progressively censored data

The `sim_progressive()` function generates individual lifetime observations under a specified withdrawal schedule.

For example, we can simulate the progressive experiment assuming Weibull-distributed component lifetimes:

```r
set.seed(17)

observed <- sim_progressive(
  progressive,
  quantile = function(u) {
    qweibull(u, shape = 2, scale = 10)
  }
)

head(observed)
table(observed$status)
```

The function returns a data frame containing one row per subject:

| Column | Description |
|---|---|
| `time` | Observed failure or withdrawal time |
| `status` | `1` for an observed failure; `0` for withdrawal |

Subjects withdrawn from the experiment are selected uniformly from the remaining survivors. Their actual, unobserved lifetimes are not returned.

The default lifetime distribution is unit-rate exponential. Other continuous lifetime distributions can be supplied through their quantile functions, allowing researchers to simulate experiments under different assumptions.

## 3. Calculating failure-rank probabilities

The population percentile reached by an observed failure varies between experiments, even when the withdrawal schedule remains unchanged.

CIBsurv provides three functions for studying this uncertainty.

### Marginal probabilities

The `pprogressive()` function calculates the probability that a specified observed failure occurs before a given population lifetime percentile.

For example, what is the probability that the fourth observed failure occurs before the population median lifetime?

```r
pprogressive(0.5, rank = 4, plan = ordinary)

pprogressive(0.5, rank = 4, plan = progressive)
```

Comparing these probabilities helps researchers understand how the withdrawal schedule affects the portion of the lifetime distribution likely to be observed.

### Marginal quantiles

The `qprogressive()` function performs the inverse calculation.

For example, we can determine the median population percentile reached by the fourth observed failure:

```r
qprogressive(0.5, rank = 4, plan = ordinary)

qprogressive(0.5, rank = 4, plan = progressive)
```

We can also calculate lower and upper quantiles that enclose 95% of the probability distribution of a particular failure rank:

```r
qprogressive(
  c(0.025, 0.975),
  rank = 4,
  plan = progressive
)
```

These calculations concern population percentiles rather than calendar time. Under the assumed progressive censoring model, their distributions do not depend on the particular continuous lifetime distribution.

### Joint probabilities

Observed failure ranks are statistically dependent. Knowing the marginal distribution of each rank is therefore insufficient to determine the probability that all ranks simultaneously fall within specified bounds.

The `progressive_rectangle()` function evaluates this joint probability.

For example, construct marginal intervals containing 95% of the probability distribution of each observed failure rank:

```r
ranks <- seq_len(progressive$m)

lower <- sapply(ranks, function(i) {
  qprogressive(0.025, rank = i, plan = progressive)
})

upper <- sapply(ranks, function(i) {
  qprogressive(0.975, rank = i, plan = progressive)
})

progressive_rectangle(lower, upper, progressive)
```

Although each marginal interval has 95% coverage, their joint coverage need not equal 95%.

This distinction is central to simultaneous statistical inference. The joint probability calculation provides a foundation for calibrating confidence bands that account for uncertainty across multiple observed failure ranks.

## 4. Available functions

| Function | Purpose |
|---|---|
| `progressive_plan()` | Specify a withdrawal schedule and calculate risk sets |
| `sim_progressive()` | Simulate progressively censored lifetime data |
| `pprogressive()` | Calculate marginal failure-rank probabilities |
| `qprogressive()` | Calculate marginal failure-rank quantiles |
| `progressive_rectangle()` | Calculate joint failure-rank probabilities |

The current implementation supports the specification, simulation, and statistical characterization of fixed withdrawal schedules. It does not automatically optimize withdrawal schedules or construct confidence bands.

## 5. Statistical foundations

Suppose $`n`$ subjects have independent and identically distributed lifetimes with continuous cumulative distribution function $`F`$. Let $`X_1,\ldots,X_m`$ denote the observed failure times, and let $`k_i`$ denote the number of subjects at risk immediately before failure $`i`$.

Under a fixed progressive Type II censoring plan, the transformed failure ranks satisfy

```math
-\log\left(1-F(X_i)\right)
=
\sum_{j=1}^{i}\frac{E_j}{k_j},
```

where $`E_1,\ldots,E_m`$ are independent unit-rate exponential random variables.

This representation makes it possible to calculate the distribution of the failure ranks without specifying $`F`$.

It also gives their expected values:

```math
\mathbb{E}[F(X_i)]
=
1-\prod_{j=1}^{i}\frac{k_j}{k_j+1}.
```

This expression produces the expected lifetime percentiles presented in Section 1.

The probability calculations use a finite-state pure-birth process, in which the transition rates correspond to the successive risk-set sizes. Matrix exponentials are evaluated using the R package `expm`.

## 6. Assumptions and numerical limitations

The implemented methods assume:

- Independent and identically distributed continuous lifetimes.
- Withdrawal counts specified before observing the experiment.
- Withdrawal of surviving subjects independently of their remaining lifetimes.

Informative or adaptive withdrawals, spontaneous censoring, competing risks, and tied failure times are not supported. The censoring mechanism differs from the independent right-censoring mechanism implemented in `sim_survival()`.

Custom lifetime quantile functions supplied to `sim_progressive()` must generate distinct, positive, finite lifetimes.

Marginal and joint probabilities are floating-point evaluations of an exact finite-sample probability law. They do not constitute exact-arithmetic probability certificates.

Transition matrices are checked for gross numerical instability, but these checks do not establish rigorous numerical error bounds.

The current implementation supports plans containing up to 10,000 subjects and 32 observed failures. Non-endpoint quantile probabilities closer than $`10^{-10}`$ to zero or one are unsupported. Extreme parameter combinations may also exceed the supported numerical range.

## References

Balakrishnan, N., and Aggarwala, R. (2000). *Progressive Censoring: Theory, Methods, and Applications*. Birkhäuser. [DOI](https://doi.org/10.1007/978-1-4612-1334-5).

Frey, J. (2005). *Inference Procedures Based on Order Statistics*. PhD dissertation, The Ohio State University. Sections 3.5–3.6. [Dissertation](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1122565389&disposition=inline).

## Development and attribution

The R implementation and selected tests were adapted from the private CIBsurv-Lab progressive censoring implementation at commit `16031607823226435dbabc4676b8c8a74685454f`, based on the GPL-3 CIBsurv package.

The development, associated derivations, and code were AI-assisted. This disclosure does not replace independent human review of the statistical assumptions or implementation.

The contribution is limited to established fixed-plan progressive censoring functionality. No confidence band optimization, unpublished design objectives, or manuscript materials are included.
