# Suggested four-slide case study

Use the PNGs for slides or SVGs for scalable editing. Each is a separate graphic; the group presentation has not been modified.

## 1. Why simulate?

**On slide**

- Real survival curves are unknown, so coverage cannot usually be checked directly.
- Simulate event times and censoring from a known model; compare the estimate with the truth.
- Repeat to learn how often a method captures the truth.

**Suggested visual:** `01_simulated_curve`.

**Speaker notes:** The Kaplan-Meier curve is calculated from observed event and censoring times. A plus sign marks a censored observation: we know that participant survived to that time, but not the eventual event time. Simulation lets us draw the true curve because we chose the data-generating model.

## 2. Design and methods

**On slide**

- Sample sizes: 50, 100, 500; expected censoring: 10%, 30%, 50%.
- Independent exponential event and censoring times; event scale = 2.
- 1,000 paired datasets in each of the nine scenarios.
- Same simulated datasets for four 95% methods: Greenwood, bootstrap, Hall-Wellner, equal precision.
- Compare at 0.5, 1 and 1.5; continuous bands span 0.5–1.5.

**Suggested visual:** `02_example_methods`.

**Speaker notes:** Each of the nine combinations uses the same replication IDs for every method. The example is selected by a prespecified censoring-based rule, not by whether it covers the truth. Bootstrap intervals here are simultaneous only at the three selected times. The two bands target the whole continuous interval. All methods use log-log transformations.

## 3. What does coverage mean?

**On slide**

- Repeat the experiment; count how often the interval contains the known truth.
- Pointwise: one time. Joint: all three chosen times. Band: every time in the domain.
- The dashed line is truth; each vertical interval comes from a new dataset.

**Suggested visual:** `03_coverage_explained`.

**Speaker notes:** A nominal 95% interval describes the long-run behavior of the procedure across repeated datasets. It does not mean there is a 95% probability that the fixed truth lies inside this particular already-computed interval. Requiring coverage at all times is a harder goal than covering at one time. Incomplete method evaluations are counted and reported separately.

## 4. Results and practical implications

**On slide**

- At n = 100 and 30% censoring: 95.1% pointwise coverage at time 1; 88.9% for all three pointwise intervals together.
- Bootstrap: 95.6% joint coverage; Hall-Wellner: 95.7% continuous coverage; equal precision: 96.1% continuous coverage.
- At 50% censoring, mean pointwise width at time 1 fell from 0.304 at n = 50 to 0.098 at n = 500.
- All evaluations returned complete limits in these scenarios; four bootstrap results warned and widened to full limits.

**Suggested visuals:** `04_coverage_results` and `05_width_availability` (or split across backup slides). See [RESULTS.md](RESULTS.md) for uncertainty and qualifications.

**Speaker notes:** Read the three coverage panels as different questions; do not rank the pointwise interval against a continuous band based on coverage alone. At 95% coverage, Monte Carlo standard error is roughly 0.7 percentage points with 1,000 replications. More observations improved precision in these scenarios, while heavier censoring widened intervals. Availability is part of performance: four bootstrap warnings produced fully widened limits despite no incomplete evaluations. These results are specific to the simulated independent-censoring setting.
