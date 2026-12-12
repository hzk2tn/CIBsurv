# Presentation figures

Run from the repository root:

```sh
Rscript validation/case-study/presentation-figures/make-figures.R /path/to/replication-records.csv.gz
```

The optional replication file checks all 40 coverage indicators and widths against the retained records. The script uses `xml2`, `ggplot2`, and `svglite`. It reads the existing study SVGs and summary CSV; it does not run a simulation or fit a model. The original run retained the random streams, coverage indicators and widths but did not save individual observed datasets or interval endpoints. To honor the no-rerun constraint, the displayed Kaplan-Meier curve, censor marks and interval endpoints are recovered from the original vector figures. They are therefore limited by the original SVG's 0.01-point coordinate rounding; they are visual reconstructions, not a new exact data archive. The known true survival curve and published summary rates are plotted directly. The five rates are asserted against the committed summary table.

The representative plot uses the existing n = 100, 30% censoring example, replication 6. The 40-interval plot uses the same first 40 replications as the original figure. The dashed horizontal line marks the true survival probability at time 1. The coverage-results dashed line marks 95%; the asterisk distinguishes the pointwise method's joint result from its individual-time target. PNGs are 2400 by 1728 pixels; SVGs are vector graphics. Figures use white panels, simple axes and the teal accent visible in the project presentation.
