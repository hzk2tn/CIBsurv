# CIBsurv 0.1.0

* Initial release with Kaplan-Meier pointwise, finite-time simultaneous,
  bootstrap and jackknife intervals; Hall-Wellner and equal-precision
  continuous bands; and intervals and bands for survival differences.
* Adds visualization and Cox-model residual diagnostics, survival simulation
  and coverage evaluation, and progressive Type II censoring calculations.
* Seeded inference and coverage evaluation reject the Box-Muller normal RNG
  when its cached state cannot be restored; other RNG settings are unchanged.
