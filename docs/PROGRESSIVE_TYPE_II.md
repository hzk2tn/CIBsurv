# Fixed-plan progressive Type II censoring

`progressive_plan()` describes prespecified nonnegative withdrawals after each
failure. The last entry counts all survivors removed at the final failure, so
the initial cohort size is the number of failures plus the sum of withdrawals.
`sim_progressive()` simulates individual iid lifetimes and selects withdrawals
uniformly from survivors. The returned `time` and `status` columns contain only
observed data. Custom lifetime quantile functions must generate positive,
finite, distinct observations. Use `set.seed()` to reproduce a simulation.

`pprogressive()` and `qprogressive()` give the probability-scale marginal law
of `F(X_i)`; `progressive_rectangle()` evaluates a joint rank rectangle.
These methods assume a fixed plan, iid continuous lifetimes, and withdrawals
independent of remaining lifetimes. Informative or adaptive withdrawals,
spontaneous censoring, competing risks and ties are not supported. They do
not model the independent right-censoring mechanism in `sim_survival()`.

On the cumulative-hazard scale, successive failure increments are independent
exponentials with rates equal to the plan's pre-failure risk counts. The
implementation evaluates the corresponding finite-state pure-birth process
with `expm`. The dependency is needed to compute stable matrix exponentials
for both marginal and joint probabilities, rather than to perform band or
design optimization. Evaluation is in floating-point arithmetic under an
exact distributional law; it is not exact arithmetic or a probability
certificate. Transition matrices are checked for gross numerical instability,
but these checks do not furnish an error bound. Supported plans are capped at
32 failures and 10,000 subjects. Non-endpoint quantile probabilities closer
than `1e-10` to zero or one are rejected. Extreme combinations may also be
rejected when the numerical hazard range is exceeded.

The rank-law and progressive censoring foundations are described by
Balakrishnan and Aggarwala, *Progressive Censoring: Theory, Methods, and
Applications* (Birkhauser, 2000),
[doi:10.1007/978-1-4612-1334-5](https://doi.org/10.1007/978-1-4612-1334-5).
The conditional order-statistic framework and rectangle calculations are also
discussed in Frey's [dissertation](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1122565389&disposition=inline),
Sections 3.5-3.6.

The R implementation and selected tests were adapted from the private
CIBsurv-Lab progressive implementation at commit
`16031607823226435dbabc4676b8c8a74685454f`, based on the GPL-3 CIBsurv
package and its retained laboratory work. That development and the associated
derivations and code were AI-assisted. This disclosure does not replace
independent human review of the statistical assumptions or implementation.
No band, numerical optimizer, unpublished design objective or manuscript
material is part of this contribution.
