# Proposed API conventions

All conventions below are proposals for agreement by the confidence interval, band, visualization, diagnostic, and simulation owners. They are not implemented contracts and do not assign or change anyone's methods.

- **Names:** Prefer descriptive `snake_case` function and argument names. Use the same term for the same concept across methods; avoid abbreviations that hide statistical meaning.
- **Inputs:** Discuss whether functions should accept `survival::Surv` responses, fitted `survival::survfit` objects, or both. Document the required class, censoring assumptions, supported models, weights, and missing values rather than silently converting incompatible inputs.
- **Confidence level:** Propose `conf_level`, a scalar probability strictly between 0 and 1 (for example, `0.95`), and document method-specific restrictions. Keep it distinct from alpha and from pointwise versus simultaneous coverage.
- **Times and domains:** Propose an optional `times` vector in the model's time units; band methods should state their supported domain, endpoints, interpolation, and treatment of times outside support. Agree on defaults with the method owners.
- **Results:** Consider a named, documented list or data frame carrying estimates, lower and upper bounds, evaluation times, confidence level, method, and assumptions. Band results should additionally identify their domain and simultaneous coverage. Agree on classes and field names before consumers depend on them.
- **Groups:** Preserve explicit group identifiers, ordering and labels alongside each estimate; document how model strata map to results and what happens for empty or sparse groups.
- **Randomness:** Stochastic methods should document random-number use and permit reproducibility with `set.seed()`. Agree whether an explicit seed or RNG argument is needed; avoid leaving unexpected global RNG changes.
- **Errors:** Validate inputs at the public boundary, give actionable errors for unsupported inputs, and use warnings for recoverable limitations. Do not silently return invalid bounds or suppress convergence problems.
- **Interoperability:** Agree on a stable result contract that plotting, diagnostics, and simulation can consume without re-fitting models or assuming undocumented internals. Preserve method metadata; distinguish pointwise intervals from simultaneous bands and numerical failure from valid results.
