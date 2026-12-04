# Making Our Functions Work Together

Since we're developing different parts of the package independently, it would be helpful to agree on a few conventions so everything works together when we combine our code.

These are suggestions for us to discuss, not requirements that have already been decided.

## Function names and arguments

- Use underscores in function and argument names, like `hall_wellner()`.
- Use `conf_level = 0.95` for a 95% confidence level.
- Use `times` when asking the user to specify times at which to calculate estimates or intervals.

## What should our functions take as inputs?

Should users pass their original survival data or a fitted survival model from the `survival` package?

For example, a user might first run:

```r
fit <- survival::survfit(
  survival::Surv(time, status) ~ 1,
  data = my_data
)
```

They could then pass `fit` into one of our functions. Some methods, particularly bootstrap methods, may also need access to the original data.

## What should our functions return?

It would be helpful if our confidence interval and band functions returned results in a similar format. For example:

| time | estimate | lower | upper |
|---:|---:|---:|---:|
| 1 | 0.85 | 0.72 | 0.94 |
| 2 | 0.70 | 0.56 | 0.82 |
| 3 | 0.55 | 0.40 | 0.68 |

These numbers are just illustrative.

We can also include the method name, confidence level, group labels (if applicable), and any other information the method needs to return.

Having consistent outputs will make it much easier to write plotting functions and compare different methods. We should also be clear about whether our results are pointwise intervals, simultaneous intervals at selected times, or confidence bands over an entire time range.

## A few general guidelines

- Document what your function takes as input and what it returns.
- Explain any assumptions or limitations, including how your function handles groups and times outside the available data.
- Write a few tests to check that your function works correctly.
- Make sure functions involving randomness can be reproduced using `set.seed()`.
- Give clear errors or warnings when a function cannot produce a valid result.

The main things we need to agree on are the inputs and outputs of our functions. Everything else can largely be worked out as we go.
