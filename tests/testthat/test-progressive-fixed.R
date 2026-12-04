test_that('plans and individual simulations honor the removal schedule', {
  p <- progressive_plan(c(2, 0, 1))
  expect_equal(p$risk, c(6, 3, 2))
  expect_equal(p$n, 6)
  set.seed(871); x <- sim_progressive(p)
  set.seed(871); expect_identical(x, sim_progressive(p))
  expect_equal(names(x), c('time', 'status'))
  expect_equal(sum(x$status), p$m)
  for (i in seq_len(p$m)) {
    t <- sort(x$time[x$status == 1])[i]
    expect_equal(sum(x$time == t & x$status == 0), p$removals[i])
  }
  expect_error(progressive_plan(c(1, -1)), 'removals')
  expect_error(progressive_plan(c(1, 0.5)), 'removals')
  expect_error(progressive_plan(rep(0, 33)), 'removals')
  expect_error(progressive_plan(c(10000)), 'removals')
  expect_error(sim_progressive(p, function(u) rep(1, length(u))), 'distinct')
  expect_error(sim_progressive(p, 1), 'function')
})

test_that('marginal probabilities agree with independent beta laws', {
  n <- 8
  for (i in seq_len(n)) {
    x <- c(0, 0.01, 0.3, 0.9, 1)
    expect_equal(pprogressive(x, i, rep(0, n)), stats::pbeta(x, i, n - i + 1), tolerance = 2e-10)
  }
  for (p in c(1e-10, 1e-7, 0.01, 0.5, 0.95, 1 - 1e-7)) {
    q <- qprogressive(p, 1, c(9999))
    expect_equal(pprogressive(q, 1, c(9999)), p, tolerance = 2e-9)
    expect_equal(q, stats::qbeta(p, 1, 10000), tolerance = 2e-10)
  }
  expect_equal(qprogressive(c(0, 1), 1, c(3)), c(0, 1))
  # Upper-tail inversion for later ranks uses a direct survival calculation.
  p <- c(1e-8, .01, .5, .95, 1 - 1e-7, 1 - 1e-10)
  expect_equal(qprogressive(p, 2, c(0, 2)), stats::qbeta(p, 2, 3), tolerance = 1e-8)
  expect_error(qprogressive(1e-12, 1, c(3)), '1e-10')
  expect_error(pprogressive(0.4, 0, c(3)), 'rank')
  expect_error(pprogressive(1.1, 1, c(3)), 'finite values')
  x <- c(0.001, 0.01, 0.03, 0.1)
  expect_equal(pprogressive(x, 32, c(rep(0, 31), 10000 - 32)),
               stats::pbeta(x, 32, 10000 - 32 + 1), tolerance = 1e-9)
})

test_that('joint probabilities match independent analytical and rational checks', {
  expect_equal(progressive_rectangle(0.1, 0.8, 2), 0.9^3 - 0.2^3, tolerance = 1e-11)
  expect_equal(progressive_rectangle(c(0, 0, 0.25, 0.5), c(0.5, 0.75, 1, 1), rep(0, 4)), 13/16, tolerance = 1e-11)
  expect_equal(progressive_rectangle(c(0, 0), c(1, 1), c(4, 2)), 1)
  expect_equal(progressive_rectangle(c(.3, .2), c(.3, .9), c(0, 1)), 0)
  expect_equal(progressive_rectangle(c(0, 0), c(.4, .6), c(0, 1)),
               1 - (1 - .4)^3 - 3 * (1 - .6)^2 * (1 - (1 - .4)), tolerance = 1e-10)
  # Rational values were independently computed from the progressive density.
  expect_equal(progressive_rectangle(c(0, .1, .2, .25), c(.5, .75, .8, .9), c(4, 0, 1, 3)),
               26060563788273721 / 40960000000000000, tolerance = 1e-10)
  expect_equal(progressive_rectangle(c(.1, 0, .2), c(.6, .8, .9), c(1, 2, 0)),
               269333 / 625000, tolerance = 1e-10)
  expect_error(progressive_rectangle(c(0, 0), c(1, 1.1), c(0, 1)), 'lower and upper')
})

test_that('subject-level simulation agrees with rank and rectangle laws', {
  plan <- progressive_plan(c(2, 0, 1))
  lower <- c(.02, .08, .15); upper <- c(.45, .65, .85)
  marginal <- pprogressive(.3, 2, plan)
  joint <- progressive_rectangle(lower, upper, plan)
  set.seed(2026)
  hits <- replicate(5000, {
    dat <- sim_progressive(plan, function(u) stats::qweibull(u, shape = 1.3, scale = 2))
    ranks <- stats::pweibull(sort(dat$time[dat$status == 1]), shape = 1.3, scale = 2)
    c(ranks[2] <= .3, all(ranks >= lower & ranks <= upper))
  })
  for (i in 1:2) {
    expected <- c(marginal, joint)[i]
    expect_lt(abs(mean(hits[i, ]) - expected), 6 * sqrt(expected * (1 - expected) / ncol(hits)) + .002)
  }
  dat <- sim_progressive(plan)
  expect_s3_class(survival::Surv(dat$time, dat$status), 'Surv')
})
