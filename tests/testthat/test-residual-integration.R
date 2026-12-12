test_that("residual diagnostics retain aligned model observations", {
  set.seed(51)
  d <- data.frame(time = rexp(60), status = rep(c(1, 0), 30),
                  z = rnorm(60), x = rnorm(60))
  rownames(d) <- paste0("id", seq_len(nrow(d)))
  d$z[c(2, 9)] <- NA_real_
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  for (action in list(stats::na.omit, stats::na.exclude)) {
    f <- survival::coxph(survival::Surv(time, status) ~ z, d,
                         na.action = action, model = TRUE)
    ids <- rownames(stats::model.frame(f))
    a <- deviance_plot(f, smooth = FALSE)
    x <- setNames(d$x[match(ids, rownames(d))], ids)
    b <- martingale_plot(f, x, smooth = FALSE)
    expect_identical(rownames(a), ids)
    expect_identical(rownames(b), ids)
    dev <- stats::residuals(f, type = "deviance")
    mart <- stats::residuals(f, type = "martingale")
    if (inherits(f$na.action, "exclude")) {
      dev <- dev[-as.integer(f$na.action)]
      mart <- mart[-as.integer(f$na.action)]
    }
    expect_equal(a$deviance, unname(dev))
    lp <- stats::predict(f, type = "lp")
    if (inherits(f$na.action, "exclude")) lp <- lp[-as.integer(f$na.action)]
    expect_equal(a$x, unname(lp))
    expect_equal(b$martingale, unname(mart))
    expect_no_error(deviance_plot(f))
    expect_error(martingale_plot(f, rev(x), smooth = FALSE), "identifiers")
  }
  f <- survival::coxph(survival::Surv(time, status) ~ 1, d,
                       subset = seq_len(nrow(d)) %% 2 == 0, model = TRUE)
  ids <- rownames(stats::model.frame(f))
  x <- setNames(d$x[match(ids, rownames(d))], ids)
  expect_no_error(martingale_plot(f, x, smooth = FALSE))
  expect_error(martingale_plot(f, setNames(x, rev(ids)), smooth = FALSE), "identifiers")
  expect_error(martingale_plot(f, d$x, smooth = FALSE), "same length")
})

test_that("finite pairs, smoothing, labels, and input types are handled explicitly", {
  set.seed(52); d <- data.frame(t = rexp(40), s = rep(c(0,1), 20), x = rnorm(40))
  f <- survival::coxph(survival::Surv(t,s) ~ 1, d)
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_no_error(deviance_plot(f, xlab = "custom", ylab = "custom", smooth = FALSE))
  expect_no_error(martingale_plot(f, d$x, xlab = "custom", ylab = "custom", smooth = FALSE))
  for (arg in list(NA, c(TRUE,FALSE), 1, NULL)) {
    expect_error(deviance_plot(f, smooth = arg), "smooth")
    expect_error(martingale_plot(f, d$x, smooth = arg), "smooth")
  }
  x <- d$x; x[1:2] <- c(NA, Inf)
  expect_warning(out <- martingale_plot(f, x), "non-finite")
  expect_equal(nrow(out), nrow(d)); expect_true(is.na(out$x[1])); expect_true(is.infinite(out$x[2]))
  expect_error(martingale_plot(f, rep(NA_real_, nrow(d))), "No finite")
  expect_error(martingale_plot(f, as.character(d$x)), "numeric vector")
  expect_warning(martingale_plot(f, rep(1, nrow(d))), "LOWESS")
  x <- rep(NA_real_, nrow(d)); x[1:2] <- 1:2
  expect_warning(martingale_plot(f, x, smooth = FALSE), "non-finite")
  warnings <- character()
  withCallingHandlers(martingale_plot(f, x), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  })
  expect_true(any(grepl("LOWESS", warnings)))
})

test_that("supported Cox model types agree with survival calculations", {
  set.seed(53); n <- 80
  d <- data.frame(t = rexp(n), s = rep(c(0,1), n/2), z = rnorm(n), x = rnorm(n))
  fits <- list(null = survival::coxph(survival::Surv(t,s) ~ 1,d),
               strata = survival::coxph(survival::Surv(t,s) ~ z + strata(x > 0),d),
               weights = survival::coxph(survival::Surv(t,s) ~ z,d,weights = seq_len(n)/n + .5),
               counting = survival::coxph(survival::Surv(rep(0,n),t,s) ~ z,d))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  for (f in fits) {
    a <- deviance_plot(f, smooth = FALSE); b <- martingale_plot(f, d$x, smooth = FALSE)
    expect_equal(a$deviance, unname(stats::residuals(f, type = "deviance")))
    expect_equal(a$x, unname(stats::predict(f, type = "lp")))
    expect_equal(b$martingale, unname(stats::residuals(f, type = "martingale")))
  }
  f <- fits$counting
  events <- unname(stats::model.response(stats::model.frame(f))[, "status"])
  m <- unname(stats::residuals(f, type = "martingale"))
  expected <- unname(stats::predict(f, type = "expected"))
  expect_equal(m, events - expected)
  transformed <- sign(m) * sqrt(-2 * (m + ifelse(events == 1, log(pmax(events - m, .Machine$double.xmin)), 0)))
  expect_equal(unname(stats::residuals(f, type = "deviance")), transformed)
  d$event <- factor(ifelse(d$s == 0, "censor", ifelse(d$z > 0, "A", "B")),
                    levels = c("censor", "A", "B"))
  f <- survival::coxph(survival::Surv(t,event) ~ z, d, id = seq_len(n))
  expect_error(deviance_plot(f), "Multistate")
  expect_error(martingale_plot(f,d$x), "Multistate")
})
