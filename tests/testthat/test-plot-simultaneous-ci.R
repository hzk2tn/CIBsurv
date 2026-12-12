test_that("plotted segments and points use their own complete coordinates", {
  calls <- new.env(parent = emptyenv()); calls$segments <- list(); calls$points <- list(); calls$zero <- 0; calls$method <- NULL; calls$title <- NULL
  local_mocked_bindings(
    segments = function(x0, y0, x1, y1, ...) calls$segments <- list(x0=x0,y0=y0,x1=x1,y1=y1),
    points = function(x, y, ...) calls$points <- list(x=x,y=y),
    abline = function(...) calls$zero <- calls$zero + 1L,
    mtext = function(text, ...) calls$method <- text,
    title = function(main, ...) calls$title <- main,
    .package = "graphics"
  )
  d <- data.frame(time=c(4,1,2,3), estimate=c(.4,.7,.6,NA), lower=c(.3,.6,NA,.2), upper=c(.5,.8,NA,.4))
  attr(d,"ci") <- list(method="Test method", interval="pointwise", conf_level=.9, groups=c("a","b"))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_warning(out <- plot_simultaneous_ci(d), "missing limits")
  expect_equal(calls$segments$x0, c(1,3,4)); expect_equal(calls$segments$x1, c(1,3,4))
  expect_equal(calls$segments$y0, c(.6,.2,.3)); expect_equal(calls$segments$y1, c(.8,.4,.5))
  expect_equal(calls$points$x, c(1,2,4)); expect_equal(calls$points$y, c(.7,.6,.4))
  expect_equal(calls$zero, 1); expect_equal(calls$method, "Test method")
  expect_match(calls$title, "90% Pointwise confidence intervals for survival difference")
  expect_equal(out$time, 1:4); expect_true(is.na(out$lower[2])); expect_true(is.na(out$estimate[3]))
  expect_equal(out$width, c(.2,NA,.2,.2))
  expect_false(withVisible(suppressWarnings(plot_simultaneous_ci(d)))$visible)
  attr(d,"ci")$interval <- "simultaneous"
  attr(d,"ci")$conf_level <- .95
  suppressWarnings(plot_simultaneous_ci(d))
  expect_match(calls$title, "95% Simultaneous confidence intervals")
})

test_that("inputs, missing values, and graphical choices are validated", {
  d <- data.frame(time=1:3,estimate=c(.8,.7,.6),lower=c(.7,.6,.5),upper=c(.9,.8,.7))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_error(plot_simultaneous_ci(1), "data frame")
  expect_error(plot_simultaneous_ci(d[,1:3]), "missing columns")
  for (field in c("time","estimate","lower","upper")) for (value in c(Inf,-Inf)) {
    b<-d;b[[field]][2]<-value;expect_error(plot_simultaneous_ci(b), "infinite|non-finite")
  }
  b<-d;b$lower[2]<-.99;expect_error(plot_simultaneous_ci(b), "lower limit")
  expect_error(plot_simultaneous_ci(d, outcome="unknown"), "arg")
  expect_error(plot_simultaneous_ci(d, cex=0), "cex")
  expect_error(plot_simultaneous_ci(d, lwd=NA), "lwd")
  expect_error(plot_simultaneous_ci(d, col=c("red","blue")), "colour")
  b<-d;b$group<-c("a","a","b");expect_error(plot_simultaneous_ci(b), "single group")
  expect_no_error(plot_simultaneous_ci(d, col="blue", pch=17, xlab="Follow-up", ylab="Value", main="Custom", las=1))
  expect_no_error(plot_simultaneous_ci(d, outcome="difference"))
  b<-d;b$estimate<-NA_real_;expect_no_error(plot_simultaneous_ci(b))
  b<-d;b$lower<-b$upper<-NA_real_;expect_warning(plot_simultaneous_ci(b), "missing limits")
})

test_that("package CI methods produce plottable selected-time results", {
  set.seed(583); one<-sim_survival(90,scale=1,censoring=.2); two<-sim_survival(90,scale=1.5,censoring=.2)
  tt<-c(.25,.5,.75)
  both<-data.frame(time=c(one$time,two$time),status=c(one$status,two$status),group=rep(c("a","b"),each=90))
  objects<-list(surv_ci(one,times=tt),simultaneous_ci(one,times=tt),
                jackknife_ci(one,times=tt,n_sim=100,seed=3),bootstrap_ci(one,times=tt,B=100,seed=3),
                bootstrap_bands(one,times=tt,B=100,seed=3),surv_diff_ci(both,times=tt))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  for (obj in objects) {
    out<-suppressWarnings(plot_simultaneous_ci(obj))
    expect_equal(out$time,obj$time);expect_equal(out$estimate,obj$estimate)
    expect_equal(out$lower,obj$lower);expect_equal(out$upper,obj$upper)
  }
  expect_identical(attr(objects[[1]],"ci")$interval,"pointwise")
  expect_identical(attr(objects[[2]],"ci")$interval,"simultaneous")
  expect_true(.viz_is_difference(objects[[6]]))
})
