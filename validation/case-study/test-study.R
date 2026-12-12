pkgload::load_all('.',quiet=TRUE)
source('validation/case-study/study.R')
scenario <- list(n=50,distribution='exponential',scale=2,censoring=.2)
run <- function(m,ids=1:3) evaluate_coverage(scenario,adapter,times=times,repetitions=length(ids),
  replication_ids=ids,settings=list(method=m,conf_level=.95),seed=master_seed,
  band_domain=if(m %in% c('hall_wellner','equal_precision')) domain else NULL)
a <- run('pointwise'); b <- run('bootstrap_maxt'); c <- run('pointwise',c(3L,1L,2L))
stopifnot(identical(a$replications$simulation_stream,b$replications$simulation_stream),
  identical(a$replications$simulation_stream,c$replications$simulation_stream[c(2,3,1)]),
  identical(a$replications$joint,apply(a$replications$pointwise,1,all)))
set.seed(123); dat <- sim_survival(50,scale=2,censoring=.2)
x <- bootstrap_ci(dat,times=times,B=50,seed=1); y <- bootstrap_bands(dat,times=times,B=50,seed=1)
stopifnot(isTRUE(all.equal(unclass(x),unclass(y),check.attributes=FALSE)))
band <- run('hall_wellner',1L); stopifnot(length(band$replications$band)==1)
# A horizontal band can cover both endpoints at its break but miss the truth just before the next break.
check <- getFromNamespace('.coverage_band','CIBsurv')
z <- check(list(breaks=c(.5,1.5),lower=c(.6,.4),upper=c(.9,.8)),domain,function(t) exp(-t/2))
stopifnot(!z$covered,abs(z$width-.3)<1e-12)
# An unavailable method evaluation stays in the operational denominator.
failing <- function(observed,times,settings) stop('deliberate failure')
failed <- evaluate_coverage(scenario,failing,times=times,repetitions=2,seed=master_seed)
stopifnot(all(failed$summary$successful==0), all(failed$summary$operational==0),
          all(failed$summary$possible_upper==1), failed$failures$count==2)
cat('Case-study adapter and coverage tests passed\n')
