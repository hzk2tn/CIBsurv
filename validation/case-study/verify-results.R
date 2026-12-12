# Independently reconcile published summaries with retained replication records.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2) stop('Usage: Rscript validation/case-study/verify-results.R SHARD_DIR RESULTS_DIR')
d <- read.csv(gzfile(file.path(args[1],'replication-records.csv.gz')))
s <- read.csv(file.path(args[2],'summary.csv'))
columns <- list(point_05=c('hit_05','width_05'),point_10=c('hit_10','width_10'),
                point_15=c('hit_15','width_15'),joint=c('joint',NA),band=c('band','band_width'))
near <- function(x,y) isTRUE(all.equal(x,y,tolerance=1e-12,check.attributes=FALSE))
for(i in seq_len(nrow(s))) {
  a <- s[i,]; z <- columns[[a$metric]]
  g <- d[d$n==a$n & d$censoring==a$censoring & d$method==a$method,]
  ok <- g$status %in% c('success','warning'); h <- g[[z[1]]]
  stopifnot(nrow(g)==a$total,sum(ok)==a$successful,sum(h[ok])==a$covered,
    near(mean(!ok),a$incomplete),near(sum(h[ok])/nrow(g),a$operational))
  if(sum(ok)) stopifnot(near(mean(h[ok]),a$conditional))
  if(!is.na(z[2]) && sum(ok)) stopifnot(near(mean(g[[z[2]]][ok]),a$mean_width))
}
manifest <- read.csv(file.path(args[2],'shard-sha256.csv'),stringsAsFactors=FALSE)
actual <- vapply(file.path(args[1],manifest$file),function(f) digest::digest(file=f,algo='sha256'),'')
stopifnot(identical(unname(actual),manifest$sha256))
cat('Verified',nrow(s),'summary rows and',nrow(manifest),'shard hashes\n')
