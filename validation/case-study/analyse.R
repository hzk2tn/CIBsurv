args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 2 || length(args)>3) stop('Usage: Rscript validation/case-study/analyse.R SHARD_DIR RESULTS_DIR [MAX_REPLICATION]')
pkgload::load_all('.',quiet=TRUE)
source('validation/case-study/study.R')
input <- args[1]; output <- args[2]
dir.create(output,recursive=TRUE,showWarnings=FALSE)
files <- sort(list.files(input,pattern='[.]rds$',full.names=TRUE))
if(length(args)==3) {
  cap <- as.integer(args[3]); if(is.na(cap) || cap<1) stop('Invalid replication cap')
  files <- files[vapply(files,function(f) max(readRDS(f)$job$ids)<=cap,TRUE)]
}
if (!length(files)) stop('No shards')
streams_by_id <- new.env(hash=TRUE, parent=emptyenv())
rows <- lapply(files,function(file) {
  s <- readRDS(file); j <- s$job; r <- s$result$replications
  stopifnot(identical(r$id,j$ids), s$result$rng$master_seed==master_seed,
            j$n %in% c(50L,100L,500L),j$censoring %in% c(.1,.3,.5),j$method %in% methods)
  for (i in seq_along(r$id)) {
    key <- as.character(r$id[i]); stream <- r$simulation_stream[[i]]
    if (exists(key,envir=streams_by_id,inherits=FALSE)) {
      if (!identical(get(key,envir=streams_by_id),stream)) stop('Simulation streams do not match by replication ID')
    } else assign(key,stream,envir=streams_by_id)
  }
  data.frame(n=j$n,censoring=j$censoring,method=j$method,id=r$id,
    status=r$status,message=r$message, warnings=vapply(r$warnings,paste,collapse=' | ',FUN.VALUE=''),
    seconds=r$inference_seconds, hit_05=r$pointwise[,1], hit_10=r$pointwise[,2], hit_15=r$pointwise[,3],
    joint=r$joint, band=r$band, width_05=r$pointwise_width[,1], width_10=r$pointwise_width[,2],
    width_15=r$pointwise_width[,3], band_width=r$band_width)
})
d <- do.call(rbind,rows)
key <- paste(d$n,d$censoring,d$method,d$id)
if(anyDuplicated(key)) stop('Duplicate replication keys')
counts <- aggregate(id~n+censoring+method,d,length); names(counts)[4] <- 'completed'
if(nrow(counts)!=36 || any(counts$completed != max(d$id))) stop('Unbalanced or incomplete study')
for (g in split(d,interaction(d$n,d$censoring,d$method,drop=TRUE)))
  if (!identical(sort(g$id),seq_len(max(d$id)))) stop('Missing replication IDs')
summary_fun <- getFromNamespace('.coverage_summary','CIBsurv')
summaries <- lapply(split(d,interaction(d$n,d$censoring,d$method,drop=TRUE)),function(g) {
  metrics <- list(point_05=c('hit_05','width_05'),point_10=c('hit_10','width_10'),
                  point_15=c('hit_15','width_15'),joint=c('joint',NA),band=c('band','band_width'))
  if (!g$method[1] %in% c('hall_wellner','equal_precision')) metrics$band <- NULL
  do.call(rbind,lapply(names(metrics),function(metric) {
    z <- metrics[[metric]]; ok <- g$status %in% c('success','warning')
    x <- summary_fun(metric,NA_real_,g[[z[1]]],if(is.na(z[2])) rep(NA_real_,nrow(g)) else g[[z[2]]],ok,.95)
    cbind(n=g$n[1],censoring=g$censoring[1],method=g$method[1],x,
          incomplete=mean(!ok),warnings=mean(g$status=='warning'))
  }))
})
summary <- do.call(rbind,summaries)
write.csv(summary,file.path(output,'summary.csv'),row.names=FALSE,na='')
write.csv(counts,file.path(output,'counts.csv'),row.names=FALSE)
failure <- d[!d$status %in% c('success','warning'),c('n','censoring','method','status','message')]
if(nrow(failure)) { failure$count <- 1L; failure <- aggregate(count~.,failure,sum) }
write.csv(failure,file.path(output,'failure-reasons.csv'),row.names=FALSE,na='')
# Pair every method with pointwise for joint coverage, and compare the two bands on common successes.
paired <- list()
for(n in c(50L,100L,500L)) for(cens in c(.1,.3,.5)) {
  sub <- d[d$n==n & d$censoring==cens,]
  pairs <- rbind(cbind('pointwise',setdiff(methods,'pointwise')),c('hall_wellner','equal_precision'))
  for (k in seq_len(nrow(pairs))) {
    a <- sub[sub$method==pairs[k,1],]; b <- sub[sub$method==pairs[k,2],]
    ab <- merge(a,b,by='id',suffixes=c('_a','_b'))
    metric <- if(all(pairs[k,] %in% c('hall_wellner','equal_precision'))) 'band' else 'joint'
    x <- ab[[paste0(metric,'_a')]]; y <- ab[[paste0(metric,'_b')]]; ok <- !is.na(x)&!is.na(y)
    delta <- as.numeric(x[ok])-as.numeric(y[ok]); se <- if(length(delta)>1) sd(delta)/sqrt(length(delta)) else NA_real_
    paired[[length(paired)+1]] <- data.frame(n=n,censoring=cens,method_a=pairs[k,1],method_b=pairs[k,2],metric=metric,
      common=sum(ok),omitted=sum(!ok),coverage_a=mean(x[ok]),coverage_b=mean(y[ok]),difference=mean(delta),mcse=se,
      lower=mean(delta)-1.96*se,upper=mean(delta)+1.96*se)
  }
}
write.csv(do.call(rbind,paired),file.path(output,'paired.csv'),row.names=FALSE)
con <- gzfile(file.path(input,'replication-records.csv.gz'),'wt'); write.csv(d,con,row.names=FALSE,na=''); close(con)
manifest <- data.frame(file=basename(files),sha256=vapply(files,function(f) digest::digest(file=f,algo='sha256'),''))
write.csv(manifest,file.path(output,'shard-sha256.csv'),row.names=FALSE)
cat('Records:',nrow(d),'replications per scenario/method:',max(d$id),'\n')
