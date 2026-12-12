args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2) stop('Usage: Rscript validation/case-study/figures.R SHARD_DIR RESULTS_DIR')
pkgload::load_all('.',quiet=TRUE); source('validation/case-study/study.R')
input <- args[1]; output <- args[2]
dir.create(output,showWarnings=FALSE,recursive=TRUE)
library(ggplot2); library(patchwork)
cols <- c(pointwise='#0072B2',bootstrap_maxt='#D55E00',hall_wellner='#009E73',equal_precision='#CC79A7')
labels <- c(pointwise='Pointwise Greenwood',bootstrap_maxt='Bootstrap max-t',hall_wellner='Hall-Wellner',equal_precision='Equal precision')
save_gg <- function(p,name,w=12,h=8) {
  ggsave(file.path(output,paste0(name,'.png')),p,width=w,height=h,dpi=300,bg='white')
  ggsave(file.path(output,paste0(name,'.svg')),p,width=w,height=h,device=svglite::svglite,bg='white')
}
device_plot <- function(name,draw,w=11,h=7) {
  png(file.path(output,paste0(name,'.png')),width=w*300,height=h*300,res=300); draw(); dev.off()
  svglite::svglite(file.path(output,paste0(name,'.svg')),width=w,height=h,bg='white'); draw(); dev.off()
}
records <- read.csv(gzfile(file.path(input,'replication-records.csv.gz')))
eligible <- subset(records,n==100 & censoring==.3 & method %in% methods & status %in% c('success','warning'))
ids <- sort(as.integer(names(which(table(eligible$id)==length(methods)))))
shards <- list.files(input,pattern='^n100_c30_pointwise_.*[.]rds$',full.names=TRUE)
streams <- unlist(lapply(shards,function(f) {z<-readRDS(f)$result$replications; setNames(z$simulation_stream,z$id)}),recursive=FALSE)
dataset <- function(i) { assign('.Random.seed',streams[[as.character(i)]],envir=.GlobalEnv); sim_survival(100,scale=2,censoring=.3) }
realized <- vapply(ids,function(i) mean(dataset(i)$status==0),0.0)
id <- ids[order(abs(realized-.3),ids)][1]
dat <- dataset(id); fit <- survival::survfit(survival::Surv(time,status)~1,data=dat)
writeLines(sprintf('Scenario n=100, target censoring=0.30; replication %d; observed censoring=%.3f. Selection: among replications with all four methods available, minimize absolute difference between observed and target censoring; break ties by smallest replication ID. No coverage outcomes used.',id,mean(dat$status==0)),file.path(output,'example-selection.txt'))
device_plot('01_simulated_curve',function() {
  par(mar=c(4.5,4.5,3,1),cex=1.25)
  plot(fit,xlim=c(0,3),ylim=c(0,1),conf.int=FALSE,mark.time=TRUE,lwd=3,col=cols[1],xlab='Time',ylab='Survival probability',main='Simulated survival: estimate and truth')
  curve(exp(-x/2),add=TRUE,col=cols[2],lwd=3,lty=2)
  legend('topright',c('Kaplan-Meier (+ censored)','Known true survival'),col=cols[1:2],lty=c(1,2),lwd=3,bty='n',cex=.85)
})
device_plot('02_example_methods',function() {
  hw <- conf_bands(fit,method='hall_wellner',transform='log_log',time_range=domain)
  ep <- conf_bands(fit,method='equal_precision',transform='log_log',time_range=domain)
  p <- surv_ci(dat,times=times,conf_type='log-log')
  assign('.Random.seed',parallel::nextRNGSubStream(streams[[as.character(id)]]),envir=.GlobalEnv)
  boot <- bootstrap_ci(dat,times=times,conf_type='log-log',B=1000)
  par(mar=c(4.5,4.5,3,1),cex=1.15)
  plot_compare_bands(list(hw,ep),labels=c('Hall-Wellner','Equal precision'),fit=fit,col=cols[3:4],fill=FALSE,legend=NULL,xlim=domain,ylim=c(0,1),main='Four methods on one dataset',xlab='Time')
  curve(exp(-x/2),add=TRUE,col='#777777',lty=3,lwd=2)
  segments(p$time-.012,p$lower,p$time-.012,p$upper,col=cols[1],lwd=3)
  segments(boot$time+.012,boot$lower,boot$time+.012,boot$upper,col=cols[2],lwd=3)
  legend('bottomleft',c('Kaplan-Meier','True survival','Pointwise intervals','Bootstrap: 3-time intervals','Hall-Wellner band','Equal-precision band'),
    col=c('black','#777777',cols),lty=c(1,3,1,1,1,2),lwd=2,bty='n',cex=.75)
})
illustration <- do.call(rbind,lapply(seq_len(min(40,max(as.integer(names(streams))))),function(i) {
  x <- surv_ci(dataset(i),times=1,conf_type='log-log')
  data.frame(replication=i,lower=x$lower,upper=x$upper,covered=x$lower<=exp(-.5)&x$upper>=exp(-.5))
}))
p <- ggplot(illustration,aes(x=replication,ymin=lower,ymax=upper,color=covered))+
  geom_hline(yintercept=exp(-.5),linetype=2,color='black')+geom_linerange(linewidth=1)+
  scale_color_manual(values=c('TRUE'='#0072B2','FALSE'='#D55E00'),labels=c('Misses truth','Covers truth'),na.value='grey70')+
  labs(x='Repeated dataset',y='95% pointwise interval at time 1',color='Interval',title='Coverage asks how often intervals include the truth',subtitle='Dashed line: known survival probability; first 40 replications, n = 100, 30% target censoring')+
  theme_minimal(base_size=16)+theme(legend.position='bottom',panel.grid.minor=element_blank())
save_gg(p,'03_coverage_explained')
s <- read.csv(file.path(output,'summary.csv'))
s$label <- factor(labels[s$method],levels=unname(labels))
s$censor_label <- factor(paste0(100*s$censoring,'% censoring'),levels=paste0(c(10,30,50),'% censoring'))
ss <- s[(s$metric=='joint' & s$method=='bootstrap_maxt') | (s$metric=='band' & s$method %in% c('hall_wellner','equal_precision')) | (s$metric=='point_10' & s$method=='pointwise'),]
ss$target <- ifelse(ss$metric=='band','Continuous band',ifelse(ss$metric=='joint','Joint: 3 times','Individual: time 1'))
ss$target <- factor(ss$target,levels=c('Individual: time 1','Joint: 3 times','Continuous band'))
p <- ggplot(ss,aes(x=factor(n),y=conditional,color=label,group=label,shape=label))+
  geom_hline(yintercept=.95,linetype=2,color='grey35')+geom_line(linewidth=.7,position=position_dodge(.15))+
  geom_errorbar(aes(ymin=conditional_lower,ymax=conditional_upper),width=.12,position=position_dodge(.15))+
  geom_point(size=2.8,position=position_dodge(.15))+facet_grid(censor_label~target)+
  scale_color_manual(values=setNames(cols,labels))+coord_cartesian(ylim=c(.70,1))+
  labs(x='Sample size',y='Conditional coverage (95% Wilson interval)',color=NULL,shape=NULL,subtitle='Dashed line: 95% target; scales begin at 70%')+
  theme_minimal(base_size=14)+theme(legend.position='bottom',panel.grid.minor=element_blank())
save_gg(p,'04_coverage_results',13,9)
wid <- subset(s,metric=='point_10')
p1 <- ggplot(wid,aes(x=factor(n),y=mean_width,color=label,group=label,shape=label))+geom_line()+geom_point(size=2.5)+
  facet_wrap(~censor_label)+scale_color_manual(values=setNames(cols,labels))+labs(x='Sample size',y='Mean width at time 1',color=NULL,shape=NULL)+theme_minimal(base_size=13)
inc <- subset(s,metric=='joint')
p2 <- ggplot(inc,aes(x=factor(n),y=100*incomplete,color=label,group=label,shape=label))+geom_line(position=position_dodge(.3))+geom_point(size=2.5,position=position_dodge(.3))+
  facet_wrap(~censor_label)+scale_color_manual(values=setNames(cols,labels))+
  scale_y_continuous(limits=c(0,max(.1,100*max(inc$incomplete)*1.1)),expand=expansion(mult=c(.03,.03)))+
  labs(x='Sample size',y='Incomplete evaluations (%)',color=NULL,shape=NULL)+theme_minimal(base_size=13)
save_gg(p1 / p2 + plot_layout(guides='collect') & theme(legend.position='bottom'),'05_width_availability',13,10)
