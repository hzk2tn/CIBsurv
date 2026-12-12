# Redraw the existing study graphics without simulating or fitting any data.
# Usage: Rscript validation/case-study/presentation-figures/make-figures.R [records.csv.gz]
library(xml2)
library(ggplot2)
root <- 'validation/case-study'
out <- file.path(root,'presentation-figures')
dir.create(out,showWarnings=FALSE,recursive=TRUE)
args <- commandArgs(trailingOnly=TRUE)
svg <- function(f) { x <- read_xml(file.path(root,'results',f)); xml_ns_strip(x); x }
num <- function(x,name) as.numeric(xml_attr(x,name))
old_curve <- svg('01_simulated_curve.svg')
curve_nodes <- xml_find_all(old_curve,".//polyline[contains(@style, '#0072B2')]")
stopifnot(length(curve_nodes)==1L)
coords <- strsplit(trimws(xml_attr(curve_nodes,'points')),'[ ,]+')[[1]]
xy <- matrix(as.numeric(coords),ncol=2,byrow=TRUE)
# Axis ticks in the archived graphic: (106.67, 748.33) -> (0, 3),
# (409.33, 67.67) -> (0, 1). SVG coordinates were rounded to 0.01 pt.
sx <- function(x) (x-106.67)*3/(748.33-106.67)
sy <- function(y) (409.33-y)/(409.33-67.67)
km <- data.frame(time=sx(xy[,1]),survival=sy(xy[,2]))
marks <- xml_find_all(old_curve,".//line[contains(@style, '#0072B2') and contains(@style, 'stroke-width: 0.75')]")
marks <- marks[abs(num(marks,'y1')-num(marks,'y2'))<1e-8]
censor <- data.frame(time=sx((num(marks,'x1')+num(marks,'x2'))/2),survival=sy(num(marks,'y1')))
stopifnot(nrow(km)>50,nrow(censor)>5,all(censor$time>=0 & censor$time<=3))

old_intervals <- svg('03_coverage_explained.svg')
interval_nodes <- xml_find_all(old_intervals,".//line[contains(@style, 'stroke-width: 2.13') and (contains(@style, '#0072B2') or contains(@style, '#D55E00'))]")
interval_nodes <- interval_nodes[num(interval_nodes,'y1') < 480 & num(interval_nodes,'x1')>70 & num(interval_nodes,'x1')<830]
interval_nodes <- interval_nodes[order(num(interval_nodes,'x1'))]
stopifnot(length(interval_nodes)==40)
# Horizontal gridlines at y=433.93 and y=73.38 are 0.4 and 0.8.
iy <- function(y) .4+(433.93-y)*.4/(433.93-73.38)
intervals <- data.frame(id=1:40,lower=iy(num(interval_nodes,'y1')),upper=iy(num(interval_nodes,'y2')),
  result=ifelse(grepl('#D55E00',xml_attr(interval_nodes,'style'),fixed=TRUE),'Misses truth','Covers truth'))
stopifnot(all((intervals$lower<=exp(-.5) & intervals$upper>=exp(-.5)) == (intervals$result=='Covers truth')))
if(length(args)) {
  records <- read.csv(gzfile(args[1]))
  records <- subset(records,n==100 & censoring==.3 & method=='pointwise' & id<=40)
  records <- records[order(records$id),]
  stopifnot(identical(records$id,intervals$id),
    all(abs((intervals$upper-intervals$lower)-records$width_10)<.00003),
    all(records$hit_10 == (intervals$result=='Covers truth')))
}

teal <- '#168F80'; dark <- '#222222'; orange <- '#C55B25'; grey <- '#707070'
theme_slide <- function() theme_classic(base_size=16,base_family='sans') +
  theme(plot.background=element_rect(fill='white',colour=NA),panel.background=element_rect(fill='white',colour=NA),
        panel.border=element_rect(fill=NA,colour=dark,linewidth=.5),axis.line=element_blank(),
        axis.title=element_text(size=15,colour=dark),axis.text=element_text(size=13,colour=dark),
        legend.title=element_blank(),legend.text=element_text(size=13),legend.position='bottom',
        plot.margin=margin(12,16,12,12))
save_pair <- function(p,name) {
  ggsave(file.path(out,paste0(name,'.png')),p,width=7.5,height=5.4,dpi=320,bg='white')
  ggsave(file.path(out,paste0(name,'.svg')),p,width=7.5,height=5.4,device=svglite::svglite,bg='white')
}
truth <- data.frame(time=seq(0,3,length.out=501)); truth$survival <- exp(-truth$time/2)
p1 <- ggplot() + geom_path(data=km,aes(time,survival,colour='Kaplan-Meier'),linewidth=.9) +
  geom_line(data=truth,aes(time,survival,colour='True survival'),linewidth=.9,linetype='dashed')+
  geom_point(data=censor,aes(time,survival,colour='Censored'),shape=3,stroke=.7,size=2.3)+
  scale_colour_manual(values=c('Kaplan-Meier'=dark,'True survival'=teal,'Censored'=dark),
    breaks=c('Kaplan-Meier','True survival','Censored'))+
  guides(colour=guide_legend(override.aes=list(linetype=c('solid','dashed','blank'),shape=c(NA,NA,3))))+
  scale_x_continuous(breaks=0:3,limits=c(0,3),expand=c(0,0))+
  scale_y_continuous(breaks=seq(0,1,.2),limits=c(0,1),expand=c(0,0))+
  labs(x='Time',y='Survival probability')+theme_slide()
save_pair(p1,'01_estimated_true_survival')

p2 <- ggplot(intervals,aes(id,ymin=lower,ymax=upper,colour=result))+
  geom_hline(aes(yintercept=exp(-.5),linetype='Truth'),colour=dark,linewidth=.7,show.legend=TRUE,inherit.aes=FALSE)+
  geom_linerange(linewidth=.85)+scale_colour_manual(values=c('Covers truth'=teal,'Misses truth'=orange),
    breaks=c('Covers truth','Misses truth'))+
  scale_linetype_manual(values=c('Truth'='dashed'))+
  scale_x_continuous(breaks=c(1,10,20,30,40),limits=c(0,41))+
  scale_y_continuous(breaks=seq(.4,.8,.1),limits=c(.36,.82))+
  labs(x='Simulated dataset',y='95% interval at time 1')+theme_slide()
save_pair(p2,'02_empirical_coverage')

s <- read.csv(file.path(root,'results','summary.csv'))
pick <- function(method,metric) { z<-s[s$n==100 & s$censoring==.3 & s$method==method & s$metric==metric,]; stopifnot(nrow(z)==1); z }
z <- do.call(rbind,list(pick('pointwise','point_10'),pick('pointwise','joint'),pick('bootstrap_maxt','joint'),
                      pick('hall_wellner','band'),pick('equal_precision','band')))
stopifnot(identical(round(z$conditional*100,1),c(95.1,88.9,95.6,95.7,96.1)))
z$label <- factor(c('Pointwise: time 1','Pointwise: all 3 times*','Bootstrap: all 3 times',
                    'Hall-Wellner: full interval','Equal precision: full interval'),
                  levels=rev(c('Pointwise: time 1','Pointwise: all 3 times*','Bootstrap: all 3 times',
                    'Hall-Wellner: full interval','Equal precision: full interval')))
p3 <- ggplot(z,aes(x=100*conditional,y=label))+
  geom_vline(xintercept=95,linetype='dashed',linewidth=.65,colour=grey)+
  geom_point(colour=teal,size=3.8)+
  geom_text(aes(label=sprintf('%.1f%%',100*conditional)),hjust=-.3,size=4.6,colour=dark)+
  scale_x_continuous(limits=c(84,100),breaks=c(85,90,95,100),labels=function(x) paste0(x,'%'),expand=c(0,0))+
  labs(x='Coverage',y=NULL,caption='* Pointwise intervals do not target 95% joint coverage.')+
  theme_slide()+theme(legend.position='none',axis.text.y=element_text(size=12),
    plot.caption=element_text(size=11.5,hjust=0,colour=dark),plot.caption.position='plot')
save_pair(p3,'03_coverage_results')
cat('Exported three figure pairs. Simulation and inference were not rerun.\n')
