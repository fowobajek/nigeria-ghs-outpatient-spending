#!/usr/bin/env Rscript
# Use a private results directory or the reviewed aggregate display file.
study <- "F07"
a <- commandArgs(trailingOnly=TRUE)
if(length(a)!=2L) stop("Supply the results directory or aggregate CSV, then a new figure directory.")
dest <- a[2]
if(file.exists(dest) || !dir.create(dest,recursive=TRUE,mode="0700")) stop("Choose a new directory")
src <- function(file) read.csv(file,colClasses="character",check.names=FALSE,na.strings=NULL)
if(dir.exists(a[1])){
  loadcsv <- function(f) src(file.path(a[1],paste0(f,".csv")))
  s <- loadcsv("survey_estimates")
  # Freeze output schema so a row change cannot silently move an estimate.
  stopifnot(identical(s$measure,c("Primary: cost barrier and zero recorded outpatient spending","Barrier 0 and positive","Barrier 1 and positive","Among barrier households: positive","Barrier 0 and observed zero","Barrier 1 and observed zero","Among barrier households: observed zero","Barrier 0 and no routed observation","Barrier 1 and no routed observation","Among barrier households: no routed observation","Joint flag among households reaching spending questions","Joint flag including travel","Admitted in previous 12 months","12-month inpatient payment per admitted member, naira","Annual recorded inpatient payments per eligible household, naira","Released health31 welfare component, released units")))
  i <- seq_len(nrow(s))
  d <- data.frame(study=study,key=i,s[,c("measure","n","PSUs","unit","estimate","lower95","upper95","status")])
  d[d$status=="empty domain",c("n","PSUs")] <- ""
} else d <- src(a[1])
stopifnot(all(d$study==study),!anyDuplicated(d$key))
write.csv(d,file.path(dest,paste0(study,"_Aggregate.csv")),row.names=FALSE,na="")
ink <- "#132F42"; teal <- "#006D70"; pale <- "#D7E2E6"; warm <- "#A9471F"
pdf(file.path(dest,paste0(study,"_Figure_1.pdf")),width=7.1,height=2.85,pointsize=11,useDingbats=FALSE)
par(family="Helvetica",fg=ink,col.axis=ink,col.lab=ink,xaxs="i",yaxs="i",las=1)
s <- d[match(c(4,7,10),d$key),]
v <- as.numeric(s$estimate); l <- as.numeric(s$lower95); h <- as.numeric(s$upper95)
stopifnot(all(is.finite(c(v,l,h))),all(l<=v & v<=h))
labels <- c("Positive payment","Observed zero","No routed observation")
y <- rev(seq_along(v))
ticks <- pretty(c(0,h),n=5); end <- max(ticks)
par(mar=c(3.2,0.2,0.3,0.3))
plot.new();plot.window(xlim=c(-.69*end,1.43*end),ylim=c(.4,max(y)+.7))
abline(v=ticks,col=pale)
segments(0,y,end,y,col="#EFF3F5")
segments(l,y,h,y,col=teal,lwd=2)
segments(l,y-.09,l,y+.09,col=teal);segments(h,y-.09,h,y+.09,col=teal)
points(v,y,pch=21,bg=ink,col="white",cex=1.45)
text(-.68*end,y,labels,adj=0,cex=.91,col=ink)
text(1.40*end,y,sprintf("%.2f",v),adj=1,font=2,col=ink)
axis(1,at=ticks,tck=-.015,col=pale,cex.axis=.9)
mtext("Weighted share of households reporting a cost barrier (%)",side=1,line=2.15,cex=.92,col=ink)
invisible(dev.off())
