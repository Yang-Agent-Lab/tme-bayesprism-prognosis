suppressPackageStartupMessages({library(survival); library(rms); library(timeROC)})
base <- normalizePath(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])))
inp <- file.path(base, "24_nomogram/Bulk")
args <- commandArgs(trailingOnly=TRUE)
out <- if (length(args) && nzchar(args[1])) args[1] else Sys.getenv("OUTPUT_DIR", unset=file.path(base, "24_nomogram/Bulk"))
if (!nzchar(out)) out <- file.path(base, "24_nomogram/Bulk")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
d <- read.csv(file.path(base, "23_independent_prognosis", "patient_clinical_join.csv"))
d$stage <- factor(d$stage,levels=c("I","II","III","IV"))
d <- d[complete.cases(d[,c("rsf_per_10","age_per_10y","stage")]),]
label(d$rsf_per_10) <- "Risk score (per 10 points)"
label(d$age_per_10y) <- "Age (10 years)"
label(d$stage) <- "Pathological stage"
dd <- datadist(d); options(datadist="dd")
fit <- readRDS(file.path(inp,"nomogram_cox.rds"))
sf <- Survival(fit); grid <- seq(-10,10,length.out=20001); at <- c(365.25,1095.75,1826.25)
funs <- vector("list",3)
for (i in 1:3) funs[[i]] <- approxfun(grid,as.vector(sf(times=at[i],lp=grid)),rule=2)
nom <- nomogram(fit,lp=TRUE,fun=funs,funlabel=c("1-year survival","3-year survival","5-year survival"),fun.at=list(c(.5,.7,.85,.95),c(.2,.4,.6,.8,.9),c(.1,.3,.5,.7,.9)))
png(file.path(out,"nomogram.png"),width=9,height=5,units="in",res=600,type="cairo"); plot(nom); dev.off()
cairo_pdf(file.path(out,"nomogram.pdf"),width=9,height=5); plot(nom); dev.off()
lp <- as.vector(predict(fit,newdata=d,type="lp"))
roc <- timeROC(T=d$os_days,delta=d$event,marker=lp,cause=1,weighting="marginal",times=at,iid=FALSE)
frozen <- read.csv(file.path(inp,"nomogram_time_roc.csv"))
stopifnot(max(abs(roc$AUC-frozen$auc))<1e-10)
for (ext in c("png","pdf")) {
 if (ext=="png") png(file.path(out,"nomogram_time_roc.png"),width=6,height=5,units="in",res=600,type="cairo") else cairo_pdf(file.path(out,"nomogram_time_roc.pdf"),width=6,height=5)
 plot(roc,time=at[1],col="#376da5",lwd=2,title=FALSE)
 plot(roc,time=at[2],col="#b86b25",lwd=2,add=TRUE)
 plot(roc,time=at[3],col="#7b4b94",lwd=2,add=TRUE)
 abline(0,1,lty=2,col="grey")
 legend("bottomright",legend=paste(c("1 year","3 years","5 years"),"AUC",round(roc$AUC,3)),col=c("#376da5","#b86b25","#7b4b94"),lwd=2,bty="n")
 dev.off()
}
summary <- data.frame(year=integer(),mean_absolute_deviation=numeric(),max_absolute_deviation=numeric(),dca_thresholds=character())
for (year in c(1,3,5)) {
 cal <- read.csv(file.path(inp,paste0("calibration_",year,"y.csv")))
 dc <- read.csv(file.path(inp,paste0("decision_curve_",year,"y.csv")))
 eligible <- dc$threshold[!is.na(dc$model) & !is.na(dc$treat_all) & dc$model>dc$treat_all & dc$model>dc$treat_none]
 summary <- rbind(summary,data.frame(year=year,mean_absolute_deviation=mean(abs(cal$KM.corrected-cal$mean.predicted),na.rm=TRUE),max_absolute_deviation=max(abs(cal$KM.corrected-cal$mean.predicted),na.rm=TRUE),dca_thresholds=paste(eligible,collapse=";")))
 for (ext in c("png","pdf")) {
  if (ext=="png") png(file.path(out,paste0("calibration_",year,"y.png")),width=6,height=5,units="in",res=600,type="cairo") else cairo_pdf(file.path(out,paste0("calibration_",year,"y.pdf")),width=6,height=5)
  plot(cal$mean.predicted,cal$KM.corrected,xlab="Predicted survival",ylab="Corrected observed survival",xlim=c(0,1),ylim=c(0,1),type="b"); abline(0,1,lty=2); dev.off()
  if (ext=="png") png(file.path(out,paste0("decision_curve_",year,"y.png")),width=6,height=5,units="in",res=600,type="cairo") else cairo_pdf(file.path(out,paste0("decision_curve_",year,"y.pdf")),width=6,height=5)
  matplot(dc$threshold,dc[,c("model","treat_all","treat_none")],type="l",lty=1,lwd=2,col=c("#b86b25","#376da5","black"),xlab="Threshold probability",ylab="Net benefit"); legend("topright",legend=c("Model","Treat all","Treat none"),col=c("#b86b25","#376da5","black"),lwd=2,bty="n"); dev.off()
 }
}
write.csv(summary,file.path(out,"calibration_dca_summary.csv"),row.names=FALSE)
