library(ggplot2)
root <- '.'
args <- commandArgs(trailingOnly=TRUE)
out <- if (length(args)>0) args[1] else Sys.getenv('OUTPUT_DIR', file.path(root,'32_IPS'))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
s <- read.csv(Sys.getenv('INPUT_21_RISK_MODEL_TCGA_BULK_01_TCGA_RSF_PATIENT_SCORES_CSV', file.path(root,'21_risk_model_TCGA/Bulk/01.TCGA_rsf_patient_scores.csv')))
p <- read.csv(Sys.getenv('IPS_SCORES_CSV', file.path(root,'00_resources/bulk_inputs/patient_IPS.csv')),check.names=FALSE)
stopifnot(nrow(p)==587,!anyDuplicated(p$sample_id),!anyDuplicated(s$sample_id))
ix <- match(p$sample_id,s$sample_id)
stopifnot(!anyNA(ix))
p$risk_group <- s$risk_group[ix]
stopifnot(sum(p$risk_group=='High')==187,sum(p$risk_group=='Low')==400)
strategies <- c('CTLA4_neg_PD1_neg','CTLA4_neg_PD1_pos','CTLA4_pos_PD1_neg','CTLA4_pos_PD1_pos')
tests <- data.frame(strategy=strategies,high_n=187,low_n=400,high_median=NA_real_,low_median=NA_real_,p=NA_real_)
long <- data.frame()
for (i in seq_along(strategies)) {
 v <- p[[strategies[i]]]
 stopifnot(all(is.finite(v)))
 tests$high_median[i] <- median(v[p$risk_group=='High'])
 tests$low_median[i] <- median(v[p$risk_group=='Low'])
 tests$p[i] <- wilcox.test(v[p$risk_group=='High'],v[p$risk_group=='Low'],exact=FALSE)$p.value
 long <- rbind(long,data.frame(strategy=strategies[i],group=p$risk_group,value=v))
}
tests$padj <- p.adjust(tests$p,'BH')
write.csv(p,file.path(out,'patient_IPS.csv'),row.names=FALSE)
write.csv(tests,file.path(out,'IPS_statistics.csv'),row.names=FALSE)
long$group <- factor(long$group,levels=c('Low','High'))
g <- ggplot(long,aes(group,value,fill=group))+geom_boxplot(outlier.size=.25)+facet_wrap(~strategy,ncol=2)+scale_fill_manual(values=c(Low='#426B99',High='#D29244'))+labs(x='Risk group',y='IPS')+theme_classic()+theme(legend.position='none')
ggsave(file.path(out,'Fig23c_IPS_combined.png'),g,width=8,height=6,dpi=600,bg='white')
ggsave(file.path(out,'Fig23c_IPS_combined.pdf'),g,width=8,height=6,device=cairo_pdf,bg='white')
for (i in seq_along(strategies)) {
 g <- ggplot(long[long$strategy==strategies[i],],aes(group,value,fill=group))+geom_boxplot(outlier.size=.25)+scale_fill_manual(values=c(Low='#426B99',High='#D29244'))+labs(x='Risk group',y='IPS')+theme_classic()+theme(legend.position='none')
 ggsave(file.path(out,paste0(strategies[i],'.png')),g,width=4,height=4,dpi=600,bg='white')
 ggsave(file.path(out,paste0(strategies[i],'.pdf')),g,width=4,height=4,device=cairo_pdf,bg='white')
}
print(tests)
