library(ggplot2)
root <- '.'
args <- commandArgs(trailingOnly=TRUE)
out <- if (length(args)>0) args[1] else Sys.getenv('OUTPUT_DIR', file.path(root,'33_drug_sensitivity'))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
s <- read.csv(Sys.getenv('INPUT_21_RISK_MODEL_TCGA_BULK_01_TCGA_RSF_PATIENT_SCORES_CSV', file.path(root,'21_risk_model_TCGA/Bulk/01.TCGA_rsf_patient_scores.csv')))
p <- read.csv(Sys.getenv('INPUT_33_DRUG_SENSITIVITY_01_PREDICTION_MATRIX_CSV', file.path(root,'33_drug_sensitivity/01.prediction_matrix.csv')),check.names=FALSE)
stopifnot(nrow(p)==587,!anyDuplicated(p$sample_id),!anyDuplicated(s$sample_id))
ix <- match(p$sample_id,s$sample_id)
stopifnot(!anyNA(ix))
p$risk_group <- s$risk_group[ix]
stopifnot(sum(p$risk_group=='High')==187,sum(p$risk_group=='Low')==400)
drugs <- setdiff(names(p),c('sample_id','risk_group'))
stopifnot(length(drugs)==12)
tests <- data.frame(drug=drugs,high_n=187,low_n=400,high_median=NA_real_,low_median=NA_real_,p=NA_real_)
long <- data.frame()
for (i in seq_along(drugs)) {
 v <- p[[drugs[i]]]
 stopifnot(all(is.finite(v)))
 tests$high_median[i] <- median(v[p$risk_group=='High'])
 tests$low_median[i] <- median(v[p$risk_group=='Low'])
 tests$p[i] <- wilcox.test(v[p$risk_group=='High'],v[p$risk_group=='Low'],exact=FALSE)$p.value
 long <- rbind(long,data.frame(drug=drugs[i],group=p$risk_group,value=v))
}
tests$padj <- p.adjust(tests$p,'BH')
tests$selected <- tests$padj < .05
write.csv(p,file.path(out,'01.prediction_matrix.csv'),row.names=FALSE)
write.csv(tests,file.path(out,'03.group_tests.csv'),row.names=FALSE)
long$group <- factor(long$group,levels=c('Low','High'))
g <- ggplot(long,aes(group,value,fill=group))+geom_boxplot(outlier.size=.2)+facet_wrap(~drug,scales='free_y',ncol=4)+scale_fill_manual(values=c(Low='#426B99',High='#D29244'))+labs(x='Risk group',y='Predicted drug response')+theme_classic()+theme(legend.position='none')
ggsave(file.path(out,'Fig24a_boxplots.png'),g,width=11,height=8,dpi=600,bg='white')
ggsave(file.path(out,'Fig24a_boxplots.pdf'),g,width=11,height=8,device=cairo_pdf,bg='white')
print(tests)
