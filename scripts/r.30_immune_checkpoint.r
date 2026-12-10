library(ggplot2)
root <- '.'
args <- commandArgs(trailingOnly=TRUE)
out <- if (length(args)>0) args[1] else Sys.getenv('OUTPUT_DIR', file.path(root,'30_immune_checkpoint/Bulk'))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
s <- read.csv(Sys.getenv('INPUT_21_RISK_MODEL_TCGA_BULK_01_TCGA_RSF_PATIENT_SCORES_CSV', file.path(root,'21_risk_model_TCGA/Bulk/01.TCGA_rsf_patient_scores.csv')))
e <- read.csv(Sys.getenv('TCGA_TPM_CSV', file.path(root,'00_resources/tcga_bulk/expression_tpm_untransformed.csv')),check.names=FALSE)
genes <- c('PDCD1','CD274','CTLA4','LAG3','TIGIT','HAVCR2','SIGLEC15')
stopifnot(nrow(s)==587,!anyDuplicated(s$sample_id),!anyDuplicated(e$symbol),all(s$sample_id %in% names(e)),all(genes %in% e$symbol),sum(s$risk_group=='High')==187,sum(s$risk_group=='Low')==400)
x <- as.matrix(e[match(genes,e$symbol),s$sample_id,drop=FALSE])
storage.mode(x) <- 'double'
stopifnot(all(is.finite(x)),all(x>=0),all(is.finite(s$rsf_score)))
x <- log2(x+1)
tests <- data.frame(gene=genes,high_n=187,low_n=400,high_median=NA_real_,low_median=NA_real_,p=NA_real_,rho=NA_real_,correlation_p=NA_real_)
long <- data.frame()
for (i in seq_along(genes)) {
 v <- x[i,]
 tests$high_median[i] <- median(v[s$risk_group=='High'])
 tests$low_median[i] <- median(v[s$risk_group=='Low'])
 tests$p[i] <- wilcox.test(v[s$risk_group=='High'],v[s$risk_group=='Low'],exact=FALSE)$p.value
 ct <- suppressWarnings(cor.test(v,s$rsf_score,method='spearman',exact=FALSE))
 tests$rho[i] <- unname(ct$estimate)
 tests$correlation_p[i] <- ct$p.value
 long <- rbind(long,data.frame(patient_id=s$patient_id,sample_id=s$sample_id,group=s$risk_group,gene=genes[i],expression=v))
}
tests$group_BH <- p.adjust(tests$p,'BH')
tests$correlation_BH <- p.adjust(tests$correlation_p,'BH')
tests$correlation_pass <- abs(tests$rho)>.3 & tests$correlation_BH<.05
write.csv(tests,file.path(out,'03.checkpoint_tests.csv'),row.names=FALSE)
write.csv(long,file.path(out,'04.patient_expression.csv'),row.names=FALSE)
write.csv(data.frame(patients=587,high=187,low=400,genes=length(genes)),file.path(out,'05.summary.csv'),row.names=FALSE)
long$group <- factor(long$group,levels=c('Low','High'))
g <- ggplot(long,aes(gene,expression,fill=group))+geom_boxplot(outlier.size=.2)+scale_fill_manual(values=c(Low='#426B99',High='#D29244'))+labs(x='',y='Expression log2(TPM + 1)',fill='Risk group')+theme_classic()+theme(axis.text.x=element_text(angle=45,hjust=1))
ggsave(file.path(out,'Fig22a.png'),g,width=9,height=5,dpi=600,bg='white')
ggsave(file.path(out,'Fig22a.pdf'),g,width=9,height=5,device=cairo_pdf,bg='white')
g <- ggplot(tests,aes(gene,'Risk score',fill=rho))+geom_tile(color='white')+geom_text(aes(label=sprintf('%.2f',rho)))+scale_fill_gradient2(low='#426B99',mid='white',high='#D29244',limits=c(-1,1))+labs(x='',y='',fill='Spearman rho')+theme_classic()
ggsave(file.path(out,'Fig22b.png'),g,width=8,height=3,dpi=600,bg='white')
ggsave(file.path(out,'Fig22b.pdf'),g,width=8,height=3,device=cairo_pdf,bg='white')
print(tests)
