library(ggplot2)
root <- '.'
args <- commandArgs(trailingOnly=TRUE)
out <- if (length(args)>0) args[1] else Sys.getenv('OUTPUT_DIR', file.path(root,'34_drug_gene_correlation'))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
p <- read.csv(Sys.getenv('INPUT_33_DRUG_SENSITIVITY_01_PREDICTION_MATRIX_CSV', file.path(root,'33_drug_sensitivity/01.prediction_matrix.csv')),check.names=FALSE)
t <- read.csv(Sys.getenv('INPUT_33_DRUG_SENSITIVITY_03_GROUP_TESTS_CSV', file.path(root,'33_drug_sensitivity/03.group_tests.csv')),check.names=FALSE)
drugs <- t$drug[t$selected]
stopifnot(length(drugs)>0,all(drugs %in% names(p)),nrow(p)==587,!anyDuplicated(p$sample_id))
e <- read.csv(Sys.getenv('TCGA_TPM_CSV', file.path(root,'00_resources/tcga_bulk/expression_tpm_untransformed.csv')),check.names=FALSE)
genes <- c('COLEC12','GPX3')
stopifnot(!anyDuplicated(e$symbol),all(genes %in% e$symbol),all(p$sample_id %in% names(e)))
x <- as.matrix(e[match(genes,e$symbol),p$sample_id,drop=FALSE])
storage.mode(x) <- 'double'
stopifnot(all(is.finite(x)),all(x>=0))
x <- log2(x+1)
results <- data.frame(drug=character(),gene=character(),n=integer(),rho=numeric(),p=numeric())
for (drug in drugs) {
 for (i in seq_along(genes)) {
  z <- suppressWarnings(cor.test(x[i,],p[[drug]],method='spearman',exact=FALSE))
  results <- rbind(results,data.frame(drug=drug,gene=genes[i],n=nrow(p),rho=unname(z$estimate),p=z$p.value))
 }
}
results$padj <- p.adjust(results$p,'BH')
results$passes <- abs(results$rho)>.3 & results$padj<.05
write.csv(results,file.path(out,'01.gene_correlations.csv'),row.names=FALSE)
selected <- which(results$passes)
if (!length(selected)) selected <- which.min(results$padj)
plotdata <- data.frame()
for (i in selected) {
 plotdata <- rbind(plotdata,data.frame(expression=x[match(results$gene[i],genes),],response=p[[results$drug[i]]],pair=paste(results$gene[i],results$drug[i],sep=' / ')))
}
g <- ggplot(plotdata,aes(expression,response))+geom_point(alpha=.4,size=.6,color='#426B99')+facet_wrap(~pair,scales='free')+labs(x='Gene expression log2(TPM + 1)',y='Predicted drug response')+theme_classic()
ggsave(file.path(out,'Fig24b_correlations.png'),g,width=8,height=6,dpi=600,bg='white')
ggsave(file.path(out,'Fig24b_correlations.pdf'),g,width=8,height=6,device=cairo_pdf,bg='white')
print(results)
