library(clusterProfiler)
library(BiocParallel)
library(matrixStats)
root <- '.'
args <- commandArgs(trailingOnly=TRUE)
out <- if (length(args)>0) args[1] else Sys.getenv('OUTPUT_DIR', file.path(root,'36_gene_GSEA/Bulk'))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
s <- read.csv(Sys.getenv('INPUT_21_RISK_MODEL_TCGA_BULK_01_TCGA_RSF_PATIENT_SCORES_CSV', file.path(root,'21_risk_model_TCGA/Bulk/01.TCGA_rsf_patient_scores.csv')))
e <- read.csv(Sys.getenv('TCGA_TPM_CSV', file.path(root,'00_resources/tcga_bulk/expression_tpm_untransformed.csv')),check.names=FALSE)
stopifnot(nrow(s)==587,!anyDuplicated(s$sample_id),!anyDuplicated(e$symbol),all(s$sample_id %in% names(e)),sum(s$risk_group=='High')==187,sum(s$risk_group=='Low')==400)
gmt <- read.gmt(Sys.getenv('MSIGDB_GMT', file.path(root,'00_resources/msigdb/c2.cp.v2026.1.Hs.symbols.gmt')))
register(SerialParam())
for (gene in c('COLEC12','GPX3')) {
 for (group in c('High','Low')) {
  ss <- s[s$risk_group==group,]
  x <- as.matrix(e[,ss$sample_id,drop=FALSE])
  storage.mode(x) <- 'double'
  rownames(x) <- e$symbol
  stopifnot(all(is.finite(x)),all(x>=0),gene %in% rownames(x))
  seed <- x[gene,]
  variance <- rowVars(x)
  valid <- is.finite(variance) & variance>0 & rownames(x)!=gene & !is.na(rownames(x)) & nzchar(rownames(x))
  y <- x[valid,,drop=FALSE]
  rho <- as.vector(cor(t(y),seed,method='spearman'))
  rank_table <- data.frame(gene=rownames(y),rho=rho)
  rank_table <- rank_table[is.finite(rank_table$rho),]
  rank_table <- rank_table[order(-rank_table$rho,rank_table$gene),]
  ranks <- rank_table$rho
  names(ranks) <- rank_table$gene
  stopifnot(!anyDuplicated(names(ranks)),length(ranks)>100)
  prefix <- paste(gene,tolower(group),sep='_')
  write.csv(rank_table,file.path(out,paste0(prefix,'_ranked.csv')),row.names=FALSE)
  set.seed(2026)
  g <- GSEA(ranks,TERM2GENE=gmt,pvalueCutoff=1,pAdjustMethod='BH',minGSSize=10,maxGSSize=500,eps=1e-10,seed=TRUE,by='fgsea',verbose=TRUE)
  tab <- as.data.frame(g)
  selected <- tab[is.finite(tab$NES) & abs(tab$NES)>1 & tab$p.adjust<.25 & tab$pvalue<.05,]
  selected <- selected[order(selected$pvalue,selected$ID),]
  write.csv(tab,file.path(out,paste0(prefix,'_all.csv')),row.names=FALSE)
  write.csv(selected,file.path(out,paste0(prefix,'_selected.csv')),row.names=FALSE)
  saveRDS(g,file.path(out,paste0(prefix,'_result.rds')))
 }
}
