suppressPackageStartupMessages({library(DESeq2); library(clusterProfiler); library(BiocParallel)})
root <- "."
run <- file.path(root, "00_resources/tcga_bulk/risk_deseq2")
args <- commandArgs(trailingOnly=TRUE)
default_out <- file.path(normalizePath(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1]))), "25_risk_GSEA/Bulk")
out <- if (length(args) && nzchar(args[1])) args[1] else Sys.getenv("OUTPUT_DIR", unset=default_out)
if (!nzchar(out)) out <- default_out
s <- read.csv(file.path(root, "21_risk_model_TCGA/Bulk/01.TCGA_rsf_patient_scores.csv"))
old <- readRDS(file.path(run, "dds.rds"))
idx <- match(colnames(old), s$sample_id)
stopifnot(!anyNA(idx), !anyDuplicated(idx), length(idx)==587, sum(s$risk_group=="High")==187, sum(s$risk_group=="Low")==400)
counts_raw <- counts(old, normalized=FALSE)
keep <- rowSums(counts_raw >= 10) >= 10
counts_raw <- counts_raw[keep,,drop=FALSE]
d <- data.frame(group=factor(s$risk_group[idx], levels=c("Low","High")), row.names=colnames(old))
dds <- DESeqDataSetFromMatrix(countData=counts_raw, colData=d, design=~group)
dds <- DESeq(dds, parallel=FALSE)
r <- as.data.frame(results(dds, contrast=c("group","High","Low")))
r$gene_id <- rownames(r)
annotation <- read.csv(file.path(run, "gene_annotation.csv"))
r$gene_name <- annotation$gene_name[match(r$gene_id, annotation$gene_id)]
write.csv(r, file.path(out,"deseq2_all.csv"), row.names=FALSE)
r <- r[is.finite(r$log2FoldChange) & is.finite(r$baseMean) & !is.na(r$gene_name) & nzchar(r$gene_name),]
r <- r[order(r$gene_name,-r$baseMean,r$gene_id),]
r <- r[!duplicated(r$gene_name),]
r <- r[order(-r$log2FoldChange,r$gene_id),]
ranks <- r$log2FoldChange
names(ranks) <- r$gene_name
gmt <- read.gmt(file.path(root,"00_resources/msigdb/c2.cp.v2026.1.Hs.symbols.gmt"))
register(SerialParam())
set.seed(2026)
g <- GSEA(ranks,TERM2GENE=gmt,pvalueCutoff=1,pAdjustMethod="BH",minGSSize=10,maxGSSize=500,eps=1e-10,seed=TRUE,by="fgsea",verbose=TRUE)
tab <- as.data.frame(g)
write.csv(tab,file.path(out,"06.GSEA_all.csv"),row.names=FALSE)
sel <- tab[is.finite(tab$NES) & abs(tab$NES)>1 & tab$pvalue<0.05 & tab$p.adjust<0.25,]
sel <- sel[order(sel$pvalue,sel$ID),]
write.csv(sel,file.path(out,"07.GSEA_selected.csv"),row.names=FALSE)
saveRDS(g,file.path(out,"gsea_result.rds"))
