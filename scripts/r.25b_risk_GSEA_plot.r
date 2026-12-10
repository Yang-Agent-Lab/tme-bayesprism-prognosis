suppressPackageStartupMessages({library(enrichplot); library(ggplot2); library(clusterProfiler)})
args <- commandArgs(trailingOnly=TRUE)
default_out <- file.path(normalizePath(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1]))), "25_risk_GSEA/Bulk")
out <- if (length(args) && nzchar(args[1])) args[1] else Sys.getenv("OUTPUT_DIR", unset=default_out)
if (!nzchar(out)) out <- default_out
root <- "."
g <- readRDS(file.path(out,"gsea_result.rds"))
s <- read.csv(file.path(out,"07.GSEA_selected.csv"))
n <- min(5,nrow(s))
if (n == 0) stop("没有满足筛选条件的通路")
s <- s[seq_len(n),,drop=FALSE]
cols <- c("#2B5C8F", "#D55E00", "#7B4B94", "#007F73", "#A6761D")
d_list <- vector("list",n)
for (i in seq_len(n)) {
  x <- enrichplot:::gsInfo(g,s$ID[i])
  x$path <- s$ID[i]
  d_list[[i]] <- x
}
d <- do.call(rbind,d_list)
d$path <- factor(d$path, levels=s$ID)
p <- ggplot(d,aes(x=x,y=runningScore,colour=path)) + geom_line(linewidth=.45) + geom_hline(yintercept=0,linewidth=.25) + scale_colour_manual(values=cols[seq_len(n)]) + labs(x="Rank in ordered dataset",y="Enrichment score",colour=NULL) + theme_classic(base_size=8) + guides(colour=guide_legend(ncol=1)) + theme(legend.position="bottom",legend.text=element_text(size=7),plot.margin=margin(12,24,12,24))
png(file.path(out,"Fig18_GSEA_top5.png"),width=6.5,height=5.8,units="in",res=600,type="cairo"); print(p); dev.off()
cairo_pdf(file.path(out,"Fig18_GSEA_top5.pdf"),width=6.5,height=5.8); print(p); dev.off()
for (i in seq_len(n)) {
  p <- ggplot(d[d$path==s$ID[i],],aes(x=x,y=runningScore)) + geom_line(colour=cols[i],linewidth=.5) + geom_hline(yintercept=0,linewidth=.25) + labs(title=gsub("_"," ",s$ID[i]),subtitle=sprintf("NES = %.2f  P = %.2g  FDR = %.2g",s$NES[i],s$pvalue[i],s$p.adjust[i]),x="Rank in ordered dataset",y="Enrichment score") + theme_classic(base_size=8)
  png(file.path(out,paste0("Fig18_pathway_",i,".png")),width=7,height=5,units="in",res=600,type="cairo"); print(p); dev.off()
  cairo_pdf(file.path(out,paste0("Fig18_pathway_",i,".pdf")),width=7,height=5); print(p); dev.off()
}
gmt <- read.gmt(file.path(root,"00_resources/msigdb/c2.cp.v2026.1.Hs.symbols.gmt"))
gmt$in_rank <- gmt$gene %in% names(g@geneList)
coverage <- aggregate(in_rank~term,data=gmt,FUN=sum)
colnames(coverage) <- c("pathway","genes_in_rank")
coverage$total_genes <- as.integer(table(gmt$term)[match(coverage$pathway,names(table(gmt$term)))])
coverage$eligible_size <- coverage$genes_in_rank >= 10 & coverage$genes_in_rank <= 500
coverage$returned <- coverage$pathway %in% g@result$ID
write.csv(coverage,file.path(out,"08.pathway_coverage_audit.csv"),row.names=FALSE)
write.csv(data.frame(total=nrow(coverage),eligible=sum(coverage$eligible_size),returned=sum(coverage$returned),selected=nrow(read.csv(file.path(out,"07.GSEA_selected.csv")))),file.path(out,"09.pathway_coverage_counts.csv"),row.names=FALSE)
