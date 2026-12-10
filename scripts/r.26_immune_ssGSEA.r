suppressPackageStartupMessages({library(ggplot2); library(pheatmap)})
root <- "."
args <- commandArgs(trailingOnly=TRUE)
default_out <- file.path(normalizePath(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1]))), "26_immune_ssGSEA/Bulk")
out <- if (length(args) && nzchar(args[1])) args[1] else Sys.getenv("OUTPUT_DIR", unset=default_out)
if (!nzchar(out)) out <- default_out
s <- read.csv(file.path(root,"21_risk_model_TCGA/Bulk/01.TCGA_rsf_patient_scores.csv"))
x <- read.csv(file.path(root,"00_resources/bulk_inputs/ssgsea_scores.csv"),check.names=FALSE)
stopifnot(nrow(s)==587,nrow(x)==28,!anyDuplicated(s$sample_id),setequal(s$sample_id,names(x)[-1]),sum(s$risk_group=="High")==187,sum(s$risk_group=="Low")==400)
m <- as.matrix(x[,s$sample_id]); rownames(m) <- x$cell_type
stopifnot(all(is.finite(m)))
tests <- data.frame(cell_type=rownames(m),high_n=187,low_n=400,high_median=NA_real_,low_median=NA_real_,p=NA_real_)
for (i in seq_len(nrow(m))) {
  tests$high_median[i] <- median(m[i,s$risk_group=="High"])
  tests$low_median[i] <- median(m[i,s$risk_group=="Low"])
  tests$p[i] <- wilcox.test(m[i,s$risk_group=="High"],m[i,s$risk_group=="Low"],exact=FALSE)$p.value
}
tests$padj <- p.adjust(tests$p,method="BH")
write.csv(tests,file.path(out,"group_wilcoxon.csv"),row.names=FALSE)
expr <- read.csv(file.path(root,"00_resources/tcga_bulk/expression_tpm_untransformed.csv"),check.names=FALSE)
stopifnot(!anyDuplicated(expr$symbol),all(c("COLEC12","GPX3") %in% expr$symbol),all(s$sample_id %in% names(expr)))
corr <- data.frame(cell_type=character(),variable=character(),rho=numeric(),p=numeric())
for (cell in tests$cell_type[tests$padj<0.05]) {
 for (v in c("rsf_score","COLEC12","GPX3")) {
  val <- s$rsf_score
  if (v != "rsf_score") val <- log2(as.numeric(expr[match(v,expr$symbol),s$sample_id])+1)
  z <- suppressWarnings(cor.test(as.numeric(m[cell,]),val,method="spearman",exact=FALSE))
  corr <- rbind(corr,data.frame(cell_type=cell,variable=v,rho=unname(z$estimate),p=z$p.value))
 }
}
corr$padj <- p.adjust(corr$p,method="BH")
write.csv(corr,file.path(out,"spearman_correlations.csv"),row.names=FALSE)
ord <- order(factor(s$risk_group,levels=c("Low","High")),s$rsf_score)
ann <- data.frame(Risk=factor(s$risk_group[ord],levels=c("Low","High")),row.names=s$sample_id[ord])
png(file.path(out,"Fig19a_heatmap.png"),width=12,height=8,units="in",res=600,type="cairo")
grid::grid.newpage(); grid::pushViewport(grid::viewport(x=0.48,width=0.92,height=0.94)); grid::grid.draw(pheatmap(m[,ord],cluster_rows=FALSE,cluster_cols=FALSE,show_colnames=FALSE,annotation_col=ann,annotation_colors=list(Risk=c(Low="#376da5",High="#b86b25")),color=colorRampPalette(c("#eff3ff","#6baed6","#54278f"))(100),border_color=NA,fontsize_row=7,silent=TRUE)$gtable); grid::popViewport()
dev.off()
cairo_pdf(file.path(out,"Fig19a_heatmap.pdf"),width=12,height=8)
grid::grid.newpage(); grid::pushViewport(grid::viewport(x=0.48,width=0.92,height=0.94)); grid::grid.draw(pheatmap(m[,ord],cluster_rows=FALSE,cluster_cols=FALSE,show_colnames=FALSE,annotation_col=ann,annotation_colors=list(Risk=c(Low="#376da5",High="#b86b25")),color=colorRampPalette(c("#eff3ff","#6baed6","#54278f"))(100),border_color=NA,fontsize_row=7,silent=TRUE)$gtable); grid::popViewport()
dev.off()
for (page in 1:4) {
  ix <- ((page-1)*7+1):(page*7)
  q <- data.frame(cell=rep(rownames(m)[ix],each=nrow(s)),group=rep(s$risk_group,times=7),value=as.vector(t(m[ix,,drop=FALSE])))
  q$group <- factor(q$group,levels=c("Low","High"))
  p <- ggplot(q,aes(group,value,fill=group))+geom_boxplot(outlier.shape=NA,width=.58)+coord_flip()+facet_wrap(~cell,ncol=1,scales="free_y")+scale_fill_manual(values=c(Low="#376da5",High="#b86b25"))+labs(x=NULL,y="ssGSEA score",fill="Risk group")+theme_bw(base_size=9)
  png(file.path(out,paste0("Fig19b_boxplots_p",page,".png")),width=8,height=12,units="in",res=600,type="cairo"); print(p); dev.off()
  cairo_pdf(file.path(out,paste0("Fig19b_boxplots_p",page,".pdf")),width=8,height=12); print(p); dev.off()
}
if (nrow(corr)>0) {
 p <- ggplot(corr,aes(variable,cell_type,fill=rho))+geom_tile()+geom_text(aes(label=sprintf("%.2f",rho)),size=3)+scale_fill_gradient2(low="#2166ac",mid="white",high="#b35806",midpoint=0)+theme_minimal(base_size=9)+labs(x=NULL,y=NULL)
 png(file.path(out,"Fig19c_spearman.png"),width=6,height=max(3,nrow(corr)/8),units="in",res=600,type="cairo"); print(p); dev.off()
 cairo_pdf(file.path(out,"Fig19c_spearman.pdf"),width=6,height=max(3,nrow(corr)/8)); print(p); dev.off()
}
