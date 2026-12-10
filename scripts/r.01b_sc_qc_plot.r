suppressPackageStartupMessages({library(Seurat); library(data.table); library(ggplot2); library(patchwork)})
setDTthreads(4)
root <- getwd()
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "01_sc_qc_integration"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
setwd(out)

a <- fread(file.path(root,"00_resources/sc_inputs/joint_qc.csv"))
b <- fread(file.path(root,"00_resources/sc_inputs/GSE200997_cell_qc.csv"))
print(names(a)); print(names(b))
a <- a[cohort %in% c("GSE132257","GSE166555"), .(barcode, cohort, sample, nFeature_RNA=nFeature, nCount_RNA=nCount, percent.mt=percent_mt)]
b <- b[, .(barcode, cohort="GSE200997", sample, nFeature_RNA, nCount_RNA, percent.mt=percent_mt)]
b[, barcode := paste0("GSE200997_", barcode)]
q <- rbindlist(list(a,b))
stopifnot(!anyDuplicated(q$barcode), !anyNA(q), nrow(q)==128861)
o <- readRDS(file.path(root,"00_resources/working_cell_v1/joint_object.rds"))
ids <- colnames(o)
cat("unmatched final cells:",sum(!ids %in% q$barcode),"\n")
stopifnot(length(ids)==101235, all(ids %in% q$barcode), !anyDuplicated(ids))
q[, retained := barcode %in% ids]
s <- q[, .(n_before=.N, n_after=sum(retained)), by=.(cohort,sample)][order(cohort,sample)]
fwrite(s,"sample_qc_summary.csv")
tot <- s[, lapply(.SD,sum), by=cohort, .SDcols=c("n_before","n_after")]
print(tot)
stopifnot(nrow(s)==56, identical(tot$n_before,c(18409L,60593L,49859L)), identical(tot$n_after,c(12054L,46483L,42698L)))
q2 <- rbindlist(list(q[,.(cohort,sample,nFeature_RNA,nCount_RNA,percent.mt,stage="Before QC")], q[retained==TRUE,.(cohort,sample,nFeature_RNA,nCount_RNA,percent.mt,stage="After QC")]))
long <- melt(q2,id.vars=c("cohort","sample","stage"),variable.name="metric",value.name="value")
long[, stage := factor(stage,levels=c("Before QC","After QC"))]
long[, metric := factor(metric, levels=c("nFeature_RNA","nCount_RNA","percent.mt"))]
limits <- data.frame(metric=factor(c("nFeature_RNA","nFeature_RNA","nCount_RNA","nCount_RNA","percent.mt"), levels=levels(long$metric)), y=c(200,4000,200,10000,15))
for (co in c("GSE132257","GSE166555","GSE200997")) {
 d <- copy(long[cohort == co])
 if (co == "GSE166555") {
  d <- d[metric %in% c("nFeature_RNA", "nCount_RNA")]
 }
 d[, metric := droplevels(metric)]
 d[, sample := factor(sample, levels = sort(unique(sample)))]
 plot_limits <- limits[limits$metric %in% levels(d$metric), ]
 p <- ggplot(d,aes(sample,value,fill=stage)) + geom_violin(scale="width",linewidth=0.12,trim=TRUE) + geom_hline(data=plot_limits,aes(yintercept=y),inherit.aes=FALSE,linetype="dashed",linewidth=0.25,color="grey35") + facet_grid(metric~stage,scales="free_y") + scale_fill_manual(values=c("Before QC"="#7896B4","After QC"="#D78662")) + labs(title=co,x="Sample",y=NULL) + theme_bw(base_size=9) + theme(legend.position="none",plot.title=element_text(size=10,face="bold"),axis.text.x=element_text(angle=60,hjust=1,size=7),strip.text=element_text(size=9),panel.grid=element_blank(),panel.spacing=unit(0.3,"lines"))
 w <- if (co == "GSE132257") 9 else 12
 h <- if (co == "GSE166555") 5 else 7
 ggsave(paste0("Fig1a_QC_",co,".png"),p,width=w,height=h,dpi=600,limitsize=FALSE)
 ggsave(paste0("Fig1a_QC_",co,".pdf"),p,width=w,height=h,device=cairo_pdf,limitsize=FALSE)
}

m <- o@meta.data[ids,,drop=FALSE]
pca <- Embeddings(o,"pca")[ids,1:2]; har <- Embeddings(o,"harmony")[ids,1:2]
up <- Embeddings(o,"umap.pca")[ids,1:2]; uh <- Embeddings(o,"umap.harmony")[ids,1:2]
df <- data.frame(cohort=m$cohort,pca1=pca[,1],pca2=pca[,2],har1=har[,1],har2=har[,2],up1=up[,1],up2=up[,2],uh1=uh[,1],uh2=uh[,2])
stopifnot(!anyNA(df),nrow(df)==101235)
set.seed(20261127); df <- df[sample.int(nrow(df)), ]
cent <- as.data.table(df)[,.(pca1=mean(pca1),pca2=mean(pca2),har1=mean(har1),har2=mean(har2)),by=cohort][order(cohort)]
pairs <- combn(cent$cohort,2)
mix <- data.table(cohort1=pairs[1,],cohort2=pairs[2,])
mix[, pca_centroid_distance := sqrt((cent$pca1[match(cohort1,cent$cohort)]-cent$pca1[match(cohort2,cent$cohort)])^2+(cent$pca2[match(cohort1,cent$cohort)]-cent$pca2[match(cohort2,cent$cohort)])^2)]
mix[, harmony_centroid_distance := sqrt((cent$har1[match(cohort1,cent$cohort)]-cent$har1[match(cohort2,cent$cohort)])^2+(cent$har2[match(cohort1,cent$cohort)]-cent$har2[match(cohort2,cent$cohort)])^2)]
fwrite(mix,"batch_mixing_summary.csv")
cols <- c(GSE132257="#2B5C8F",GSE166555="#D55E00",GSE200997="#7B4B94")
base <- theme_bw(base_size=9)+theme(panel.grid=element_blank(),plot.title=element_text(size=10),legend.position="bottom",legend.title=element_blank())
p1 <- ggplot(df,aes(pca1,pca2,color=cohort))+geom_point(size=0.08,alpha=0.45)+labs(title="Before Harmony (PCA)",x="PC 1",y="PC 2")
p2 <- ggplot(df,aes(har1,har2,color=cohort))+geom_point(size=0.08,alpha=0.45)+labs(title="After Harmony (Harmony)",x="Harmony 1",y="Harmony 2")
p3 <- ggplot(df,aes(up1,up2,color=cohort))+geom_point(size=0.08,alpha=0.45)+labs(title="Before Harmony (UMAP)",x="UMAP 1",y="UMAP 2")
p4 <- ggplot(df,aes(uh1,uh2,color=cohort))+geom_point(size=0.08,alpha=0.45)+labs(title="After Harmony (UMAP)",x="UMAP 1",y="UMAP 2")
p <- ((p1+scale_color_manual(values=cols)+base)+(p2+scale_color_manual(values=cols)+base))/((p3+scale_color_manual(values=cols)+base)+(p4+scale_color_manual(values=cols)+base))+plot_layout(guides="collect")+plot_annotation(tag_levels="A") & theme(legend.position="bottom") & guides(color=guide_legend(override.aes=list(size=2.5,alpha=1)))
ggsave("FigS1_Harmony_PCA_UMAP.png",p,width=9.5,height=8.2,dpi=600,limitsize=FALSE)
ggsave("FigS1_Harmony_PCA_UMAP.pdf",p,width=9.5,height=8.2,device=cairo_pdf,limitsize=FALSE)
