Sys.setenv(OPENBLAS_NUM_THREADS='4', OMP_NUM_THREADS='4')
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly=TRUE)
out <- if (length(args)) args[1] else '05_pseudotime/SC'
d <- read.csv(if (length(args) >= 2) args[2] else '00_resources/working_cell_v1/pseudotime_cell_source.csv')
stopifnot(nrow(d)==3538, sum(is.finite(d$pseudotime))==3107, !anyDuplicated(d$barcode))

d <- d[is.finite(d$pseudotime),]; d <- d[order(d$pseudotime,d$barcode),]
stopifnot(all(is.finite(d$COLEC12)), all(is.finite(d$GPX3)))
d$bin <- ceiling(seq_len(nrow(d))*30/nrow(d))
tab <- aggregate(cbind(pseudotime,COLEC12,GPX3)~bin,d,mean)
detect <- aggregate(cbind(COLEC12,GPX3)~bin,transform(d,COLEC12=as.numeric(COLEC12>0),GPX3=as.numeric(GPX3>0)),mean)
counts <- as.data.frame(table(d$bin,d$cluster)); names(counts) <- c('bin','cluster','n'); counts$bin <- as.integer(as.character(counts$bin))
counts <- counts[order(counts$bin,-counts$n,counts$cluster),]; dominant <- counts[!duplicated(counts$bin),]
tab$n_cells <- as.integer(table(d$bin)); tab$dominant_cluster <- as.character(dominant$cluster)
tab$COLEC12_detection <- detect$COLEC12; tab$GPX3_detection <- detect$GPX3
tab$COLEC12_z <- as.numeric(scale(tab$COLEC12)); tab$GPX3_z <- as.numeric(scale(tab$GPX3))
dir.create(out,recursive=TRUE,showWarnings=FALSE); write.csv(tab,file.path(out,'01.pseudotime_binned_expression.csv'),row.names=FALSE)
heat <- rbind(data.frame(bin=tab$bin,gene='COLEC12',z=tab$COLEC12_z),data.frame(bin=tab$bin,gene='GPX3',z=tab$GPX3_z)); heat$gene <- factor(heat$gene,levels=c('GPX3','COLEC12'))
clusters <- sort(unique(tab$dominant_cluster)); pal <- c('#607fa2','#e09c6a','#81a78c','#b68ab2','#dfc76b','#70aeb1','#bc7978','#9c9c9c','#aaa1d0','#b1b87a'); stopifnot(length(clusters)<=length(pal))
heatplot <- ggplot(heat,aes(bin,gene,fill=z))+geom_tile()+scale_fill_gradient2(low='#365f91',mid='white',high='#ba5a40',name='Z-score')+scale_x_continuous(breaks=c(1,15,30),labels=c('Early','Middle','Late'),expand=c(0,0))+labs(x='Pseudotime',y=NULL)+theme_minimal(base_size=13)+theme(panel.grid=element_blank(),axis.text.y=element_text(face='italic',color='black'),axis.text.x=element_text(color='black'),legend.position='right',plot.margin=margin(2,5,3,5))
clplot <- ggplot(tab,aes(bin,1,fill=dominant_cluster))+geom_tile()+scale_fill_manual(values=setNames(pal[seq_along(clusters)],clusters),name='Cluster')+scale_x_continuous(expand=c(0,0))+labs(x=NULL,y=NULL)+theme_void(base_size=12)+theme(legend.position='right',plot.margin=margin(0,5,0,5))
timeplot <- ggplot(tab,aes(bin,1,fill=pseudotime))+geom_tile()+scale_fill_gradient(low='#e6eef6',high='#385d82',name='Pseudotime')+scale_x_continuous(expand=c(0,0))+labs(x=NULL,y=NULL)+theme_void(base_size=12)+theme(legend.position='right',plot.margin=margin(5,5,0,5))
suppressPackageStartupMessages(library(patchwork)); p <- timeplot / clplot / heatplot + plot_layout(heights=c(.17,.17,1),guides='collect') & theme(legend.position='right',legend.key.height=grid::unit(.22,'cm'),legend.key.width=grid::unit(.28,'cm'),legend.title=element_text(size=9),legend.text=element_text(size=8),legend.spacing.y=grid::unit(.08,'cm'))
png(file.path(out,'Fig4_genes_pseudotime_heatmap.png'),width=4800,height=2700,res=600,type='cairo'); print(p); dev.off()
cairo_pdf(file.path(out,'Fig4_genes_pseudotime_heatmap.pdf'),width=8,height=4.5); print(p); dev.off()
