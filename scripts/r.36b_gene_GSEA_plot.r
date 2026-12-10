root <- '.'
library(enrichplot)
args <- commandArgs(trailingOnly=TRUE)
out <- if (length(args)>0) args[1] else Sys.getenv('OUTPUT_DIR', file.path(root,'36_gene_GSEA/Bulk'))
manifest <- data.frame(gene=character(),group=character(),rank=integer(),pathway=character(),NES=numeric(),FDR=numeric(),png=character(),pdf=character())
counter <- 0L
for (gene in c('COLEC12','GPX3')) {
 for (group in c('high','low')) {
  prefix <- paste(gene,group,sep='_')
  selected <- read.csv(file.path(out,paste0(prefix,'_selected.csv')),check.names=FALSE)
  g <- readRDS(file.path(out,paste0(prefix,'_result.rds')))
  stopifnot(nrow(selected)>0)
  for (i in seq_len(min(10,nrow(selected)))) {
   counter <- counter+1L
   name <- sprintf('%02d.Fig26_%s_%02d',counter,prefix,i)
   plot <- gseaplot2(g,geneSetID=selected$ID[i],title=selected$ID[i])
   png(file.path(out,paste0(name,'.png')),width=8,height=6,units='in',res=600,type='cairo')
   print(plot)
   dev.off()
   cairo_pdf(file.path(out,paste0(name,'.pdf')),width=8,height=6)
   print(plot)
   dev.off()
   manifest <- rbind(manifest,data.frame(gene=gene,group=group,rank=i,pathway=selected$ID[i],NES=selected$NES[i],FDR=selected$p.adjust[i],png=paste0(name,'.png'),pdf=paste0(name,'.pdf')))
  }
  name <- paste0('Fig26_',prefix,'_top5')
  selected_top <- selected[seq_len(min(5,nrow(selected))),,drop=FALSE]
  d_list <- vector("list",nrow(selected_top))
  for (j in seq_len(nrow(selected_top))) {
   x <- enrichplot:::gsInfo(g,selected_top$ID[j])
   x$path <- selected_top$ID[j]
   d_list[[j]] <- x
  }
  d <- do.call(rbind,d_list)
  d$path <- factor(d$path,levels=selected_top$ID)
  plot <- ggplot2::ggplot(d,ggplot2::aes(x=x,y=runningScore,colour=path)) + ggplot2::geom_line(linewidth=.45) + ggplot2::geom_hline(yintercept=0,linewidth=.25) + ggplot2::scale_colour_manual(values=c("#2B5C8F","#D55E00","#7B4B94","#007F73","#A6761D")[seq_len(nrow(selected_top))]) + ggplot2::labs(x="Rank in ordered dataset",y="Enrichment score",colour=NULL) + ggplot2::theme_classic(base_size=8) + ggplot2::guides(colour=ggplot2::guide_legend(ncol=1)) + ggplot2::theme(legend.position="bottom",legend.text=ggplot2::element_text(size=7),plot.margin=ggplot2::margin(12,24,12,24))
  png(file.path(out,paste0(name,'.png')),width=6.5,height=5.8,units='in',res=600,type='cairo')
  print(plot)
  dev.off()
  cairo_pdf(file.path(out,paste0(name,'.pdf')),width=6.5,height=5.8)
  print(plot)
  dev.off()
 }
}
write.csv(manifest,file.path(out,'41.Fig26_manifest.csv'),row.names=FALSE)
