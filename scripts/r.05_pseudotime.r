a <- commandArgs(trailingOnly=TRUE)
if(length(a)!=3 || !a[[1]] %in% c('smoke','full')) stop('usage: Rscript fig4_native.R smoke|full PROJECT_ROOT NEW_OUTPUT_DIR')
mode <- a[[1]]
root <- a[[2]]
out <- a[[3]]
stopifnot(!dir.exists(out),!file.exists(out))
suppressPackageStartupMessages(library(ggplot2))
base <- file.path(root,'00_resources/sc_inputs')
cells <- read.csv(file.path(base,'fig4_cell_source.csv'),check.names=FALSE)
nodes <- read.csv(file.path(base,'trajectory_nodes.csv'))
edges <- read.csv(file.path(base,'trajectory_edges.csv'))
policy <- read.csv(file.path(base,'policy.csv'))
fixed <- tolower(as.character(policy$fixed_downstream))=='true'
member <- tolower(as.character(policy$strict_list_member))=='true'
bulk <- tolower(as.character(policy$bulk_same_direction))=='true'
stopifnot(nrow(cells)==3538,!anyDuplicated(cells$barcode),sum(is.finite(cells$pseudotime))==3107,setequal(policy$gene[fixed],c('COLEC12','GPX3')),all(member[fixed]),all(bulk[fixed]),!anyDuplicated(nodes$node),'Y_58' %in% nodes$node,all(edges$from %in% nodes$node),all(edges$to %in% nodes$node))
from <- nodes[match(edges$from,nodes$node),]
to <- nodes[match(edges$to,nodes$node),]
segments <- data.frame(x=from$UMAP1,y=from$UMAP2,xend=to$UMAP1,yend=to$UMAP2)
branch <- nodes[nodes$degree>2,]
origin <- nodes[nodes$node=='Y_58',]
finite <- cells[is.finite(cells$pseudotime),]
stopifnot(all(is.finite(finite$COLEC12)),all(is.finite(finite$GPX3)))
if(mode=='smoke') { cells <- head(cells,200);finite <- head(finite,200) }
cols <- c('#636EFA','#EF553B','#00CC96','#AB63FA','#FFA15A','#19D3F3','#FF6692','#B6E880','#FF97FF','#FECB52')
clusters <- sort(unique(as.character(cells$cluster)))
stopifnot(length(clusters)<=length(cols))
p <- ggplot(cells,aes(x=UMAP1,y=UMAP2,color=factor(cluster)))+geom_point(size=.45,alpha=.35)+scale_color_manual(values=setNames(cols[seq_along(clusters)],clusters),name='Cluster')+geom_segment(data=segments,aes(x=x,y=y,xend=xend,yend=yend),inherit.aes=FALSE,color='#222222',linewidth=.35)+geom_point(data=branch,aes(x=UMAP1,y=UMAP2),inherit.aes=FALSE,shape=18,size=2,color='#222222')+geom_point(data=origin,aes(x=UMAP1,y=UMAP2),inherit.aes=FALSE,shape=8,size=3,color='#b82f37')+coord_equal()+labs(x='UMAP 1',y='UMAP 2',caption='Frozen Monocle trajectory; root Y_58, branch nodes have degree > 2. 431 cells lack directed pseudotime.')+theme_classic()+theme(plot.caption=element_text(hjust=0,size=8))
dir.create(out,recursive=TRUE)
for(device in c('png','pdf')) {
 if(device=='png') png(file.path(out,'Fig4_trajectory.png'),width=2400,height=1800,res=300,type='cairo') else cairo_pdf(file.path(out,'Fig4_trajectory.pdf'),width=8,height=6)
 print(p)
 dev.off()
}
for(gene in c('COLEC12','GPX3')) {
 plotdata <- data.frame(pseudotime=finite$pseudotime,expression=finite[[gene]])
 p <- ggplot(plotdata,aes(pseudotime,expression))+geom_point(size=.7,alpha=.35,color='#537f91')+labs(x='Pseudotime',y=paste(gene,'log-normalized expression'),caption=if(mode=='smoke') 'Smoke: first 200 finite cells; not a final result.' else '3107 cells have finite pseudotime; 431 remain undirected. Cells are not independent patients; no significance test.')+theme_classic(base_size=12)+theme(plot.caption=element_text(hjust=0,size=8))
 for(device in c('png','pdf')) {
  if(device=='png') png(file.path(out,paste0('Fig4_',gene,'_pseudotime.png')),width=2400,height=1800,res=300,type='cairo') else cairo_pdf(file.path(out,paste0('Fig4_',gene,'_pseudotime.pdf')),width=8,height=6)
  print(p)
  dev.off()
 }
}
writeLines('Frozen cells, UMAP nodes and edges; no Monocle refit. Branches are graph degree >2 and are not independently validated fates.',file.path(out,'scope.txt'))
cat('PLOT_OK',mode,'trajectory and two gene panels\n')
