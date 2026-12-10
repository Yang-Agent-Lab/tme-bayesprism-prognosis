import sys
from pathlib import Path
base = Path(__file__).resolve().parent / '09_SCENIC'
out = Path(sys.argv[1]) if len(sys.argv)>1 else base
out.mkdir(parents=True, exist_ok=True)
import subprocess
r_code = r'''
suppressPackageStartupMessages(library(igraph))
args <- commandArgs(trailingOnly=TRUE); root <- args[1]; out <- args[2]
nodes<-read.csv(file.path(root,'Fig8d_nodes.csv')); edges<-read.csv(file.path(root,'Fig8d_edges.csv'))
g<-graph_from_data_frame(edges,directed=TRUE,vertices=nodes); stopifnot(gorder(g)==37,gsize(g)==36)
xy<-matrix(0,nrow(nodes),2); tf<-which(nodes$type=='TF'); left<-tf[seq_len(ceiling(length(tf)/2))]; right<-setdiff(tf,left); target<-which(nodes$type=='Target')
xy[left,1]<- -1; xy[left,2]<-seq(.92,-.92,length.out=length(left));xy[right,1]<-1;xy[right,2]<-seq(.92,-.92,length.out=length(right));xy[target,1]<-0;xy[target,2]<-c(.32,-.32)
for(ext in c('png','pdf')) {
 path<-file.path(out,paste0('Fig8d_SCENIC_GRN.',ext))
 if(ext=='png') png(path,width=6.3,height=9,units='in',res=400,type='cairo') else cairo_pdf(path,width=6.3,height=9)
 par(mar=c(.2,.2,.2,.2));plot(g,layout=xy,rescale=FALSE,asp=0,xlim=c(-1.85,1.85),ylim=c(-1.04,1.04),vertex.shape=ifelse(nodes$type=='TF','circle','square'),vertex.color=ifelse(nodes$type=='TF','#6387B5','#D28F47'),vertex.frame.color='#33485D',vertex.size=ifelse(nodes$type=='TF',6,13),vertex.label=NA,edge.color=adjustcolor('#53677D',.65),edge.arrow.size=.3,edge.width=1.1)
 text(xy[left,1]-.08,xy[left,2],nodes$name[left],adj=1,cex=.85);text(xy[right,1]+.08,xy[right,2],nodes$name[right],adj=0,cex=.85);text(xy[target,1]+.08,xy[target,2],nodes$name[target],adj=0,cex=.9);dev.off()
}
'''
subprocess.run(['Rscript', '--vanilla', '-e', r_code, str(base), str(out)], check=True)
