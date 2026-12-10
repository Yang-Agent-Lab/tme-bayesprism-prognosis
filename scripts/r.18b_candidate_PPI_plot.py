import sys
from pathlib import Path
base = Path(__file__).resolve().parent / '18_candidate_PPI'
out = Path(sys.argv[1]) if len(sys.argv)>1 else base
out.mkdir(parents=True, exist_ok=True)
import subprocess
r_code = r'''
suppressPackageStartupMessages(library(igraph))
args <- commandArgs(trailingOnly=TRUE); root <- args[1]; out <- args[2]
n <- read.csv(file.path(root,'03.Fig13_nodes.csv'),check.names=FALSE)
e <- read.csv(file.path(root,'04.Fig13_edges.csv'),check.names=FALSE)
stopifnot(nrow(n)==11,nrow(e)==20,!anyDuplicated(e[c('gene_a','gene_b')]))
p <- graph_from_data_frame(e,directed=FALSE,vertices=data.frame(name=n$symbol))
stopifnot(gorder(p)==11,gsize(p)==20,all(degree(p)==n$degree))

set.seed(TME); layout <- layout_in_circle(p)
for(ext in c('png','pdf')) {
 path <- file.path(out,paste0('Fig13_PPI_network.',ext))
 if(ext=='png') png(path,width=9,height=9,units='in',res=400,type='cairo') else cairo_pdf(path,width=9,height=9)
 par(mar=c(2,2,2,2));plot(p,layout=layout,vertex.size=18+degree(p)*2.5,vertex.color='#87A8C9',vertex.frame.color='#385777',vertex.label=V(p)$name,vertex.label.color='#172B3D',vertex.label.cex=.85,edge.color='#7A8898',edge.width=1+E(p)$combined_score*4,margin=.35);dev.off()
}
'''
subprocess.run(['Rscript', '--vanilla', '-e', r_code, str(base), str(out)], check=True)
