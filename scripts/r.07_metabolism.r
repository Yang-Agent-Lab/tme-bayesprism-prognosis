stage <- Sys.getenv("POINT07_STAGE"); if (!stage %in% c("metabolism", "subclusters", "external")) stop("valid stage required")
if (stage == "metabolism") {

args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2,args[1] %in% c('smoke','full'),dir.exists(dirname(args[2])),!dir.exists(args[2]))
dir.create(args[2],recursive=TRUE)
root <- '.'
base <- file.path(root,'00_resources/sc_inputs/metabolism')
md <- read.csv(file.path(base,'cell_metadata.csv'),check.names=FALSE)
cov <- read.csv(file.path(root,'00_resources/sc_inputs/scenic_patient_capture_cells.csv'),check.names=FALSE)
inc <- read.csv(file.path(root,'00_resources/sc_inputs/capture_inclusion.csv'),check.names=FALSE)
stopifnot(nrow(md)==3538,!anyDuplicated(md$barcode))
ids <- sort(unique(inc$patient[inc$inclusion=='included']))
stopifnot(length(ids)==10)
if(args[1]=='smoke') ids <- ids[1:3]
allowed <- inc[inc$inclusion=='included' & inc$patient %in% ids,c('cohort','patient','sample','condition')]
key <- paste(md$cohort,md$patient,md$sample,md$condition,sep='|')
allowkey <- paste(allowed$cohort,allowed$patient,allowed$sample,allowed$condition,sep='|')
md$included <- key %in% allowkey
observed <- aggregate(rep(1,nrow(md)),md[c('cohort','patient','patient_status','sample','condition')],sum)
names(observed)[6] <- 'observed_cells'
check <- merge(cov,observed,by=c('cohort','patient','patient_status','sample','condition'),all=TRUE)
check$observed_cells[is.na(check$observed_cells)] <- 0
stopifnot(!anyNA(check$myeloid_cells),all(check$myeloid_cells==check$observed_cells))
write.csv(check,file.path(args[2],'capture_coverage_all.csv'),row.names=FALSE)
write.csv(md[md$included,c('barcode','cohort','patient','sample','condition','seurat_clusters')],file.path(args[2],'included_cells.csv'),row.names=FALSE)

for (db in c('KEGG','REACTOME')) {
 scores <- readRDS(file.path(base,paste0(db,'_scores.rds')))
 stopifnot(is.matrix(scores),identical(colnames(scores),md$barcode),all(is.finite(scores)))
 patients <- list()
 for (patient in ids) {
  for (cond in c('Normal','Tumor')) {
   rows <- which(md$included & md$patient==patient & md$condition==cond)
   captures <- unique(md$sample[rows])
   stopifnot(length(rows)>0,length(captures)>0)
   capmeans <- matrix(NA_real_,nrow=nrow(scores),ncol=length(captures))
   for (j in seq_along(captures)) {
    cols <- rows[md$sample[rows]==captures[j]]
    capmeans[,j] <- rowMeans(scores[,cols,drop=FALSE])
   }
   patients[[paste(patient,cond,sep='|')]] <- data.frame(patient=patient,condition=cond,pathway=rownames(scores),score=rowMeans(capmeans),n_cells=length(rows),n_captures=length(captures))
  }
 }
 patient_table <- do.call(rbind,patients)
 write.csv(patient_table,file.path(args[2],paste0(db,'_patient_scores.csv')),row.names=FALSE)
 
 result <- data.frame(pathway=rownames(scores),n_pairs=length(ids),median_difference=NA_real_,pvalue=NA_real_)
 for (i in seq_len(nrow(scores))) {
  pathway <- rownames(scores)[i]
  n <- patient_table[patient_table$pathway==pathway & patient_table$condition=='Normal',]
  t <- patient_table[patient_table$pathway==pathway & patient_table$condition=='Tumor',]
  n <- n[match(ids,n$patient),]
  t <- t[match(ids,t$patient),]
  stopifnot(identical(n$patient,ids),identical(t$patient,ids))
  d <- t$score-n$score
  result$median_difference[i] <- median(d)
  d <- d[d!=0]
  if(length(d)==0) {
   result$pvalue[i] <- 1
  } else {
   ranks <- rank(abs(d),ties.method='average')
   observed_stat <- abs(sum(sign(d)*ranks))
   permutations <- 0
   for (v in ranks) permutations <- c(permutations+v,permutations-v)
   result$pvalue[i] <- mean(abs(permutations)>=observed_stat-1e-12)
  }
 }
 result$padj <- p.adjust(result$pvalue,method='BH')
 write.csv(result,file.path(args[2],paste0(db,'_paired_tests.csv')),row.names=FALSE)
}
writeLines(c(paste('mode',args[1]),paste('pairs',length(ids)),'GSE166555 confirmed capture mapping; capture equal-weight, two-sided exact signed-rank, BH per database; GSE132257 two pairs remain descriptive.',capture.output(sessionInfo())),file.path(args[2],'run_info.txt'))
writeLines('COMPLETE',file.path(args[2],'COMPLETE'))

}
if (stage == "subclusters") {

args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2,args[1] %in% c('smoke','full'),dir.exists(dirname(args[2])),!dir.exists(args[2]))
dir.create(args[2],recursive=TRUE)
root <- '.'
base <- file.path(root,'00_resources/sc_inputs/metabolism')
md <- read.csv(file.path(base,'cell_metadata.csv'),check.names=FALSE)
inc <- read.csv(file.path(root,'00_resources/sc_inputs/capture_inclusion.csv'))
ids <- sort(unique(inc$patient[inc$inclusion=='included']))
stopifnot(length(ids)==10)
if(args[1]=='smoke') ids <- ids[1:3]
allowed <- inc[inc$inclusion=='included' & inc$patient %in% ids,c('cohort','patient','sample','condition')]
key <- paste(md$cohort,md$patient,md$sample,md$condition,sep='|')
allowkey <- paste(allowed$cohort,allowed$patient,allowed$sample,allowed$condition,sep='|')
md$included <- key %in% allowkey
clusters <- sort(unique(as.character(md$seurat_clusters)))
coverage <- expand.grid(patient=ids,condition=c('Normal','Tumor'),cluster=clusters,stringsAsFactors=FALSE)
coverage$n_cells <- 0L
coverage$n_captures <- 0L
for(i in seq_len(nrow(coverage))) {
 z <- which(md$included & md$patient==coverage$patient[i] & md$condition==coverage$condition[i] & as.character(md$seurat_clusters)==coverage$cluster[i])
 coverage$n_cells[i] <- length(z)
 coverage$n_captures[i] <- length(unique(md$sample[z]))
}
write.csv(coverage,file.path(args[2],'patient_cluster_coverage.csv'),row.names=FALSE)
for(db in c('KEGG','REACTOME')) {
 scores <- readRDS(file.path(base,paste0(db,'_scores.rds')))
 stopifnot(identical(colnames(scores),md$barcode))
 values <- list()
 for(i in seq_len(nrow(coverage))) {
  z <- which(md$included & md$patient==coverage$patient[i] & md$condition==coverage$condition[i] & as.character(md$seurat_clusters)==coverage$cluster[i])
  if(length(z)==0) next
  captures <- unique(md$sample[z])
  mat <- matrix(NA_real_,nrow=nrow(scores),ncol=length(captures))
  for(j in seq_along(captures)) mat[,j] <- rowMeans(scores[,z[md$sample[z]==captures[j]],drop=FALSE])
  values[[length(values)+1]] <- data.frame(patient=coverage$patient[i],condition=coverage$condition[i],cluster=coverage$cluster[i],pathway=rownames(scores),score=rowMeans(mat),n_cells=length(z),n_captures=length(captures))
 }
 val <- do.call(rbind,values)
 write.csv(val,file.path(args[2],paste0(db,'_cluster_patient_scores.csv')),row.names=FALSE)
 tests <- expand.grid(cluster=clusters,pathway=rownames(scores),stringsAsFactors=FALSE)
 tests$n_pairs <- 0L
 tests$median_difference <- NA_real_
 tests$pvalue <- NA_real_
 for(i in seq_len(nrow(tests))) {
  sub <- val[val$cluster==tests$cluster[i] & val$pathway==tests$pathway[i],]
  n <- sub[sub$condition=='Normal',]
  t <- sub[sub$condition=='Tumor',]
  paired <- intersect(n$patient,t$patient)
  tests$n_pairs[i] <- length(paired)
  if(length(paired)<3) next
  d <- t$score[match(paired,t$patient)]-n$score[match(paired,n$patient)]
  tests$median_difference[i] <- median(d)
  d <- d[d!=0]
  if(length(d)==0) { tests$pvalue[i] <- 1; next }
  ranks <- rank(abs(d),ties.method='average')
  obs <- abs(sum(sign(d)*ranks))
  perms <- 0
  for(v in ranks) perms <- c(perms+v,perms-v)
  tests$pvalue[i] <- mean(abs(perms)>=obs-1e-12)
 }
 tests$padj <- NA_real_
 valid <- is.finite(tests$pvalue)
 tests$padj[valid] <- p.adjust(tests$pvalue[valid],method='BH')
 write.csv(tests,file.path(args[2],paste0(db,'_cluster_paired_tests.csv')),row.names=FALSE)
 write.csv(tests[valid & tests$pvalue<0.05,],file.path(args[2],paste0(db,'_cluster_nominal.csv')),row.names=FALSE)
}
writeLines(c('GSE166555 confirmed 10 paired patients; missing cluster is not zero; >=3 pairs per test; BH within each database across all evaluable cluster-pathway tests.',capture.output(sessionInfo())),file.path(args[2],'run_info.txt'))
writeLines('COMPLETE',file.path(args[2],'COMPLETE'))

}
if (stage == "external") {

args <- commandArgs(TRUE)
stopifnot(length(args)==2,args[1] %in% c('smoke','full'),dir.exists(dirname(args[2])),!dir.exists(args[2]))
dir.create(args[2],recursive=TRUE)
root <- '.'
base <- file.path(root,'00_resources/sc_inputs/metabolism')
md <- read.csv(file.path(base,'cell_metadata.csv'),check.names=FALSE)
cov <- read.csv(file.path(root,'00_resources/sc_inputs/scenic_patient_capture_cells.csv'),check.names=FALSE)
x <- cov[cov$cohort=='GSE132257' & cov$patient_status=='author_annotation',]
pair <- table(x$patient,x$condition)
ids <- sort(rownames(pair)[pair[,'Normal']>0 & pair[,'Tumor']>0])
stopifnot(length(ids)==2)
if(args[1]=='smoke') ids <- ids[1]
md <- md[md$cohort=='GSE132257' & md$patient_status=='author_annotation' & md$patient %in% ids,,drop=FALSE]
stopifnot(!anyDuplicated(md$barcode))
allowed <- x[x$patient %in% ids,c('cohort','patient','sample','condition')]
stopifnot(all(paste(md$cohort,md$patient,md$sample,md$condition,sep='|') %in% paste(allowed$cohort,allowed$patient,allowed$sample,allowed$condition,sep='|')))

clusters <- c('all',sort(unique(as.character(md$seurat_clusters))))
coverage <- expand.grid(patient=ids,condition=c('Normal','Tumor'),cluster=clusters,stringsAsFactors=FALSE)
coverage$n_cells <- 0L
coverage$n_captures <- 0L
for(i in seq_len(nrow(coverage))) {
 rows <- which(md$patient==coverage$patient[i] & md$condition==coverage$condition[i])
 if(coverage$cluster[i]!='all') rows <- rows[as.character(md$seurat_clusters[rows])==coverage$cluster[i]]
 coverage$n_cells[i] <- length(rows)
 coverage$n_captures[i] <- length(unique(md$sample[rows]))
}
write.csv(coverage,file.path(args[2],'patient_cluster_coverage.csv'),row.names=FALSE)
for(db in c('KEGG','REACTOME')) {
 scores <- readRDS(file.path(base,paste0(db,'_scores.rds')))
 stopifnot(all(md$barcode %in% colnames(scores)),!anyDuplicated(colnames(scores)))
 scores <- scores[,match(md$barcode,colnames(scores)),drop=FALSE]
 stopifnot(identical(colnames(scores),md$barcode))
 vals <- list()
 for(i in seq_len(nrow(coverage))) {
  rows <- which(md$patient==coverage$patient[i] & md$condition==coverage$condition[i])
  if(coverage$cluster[i]!='all') rows <- rows[as.character(md$seurat_clusters[rows])==coverage$cluster[i]]
  if(!length(rows)) next
  cap <- unique(md$sample[rows])
  mat <- matrix(NA_real_,nrow=nrow(scores),ncol=length(cap))
  for(j in seq_along(cap)) mat[,j] <- rowMeans(scores[,rows[md$sample[rows]==cap[j]],drop=FALSE])
  vals[[length(vals)+1]] <- data.frame(patient=coverage$patient[i],condition=coverage$condition[i],cluster=coverage$cluster[i],pathway=rownames(scores),score=rowMeans(mat),n_cells=length(rows),n_captures=length(cap))
 }
 write.csv(do.call(rbind,vals),file.path(args[2],paste0(db,'_descriptive_patient_scores.csv')),row.names=FALSE)
}
writeLines('GSE132257 two confirmed patient pairs; capture means equally weighted within patient/condition/cluster; descriptive only; absent clusters missing.',file.path(args[2],'method.txt'))
writeLines('COMPLETE',file.path(args[2],'COMPLETE'))

}
