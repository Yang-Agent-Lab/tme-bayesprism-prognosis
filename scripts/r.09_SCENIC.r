
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !args[1] %in% c("smoke","full")) stop("smoke or full required")
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(SCENIC))
suppressPackageStartupMessages(library(RcisTarget))
suppressPackageStartupMessages(library(AUCell))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(arrow))
setDTthreads(1L)
options(mc.cores = 1L)
future::plan(future::sequential)
set.seed(20261117)
mode <- args[1]
root <- normalizePath(".")
out <- Sys.getenv("POINT09_OUTPUT_DIR", unset = "")
if (!nzchar(out) || file.exists(out) || !dir.exists(dirname(out))) stop("POINT09_OUTPUT_DIR must name a new directory")
if (!dir.create(out, recursive = FALSE, showWarnings = FALSE)) stop("cannot create output directory")
out <- normalizePath(out)
ref_dir <- "/data/nas2/database/SCENIC"
rank <- file.path(ref_dir, "hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather")
annot <- file.path(ref_dir, "motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl")
if (!file.exists(rank) || !file.exists(annot)) stop("missing v10 resources")
cat("STAGE reference_hash\n")
flush.console()
writeLines(system2("sha256sum", c(shQuote(rank), shQuote(annot)), stdout = TRUE), file.path(out,
    "reference_sha256.txt"))
cat("STAGE rank_schema_adaptation\n")
flush.console()
tab <- arrow::read_feather(rank, as_data_frame = FALSE)
if (!"motifs" %in% names(tab) || "features" %in% names(tab)) stop("unexpected ranking schema")
names(tab)[names(tab) == "motifs"] <- "features"
adapted <- file.path(out, "hg38_v10_features.genes_vs_motifs.rankings.feather")
arrow::write_feather(tab, adapted)
check <- arrow::read_feather(adapted, as_data_frame = FALSE)
if (!tab$Equals(check)) stop("ranking schema adaptation changed table values")
writeLines(c("motifs index column renamed to features for installed SCENIC; complete Arrow table equality passed",
    system2("sha256sum", shQuote(adapted), stdout = TRUE)), file.path(out, "ranking_adaptation.txt"))
rm(tab, check)
gc()
cat("STAGE v10_annotations\n")
flush.console()
a <- RcisTarget::importAnnotations(annot)
if (!all(c("motif", "TF", "annotationSource") %in% names(a)) || nrow(a) == 0L) stop("annotation conversion invalid")
annotation_file <- file.path(out, "v10_hgnc_imported.tsv")

motifAnnotations_hgnc <- a

fwrite(a, annotation_file, sep = "\t")
writeLines(c(paste("annotation_rows", nrow(a)), system2("sha256sum", shQuote(annotation_file),
    stdout = TRUE)), file.path(out, "annotation_provenance.txt"))
rm(a)
gc()


files <- file.path(root, "00_resources/sc_inputs/scenic_genie_links", paste0("tf_target_links_part_",
    if (mode == "smoke") 1L else 1:10, ".csv"))
if (any(!file.exists(files)) || any(file.info(files)$size <= 0)) stop("missing link parts")
links <- rbindlist(lapply(files, fread), use.names = TRUE)
if (!all(c("regulatoryGene", "targetGene", "weight") %in% names(links))) stop("link schema mismatch")
setnames(links, c("regulatoryGene", "targetGene"), c("TF", "Target"))
if (anyDuplicated(links[, .(TF, Target)]) || anyNA(links$TF) || anyNA(links$Target) || any(!is.finite(links$weight))) stop("invalid links")
if (mode == "smoke" && (nrow(links) != 281279L || uniqueN(links$Target) != 813L || uniqueN(links$TF) !=
    530L)) stop("completed part 1 content mismatch")
setorder(links, -weight)
fwrite(data.table(mode = mode, files = paste(files, collapse = ";"), links = nrow(links), tfs = uniqueN(links$TF),
    targets = uniqueN(links$Target)), file.path(out, "links_provenance.csv"))
cat("STAGE input_and_correlation\n")
flush.console()

s <- readRDS(file.path(root, "00_resources/working_cell_v1/myeloid_subclusters.rds"))
working <- fread(file.path(root, "00_resources/working_cell_v1/myeloid_working_cells.csv"))
if (ncol(s) != 3538L || anyDuplicated(colnames(s)) || !setequal(colnames(s), working$barcode)) stop("working cells mismatch")
counts <- Seurat::GetAssayData(s, assay = "RNA", layer = "counts")
if (nrow(counts) != 39712L || anyDuplicated(rownames(counts))) stop("unexpected gene background")
features <- intersect(unique(c(links$TF, links$Target)), rownames(counts))
if (!all(links$TF %in% features) || !all(links$Target %in% features)) stop("links genes absent from expression")
expr <- log2(counts + 1)
corr <- cor(t(as.matrix(expr[features, , drop = FALSE])))
setwd(out)
cat("STAGE scenic_init_v10\n")
flush.console()
opts <- SCENIC::initializeScenic(org = "hgnc", dbDir = out, dbs = c(v10 = basename(adapted)),
    nCores = 1, dbIndexCol = "features")
opts@settings$db_annotFiles <- annotation_file
used_annot <- SCENIC:::getDbAnnotations(opts)
if (nrow(used_annot) == 0L || !identical(normalizePath(opts@settings$db_annotFiles), normalizePath(annotation_file))) stop("v10 annotation not active")
writeLines(c(paste("active_annotation", normalizePath(annotation_file)), paste("rows", nrow(used_annot)),
    paste("ranking", normalizePath(adapted))), "active_resources.txt")
cat("STAGE coexpression_modules\n")
flush.console()
opts <- SCENIC::runSCENIC_1_coexNetwork2modules(opts, linkList = as.data.frame(links), corrMat = corr)
rm(corr)
gc()
cat("STAGE motif_pruning\n")
flush.console()

step2 <- SCENIC::runSCENIC_2_createRegulons

tree <- body(step2)
pending <- list(integer())
hits <- 0L
while (length(pending)) {
  path <- pending[[length(pending)]]
  pending <- pending[-length(pending)]
  box <- list(tree)
  missing_arg <- FALSE
  if (length(path)) for (k0 in path) {
    box <- as.list(box[[1L]])[k0]
    if (identical(unname(box), unname(alist(x=)[1L]))) { missing_arg <- TRUE; break }
  }
  if (missing_arg) next
  x <- box[[1L]]
  if (!is.call(x)) next
  if (identical(x[[1L]], as.name("importRankings")) && !is.null(x$columns) && identical(x$columns, as.name("allGenes"))) {
    k <- which(names(x) == "columns")
    tree[[c(path,k)]] <- quote(unique(c(allGenes, unlist(tfModules, use.names = FALSE))))
    hits <- hits + 1L
  }
  for (j in seq_along(x)[-1L]) pending[[length(pending)+1L]] <- c(path,j)
}
stopifnot(hits == 2L)
body(step2) <- tree
cat("SCENIC ranking import patch applied to", hits, "calls\n")
flush.console()
opts <- step2(opts, dbIndexCol = "features")
cat("STAGE aucell\n")
flush.console()

expr_auc <- as(expr, "CsparseMatrix")
if (!inherits(expr_auc, "dgCMatrix") || !identical(dim(expr), dim(expr_auc)) || !identical(dimnames(expr),
    dimnames(expr_auc))) stop("AUCell expression dimensions or labels changed")
for (j in seq_len(ncol(expr))) {
    old_col <- as.numeric(expr[, j])
    new_col <- as.numeric(expr_auc[, j])
    if (!identical(old_col, new_col) || sum(old_col == 0) != sum(new_col == 0))
        stop(paste("AUCell conversion changed values or zeros at column", j))
}
rm(old_col, new_col, expr)
gc()
cat("STAGE aucell_sparse_conversion_verified\n")
flush.console()
opts <- SCENIC::runSCENIC_3_scoreCells(opts, exprMat = expr_auc, skipBinaryThresholds = TRUE,
    skipHeatmap = TRUE, skipTsne = TRUE)
rm(expr_auc)
gc()
regulons <- readRDS("int/2.6_regulons_asGeneSet.Rds")
auc <- readRDS("int/3.4_regulonAUC.Rds")
saveRDS(opts, "scenic_options.rds")
fwrite(data.table(regulon = rep(names(regulons), lengths(regulons)), target_gene = unlist(regulons,
    use.names = FALSE)), "regulon_target_genes.csv")
fwrite(data.table(regulon = rownames(AUCell::getAUC(auc)), AUCell::getAUC(auc), check.names = FALSE),
    "regulon_activity_by_cell.csv")
cat("COMPLETE", mode, "cells", ncol(counts), "background_genes", nrow(counts), "regulons",
    length(regulons), "\n")
flush.console()
