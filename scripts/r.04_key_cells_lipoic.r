




args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !args[1] %in% c("smoke", "full")) {
  stop("Usage: Rscript r.04_key_cells_lipoic.r smoke|full")
}

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(Matrix)
  library(data.table)
})

set.seed(20261117)
setDTthreads(1)
options(mc.cores = 1L)
future::plan(future::sequential)

mode <- args[1]
root_dir <- getwd()

out <- Sys.getenv("POINT04_OUTPUT_DIR", unset = "")
if (!nzchar(out) || file.exists(out) || !dir.exists(dirname(out))) {
  stop("POINT04_OUTPUT_DIR must name a new directory")
}
if (!dir.create(out, recursive = FALSE, showWarnings = FALSE)) {
  stop("cannot create output directory")
}

rds_path <- Sys.getenv(
  "POINT04_INPUT_RDS",
  file.path(root_dir, "00_resources", "working_cell_v1", "joint_object.rds")
)
shared_features_csv <- Sys.getenv(
  "POINT04_SHARED_FEATURES",
  file.path(root_dir, "00_resources", "working_cell_v1", "shared_features.csv")
)
working_myeloid_csv <- Sys.getenv(
  "WORKING_MYELOID_CSV",
  file.path(root_dir, "00_resources", "working_cell_v1", "myeloid_working_cells.csv")
)
labels_csv <- Sys.getenv(
  "POINT04_LABELS_CSV",
  file.path(root_dir, "02_cell_annotation", "03.cell_revised_labels.csv")
)

if (!file.exists(rds_path)) {
  stop("Input Seurat RDS not found: ", rds_path)
}
if (!file.exists(shared_features_csv)) {
  stop("Shared features CSV not found: ", shared_features_csv)
}
if (!file.exists(working_myeloid_csv)) {
  stop("Working myeloid cells CSV not found: ", working_myeloid_csv)
}

cat("STAGE input\n")
flush.console()
s <- readRDS(rds_path)
working <- read.csv(working_myeloid_csv, stringsAsFactors = FALSE)
if (nrow(working) != 3538L || anyDuplicated(working$barcode) ||
    !setequal(working$barcode, colnames(s)[s$celltype_candidate == "myeloid"])) {
  stop("working-cell barcode mismatch")
}
if (file.exists(labels_csv)) {
  labels_dt <- fread(labels_csv, nThread = 1)
  myeloid_from_labels <- labels_dt$barcode[labels_dt$revised_label == "myeloid"]
  if (length(myeloid_from_labels) != 3538L || !setequal(working$barcode, myeloid_from_labels)) {
    stop("working-cell barcode mismatch against 02_cell_annotation/03.cell_revised_labels.csv")
  }
}

keep <- match(working$barcode, colnames(s))
if (anyNA(keep)) {
  stop("working cells not found")
}
if (mode == "smoke") {
  keep <- unlist(by(keep, interaction(s$cohort[keep], s$condition[keep], drop = TRUE), head, 100), use.names = FALSE)
}
s <- subset(s, cells = colnames(s)[keep])
if (length(unique(s$cohort)) < 2L || length(unique(s$condition)) < 2L) {
  stop("missing cohort or condition")
}

metadata <- s@meta.data
counts <- GetAssayData(s, assay = "RNA", layer = "counts")
s <- CreateSeuratObject(counts, meta.data = metadata, min.cells = 0, min.features = 0)
counts <- NULL
gc(FALSE)

common <- read.csv(shared_features_csv, stringsAsFactors = FALSE)$gene
cat("STAGE clustering", ncol(s), "cells", nrow(s), "genes\n")
flush.console()
s <- NormalizeData(s, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
s <- FindVariableFeatures(s, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
VariableFeatures(s) <- intersect(VariableFeatures(s), common)
if (length(VariableFeatures(s)) < 100L) {
  stop("too few shared variable genes")
}
s <- ScaleData(s, features = VariableFeatures(s), verbose = FALSE)
s <- RunPCA(s, features = VariableFeatures(s), npcs = 20, seed.use = 20261117, verbose = FALSE)
s <- RunHarmony(s, group.by.vars = "cohort", reduction.use = "pca", dims.use = 1:15, verbose = FALSE)
s <- FindNeighbors(s, reduction = "harmony", dims = 1:15, verbose = FALSE)
s <- FindClusters(s, resolution = 0.4, random.seed = 20261117, verbose = FALSE)
s <- RunUMAP(s, reduction = "harmony", dims = 1:15, seed.use = 20261117, verbose = FALSE)

cat("STAGE markers\n")
flush.console()
markers <- FindAllMarkers(
  s,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25,
  test.use = "wilcox",
  verbose = FALSE
)
write.csv(markers, file.path(out, "cluster_positive_markers.csv"), row.names = FALSE)

features <- c(
  "PTPRC", "LYZ", "LST1", "TYROBP", "C1QA", "C1QB", "C1QC", "APOE", "CD68",
  "S100A8", "S100A9", "VCAN", "FCGR3A", "CD14", "FCER1A", "CD1C", "CLEC10A",
  "LILRA4", "CLEC4C", "CD3D", "MS4A1", "EPCAM", "COL1A1"
)
present <- intersect(features, rownames(s))
write.csv(data.frame(gene = features, present = features %in% present), file.path(out, "marker_coverage.csv"), row.names = FALSE)

m <- as.matrix(GetAssayData(s, assay = "RNA", layer = "data")[present, , drop = FALSE])
wide <- as.data.table(t(m))
wide[, barcode := colnames(s)]
long <- melt(wide, id.vars = "barcode", variable.name = "marker", value.name = "log_normalized")
meta <- data.table(
  barcode = colnames(s),
  cohort = s$cohort,
  patient = s$patient,
  patient_status = s$patient_status,
  sample = s$sample,
  condition = s$condition,
  subcluster = as.character(s$seurat_clusters)
)
long <- merge(long, meta, by = "barcode", sort = FALSE)
evidence <- long[, .(
  n_cells = .N,
  mean_log_normalized = mean(log_normalized),
  pct_detected = 100 * mean(log_normalized > 0)
), by = .(cohort, patient, patient_status, sample, condition, subcluster, marker)]
fwrite(evidence, file.path(out, "marker_by_sample_patient.csv"))
fwrite(meta, file.path(out, "cell_subclusters.csv"))
saveRDS(s, file.path(out, "myeloid_subclusters.rds"))

cat("COMPLETE 04", mode, "cells", ncol(s), "subclusters", length(unique(s$seurat_clusters)), "\n")
flush.console()
