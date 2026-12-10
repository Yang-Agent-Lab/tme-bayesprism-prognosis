



args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !args[1] %in% c("smoke", "full")) {
  stop("Usage: Rscript r.02_cell_annotation.r smoke|full")
}

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(Matrix)
  library(SingleR)
  library(SummarizedExperiment)
  library(BiocParallel)
})

setDTthreads(4)
options(mc.cores = 4L)
future::plan(future::sequential)
register(SerialParam())

mode <- args[1]
root_dir <- getwd()

input_rds <- Sys.getenv(
  "ANNOTATION_INPUT_RDS",
  file.path(root_dir, "00_resources", "working_cell_v1", "joint_object.rds")
)
out_dir <- Sys.getenv("ANNOTATION_OUTPUT_OVERRIDE", file.path(root_dir, "02_cell_annotation"))
working_myeloid_csv <- Sys.getenv(
  "WORKING_MYELOID_CSV",
  file.path(root_dir, "00_resources", "working_cell_v1", "myeloid_working_cells.csv")
)
ref_counts_path <- Sys.getenv(
  "SINGLER_REF_COUNTS",
  file.path(root_dir, "00_resources", "singler_hpca", "hpca_counts.rds")
)
ref_labels_path <- Sys.getenv(
  "SINGLER_REF_LABELS",
  file.path(root_dir, "00_resources", "singler_hpca", "hpca_labels.rds")
)
save_meta_path <- Sys.getenv("SAVE_UPDATED_METADATA", "")
save_rds_path <- Sys.getenv("SAVE_UPDATED_RDS", "")
allow_existing_out <- tolower(Sys.getenv("ALLOW_EXISTING_OUTPUT", "false")) == "true"

if (!file.exists(input_rds)) {
  stop("Input Seurat RDS not found: ", input_rds)
}
if (!file.exists(ref_counts_path) || !file.exists(ref_labels_path)) {
  stop("SingleR HPCA reference RDS files not found: ", ref_counts_path, " / ", ref_labels_path)
}
if (!nzchar(out_dir)) {
  stop("Output directory path is empty")
}
if (file.exists(out_dir) && !allow_existing_out) {
  stop("Output directory already exists: ", out_dir)
}
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
}

cat("STAGE load_input\n")
flush.console()
x <- readRDS(input_rds)
if (mode == "smoke") {
  keep_idx <- integer(0)
  grp_keys <- unique(paste(x$cohort, x$condition, sep = "__"))
  for (gk in grp_keys) {
    idx_g <- which(paste(x$cohort, x$condition, sep = "__") == gk)
    if (length(idx_g) > 200L) {
      idx_g <- idx_g[seq_len(200L)]
    }
    keep_idx <- c(keep_idx, idx_g)
  }
  x <- subset(x, cells = colnames(x)[keep_idx])
}


cat("STAGE singleR_auxiliary\n")
flush.console()
ref_counts <- readRDS(ref_counts_path)
ref_labels <- readRDS(ref_labels_path)
stopifnot(
  is.matrix(ref_counts),
  identical(colnames(ref_counts), rownames(ref_labels)),
  !anyDuplicated(rownames(ref_counts))
)
reference <- SummarizedExperiment(assays = list(logcounts = ref_counts), colData = ref_labels)
keep_genes <- intersect(rownames(x), rownames(reference))
if (length(keep_genes) <= 500L) {
  stop("Insufficient overlapping reference genes for SingleR")
}
test_mat <- GetAssayData(x, assay = "RNA", layer = "data")[keep_genes, , drop = FALSE]
reference_test <- reference[keep_genes, ]
pred <- SingleR(
  test = test_mat,
  ref = reference_test,
  labels = reference$label.main,
  clusters = as.character(x$seurat_clusters),
  assay.type.test = 1,
  assay.type.ref = "logcounts",
  BPPARAM = SerialParam()
)
refmap <- data.table(
  cluster = rownames(pred),
  singleR_label = as.character(pred$labels),
  singleR_pruned = as.character(pred$pruned.labels),
  delta_next = as.numeric(pred$delta.next)
)
fwrite(refmap, file.path(out_dir, "06.singleR_auxiliary_labels.csv"))


cat("STAGE marker_evidence\n")
flush.console()
all_markers <- c(
  "EPCAM", "KRT8", "KRT18", "KRT19",
  "SH2D6", "TRPM5", "POU2F3",
  "PTPRC", "CD3D", "CD3E", "TRAC", "CD4", "CD8A", "CD8B", "NKG7", "GNLY",
  "IL7R", "KLRB1", "KIT",
  "MS4A1", "CD79A", "CD79B", "MZB1", "JCHAIN", "IGHA1",
  "LYZ", "LST1", "FCGR3A", "C1QA", "MARCO", "CD68",
  "TPSAB1", "CPA3",
  "COL1A1", "COL1A2", "DCN", "PDGFRA", "C1R",
  "PECAM1", "VWF", "CLDN5",
  "RGS5", "PDGFRB", "ACTA2",
  "MKI67"
)
measured_flags <- all_markers %in% rownames(x)
coverage_df <- data.frame(marker = all_markers, measured = measured_flags, stringsAsFactors = FALSE)
write.csv(coverage_df, file.path(out_dir, "07.marker_coverage.csv"), row.names = FALSE)

present_markers <- all_markers[measured_flags]
expr_sub <- GetAssayData(x, assay = "RNA", layer = "data")[present_markers, , drop = FALSE]
meta_dt <- data.table(
  barcode = colnames(x),
  cohort = as.character(x$cohort),
  patient = as.character(x$patient),
  patient_status = as.character(x$patient_status),
  sample = as.character(x$sample),
  condition = as.character(x$condition),
  cluster = as.character(x$seurat_clusters),
  candidate = as.character(x$celltype_candidate)
)
expr_dt <- as.data.table(as.matrix(t(expr_sub)))
expr_dt <- cbind(meta_dt, expr_dt)
long_dt <- melt(
  expr_dt,
  id.vars = c("barcode", "cohort", "patient", "patient_status", "sample", "condition", "cluster", "candidate"),
  variable.name = "marker",
  value.name = "log_normalized"
)
long_dt[, marker := as.character(marker)]
e_dt <- long_dt[, .(
  n_cells = .N,
  mean_log_normalized = mean(log_normalized),
  percent_detected = 100 * mean(log_normalized > 0)
), by = .(cohort, patient, patient_status, sample, condition, cluster, candidate, marker)]
fwrite(e_dt, file.path(out_dir, "08.marker_by_capture_patient.csv"))


cat("STAGE marker_crosscheck\n")
flush.console()
needed <- c(
  "EPCAM", "KRT8", "KRT18", "SH2D6", "TRPM5", "POU2F3",
  "PTPRC", "CD3D", "TRAC", "IL7R", "KLRB1", "KIT",
  "MS4A1", "CD79A", "MZB1", "JCHAIN", "IGHA1",
  "LYZ", "LST1", "TPSAB1", "CPA3",
  "COL1A1", "DCN", "PDGFRA",
  "PECAM1", "VWF", "RGS5", "ACTA2"
)
if (!all(needed %in% e_dt$marker)) {
  stop("Required positive/exclusion markers are missing from expression matrix")
}

min_cells_std <- if (mode == "smoke") 3L else 20L
min_cells_rare <- if (mode == "smoke") 3L else 10L
e_filt <- e_dt[(cluster == "18" & n_cells >= min_cells_rare) | (cluster != "18" & n_cells >= min_cells_std)]
if (!nrow(e_filt)) {
  stop("No eligible capture-cluster records after minimum cell threshold")
}

w <- dcast(
  e_filt,
  cohort + patient + patient_status + sample + condition + cluster + candidate + n_cells ~ marker,
  value.var = c("mean_log_normalized", "percent_detected"),
  fill = 0
)
w[, cluster := as.character(cluster)]
w <- merge(w, refmap, by = "cluster", all.x = TRUE, sort = FALSE)

p_mat <- as.matrix(w[, paste0("percent_detected_", needed), with = FALSE])
m_mat <- as.matrix(w[, paste0("mean_log_normalized_", needed), with = FALSE])
colnames(p_mat) <- needed
colnames(m_mat) <- needed
pres <- (p_mat >= 20) & (m_mat >= 0.25)

r_pruned <- w$singleR_pruned
r_pruned[is.na(r_pruned)] <- ""
cap_label <- rep("unknown", nrow(w))


idx <- which(
  r_pruned == "Epithelial_cells" & pres[, "EPCAM"] & (pres[, "KRT8"] | pres[, "KRT18"]) &
    !pres[, "PTPRC"] & !(pres[, "LYZ"] & pres[, "LST1"]) & !pres[, "SH2D6"] & !pres[, "POU2F3"]
)
cap_label[idx] <- "epithelial"

idx <- which(
  r_pruned == "T_cells" & pres[, "PTPRC"] & pres[, "CD3D"] & pres[, "TRAC"] &
    !pres[, "EPCAM"] & !pres[, "MS4A1"] & !pres[, "LST1"]
)
cap_label[idx] <- "T_cell"

idx <- which(
  r_pruned == "B_cell" & pres[, "PTPRC"] & pres[, "MS4A1"] & pres[, "CD79A"] &
    !pres[, "EPCAM"] & !pres[, "CD3D"]
)
cap_label[idx] <- "B_cell"

idx <- which(
  r_pruned %in% c("Monocyte", "Macrophage", "DC", "Neutrophils") &
    pres[, "PTPRC"] & pres[, "LYZ"] & pres[, "LST1"] & !pres[, "EPCAM"] & !pres[, "TRAC"]
)
cap_label[idx] <- "myeloid"

idx <- which(
  r_pruned == "Endothelial_cells" & pres[, "PECAM1"] & pres[, "VWF"] &
    !pres[, "PTPRC"] & !pres[, "EPCAM"]
)
cap_label[idx] <- "endothelial"

idx <- which(
  r_pruned == "Smooth_muscle_cells" & pres[, "RGS5"] & pres[, "ACTA2"] &
    !pres[, "PDGFRA"] & !pres[, "PTPRC"] & !pres[, "EPCAM"]
)
cap_label[idx] <- "mural"


idx <- which(
  pres[, "MZB1"] & pres[, "JCHAIN"] & !pres[, "MS4A1"] & !pres[, "EPCAM"] & !pres[, "CD3D"]
)
cap_label[idx] <- "Plasma_cell"

idx <- which(
  pres[, "COL1A1"] & pres[, "DCN"] & pres[, "PDGFRA"] & !pres[, "RGS5"] &
    !pres[, "PTPRC"] & !pres[, "EPCAM"]
)
cap_label[idx] <- "Fibroblast"

idx <- which(
  pres[, "EPCAM"] & (pres[, "KRT8"] | pres[, "KRT18"]) &
    (pres[, "SH2D6"] | pres[, "TRPM5"] | pres[, "POU2F3"]) & !pres[, "PTPRC"]
)
cap_label[idx] <- "Tuft_cell"

idx <- which(
  pres[, "PTPRC"] & pres[, "TPSAB1"] & pres[, "CPA3"] & !pres[, "CD3D"] & !pres[, "EPCAM"]
)
cap_label[idx] <- "Mast_cell"

idx <- which(
  pres[, "PTPRC"] & pres[, "IL7R"] & pres[, "KLRB1"] & pres[, "KIT"] &
    !pres[, "CD3D"] & !pres[, "TPSAB1"] & !pres[, "EPCAM"]
)
cap_label[idx] <- "ILC"

w[, capture_label := cap_label]
fwrite(w, file.path(out_dir, "05.capture_marker_reference_decisions.csv"))


supported <- unique(w[capture_label != "unknown", .(cohort, patient, patient_status, sample, cluster, capture_label)])
all_clusters <- sort(unique(as.character(x$seurat_clusters)))
cluster_dt <- data.table(
  cluster = all_clusters,
  revised_label = rep("unknown", length(all_clusters)),
  n_confirmed_patients = integer(length(all_clusters)),
  n_unverified_samples = integer(length(all_clusters)),
  n_cohorts_support = integer(length(all_clusters)),
  support_basis = rep("no_support", length(all_clusters))
)

for (i in seq_len(nrow(cluster_dt))) {
  target_cl <- cluster_dt$cluster[i]
  sub_v <- supported[as.character(cluster) == target_cl]
  labs <- unique(sub_v$capture_label)
  if (length(labs) == 1L) {
    confirmed <- unique(sub_v[patient_status %in% c("author_annotation", "geo_and_author_match"), .(cohort, patient)])
    unverified <- unique(sub_v[!patient_status %in% c("author_annotation", "geo_and_author_match"), .(cohort, sample)])
    cluster_dt$n_confirmed_patients[i] <- nrow(confirmed)
    cluster_dt$n_unverified_samples[i] <- nrow(unverified)
    cluster_dt$n_cohorts_support[i] <- uniqueN(sub_v$cohort)
    if (nrow(confirmed) + nrow(unverified) > 0L) {
      cluster_dt$revised_label[i] <- labs[1]
      if (nrow(confirmed) >= 2L) {
        cluster_dt$support_basis[i] <- "at_least_2_confirmed_patients"
      } else if (nrow(confirmed) > 0L) {
        cluster_dt$support_basis[i] <- "limited_confirmed_patient"
      } else {
        cluster_dt$support_basis[i] <- "unverified_samples_atlas_only"
      }
    }
  }
}

cluster_dt$annotation_status <- "marker_and_reference_supported_schemeA"
cluster_dt$rule <- paste0(
  "Canonical CRC markers primary + SingleR auxiliary; capture >=20 cells (rare ILC >=10 cells), ",
  ">=20% detected, mean log >=0.25; conflicts or insufficient support kept unknown"
)
fwrite(cluster_dt, file.path(out_dir, "04.cluster_revised_labels.csv"))


lookup_map <- setNames(cluster_dt$revised_label, cluster_dt$cluster)
x$celltype_candidate <- unname(lookup_map[as.character(x$seurat_clusters)])
x$celltype_candidate[is.na(x$celltype_candidate)] <- "unknown"

if (mode == "full") {
  expected_map <- c(
    "0" = "T_cell", "1" = "T_cell", "4" = "T_cell", "17" = "T_cell",
    "2" = "epithelial", "6" = "epithelial", "7" = "epithelial", "8" = "epithelial", "11" = "epithelial",
    "3" = "B_cell", "15" = "B_cell",
    "5" = "Plasma_cell",
    "9" = "myeloid",
    "10" = "Fibroblast",
    "12" = "Tuft_cell",
    "13" = "mural",
    "14" = "endothelial",
    "16" = "Mast_cell",
    "18" = "ILC",
    "19" = "unknown"
  )
  for (cl_k in names(expected_map)) {
    got_val <- unname(lookup_map[cl_k])
    if (!identical(got_val, unname(expected_map[cl_k]))) {
      stop("Cluster ", cl_k, " mapped to ", got_val, " instead of expected ", expected_map[cl_k])
    }
  }
  if (file.exists(working_myeloid_csv)) {
    working_df <- read.csv(working_myeloid_csv, stringsAsFactors = FALSE)
    myeloid_barcodes <- colnames(x)[x$celltype_candidate == "myeloid"]
    if (length(myeloid_barcodes) != 3538L || !setequal(myeloid_barcodes, working_df$barcode)) {
      stop("Myeloid working-cell barcode lock failed")
    }
    cat("VERIFIED myeloid_lock=3538\n")
  }
}

cell_labels_dt <- data.table(
  barcode = colnames(x),
  cohort = as.character(x$cohort),
  patient = as.character(x$patient),
  patient_status = as.character(x$patient_status),
  sample = as.character(x$sample),
  condition = as.character(x$condition),
  cluster = as.character(x$seurat_clusters),
  revised_label = as.character(x$celltype_candidate)
)
fwrite(cell_labels_dt, file.path(out_dir, "03.cell_revised_labels.csv"))

caption_02 <- paste0(
  "图1i展示全部20个单细胞聚类簇中28个结直肠癌经典谱系标志基因的表达分布。",
  "点面积表示该基因在对应簇中的检出细胞比例，颜色深浅表示基因经缩放后的平均表达水平。",
  "结合经典标志基因与SingleR辅助参考，将20个簇注释为11个明确细胞大类，仅含2个细胞的19号离群簇保留为unknown。"
)
writeLines(caption_02, file.path(out_dir, "09.Fig1i_marker.caption.txt"))

if (nzchar(save_meta_path)) {
  umap_h <- Embeddings(x, "umap.harmony")
  meta_export <- data.table(
    barcode = colnames(x),
    cohort = as.character(x$cohort),
    patient = as.character(x$patient),
    patient_status = as.character(x$patient_status),
    sample = as.character(x$sample),
    condition = as.character(x$condition),
    seurat_clusters = as.character(x$seurat_clusters),
    celltype_candidate = as.character(x$celltype_candidate),
    thioctic_auc = as.numeric(x$thioctic_auc),
    umap_harmony_1 = as.numeric(umap_h[, 1]),
    umap_harmony_2 = as.numeric(umap_h[, 2])
  )
  fwrite(meta_export, save_meta_path)
}

if (nzchar(save_rds_path)) {
  saveRDS(x, save_rds_path)
}

cat("COMPLETE 02", mode, "cells", ncol(x), "clusters", nrow(cluster_dt), "unknown", sum(x$celltype_candidate == "unknown"), "\n")
flush.console()
