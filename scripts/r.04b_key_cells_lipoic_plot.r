




suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(data.table)
})

setDTthreads(4)
options(mc.cores = 4L)
future::plan(future::sequential)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("用法: Rscript --vanilla r.04b_key_cells_lipoic_plot.r OUTPUT_DIR")
}
out_dir <- args[[1]]
allow_existing_out <- tolower(Sys.getenv("ALLOW_EXISTING_OUTPUT", "false")) == "true"
if ((file.exists(out_dir) || dir.exists(out_dir)) && !allow_existing_out) {
  stop("输出目录已存在，拒绝覆盖")
}
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
}

root_dir <- getwd()
rds_path <- Sys.getenv(
  "POINT04_INPUT_RDS",
  file.path(root_dir, "00_resources", "working_cell_v1", "joint_object.rds")
)
labels_dir <- Sys.getenv("POINT04_LABELS_DIR", file.path(root_dir, "02_cell_annotation"))
labels_csv <- Sys.getenv("POINT04_LABELS_CSV", file.path(labels_dir, "03.cell_revised_labels.csv"))
cluster_labels_csv <- Sys.getenv("POINT04_CLUSTER_LABELS_CSV", file.path(labels_dir, "04.cluster_revised_labels.csv"))
working_myeloid_csv <- Sys.getenv(
  "WORKING_MYELOID_CSV",
  file.path(root_dir, "00_resources", "working_cell_v1", "myeloid_working_cells.csv")
)

if (!file.exists(rds_path)) {
  stop("Input Seurat RDS not found: ", rds_path)
}
if (!file.exists(labels_csv) || !file.exists(cluster_labels_csv)) {
  stop("Annotation label tables not found: ", labels_csv, " / ", cluster_labels_csv)
}

cat("STAGE load_inputs\n")
flush.console()
seu <- readRDS(rds_path)
labels_dt <- fread(labels_csv, nThread = 4)
cluster_support <- fread(cluster_labels_csv, nThread = 4)
stopifnot(!anyDuplicated(labels_dt$barcode), setequal(colnames(seu), labels_dt$barcode))
matched_labels <- as.character(labels_dt$revised_label[match(colnames(seu), labels_dt$barcode)])

score <- as.numeric(seu$thioctic_auc)
if (length(score) != ncol(seu) || anyNA(score) || any(!is.finite(score))) {
  stop("Missing or invalid TARGs AUCell scores in Seurat object")
}

if (file.exists(working_myeloid_csv)) {
  working_df <- read.csv(working_myeloid_csv, stringsAsFactors = FALSE)
  myeloid_bc <- colnames(seu)[matched_labels == "myeloid"]
  if (length(myeloid_bc) != 3538L || !setequal(myeloid_bc, working_df$barcode)) {
    stop("Myeloid working-cell barcode lock failed in step 04b")
  }
}


cell_cols <- c(
  T_cell      = "#4477AA",
  epithelial  = "#DFB43A",
  B_cell      = "#332288",
  Plasma_cell = "#AA4499",
  myeloid     = "#0099B4",
  Fibroblast  = "#E07B39",
  Tuft_cell   = "#88CCEE",
  mural       = "#8C564B",
  endothelial = "#5B6B82",
  Mast_cell   = "#CC6677",
  ILC         = "#117777",
  unknown     = "#C4C4C4"
)


z <- data.frame(
  cohort = as.character(seu$cohort),
  patient = as.character(seu$patient),
  patient_status = as.character(seu$patient_status),
  sample = as.character(seu$sample),
  condition = as.character(seu$condition),
  celltype = matched_labels,
  auc_human_v1 = score,
  stringsAsFactors = FALSE
)

sample_auc <- aggregate(auc_human_v1 ~ cohort + patient + patient_status + sample + condition + celltype, data = z, mean)
patient_auc <- aggregate(auc_human_v1 ~ cohort + patient + patient_status + condition + celltype, data = sample_auc, mean)

supported_labels <- unique(cluster_support$revised_label[
  cluster_support$n_confirmed_patients >= 2L & cluster_support$revised_label != "unknown"
])
verified_auc <- patient_auc[
  patient_auc$patient_status %in% c("author_annotation", "geo_and_author_match") &
    patient_auc$celltype %in% supported_labels,
  ,
  drop = FALSE
]
norm_a <- verified_auc[verified_auc$condition == "Normal", c("cohort", "patient", "celltype", "auc_human_v1")]
tum_a <- verified_auc[verified_auc$condition == "Tumor", c("cohort", "patient", "celltype", "auc_human_v1")]
paired_auc <- merge(norm_a, tum_a, by = c("cohort", "patient", "celltype"), suffixes = c("_normal", "_tumor"))
paired_auc <- paired_auc[order(paired_auc$cohort, paired_auc$celltype, paired_auc$patient), ]

paired_auc_tests <- unique(paired_auc[, c("cohort", "celltype")])
paired_auc_tests <- paired_auc_tests[order(paired_auc_tests$cohort, paired_auc_tests$celltype), ]
paired_auc_tests$n_pairs <- integer(nrow(paired_auc_tests))
paired_auc_tests$p_value <- rep(NA_real_, nrow(paired_auc_tests))
paired_auc_tests$effect_median <- rep(NA_real_, nrow(paired_auc_tests))
for (i in seq_len(nrow(paired_auc_tests))) {
  v <- paired_auc[paired_auc$cohort == paired_auc_tests$cohort[i] & paired_auc$celltype == paired_auc_tests$celltype[i], , drop = FALSE]
  paired_auc_tests$n_pairs[i] <- nrow(v)
  paired_auc_tests$effect_median[i] <- median(v$auc_human_v1_tumor - v$auc_human_v1_normal)
  if (nrow(v) >= 3L && any(v$auc_human_v1_tumor != v$auc_human_v1_normal)) {
    paired_auc_tests$p_value[i] <- wilcox.test(v$auc_human_v1_tumor, v$auc_human_v1_normal, paired = TRUE, exact = FALSE)$p.value
  }
}
paired_auc_tests$p_BH <- p.adjust(paired_auc_tests$p_value, method = "BH")
paired_auc_tests$selection_version <- rep("human_only_v1_schemeA", nrow(paired_auc_tests))

myeloid_test <- paired_auc_tests[
  paired_auc_tests$cohort == "GSE166555" & paired_auc_tests$celltype == "myeloid",
  c("cohort", "celltype", "n_pairs", "p_value", "effect_median", "p_BH", "selection_version"),
  drop = FALSE
]
stopifnot(nrow(myeloid_test) == 1L)
write.csv(myeloid_test, file.path(out_dir, "04.myeloid_pair_test.csv"), row.names = FALSE)

gse166_paired_auc <- paired_auc[paired_auc$cohort == "GSE166555", , drop = FALSE]
tum_n <- aggregate(auc_human_v1_tumor ~ celltype, data = gse166_paired_auc, length)
tum_m <- aggregate(auc_human_v1_tumor ~ celltype, data = gse166_paired_auc, mean)
tum_means <- merge(tum_n, tum_m, by = "celltype")
names(tum_means) <- c("celltype", "n", "mean")
tum_means <- tum_means[order(-tum_means$mean, tum_means$celltype), ]
stopifnot(nrow(tum_means) == 11L, identical(tum_means$celltype[1], "myeloid"))
write.csv(tum_means, file.path(out_dir, "05.tumor_patient_means.csv"), row.names = FALSE)


umap_coords <- Embeddings(seu, "umap.harmony")
umap_df <- data.frame(
  UMAP_1 = as.numeric(umap_coords[, 1]),
  UMAP_2 = as.numeric(umap_coords[, 2]),
  celltype = matched_labels,
  auc = score,
  stringsAsFactors = FALSE
)

umap_df$myeloid_group <- ifelse(umap_df$celltype == "myeloid", "myeloid", "Other cells")
umap_df$myeloid_group <- factor(umap_df$myeloid_group, levels = c("Other cells", "myeloid"))
umap_loc_df <- umap_df[order(umap_df$myeloid_group), , drop = FALSE]

p_loc <- ggplot(umap_loc_df, aes(x = UMAP_1, y = UMAP_2, color = myeloid_group)) +
  geom_point(data = umap_loc_df[umap_loc_df$myeloid_group == "Other cells", ], size = 0.34, alpha = 0.9, stroke = 0) +
  geom_point(data = umap_loc_df[umap_loc_df$myeloid_group == "myeloid", ], size = 0.44, alpha = 1.0, stroke = 0) +
  scale_color_manual(values = c("Other cells" = "#D2D2D2", "myeloid" = unname(cell_cols["myeloid"])), name = NULL) +
  labs(x = "UMAP 1", y = "UMAP 2") +
  guides(color = guide_legend(override.aes = list(size = 2.6, alpha = 1))) +
  theme_classic(base_size = 9) +
  theme(
    axis.title = element_text(size = 9, color = "#111111"),
    axis.text = element_text(size = 8, color = "#222222"),
    axis.line = element_line(linewidth = 0.45, color = "#222222"),
    axis.ticks = element_line(linewidth = 0.4, color = "#222222"),
    legend.text = element_text(size = 8.5, color = "#111111"),
    legend.key.height = unit(4.5, "mm"),
    plot.margin = margin(4, 6, 4, 4)
  )

ggsave(file.path(out_dir, "Fig3_myeloid_location.pdf"), p_loc, width = 5.71, height = 4.0, device = cairo_pdf, limitsize = FALSE)
ggsave(file.path(out_dir, "Fig3_myeloid_location.png"), p_loc, width = 5.71, height = 4.0, dpi = 600, bg = "white", limitsize = FALSE)


umap_score_df <- umap_df[order(umap_df$auc), , drop = FALSE]

p_score <- ggplot(umap_score_df, aes(x = UMAP_1, y = UMAP_2, color = auc)) +
  geom_point(size = 0.36, alpha = 0.95, stroke = 0) +
  scale_color_gradientn(
    colors = c("#DCE4EC", "#7EAEC9", "#2F6F9F", "#D97F3E", "#9E2A2B"),
    name = "AUCell"
  ) +
  labs(x = "UMAP 1", y = "UMAP 2") +
  guides(color = guide_colorbar(display = "rectangles", barwidth = unit(4.0, "mm"), barheight = unit(28, "mm"))) +
  theme_classic(base_size = 9) +
  theme(
    axis.title = element_text(size = 9, color = "#111111"),
    axis.text = element_text(size = 8, color = "#222222"),
    axis.line = element_line(linewidth = 0.45, color = "#222222"),
    axis.ticks = element_line(linewidth = 0.4, color = "#222222"),
    legend.title = element_text(size = 8.5, face = "bold", color = "#111111"),
    legend.text = element_text(size = 8, color = "#111111"),
    plot.margin = margin(4, 6, 4, 4)
  )

ggsave(file.path(out_dir, "Fig3_score.pdf"), p_score, width = 5.71, height = 4.0, device = cairo_pdf, limitsize = FALSE)
ggsave(file.path(out_dir, "Fig3_score.png"), p_score, width = 5.71, height = 4.0, dpi = 600, bg = "white", limitsize = FALSE)


rank_levels <- rev(tum_means$celltype)
gse166_paired_auc$celltype <- factor(gse166_paired_auc$celltype, levels = rank_levels)
tum_means$celltype <- factor(tum_means$celltype, levels = rank_levels)

p_pat <- ggplot(gse166_paired_auc, aes(x = auc_human_v1_tumor, y = celltype, fill = celltype, color = celltype)) +
  geom_boxplot(outlier.shape = NA, width = 0.62, alpha = 0.30, linewidth = 0.55) +
  geom_point(size = 1.65, alpha = 0.92, stroke = 0) +
  scale_fill_manual(values = cell_cols[as.character(rank_levels)], guide = "none") +
  scale_color_manual(values = cell_cols[as.character(rank_levels)], guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0.04, 0.08))) +
  labs(x = "Patient mean AUCell", y = NULL) +
  theme_classic(base_size = 9) +
  theme(
    axis.title.x = element_text(size = 9, color = "#111111"),
    axis.text.x = element_text(size = 8, color = "#222222"),
    axis.text.y = element_text(size = 8.5, color = "#111111"),
    axis.line = element_line(linewidth = 0.45, color = "#222222"),
    axis.ticks = element_line(linewidth = 0.4, color = "#222222"),
    plot.margin = margin(4, 8, 4, 4)
  )

ggsave(file.path(out_dir, "Fig3_tumor_patient_score.pdf"), p_pat, width = 5.71, height = 4.4, device = cairo_pdf, limitsize = FALSE)
ggsave(file.path(out_dir, "Fig3_tumor_patient_score.png"), p_pat, width = 5.71, height = 4.4, dpi = 600, bg = "white", limitsize = FALSE)


caption_3_loc <- paste0(
  "图3展示合并单细胞数据中髓系细胞的空间定位与肿瘤患者硫辛酸相关基因集（TARGs）AUCell评分排序。",
  "髓系定位图突出显示三队列101,235个细胞中3,538个髓系细胞在Harmony UMAP上的分布。",
  "患者水平评分图汇总GSE166555肿瘤配对样本中11个明确注释细胞大类的平均AUCell得分，",
  "其中髓系细胞（myeloid）均值0.07413稳居第1位，其次为Fibroblast（0.06540）与mural（0.06171）；",
  "髓系细胞肿瘤与正常配对AUCell比较P=0.2622、BH校正P=0.4120。"
)
writeLines(caption_3_loc, file.path(out_dir, "01.Fig3_myeloid.caption.txt"))

caption_3_score <- paste0(
  "图3评分图在Harmony UMAP坐标上按单细胞条形码一一对应展示全部101,235个细胞的硫辛酸相关基因集（TARGs）AUCell得分分布，",
  "高分区域集中富集于髓系细胞群及部分间质细胞群。"
)
writeLines(caption_3_score, file.path(out_dir, "06.Fig3_score.caption.txt"))

cat("PLOT_OK 04b ->", out_dir, "top_celltype=", as.character(tum_means$celltype[1]), "mean=", sprintf("%.5f", tum_means$mean[1]), "\n")
flush.console()
