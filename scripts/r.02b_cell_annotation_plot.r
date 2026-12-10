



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
  stop("用法: Rscript --vanilla r.02b_cell_annotation_plot.r OUTPUT_DIR")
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
  "ANNOTATION_INPUT_RDS",
  file.path(root_dir, "00_resources", "working_cell_v1", "joint_object.rds")
)
labels_path <- Sys.getenv(
  "ANNOTATION_LABELS_CSV",
  file.path(root_dir, "02_cell_annotation", "03.cell_revised_labels.csv")
)

if (!file.exists(rds_path)) {
  stop("Input Seurat RDS not found: ", rds_path)
}
if (!file.exists(labels_path)) {
  stop("Cell labels CSV not found: ", labels_path)
}

seu <- readRDS(rds_path)
labels_dt <- fread(labels_path, nThread = 4)
stopifnot(!anyDuplicated(labels_dt$barcode), setequal(colnames(seu), labels_dt$barcode))

cell_levels <- c(
  "T_cell", "epithelial", "B_cell", "Plasma_cell", "myeloid",
  "Fibroblast", "Tuft_cell", "mural", "endothelial", "Mast_cell",
  "ILC", "unknown"
)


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

matched_labels <- labels_dt$revised_label[match(colnames(seu), labels_dt$barcode)]
seu$celltype_plot <- factor(matched_labels, levels = cell_levels)


cluster_order <- c(
  "0", "1", "4", "17",
  "2", "6", "7", "8", "11",
  "12",
  "3", "15",
  "5",
  "9",
  "16",
  "18",
  "10",
  "13",
  "14",
  "19"
)
seu$cluster_ordered <- factor(as.character(seu$seurat_clusters), levels = cluster_order)


umap_coords <- Embeddings(seu, "umap.harmony")
umap_df <- data.frame(
  UMAP_1 = as.numeric(umap_coords[, 1]),
  UMAP_2 = as.numeric(umap_coords[, 2]),
  celltype = seu$celltype_plot,
  stringsAsFactors = FALSE
)

p_annot <- ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2, color = celltype)) +
  geom_point(size = 0.36, alpha = 0.95, stroke = 0) +
  scale_color_manual(values = cell_cols, drop = FALSE, name = "Cell type") +
  labs(x = "UMAP 1", y = "UMAP 2") +
  guides(color = guide_legend(ncol = 1, override.aes = list(size = 2.6, alpha = 1))) +
  theme_classic(base_size = 9) +
  theme(
    axis.title = element_text(size = 9, color = "#111111"),
    axis.text = element_text(size = 8, color = "#222222"),
    axis.line = element_line(linewidth = 0.45, color = "#222222"),
    axis.ticks = element_line(linewidth = 0.4, color = "#222222"),
    legend.title = element_text(size = 8.5, face = "bold", color = "#111111"),
    legend.text = element_text(size = 8, color = "#111111"),
    legend.key.height = unit(3.8, "mm"),
    legend.key.width = unit(3.8, "mm"),
    legend.margin = margin(0, 2, 0, 2),
    plot.margin = margin(4, 6, 4, 4)
  )

ggsave(
  file.path(out_dir, "Fig1h_candidate_annotation.pdf"),
  p_annot,
  width = 5.71,
  height = 4.0,
  device = cairo_pdf,
  limitsize = FALSE
)
ggsave(
  file.path(out_dir, "Fig1h_candidate_annotation.png"),
  p_annot,
  width = 5.71,
  height = 4.0,
  dpi = 600,
  bg = "white",
  limitsize = FALSE
)


marker_genes <- c(
  "PTPRC", "CD3D", "TRAC",
  "EPCAM", "KRT8", "KRT18",
  "SH2D6", "TRPM5", "POU2F3",
  "MS4A1", "CD79A",
  "MZB1", "JCHAIN", "IGHA1",
  "LYZ", "LST1",
  "TPSAB1", "CPA3", "KIT",
  "IL7R", "KLRB1",
  "COL1A1", "DCN", "PDGFRA",
  "RGS5", "ACTA2",
  "PECAM1", "VWF"
)
marker_genes <- marker_genes[marker_genes %in% rownames(seu)]

p_marker <- DotPlot(
  seu,
  features = marker_genes,
  group.by = "cluster_ordered",
  cols = c("#EAEAEA", "#21538F"),
  dot.scale = 3.8
) +
  labs(x = NULL, y = "Seurat cluster") +
  guides(
    size = guide_legend(
      title = "Percent expressed",
      nrow = 1,
      title.position = "left",
      order = 1
    ),
    color = guide_colorbar(
      title = "Avg. scaled expr.",
      display = "rectangles",
      barwidth = unit(26, "mm"),
      barheight = unit(3.2, "mm"),
      title.position = "left",
      order = 2
    )
  ) +
  theme_bw(base_size = 8.5) +
  theme(
    panel.grid.major = element_line(linewidth = 0.25, color = "#EEEEEE"),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(linewidth = 0.45, color = "#333333"),
    axis.title = element_text(size = 8.5, color = "#111111"),
    axis.text.x = element_text(angle = 50, hjust = 1, vjust = 1, size = 7.5, color = "#111111"),
    axis.text.y = element_text(size = 8, color = "#111111"),
    legend.position = "top",
    legend.box = "vertical",
    legend.spacing.y = unit(1.5, "mm"),
    legend.margin = margin(0, 0, 2, 0),
    legend.title = element_text(size = 8, color = "#111111"),
    legend.text = element_text(size = 7.5, color = "#111111"),
    plot.margin = margin(4, 6, 4, 4)
  )

ggsave(
  file.path(out_dir, "Fig1i_marker.pdf"),
  p_marker,
  width = 5.71,
  height = 4.6,
  device = cairo_pdf,
  limitsize = FALSE
)
ggsave(
  file.path(out_dir, "Fig1i_marker.png"),
  p_marker,
  width = 5.71,
  height = 4.6,
  dpi = 600,
  bg = "white",
  limitsize = FALSE
)

p_celltype <- DotPlot(seu, features = marker_genes, group.by = "celltype_plot",
                      cols = c("#F5E6C8", "#7A3480"), dot.scale = 3.8) +
  labs(x = NULL, y = "Cell type") +
  guides(size = guide_legend(title = "Percent expressed", nrow = 1, title.position = "left"),
         color = guide_colorbar(title = "Avg. scaled expr.", display = "rectangles",
                                barwidth = unit(26, "mm"), barheight = unit(3.2, "mm"),
                                title.position = "left")) +
  theme_bw(base_size = 8.5) +
  theme(panel.grid.major = element_line(linewidth = 0.25, color = "#EEEEEE"),
        panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 50, hjust = 1, vjust = 1, size = 7.5),
        axis.text.y = element_text(size = 8), legend.position = "top",
        legend.box = "vertical")
ggsave(file.path(out_dir, "Fig1j_celltype_marker.pdf"), p_celltype,
       width = 5.71, height = 4.2, device = cairo_pdf, limitsize = FALSE)
ggsave(file.path(out_dir, "Fig1j_celltype_marker.png"), p_celltype,
       width = 5.71, height = 4.2, dpi = 600, bg = "white", limitsize = FALSE)
cat("PLOT_OK 02b ->", out_dir, "\n")
