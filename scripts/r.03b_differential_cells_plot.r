





suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

setDTthreads(4)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("用法: Rscript --vanilla r.03b_differential_cells_plot.r OUTPUT_DIR")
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
labels_dir <- Sys.getenv("POINT03_LABELS_DIR", file.path(root_dir, "02_cell_annotation"))
cell_labels_csv <- file.path(labels_dir, "03.cell_revised_labels.csv")
cluster_labels_csv <- file.path(labels_dir, "04.cluster_revised_labels.csv")
tests_csv <- Sys.getenv("POINT03_TESTS_CSV", file.path(root_dir, "03_differential_cells", "03.tests_used.csv"))

if (!file.exists(cell_labels_csv) || !file.exists(cluster_labels_csv)) {
  stop("Annotation label tables not found under: ", labels_dir)
}
if (!file.exists(tests_csv)) {
  stop("Paired proportion tests table not found: ", tests_csv)
}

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

cond_cols <- c(Normal = "#DF9B8B", Tumor = "#69B8B8")


label_table <- fread(cell_labels_csv, nThread = 4)
cluster_support <- fread(cluster_labels_csv, nThread = 4)

z <- data.frame(
  cohort = as.character(label_table$cohort),
  patient = as.character(label_table$patient),
  patient_status = as.character(label_table$patient_status),
  sample = as.character(label_table$sample),
  condition = as.character(label_table$condition),
  celltype = as.character(label_table$revised_label),
  stringsAsFactors = FALSE
)

ct <- as.data.frame(
  table(z$cohort, z$patient, z$patient_status, z$sample, z$condition, z$celltype),
  stringsAsFactors = FALSE
)
names(ct) <- c("cohort", "patient", "patient_status", "sample", "condition", "celltype", "n_cells")
ct <- ct[ct$n_cells > 0, , drop = FALSE]
sample_index <- unique(z[, c("cohort", "patient", "patient_status", "sample", "condition")])
grid <- merge(sample_index, data.frame(celltype = sort(unique(z$celltype)), stringsAsFactors = FALSE), by = NULL)
sample_prop <- merge(grid, ct, by = c("cohort", "patient", "patient_status", "sample", "condition", "celltype"), all.x = TRUE)
sample_prop$n_cells[is.na(sample_prop$n_cells)] <- 0L
tot <- aggregate(n_cells ~ cohort + patient + patient_status + sample + condition, data = sample_prop, sum)
names(tot)[6] <- "total_cells"
sample_prop <- merge(sample_prop, tot, by = c("cohort", "patient", "patient_status", "sample", "condition"))
sample_prop$proportion <- sample_prop$n_cells / sample_prop$total_cells

patient_prop <- aggregate(proportion ~ cohort + patient + patient_status + condition + celltype, data = sample_prop, mean)
prop_check <- aggregate(proportion ~ cohort + patient + patient_status + condition, data = patient_prop, sum)
if (any(!is.finite(prop_check$proportion)) || any(abs(prop_check$proportion - 1) > 1e-08)) {
  stop("Patient-condition cell proportions do not sum to 1")
}

supported_labels <- unique(cluster_support$revised_label[
  cluster_support$n_confirmed_patients >= 2L & cluster_support$revised_label != "unknown"
])
verified_prop <- patient_prop[
  patient_prop$patient_status %in% c("author_annotation", "geo_and_author_match") &
    patient_prop$celltype %in% supported_labels,
  ,
  drop = FALSE
]
norm_p <- verified_prop[verified_prop$condition == "Normal", c("cohort", "patient", "celltype", "proportion")]
tum_p <- verified_prop[verified_prop$condition == "Tumor", c("cohort", "patient", "celltype", "proportion")]
paired_df <- merge(norm_p, tum_p, by = c("cohort", "patient", "celltype"), suffixes = c("_normal", "_tumor"))
paired_df <- paired_df[order(paired_df$cohort, paired_df$celltype, paired_df$patient), ]


sample_prop$sample_id <- paste(sample_prop$cohort, sample_prop$sample, sep = ":")
sample_order <- unique(sample_prop$sample_id[order(sample_prop$condition, sample_prop$cohort, sample_prop$sample)])
sample_prop$sample_id <- factor(sample_prop$sample_id, levels = sample_order)
sample_prop$condition <- factor(sample_prop$condition, levels = c("Normal", "Tumor"))
sample_prop$celltype <- factor(sample_prop$celltype, levels = cell_levels)

p_fig2a <- ggplot(sample_prop, aes(x = sample_id, y = proportion, fill = celltype)) +
  geom_col(width = 0.92, color = NA) +
  facet_grid(~condition, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = cell_cols, drop = FALSE) +
  scale_y_continuous(expand = c(0, 0), breaks = c(0, 0.25, 0.50, 0.75, 1.00)) +
  labs(x = NULL, y = "Cell proportion", fill = "Cell type") +
  theme_classic(base_size = 9) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = 8, color = "#222222"),
    axis.title.y = element_text(size = 9, color = "#111111"),
    axis.line = element_line(linewidth = 0.45, color = "#222222"),
    axis.ticks.y = element_line(linewidth = 0.4, color = "#222222"),
    strip.background = element_blank(),
    strip.text = element_text(size = 8.5, face = "bold", color = "#111111"),
    legend.title = element_text(size = 8.5, face = "bold", color = "#111111"),
    legend.text = element_text(size = 8, color = "#111111"),
    legend.key.size = unit(3.6, "mm"),
    plot.margin = margin(4, 6, 4, 4)
  )

ggsave(file.path(out_dir, "Fig2a.pdf"), p_fig2a, width = 5.71, height = 3.9, device = cairo_pdf, limitsize = FALSE)
ggsave(file.path(out_dir, "Fig2a.png"), p_fig2a, width = 5.71, height = 3.9, dpi = 600, bg = "white", limitsize = FALSE)


tests_df <- read.csv(tests_csv, stringsAsFactors = FALSE)

tests_166 <- tests_df[tests_df$cohort == "GSE166555", , drop = FALSE]
tests_166 <- tests_166[order(tests_166$p_BH, tests_166$p_value, tests_166$celltype), ]
panel_order <- tests_166$celltype

tests_166$stars <- ifelse(
  tests_166$p_BH < 0.001, "***",
  ifelse(tests_166$p_BH < 0.01, "**",
    ifelse(tests_166$p_BH < 0.05, "*", "ns"))
)
tests_166$label <- sprintf("P adj = %.4f %s", tests_166$p_BH, tests_166$stars)
tests_166$celltype <- factor(tests_166$celltype, levels = panel_order)

paired_166 <- paired_df[paired_df$cohort == "GSE166555", , drop = FALSE]
paired_166_long <- pivot_longer(
  paired_166,
  cols = c("proportion_normal", "proportion_tumor"),
  names_to = "condition",
  values_to = "value"
)
paired_166_long$condition <- factor(
  ifelse(paired_166_long$condition == "proportion_normal", "Normal", "Tumor"),
  levels = c("Normal", "Tumor")
)
paired_166_long$celltype <- factor(paired_166_long$celltype, levels = panel_order)

paired_132 <- paired_df[paired_df$cohort == "GSE132257", , drop = FALSE]
paired_132_long <- pivot_longer(
  paired_132,
  cols = c("proportion_normal", "proportion_tumor"),
  names_to = "condition",
  values_to = "value"
)
paired_132_long$condition <- factor(
  ifelse(paired_132_long$condition == "proportion_normal", "Normal", "Tumor"),
  levels = c("Normal", "Tumor")
)
paired_132_long$celltype <- factor(paired_132_long$celltype, levels = panel_order)

set.seed(20261125)
p_gse166 <- ggplot(paired_166_long, aes(x = condition, y = value, colour = condition)) +
  geom_boxplot(outlier.shape = NA, width = 0.48, fill = "white", linewidth = 0.55) +
  geom_jitter(width = 0.13, height = 0, alpha = 0.72, size = 1.05, stroke = 0) +
  facet_wrap(~celltype, scales = "free_y", ncol = 4) +
  geom_text(
    data = tests_166,
    aes(x = 1.5, y = Inf, label = label),
    inherit.aes = FALSE,
    vjust = 1.25,
    size = 2.68,
    color = "#111111"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.30)), breaks = scales::pretty_breaks(n = 3)) +
  scale_colour_manual(values = cond_cols) +
  labs(title = "GSE166555 (n = 10 paired patients)", x = NULL, y = "Patient-level proportion", colour = NULL) +
  theme_classic(base_size = 8.5) +
  theme(
    plot.title = element_text(size = 9, face = "bold", hjust = 0, color = "#111111", margin = margin(0, 0, 3, 0)),
    strip.background = element_blank(),
    strip.text = element_text(size = 8, face = "bold", color = "#111111", margin = margin(1, 0, 2, 0)),
    axis.text.x = element_text(size = 7.5, color = "#222222"),
    axis.text.y = element_text(size = 7.5, color = "#222222"),
    axis.title.y = element_text(size = 8.5, color = "#111111"),
    axis.line = element_line(linewidth = 0.42, color = "#222222"),
    axis.ticks = element_line(linewidth = 0.38, color = "#222222"),
    panel.spacing.x = unit(3.2, "mm"),
    panel.spacing.y = unit(2.8, "mm"),
    legend.position = "top",
    legend.text = element_text(size = 8, color = "#111111"),
    legend.margin = margin(0, 0, 2, 0),
    plot.margin = margin(3, 4, 3, 4)
  )

set.seed(20261126)
p_gse132 <- ggplot(paired_132_long, aes(x = condition, y = value, colour = condition)) +
  geom_boxplot(outlier.shape = NA, width = 0.48, fill = "white", linewidth = 0.55) +
  geom_jitter(width = 0.13, height = 0, alpha = 0.78, size = 1.15, stroke = 0) +
  facet_wrap(~celltype, scales = "free_y", ncol = 4) +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.14)), breaks = scales::pretty_breaks(n = 3)) +
  scale_colour_manual(values = cond_cols) +
  labs(title = "GSE132257 (n = 2 paired patients)", x = NULL, y = "Patient-level proportion", colour = NULL) +
  theme_classic(base_size = 8.5) +
  theme(
    plot.title = element_text(size = 9, face = "bold", hjust = 0, color = "#111111", margin = margin(4, 0, 3, 0)),
    strip.background = element_blank(),
    strip.text = element_text(size = 8, face = "bold", color = "#111111", margin = margin(1, 0, 2, 0)),
    axis.text.x = element_text(size = 7.5, color = "#222222"),
    axis.text.y = element_text(size = 7.5, color = "#222222"),
    axis.title.y = element_text(size = 8.5, color = "#111111"),
    axis.line = element_line(linewidth = 0.42, color = "#222222"),
    axis.ticks = element_line(linewidth = 0.38, color = "#222222"),
    panel.spacing.x = unit(3.2, "mm"),
    panel.spacing.y = unit(2.8, "mm"),
    legend.position = "none",
    plot.margin = margin(2, 4, 4, 4)
  )

p_pair <- p_gse166 / p_gse132 + plot_layout(heights = c(1.06, 0.94))

ggsave(file.path(out_dir, "Fig2_pairwise.pdf"), p_pair, width = 5.71, height = 8.4, device = cairo_pdf, limitsize = FALSE)
ggsave(file.path(out_dir, "Fig2_pairwise.png"), p_pair, width = 5.71, height = 8.4, dpi = 600, bg = "white", limitsize = FALSE)


caption_2a <- paste0(
  "图2a展示三套单细胞队列全部56个组织样本按正常对照（Normal）与结直肠癌肿瘤（Tumor）分组后的细胞组成比例。",
  "共包含11个明确注释细胞大类，仅含2个细胞的19号离群簇（unknown）保留在样本总细胞数分母中。"
)
writeLines(caption_2a, file.path(out_dir, "04.Fig2a.caption.txt"))

caption_2p <- paste0(
  "图2b展示结直肠癌与配对正常组织间11个细胞大类的患者水平比例分布。",
  "上半部分为GSE166555队列（10对配对患者），采用配对Wilcoxon检验并以BH法校正P值（*表示adj.P<0.05，ns表示无统计学差异），",
  "其中myeloid（adj.P=0.0295）、T_cell（adj.P=0.0298）和Mast_cell（adj.P=0.0419）在肿瘤组织中显著升高，",
  "epithelial（adj.P=0.0295）和Tuft_cell（adj.P=0.0295）在肿瘤组织中显著降低；下半部分为GSE132257队列（仅2对配对患者，仅展示分布，不进行显著性检验）。"
)
writeLines(caption_2p, file.path(out_dir, "01.Fig2_pairwise.caption.txt"))

cat("PLOT_OK 03b ->", out_dir, "\n")
