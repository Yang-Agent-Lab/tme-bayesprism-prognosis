


suppressPackageStartupMessages({
  library(ggplot2)
})


args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("用法: Rscript --vanilla r.07b_metabolism_plot.r NEW_OUTPUT_DIR")
}
out_dir <- args[[1]]
if (file.exists(out_dir) || dir.exists(out_dir)) {
  stop("输出目录已存在，拒绝覆盖")
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

root_dir <- getwd()
cond_cols <- c(Normal = "#DF9B8B", Tumor = "#69B8B8")
theme_set(
  theme_classic(base_size = 9) +
    theme(
      plot.title = element_text(hjust = 0.5),
      strip.background = element_blank(),
      strip.text = element_text(size = 8),
      legend.title = element_text(size = 8)
    )
)


base_dir <- file.path(root_dir, "00_resources/sc_inputs/metabolism")
md <- read.csv(file.path(base_dir, "cell_metadata.csv"))
inc <- read.csv(file.path(root_dir, "00_resources/sc_inputs/capture_inclusion.csv"))
allowed <- inc[inc$inclusion == "included", ]

md_key <- paste(md$cohort, md$patient, md$sample, md$condition, sep = "|")
allowed_key <- paste(allowed$cohort, allowed$patient, allowed$sample, allowed$condition, sep = "|")
md$included <- md_key %in% allowed_key
stopifnot(nrow(md) == 3538L, length(unique(md$patient[md$included])) == 10L)

prefix_dir <- file.path(root_dir, "00_resources/sc_inputs/fig6_scores")


for (db in c("KEGG", "REACTOME")) {
  tests <- read.csv(file.path(prefix_dir, paste0(db, "_paired_tests.csv")))
  tests <- tests[!is.na(tests$pvalue) & tests$pvalue < 0.05, ]
  expected_n <- if (db == "KEGG") 15L else 14L
  stopifnot(nrow(tests) == expected_n, all(tests$n_pairs == 10L))

  scores <- readRDS(file.path(base_dir, paste0(db, "_scores.rds")))
  stopifnot(identical(colnames(scores), md$barcode), all(tests$pathway %in% rownames(scores)))
  scores_sub <- scores[tests$pathway, , drop = FALSE]

  clusters <- sort(unique(md$seurat_clusters))
  stopifnot(length(clusters) == 10L)

  
  mat <- matrix(NA_real_, nrow = nrow(scores_sub), ncol = length(clusters))
  rownames(mat) <- rownames(scores_sub)
  colnames(mat) <- as.character(clusters)

  for (ci in seq_along(clusters)) {
    cl <- clusters[ci]
    rows <- which(md$included & md$seurat_clusters == cl)
    group_keys <- paste(md$patient[rows], md$condition[rows], md$sample[rows], sep = "|")
    groups <- split(rows, group_keys)
    cap_names <- names(groups)
    cap_mat <- matrix(NA_real_, nrow = nrow(scores_sub), ncol = length(cap_names))
    for (gi in seq_along(cap_names)) {
      cap_mat[, gi] <- rowMeans(scores_sub[, groups[[gi]], drop = FALSE])
    }
    patient_cond_ids <- sub("\\|[^|]+$", "", cap_names)
    uniq_ids <- unique(patient_cond_ids)
    pat_mat <- matrix(NA_real_, nrow = nrow(scores_sub), ncol = length(uniq_ids))
    for (pi in seq_along(uniq_ids)) {
      pat_mat[, pi] <- rowMeans(cap_mat[, patient_cond_ids == uniq_ids[pi], drop = FALSE])
    }
    mat[, ci] <- rowMeans(pat_mat)
  }

  
  mat_z <- t(scale(t(mat)))
  mat_z[!is.finite(mat_z)] <- 0
  heat_df <- as.data.frame(as.table(mat_z))
  names(heat_df) <- c("pathway", "cluster", "value")
  heat_df$pathway <- factor(heat_df$pathway, levels = rev(rownames(mat_z)))
  heat_df$x <- as.numeric(heat_df$cluster)
  heat_df$y <- as.numeric(heat_df$pathway)

  y_raw <- rev(rownames(mat_z))
  y_labels <- character(length(y_raw))
  for (yi in seq_along(y_raw)) {
    y_labels[yi] <- paste(strwrap(y_raw[yi], width = 50), collapse = "\n")
  }

  p_heat <- ggplot(heat_df, aes(fill = value)) +
    geom_rect(aes(xmin = x - 0.501, xmax = x + 0.501, ymin = y - 0.501, ymax = y + 0.501), colour = NA) +
    scale_x_continuous(breaks = seq_len(ncol(mat_z)), labels = colnames(mat_z), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq_len(nrow(mat_z)), labels = y_labels, expand = c(0, 0)) +
    scale_fill_gradient2(
      low = "#4279A8",
      mid = "#FAF3D0",
      high = "#C65A4B",
      name = "Z-score",
      guide = guide_colourbar(raster = FALSE)
    ) +
    labs(x = "Myeloid subcluster", y = NULL) +
    theme(
      axis.text = element_text(size = 8),
      axis.text.x = element_text(size = 8, angle = 90, hjust = 1, vjust = 0.5),
      axis.text.y = element_text(size = 8),
      axis.title = element_text(size = 9),
      legend.text = element_text(size = 8),
      legend.title = element_text(size = 8),
      strip.text = element_text(size = 8),
      axis.ticks = element_blank(),
      axis.line = element_blank(),
      legend.position = "bottom",
      legend.key.width = unit(0.7, "cm")
    )

  heat_h <- if (db == "KEGG") 4.9 else 4.8
  heat_stem <- paste0("Fig6_", db, "_subcluster_heatmap")
  ggsave(file.path(out_dir, paste0(heat_stem, ".pdf")), p_heat, width = 5.71, height = heat_h, device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(heat_stem, ".png")), p_heat, width = 5.71, height = heat_h, dpi = 300, bg = "white")

  
  pat_scores <- read.csv(file.path(prefix_dir, paste0(db, "_patient_scores.csv")))
  pat_scores <- pat_scores[pat_scores$pathway %in% tests$pathway, ]
  stopifnot(all(table(pat_scores$pathway, pat_scores$condition) == 10L))

  stars <- ifelse(tests$pvalue < 0.001, "***", ifelse(tests$pvalue < 0.01, "**", "*"))
  tests$label <- sprintf("P = %.3g %s", tests$pvalue, stars)

  p_box <- ggplot(pat_scores, aes(condition, score, colour = condition)) +
    geom_boxplot(outlier.shape = NA, width = 0.5, fill = "white", linewidth = 0.4) +
    geom_jitter(width = 0.12, height = 0, alpha = 0.5, size = 0.7) +
    facet_wrap(~pathway, scales = "free_y", ncol = 3, labeller = label_wrap_gen(width = 20)) +
    geom_text(
      data = tests,
      aes(x = 1.5, y = Inf, label = label),
      inherit.aes = FALSE,
      vjust = 1.1,
      size = 2.8
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.35))) +
    scale_colour_manual(values = cond_cols) +
    labs(x = NULL, y = "Pathway activity") +
    theme(
      legend.position = "none",
      axis.text = element_text(size = 8),
      strip.text = element_text(size = 8)
    )

  box_h <- if (db == "KEGG") 6.6 else 6.4
  box_stem <- paste0("Fig6_", db, "_paired_boxplot")
  ggsave(file.path(out_dir, paste0(box_stem, ".pdf")), p_box, width = 5.71, height = box_h, device = cairo_pdf)
  ggsave(file.path(out_dir, paste0(box_stem, ".png")), p_box, width = 5.71, height = box_h, dpi = 300, bg = "white")
}

cat("PLOT_OK 07b ->", out_dir, "\n")
