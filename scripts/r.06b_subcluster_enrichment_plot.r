


suppressPackageStartupMessages({
  library(ggplot2)
})


args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("用法: Rscript --vanilla r.06b_subcluster_enrichment_plot.r NEW_OUTPUT_DIR")
}
out_dir <- args[[1]]
if (file.exists(out_dir) || dir.exists(out_dir)) {
  stop("输出目录已存在，拒绝覆盖")
}
sc_out <- file.path(out_dir, "SC")
dir.create(sc_out, recursive = TRUE, showWarnings = FALSE)

root_dir <- getwd()
theme_set(
  theme_classic(base_size = 9) +
    theme(
      plot.title = element_text(hjust = 0.5),
      strip.background = element_blank(),
      strip.text = element_text(size = 8),
      legend.title = element_text(size = 8)
    )
)


score_df <- read.csv(file.path(root_dir, "06_subcluster_enrichment/SC/03.plotted_scores.csv"), check.names = FALSE)
mat <- as.matrix(score_df[, -1, drop = FALSE])
rownames(mat) <- gsub("_", " ", sub("^REACTOME_", "", score_df$pathway))
stopifnot(nrow(mat) == 15L, ncol(mat) == 10L)

mat_z <- t(scale(t(mat)))
mat_z[!is.finite(mat_z)] <- 0


heat_df <- as.data.frame(as.table(mat_z))
names(heat_df) <- c("pathway", "cluster", "value")
heat_df$pathway <- factor(heat_df$pathway, levels = rev(rownames(mat_z)))
heat_df$x <- as.numeric(heat_df$cluster)
heat_df$y <- as.numeric(heat_df$pathway)

y_raw <- rev(rownames(mat_z))
y_labels <- character(length(y_raw))
for (idx in seq_along(y_raw)) {
  y_labels[idx] <- paste(strwrap(y_raw[idx], width = 50), collapse = "\n")
}


p_fig5 <- ggplot(heat_df, aes(fill = value)) +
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

ggsave(file.path(sc_out, "Fig5.pdf"), p_fig5, width = 5.71, height = 5.0, device = cairo_pdf)
ggsave(file.path(sc_out, "Fig5.png"), p_fig5, width = 5.71, height = 5.0, dpi = 300, bg = "white")

cat("PLOT_OK 06b ->", sc_out, "\n")
