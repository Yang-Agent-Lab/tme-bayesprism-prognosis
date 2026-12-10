


.libPaths(c("/data/nas2/software/miniconda3/envs/R4.3.3_rev41_restore_20260617_174941/lib/R/library", .libPaths()))
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("用法: Rscript --vanilla r.47b_virtual_knockout_plot.r NEW_OUTPUT_DIR")
}
out_dir <- args[[1]]
if (file.exists(out_dir) || dir.exists(out_dir)) {
  stop("输出目录已存在，拒绝覆盖")
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

root_dir <- getwd()
a <- read.csv(file.path(root_dir, "47_virtual_knockout/01.differential_regulation_all.csv"), stringsAsFactors = FALSE)
sel <- read.csv(file.path(root_dir, "47_virtual_knockout/02.differential_regulation_selected.csv"), stringsAsFactors = FALSE)
stopifnot(
  nrow(a) == 11232L,
  nrow(sel) == 6L,
  !anyDuplicated(a$gene),
  all(is.finite(a$Z)),
  all(is.finite(a$p.adj)),
  all(a$p.adj >= 0),
  sum(a$p.adj == 0) == 3L
)

a$selected <- a$gene %in% sel$gene
stopifnot(setequal(a$gene[abs(a$Z) > 2 & a$p.adj < 0.05], sel$gene))
a$logp <- -log10(pmax(a$p.adj, 1e-9))
a$label <- ifelse(a$selected, a$gene, "")

g <- ggplot(a, aes(x = Z, y = logp)) +
  geom_point(aes(colour = selected), size = 0.9, alpha = 0.8) +
  scale_colour_manual(values = c("FALSE" = "#9da3a8", "TRUE" = "#ae6caa"), guide = "none") +
  geom_vline(xintercept = c(-2, 2), linetype = "dashed", colour = "#6368c4", linewidth = 0.35) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "#c86464", linewidth = 0.35) +
  geom_text_repel(
    data = a[a$selected, ],
    aes(label = label),
    seed = 2026,
    family = "sans",
    size = 3.2,
    max.overlaps = Inf,
    box.padding = 0.4
  ) +
  labs(x = "Z-score", y = "-log10(adjusted P) [capped at 9]") +
  scale_y_continuous(limits = c(-0.35, 10), expand = expansion(mult = c(0, 0.04))) +
  theme_classic(base_size = 9, base_family = "sans") +
  theme(
    axis.text = element_text(size = 8),
    plot.margin = margin(15, 25, 15, 15)
  )

pdf(file.path(out_dir, "Fig33_scatter.pdf"), width = 5.71, height = 4, useDingbats = FALSE)
print(g)
dev.off()

png(file.path(out_dir, "Fig33_scatter.png"), width = 5.71, height = 4, units = "in", res = 300)
print(g)
dev.off()

cat("POINT47B_PLOT_OK\n")
