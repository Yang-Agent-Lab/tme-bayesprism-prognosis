


.libPaths(c("/data/nas2/software/miniconda3/envs/R4.3.3_rev41_restore_20260617_174941/lib/R/library", .libPaths()))
suppressPackageStartupMessages({
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("用法: Rscript --vanilla r.48b_knockout_enrichment_plot.r NEW_OUTPUT_DIR")
}
out_dir <- args[[1]]
if (file.exists(out_dir) || dir.exists(out_dir)) {
  stop("输出目录已存在，拒绝覆盖")
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

root_dir <- getwd()
res <- read.csv(file.path(root_dir, "48_knockout_enrichment/MF_BH_lt_0.05.csv"), check.names = FALSE, stringsAsFactors = FALSE)
map <- read.csv(file.path(root_dir, "48_knockout_enrichment/05_go_term_gene.csv"), check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(nrow(res) == 4L, all(res$p.adjust < 0.05), !anyDuplicated(res$ID))

res <- res[order(res$p.adjust), ]
stopifnot(identical(res$ID, c("GO:0035325", "GO:0005504", "GO:0036041", "GO:0008017")))

genes <- strsplit(res$core_enrichment, "/", fixed = TRUE)
edges <- data.frame(
  term = rep(res$ID, lengths(genes)),
  gene = unlist(genes, use.names = FALSE),
  stringsAsFactors = FALSE
)
stopifnot(
  !anyDuplicated(edges),
  all(paste(edges$term, edges$gene) %in% paste(map$GOALL, map$SYMBOL))
)

term <- data.frame(
  term = res$ID,
  label = c(
    "Toll-like receptor\nbinding",
    "fatty acid\nbinding",
    "long-chain fatty acid\nbinding",
    "microtubule\nbinding"
  ),
  x = c(-2.2, 2.2, -2.2, 2.2),
  y = c(1.5, 1.5, -1.5, -1.5),
  colour = c("#c65a58", "#df9350", "#9d74b1", "#5e91b5"),
  stringsAsFactors = FALSE
)
term$label_y <- term$y + c(0.48, 0.48, -0.48, -0.48)

node <- data.frame(
  gene = c("S100A8", "S100A9", "APOC1"),
  x = c(-0.18, 0.18, 0),
  y = c(0.68, -0.68, 0),
  stringsAsFactors = FALSE
)
stopifnot(setequal(unique(edges$gene), node$gene))

edges <- merge(edges, term[, c("term", "x", "y", "colour")], by = "term")
edges <- merge(edges, node, by = "gene", suffixes = c("_term", "_gene"))

g <- ggplot() +
  geom_segment(
    data = edges,
    aes(x = x_term, y = y_term, xend = x_gene, yend = y_gene, colour = colour),
    linewidth = 0.75,
    alpha = 0.65,
    show.legend = FALSE
  ) +
  scale_colour_identity() +
  geom_point(
    data = term,
    aes(x = x, y = y, fill = colour),
    shape = 21,
    size = 13,
    colour = "white",
    stroke = 0.8
  ) +
  scale_fill_identity() +
  geom_point(
    data = node,
    aes(x = x, y = y),
    shape = 21,
    fill = "#dde4e8",
    colour = "white",
    size = 9,
    stroke = 0.8
  ) +
  geom_text(
    data = term,
    aes(x = x, y = label_y, label = label),
    family = "sans",
    fontface = "plain",
    size = 3.2,
    vjust = 0.5,
    lineheight = 0.95
  ) +
  geom_text(
    data = node,
    aes(x = x, y = y, label = gene),
    family = "sans",
    size = 3.2,
    vjust = 1.9
  ) +
  coord_equal(xlim = c(-3.5, 3.5), ylim = c(-2.3, 2.3), clip = "off") +
  theme_void(base_family = "sans") +
  theme(plot.margin = margin(10, 25, 10, 25))

pdf(file.path(out_dir, "Fig34_network.pdf"), width = 5.71, height = 4.2, useDingbats = FALSE)
print(g)
dev.off()

png(file.path(out_dir, "Fig34_network.png"), width = 5.71, height = 4.2, units = "in", res = 300)
print(g)
dev.off()

cat("POINT48B_PLOT_OK\n")
