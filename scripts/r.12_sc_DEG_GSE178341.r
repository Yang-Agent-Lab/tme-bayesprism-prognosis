ORIGINAL_DIR <- normalizePath(".")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !args[1] %in% c("smoke","full")) stop("smoke or full required")
mode <- args[1]
output <- Sys.getenv("POINT12_OUTPUT_DIR", unset = "")
if (!nzchar(output) || file.exists(output) || !dir.exists(dirname(output))) stop("output must be a new directory")
if (!dir.create(output, recursive = FALSE, showWarnings = FALSE)) stop("cannot create output")
setwd(ORIGINAL_DIR)


library(DESeq2)
library(ggplot2)
library(ggrepel)
library(pheatmap)
out <- file.path(output, "SC")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
base <- "00_resources/sc_inputs/gse178341"
files <- file.path(out, c("01.fig10b.svg", "02.fig10b.html", "03.volcano_counts.csv",
                          "04.fig10c.svg", "05.fig10c.html", "06.heatmap_genes.csv"))
if (any(file.exists(files))) {
  stop("输出文件已存在，拒绝覆盖")
}
a <- read.csv(file.path(base, "results_with_mapping.csv"), stringsAsFactors = FALSE)
s <- read.csv(file.path(base, "compatible_strict.csv"), stringsAsFactors = FALSE)
if (anyDuplicated(s$gene_id) || !all(s$gene_id %in% a$gene_id)) {
  stop("冻结差异基因名单存在重复或不属于结果表")
}


selected <- a[!is.na(a$mapped_unique_agree) & a$mapped_unique_agree & !is.na(a$padj) & !is.na(a$log2FoldChange), ]
selected$category <- "NS"
selected$category[selected$gene_id %in% s$gene_id & selected$log2FoldChange > 0] <- "Up"
selected$category[selected$gene_id %in% s$gene_id & selected$log2FoldChange < 0] <- "Down"
if (!setequal(selected$gene_id[selected$category != "NS"], s$gene_id)) {
  stop("火山图标记与冻结差异名单不一致")
}
up <- selected[selected$category == "Up", ]
down <- selected[selected$category == "Down", ]
up <- up[order(-up$log2FoldChange, up$padj, up$gene_id), ]
down <- down[order(down$log2FoldChange, down$padj, down$gene_id), ]
if (nrow(up) < 10 || nrow(down) < 10) {
  stop("上下调基因数量不足以按冻结规则标记")
}
labels <- rbind(head(up, 10), head(down, 10))


fit_path <- "00_resources/sc_inputs/gse178341/deseq2_fit.rds"
fit <- readRDS(fit_path)
metadata <- as.data.frame(colData(fit))
if (nrow(metadata) != 62 || length(unique(metadata$patient)) != 31 ||
    !all(table(metadata$patient, metadata$condition) == 1)) {
  stop("冻结拟合对象不满足 31 对患者的配对要求")
}
heat_genes <- rbind(head(up, 5), head(down, 5))
normalized <- counts(fit, normalized = TRUE)
if (!all(heat_genes$gene_id %in% rownames(normalized))) {
  stop("热图基因缺少标准化计数")
}
mat <- log2(normalized[heat_genes$gene_id, , drop = FALSE] + 1)
rownames(mat) <- heat_genes$mapped_gene
if (ncol(mat) != nrow(metadata) || !all(is.finite(mat)) || !all(apply(mat, 1, sd) > 0)) {
  stop("热图样本、计数或基因方差不符合要求")
}
if (mode == "smoke") {
  keep <- head(unique(as.character(metadata$patient)), 3L)
  chosen <- as.character(metadata$patient) %in% keep
  mat <- mat[, chosen, drop = FALSE]
  metadata <- metadata[chosen, , drop = FALSE]
}
ann <- data.frame(Group = as.character(metadata$condition), row.names = colnames(mat))
selected$neglog10 <- -log10(pmax(selected$padj, .Machine$double.xmin))
labels$neglog10 <- -log10(pmax(labels$padj, .Machine$double.xmin))


p <- ggplot(selected, aes(log2FoldChange, neglog10, color = category)) +
  annotate("label", x = -Inf, y = Inf, label = paste0("Down: ", nrow(down), "    Up: ", nrow(up)),
           hjust = -0.05, vjust = 1.1, size = 3.5, fill = "white", label.size = 0) +
  geom_point(size = .45, alpha = .6) +
  scale_color_manual(values = c(Down = "#527DA6", NS = "#B6B6B6", Up = "#C66A55")) +
  geom_text_repel(data = labels, aes(label = mapped_gene), size = 2.7, max.overlaps = Inf,
                  seed = 1, show.legend = FALSE) +
  labs(x = "log2 fold change", y = "−log10 adjusted P", color = NULL) +
  theme_classic(base_size = 12) +
  theme(legend.position = "top")
svg(file.path(out, "01.fig10b.svg"), width = 9, height = 7)
print(p)
dev.off()


text <- readLines(file.path(out, "01.fig10b.svg"), warn = FALSE)
text <- text[seq(which(grepl("<svg", text))[1], length(text))]
writeLines(c('<!doctype html><html><meta charset="UTF-8"><body>', text, '</body></html>'),
           file.path(out, "02.fig10b.html"))
write.csv(data.frame(category = c("Up", "Down", "NS"),
                     count = c(nrow(up), nrow(down), sum(selected$category == "NS"))),
          file.path(out, "03.volcano_counts.csv"), row.names = FALSE)

svg(file.path(out, "04.fig10c.svg"), width = 12, height = 6)
pheatmap(mat, scale = "row", color = colorRampPalette(c("#507DA8", "white", "#C76A56"))(100),
         annotation_col = ann, show_colnames = FALSE, cluster_cols = TRUE, fontsize_row = 10, border_color = NA)
dev.off()
text <- readLines(file.path(out, "04.fig10c.svg"), warn = FALSE)
text <- text[seq(which(grepl("<svg", text))[1], length(text))]
writeLines(c('<!doctype html><html><meta charset="UTF-8"><body>', text, '</body></html>'),
           file.path(out, "05.fig10c.html"))
write.csv(heat_genes[, c("gene_id", "mapped_gene", "log2FoldChange", "padj")],
          file.path(out, "06.heatmap_genes.csv"), row.names = FALSE)
cat("PLOT_OK", ncol(mat), "samples", nrow(s), "frozen genes\n")
