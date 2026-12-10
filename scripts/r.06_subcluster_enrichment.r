ORIGINAL_DIR <- normalizePath(".")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !args[1] %in% c("smoke","full")) stop("smoke or full required")
mode <- args[1]
output <- Sys.getenv("POINT06_OUTPUT_DIR", unset = "")
if (!nzchar(output) || file.exists(output) || !dir.exists(dirname(output))) stop("output must be a new directory")
if (!dir.create(output, recursive = FALSE, showWarnings = FALSE)) stop("cannot create output")
setwd(ORIGINAL_DIR)


library(pheatmap)
out <- file.path(output, "SC")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
base <- "00_resources/sc_inputs/fig5_scores"
files <- file.path(out, c("01.Fig5.svg", "02.Fig5.html", "03.plotted_scores.csv"))
if (any(file.exists(files))) {
  stop("输出文件已存在，拒绝覆盖")
}
scores <- read.csv(file.path(base, "ssgsea_all_scores.csv"), check.names = FALSE)
top <- read.csv(file.path(base, "top15_pathways.csv"), check.names = FALSE)
cluster <- read.csv(file.path(base, "cluster_cell_counts.csv"), check.names = FALSE)
if (nrow(top) != 15 || anyDuplicated(top$pathway) || anyDuplicated(scores$pathway) ||
    !all(top$pathway %in% scores$pathway) || !identical(names(scores)[-1], as.character(cluster$cluster))) {
  stop("冻结通路或细胞簇不一致")
}
x <- as.matrix(scores[match(top$pathway, scores$pathway), -1])
rownames(x) <- top$pathway
if (!all(is.finite(x))) {
  stop("通路评分含非有限数值")
}


observed_range <- numeric(nrow(x))
for (i in seq_len(nrow(x))) {
  observed_range[i] <- max(x[i, ]) - min(x[i, ])
}
if (max(abs(observed_range - top$range)) >= 1e-10) {
  stop("通路极差与冻结结果不一致")
}
if (mode == "smoke") x <- x[seq_len(3L), , drop = FALSE]
svg(file.path(out, "01.Fig5.svg"), width = 16, height = 9)
pheatmap(x, cluster_rows = FALSE, cluster_cols = FALSE,
         color = colorRampPalette(c("#557da7", "#f4f3ef", "#c67960"))(100),
         border_color = NA, fontsize_row = 9, fontsize_col = 11, angle_col = 0)
dev.off()


svgtext <- readLines(file.path(out, "01.Fig5.svg"), warn = FALSE)
svgtext <- svgtext[seq(which(grepl("<svg", svgtext))[1], length(svgtext))]
note <- if (mode == "smoke") "小样本运行检查，不解释结果。" else "本地图谱的细胞簇平均表达经本地 ssGSEA 计算，显示跨簇分数极差最大的15条通路；色值为未作行缩放的原始分数。"
writeLines(c('<!doctype html><html><meta charset="UTF-8"><body>', svgtext,
             paste0('<p style="max-width:1000px;font-family:SimSun,serif">', note, '</p></body></html>')),
           file.path(out, "02.Fig5.html"))
write.csv(data.frame(pathway = rownames(x), x, check.names = FALSE),
          file.path(out, "03.plotted_scores.csv"), row.names = FALSE)
cat("PLOT_OK", nrow(x), ncol(x), "\n")
