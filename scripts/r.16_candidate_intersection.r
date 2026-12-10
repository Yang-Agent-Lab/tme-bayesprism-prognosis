ORIGINAL_DIR <- normalizePath(".")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !args[1] %in% c("smoke","full")) stop("smoke or full required")
mode <- args[1]
output <- Sys.getenv("POINT16_OUTPUT_DIR", unset = "")
if (!nzchar(output) || file.exists(output) || !dir.exists(dirname(output))) stop("output must be a new directory")
if (!dir.create(output, recursive = FALSE, showWarnings = FALSE)) stop("cannot create output")
setwd(ORIGINAL_DIR)


library(VennDiagram)
library(grid)
out <- output
base <- "00_resources"
files <- file.path(out, c("01.Fig11_candidate_intersection.svg", "02.Fig11_candidate_intersection.html", "03.candidate_genes.csv"))
if (any(file.exists(files))) {
  stop("输出文件已存在，拒绝覆盖")
}
bulk <- read.csv(file.path(base, "tcga_bulk/mapped_all_with_exclusion.csv"), check.names = FALSE)
sc <- read.csv(file.path(base, "sc_inputs/gse178341/compatible_strict.csv"), check.names = FALSE)
module <- read.csv(file.path(base, "sc_inputs/hdwgcna/module_membership_with_kME.csv"), check.names = FALSE)
frozen <- read.csv("16_candidate_intersection/03.candidate_genes.csv")$symbol
if (anyDuplicated(bulk$symbol) || anyDuplicated(sc$mapped_gene)) {
  stop("冻结差异基因表存在重复基因符号")
}


keep <- !is.na(bulk$tcga_padj) & bulk$tcga_padj < .05 & abs(bulk$tcga_log2FoldChange) > 1 &
  !is.na(bulk$emt_paired_padj) & bulk$emt_paired_padj < .05 & abs(bulk$emt_paired_log2FoldChange) > 1 &
  bulk$tcga_log2FoldChange * bulk$emt_paired_log2FoldChange > 0
keep[is.na(keep)] <- FALSE
bulk_genes <- bulk$symbol[keep]
sc_genes <- sc$mapped_gene
module_genes <- unique(module$gene_name[module$module %in% c("red", "pink") &
                                           !is.na(module$own_kME) & module$own_kME > .2])
intersection <- Reduce(intersect, list(bulk_genes, sc_genes, module_genes))
if (length(bulk_genes) != 3233 || length(sc_genes) != 1186 || length(module_genes) != 217 ||
    length(intersection) != 11 || !setequal(intersection, frozen)) {
  stop("交集大小或基因名单与冻结结果不一致")
}


sets <- list("Bulk same direction" = bulk_genes, "Single-cell DEGs" = sc_genes, "Modules" = module_genes)
if (mode == "smoke") {
  for (i in seq_along(sets)) sets[[i]] <- unique(c(intersection, head(setdiff(sets[[i]], intersection), 50L)))
}
svg(file.path(out, "01.Fig11_candidate_intersection.svg"), width = 10, height = 8)
grid.newpage()
v <- venn.diagram(x = sets, filename = NULL, disable.logging = TRUE,
                  fill = c("#7199ba", "#d89178", "#91b89b"), alpha = .45, cex = 1.3,
                  cat.cex = 1.05, cat.pos = c(-20, 20, 180), cat.dist = c(.10, .10, .07), margin = .16)
grid.draw(v)
dev.off()


svgtext <- readLines(file.path(out, "01.Fig11_candidate_intersection.svg"), warn = FALSE)
svgtext <- svgtext[seq(which(grepl("<svg", svgtext))[1], length(svgtext))]
note <- if (mode == "smoke") "小样本运行检查，不解释结果。" else "两转录组同向差异先分别筛选并取交集，再与GSE178341单细胞差异及红、粉模块基因取交集。图中两个转录组作为一个已取交集的集合，中心11个基因与冻结名单一致。"
writeLines(c('<!doctype html><html lang="zh"><meta charset="utf-8"><body><figure>', svgtext,
             paste0("<figcaption>", note, "</figcaption></figure></body></html>")),
           file.path(out, "02.Fig11_candidate_intersection.html"))
write.csv(data.frame(symbol = sort(intersection)), file.path(out, "03.candidate_genes.csv"), row.names = FALSE)
cat("PLOT_OK", length(bulk_genes), length(sc_genes), length(module_genes), "intersection", length(intersection), "\n")
