
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2 || !args[1] %in% c("mapping", "plot") || !args[2] %in% c("smoke", "full")) stop("usage: mapping|plot smoke|full; set POINT15_OUTPUT_DIR to a new directory")
if (args[1] == "mapping") {
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
mode <- args[2]
out <- Sys.getenv("POINT15_OUTPUT_DIR", unset = "")
if (!nzchar(out) || file.exists(out) || !dir.exists(dirname(out))) stop("POINT15_OUTPUT_DIR must name a new output directory")
if (!dir.create(out, recursive = FALSE, showWarnings = FALSE)) stop("cannot create output directory")

manifest <- fread("00_resources/clinical/tcga_paired_manifest.csv")
design <- fread("00_resources/tcga_bulk/design.csv")
if (nrow(manifest) != 94L || uniqueN(manifest$patient) != 47L || anyDuplicated(manifest$sample) ||
    anyDuplicated(manifest$file_id)) stop("invalid paired manifest")
pairs <- table(manifest$patient, manifest$condition)
if (!all(c("Normal", "Tumor") %in% colnames(pairs)) || any(pairs[, c("Normal", "Tumor"), drop = FALSE] !=
    1L)) stop("invalid pairs")
if (nrow(design) != 94L || anyDuplicated(design$sample) || !setequal(design$sample, manifest$sample) ||
    !"conditionTumor" %in% names(design)) stop("design sample mismatch")
design <- merge(design[, .(sample, conditionTumor)], manifest[, .(sample, patient, condition)],
    by = "sample", all.x = TRUE)
if (any(design$conditionTumor != as.integer(design$condition == "Tumor"))) stop("design contrast mismatch")

fwrite(design, file.path(out, "tcga_paired_design_check.csv"))
tc <- fread("00_resources/tcga_bulk/tcga_deseq2_full_results.csv")
tmap <- fread("00_resources/tcga_bulk/mapping_one_to_one_agree.csv")
em <- fread("00_resources/tcga_bulk/emt_paired_full_results.csv")
emmap <- fread("00_resources/tcga_bulk/ensembl_symbol_one_to_one.csv")
sc <- fread("00_resources/sc_inputs/myeloid_pseudobulk_results.csv")
required <- c("log2FoldChange", "pvalue", "padj", "primary_BH_FC1", "selection_version")
for (obj in list(tc, em, sc)) {
    if (!all(required %in% names(obj)))
        stop("missing differential result fields")
    for (field in c("pvalue", "padj")) if (any(!is.na(obj[[field]]) & (!is.finite(obj[[field]]) |
        obj[[field]] < 0 | obj[[field]] > 1)))
        stop("invalid p value")
    if (any(!is.na(obj$log2FoldChange) & !is.finite(obj$log2FoldChange)))
        stop("invalid fold change")
    primary <- !is.na(obj$padj) & !is.na(obj$log2FoldChange) & obj$padj < 0.05 & abs(obj$log2FoldChange) >
        1
    if (anyNA(obj$primary_BH_FC1) || any(obj$primary_BH_FC1 != primary))
        stop("selection fields disagree with thresholds")
}
for (obj_name in c("tc", "em", "sc")) {
    obj <- get(obj_name)
    old_fields <- grep("authorized_unadjustedP_FC05", names(obj), value = TRUE)
    if (length(old_fields)) obj[, (old_fields) := NULL]
    assign(obj_name, obj)
}
if (nrow(tc) != 41768L || nrow(em) != 18883L || nrow(sc) != 11701L) stop("unexpected result row count")
if (sum(em$primary_BH_FC1) != 4279L) stop("paired EMT strict count mismatch")
if (anyDuplicated(tc$gene_id) || anyDuplicated(tc$ensembl_unversioned) || anyDuplicated(tmap$gene_id) ||
    anyDuplicated(tmap$ensembl_unversioned) || anyDuplicated(tmap$gencode_symbol) || anyDuplicated(tmap$entrez) ||
    any(tmap$gencode_symbol != tmap$ncbi_symbol)) stop("invalid TCGA one-to-one mapping")
em[, ensembl := sub("\\.[0-9]+$", "", ensembl)]
if (anyDuplicated(em$ensembl) || anyDuplicated(emmap$ensembl) || anyDuplicated(emmap$symbol) ||
    anyDuplicated(sc$gene)) stop("duplicated EMT/sc identifiers")
if (anyNA(tmap$gencode_symbol) || anyNA(emmap$symbol)) stop("missing mapped symbols")
fwrite(tc[!gene_id %in% tmap$gene_id], file.path(out, "tcga_unmapped_or_not_conservative.csv"))
tc <- merge(tc, tmap[, .(gene_id, symbol = gencode_symbol, tcga_entrez = entrez)], by = "gene_id",
    all.x = TRUE, sort = FALSE)
tc <- tc[!is.na(symbol) & nzchar(symbol)]
em <- merge(em, emmap[, .(ensembl, symbol, emt_entrez = entrez)], by = "ensembl", all.x = TRUE,
    sort = FALSE)
fwrite(em[is.na(symbol) | !nzchar(symbol)], file.path(out, "emt_unmapped_or_not_conservative.csv"))
em <- em[!is.na(symbol) & nzchar(symbol)]
setnames(sc, "gene", "symbol")
setnames(tc, setdiff(names(tc), "symbol"), paste0("tcga_", setdiff(names(tc), "symbol")))
setnames(em, setdiff(names(em), "symbol"), paste0("emt_paired_", setdiff(names(em), "symbol")))
setnames(sc, setdiff(names(sc), "symbol"), paste0("sc_", setdiff(names(sc), "symbol")))
joint <- merge(tc, sc, by = "symbol", all = TRUE, sort = FALSE)
joint <- merge(joint, em, by = "symbol", all = TRUE, sort = FALSE)
if (anyDuplicated(joint$symbol)) stop("many-to-many join")
joint[, tcga_sc_same_direction := !is.na(tcga_log2FoldChange) & !is.na(sc_log2FoldChange) &
    tcga_log2FoldChange != 0 & sign(tcga_log2FoldChange) == sign(sc_log2FoldChange)]
joint[, three_same_direction := tcga_sc_same_direction & !is.na(emt_paired_log2FoldChange) &
    sign(tcga_log2FoldChange) == sign(emt_paired_log2FoldChange)]
joint[, strict_tcga_sc := tcga_sc_same_direction & !is.na(tcga_primary_BH_FC1) & tcga_primary_BH_FC1 &
    !is.na(sc_primary_BH_FC1) & sc_primary_BH_FC1]
joint[, strict_three := strict_tcga_sc & three_same_direction & !is.na(emt_paired_primary_BH_FC1) &
    emt_paired_primary_BH_FC1]
for (field in c("strict_tcga_sc", "strict_three")) set(joint,
    which(is.na(joint[[field]])), field, FALSE)
joint[, tcga_sc_exclusion := fcase(is.na(tcga_gene_id), "missing_tcga_conservative", is.na(sc_log2FoldChange),
    "missing_sc_or_effect", is.na(tcga_log2FoldChange), "missing_tcga_effect", !tcga_sc_same_direction,
    "direction_conflict_or_zero", default = "same_direction")]
joint[, three_exclusion := fcase(tcga_sc_exclusion != "same_direction", tcga_sc_exclusion,
    is.na(emt_paired_ensembl), "missing_emt_conservative", is.na(emt_paired_log2FoldChange),
    "missing_emt_effect", !three_same_direction, "direction_conflict_or_zero", default = "same_direction")]

tc_text <- fread("00_resources/tcga_bulk/tcga_deseq2_full_results.csv", select = c("gene_id",
    "pvalue", "padj"), colClasses = "character")
em_text <- fread("00_resources/tcga_bulk/emt_paired_full_results.csv", select = c("ensembl",
    "pvalue", "padj"), colClasses = "character")
em_text[, ensembl := sub("\\.[0-9]+$", "", ensembl)]
sc_text <- fread("00_resources/sc_inputs/myeloid_pseudobulk_results.csv", select = c("gene",
    "pvalue", "padj"), colClasses = "character")
for (field in c("pvalue", "padj")) {
    set(joint, j = paste0("tcga_", field), value = tc_text[[field]][match(joint$tcga_gene_id,
        tc_text$gene_id)])
    set(joint, j = paste0("emt_paired_", field), value = em_text[[field]][match(joint$emt_paired_ensembl,
        em_text$ensembl)])
    set(joint, j = paste0("sc_", field), value = sc_text[[field]][match(joint$symbol, sc_text$gene)])
}
drop_columns <- grep("authorized_unadjustedP_FC05", names(joint), value = TRUE)
if (length(drop_columns)) joint[, (drop_columns) := NULL]
fwrite(joint, file.path(out, "mapped_all_with_exclusion.csv"))
fwrite(joint[strict_tcga_sc == TRUE], file.path(out, "strict_tcga_sc.csv"))
fwrite(joint[strict_three == TRUE], file.path(out, "strict_tcga_emt_sc.csv"))
fwrite(joint[, .N, by = .(tcga_sc_exclusion, three_exclusion)], file.path(out, "exclusion_counts.csv"))

back <- fread(file.path(out, "mapped_all_with_exclusion.csv"), colClasses = "character", na.strings = c("",
    "NA"))
if (!identical(back$symbol, joint$symbol)) stop("export row order mismatch")
for (field in c("tcga_pvalue", "tcga_padj", "emt_paired_pvalue", "emt_paired_padj", "sc_pvalue",
    "sc_padj")) {
    if (!identical(back[[field]], joint[[field]]))
        stop(paste("source decimal text changed", field))
}
previous <- "00_resources/tcga_bulk/previous_strict"
for (name in c("strict_tcga_sc.csv", "strict_tcga_emt_sc.csv")) {
    prior <- fread(file.path(previous, name), select = "symbol")
    current <- fread(file.path(out, name), select = "symbol")
    if (anyDuplicated(prior$symbol) || anyDuplicated(current$symbol) || !setequal(prior$symbol,
        current$symbol))
        stop(paste("candidate set changed", name))
}
fwrite(joint[symbol %in% c("CA7", "CDH3", "CEMIP", "CLDN1", "KRT80"), .(symbol, emt_paired_pvalue,
    emt_paired_padj)], file.path(out, "extreme_source_values.csv"))
writeLines("All six exported P/BH text columns match source strings across all joined rows; two strict candidate sets unchanged.",
    file.path(out, "decimal_and_candidate_verification.txt"))
cat("COMPLETE", mode, "tcga_rows", nrow(tc), "emt_rows", nrow(em), "sc_rows", nrow(sc), "tcga_sc_strict",
    sum(joint$strict_tcga_sc), "three_strict", sum(joint$strict_three), "\n")

} else {
out <- Sys.getenv("POINT15_OUTPUT_DIR", unset = "")
if (!nzchar(out) || file.exists(out) || !dir.exists(dirname(out))) stop("POINT15_OUTPUT_DIR must name a new output directory")
if (!dir.create(out, recursive = FALSE, showWarnings = FALSE)) stop("cannot create output directory")
mapping_input <- Sys.getenv("POINT15_MAPPING_INPUT", unset = "00_resources/tcga_bulk/mapped_all_with_exclusion.csv")
bulk <- read.csv(mapping_input, check.names = FALSE, stringsAsFactors = FALSE)
if (anyDuplicated(bulk$symbol)) {
  stop("冻结映射表存在重复基因符号")
}
sets <- list()


for (direction in c("Up", "Down")) {
  if (direction == "Up") {
    t <- !is.na(bulk$tcga_padj) & bulk$tcga_padj < .05 & !is.na(bulk$tcga_log2FoldChange) & bulk$tcga_log2FoldChange > 1
    e <- !is.na(bulk$emt_paired_padj) & bulk$emt_paired_padj < .05 & !is.na(bulk$emt_paired_log2FoldChange) & bulk$emt_paired_log2FoldChange > 1
  } else {
    t <- !is.na(bulk$tcga_padj) & bulk$tcga_padj < .05 & !is.na(bulk$tcga_log2FoldChange) & bulk$tcga_log2FoldChange < -1
    e <- !is.na(bulk$emt_paired_padj) & bulk$emt_paired_padj < .05 & !is.na(bulk$emt_paired_log2FoldChange) & bulk$emt_paired_log2FoldChange < -1
  }
  t[is.na(t)] <- FALSE
  e[is.na(e)] <- FALSE
  tcga <- bulk$symbol[t]
  emt <- bulk$symbol[e]
  same <- intersect(tcga, emt)
  sets[[direction]] <- same
  counts <- data.frame(region = c("TCGA only", "Same direction", "E-MTAB only"),
                       count = c(length(setdiff(tcga, emt)), length(same), length(setdiff(emt, tcga))))
  csv_prefix <- if (direction == "Up") "03." else "06."
  svg_prefix <- if (direction == "Up") "01." else "04."
  html_prefix <- if (direction == "Up") "02." else "05."
  filename <- paste0("Fig11e_", direction)
  write.csv(counts, file.path(out, paste0(csv_prefix, filename, "_counts.csv")), row.names = FALSE)

  
  svg(file.path(out, paste0(svg_prefix, filename, ".svg")), width = 7, height = 5)
  par(mar = c(1, 1, 1, 1))
  plot(NA, xlim = c(0, 10), ylim = c(0, 7), axes = FALSE, xlab = "", ylab = "", asp = 1)
  symbols(c(4, 6), c(3.5, 3.5), circles = c(2.2, 2.2), inches = FALSE, add = TRUE,
          bg = adjustcolor(c("#7295bd", "#d99878"), alpha.f = .4), fg = c("#55779f", "#b67758"))
  text(c(2.9, 5, 7.1), 3.5, counts$count, cex = 1.25)
  text(c(3.2, 6.8), 6.2, c("TCGA", "E-MTAB-12862"), cex = 1.05)
  dev.off()

  
  text <- readLines(file.path(out, paste0(svg_prefix, filename, ".svg")), warn = FALSE)
  text <- text[seq(which(grepl("<svg", text))[1], length(text))]
  direction_note <- if (direction == "Up") "上调" else "下调"
  note <- paste0("图示两队列", direction_note, "基因的重叠。基因范围来自项目冻结的保守符号映射表。两队列均以校正 P<0.05 且绝对 log2FC>1 筛选；两方向分别取交集，再合并。")
  writeLines(c('<!doctype html><html lang="zh"><meta charset="utf-8"><body><figure>',
               text, paste0("<figcaption>", note, "</figcaption></figure></body></html>")),
             file.path(out, paste0(html_prefix, filename, ".html")))
}
if (length(union(sets$Up, sets$Down)) != 3233) {
  stop("同向差异基因总数与冻结结果不一致")
}
cat("PLOT_OK 同向基因数", length(union(sets$Up, sets$Down)), "\n")

}
