
root <- normalizePath(".")
full_path <- file.path(root, "47_virtual_knockout/01.differential_regulation_all.csv")
bg_path <- file.path(root, "47_virtual_knockout/03.valid_gene_background.csv")
selected_path <- file.path(root, "47_virtual_knockout/02.differential_regulation_selected.csv")
gmt_path <- file.path(root, "00_resources/msigdb/c2.cp.v2026.1.Hs.symbols.gmt")
smoke <- identical(Sys.getenv("FIG34_SMOKE"), "1")
out_path <- Sys.getenv("POINT48_OUTPUT_DIR"); if (!nzchar(out_path) || !dir.exists(dirname(out_path))) stop("new output directory required")
stopifnot(!dir.exists(out_path))
stopifnot(file.exists(full_path), file.exists(bg_path), file.exists(selected_path), file.exists(gmt_path))
library(clusterProfiler)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(GO.db)
library(BiocParallel)
all <- read.csv(full_path, stringsAsFactors = FALSE, check.names = FALSE)
bg <- read.csv(bg_path, stringsAsFactors = FALSE)
selected <- read.csv(selected_path, stringsAsFactors = FALSE)
stopifnot(all(c("gene", "distance", "Z", "FC", "p.value", "p.adj") %in% names(all)))
stopifnot(nrow(all) == 11232L, !anyDuplicated(all$gene), !anyDuplicated(bg$gene))
stopifnot(setequal(all$gene, bg$gene), sum(all$gene == "GPX3") == 1L)
stopifnot(all(is.finite(all$distance)), all(all$distance >= 0))
expected <- all[abs(all$Z) > 2 & all$p.adj < 0.05, , drop = FALSE]
expected <- expected[order(-expected$distance, expected$gene, method = "radix"), , drop = FALSE]
expected <- head(expected, 20)
stopifnot(setequal(expected$gene, selected$gene))
downstream <- expected[expected$gene != "GPX3", , drop = FALSE]
stopifnot(nrow(downstream) == 5L)
ranks <- all[all$gene != "GPX3", , drop = FALSE]
ranks <- ranks[order(-ranks$distance, ranks$gene, method = "radix"), , drop = FALSE]

stopifnot(!anyDuplicated(ranks$distance))
gene_list <- ranks$distance
names(gene_list) <- ranks$gene
mapping <- AnnotationDbi::select(org.Hs.eg.db, keys = ranks$gene, keytype = "SYMBOL", columns = c("GOALL", "ONTOLOGYALL", "ENTREZID"))
go_map <- unique(mapping[!is.na(mapping$GOALL) & mapping$ONTOLOGYALL %in% c("BP", "MF", "CC"), c("GOALL", "SYMBOL", "ONTOLOGYALL")])
gmt <- clusterProfiler::read.gmt(gmt_path)

kegg <- gmt[grepl("^KEGG_", gmt$term) & !grepl("^KEGG_MEDICUS_", gmt$term), , drop = FALSE]
stopifnot(length(unique(kegg$term)) == 186L)
dir.create(out_path, recursive = TRUE, showWarnings = FALSE)
write.csv(downstream, file.path(out_path, "01_downstream_statistics.csv"), row.names = FALSE)
write.csv(ranks, file.path(out_path, "02_full_rank.csv"), row.names = FALSE)
write.csv(mapping, file.path(out_path, "03_go_symbol_mapping.csv"), row.names = FALSE)
write.csv(kegg, file.path(out_path, "04_kegg_term_gene.csv"), row.names = FALSE)
write.csv(go_map, file.path(out_path, "05_go_term_gene.csv"), row.names = FALSE)
coverage <- data.frame(category = c("BP", "MF", "CC", "KEGG"), mapped_rank_genes = c(length(intersect(ranks$gene, go_map$SYMBOL[go_map$ONTOLOGYALL == "BP"])), length(intersect(ranks$gene, go_map$SYMBOL[go_map$ONTOLOGYALL == "MF"])), length(intersect(ranks$gene, go_map$SYMBOL[go_map$ONTOLOGYALL == "CC"])), length(intersect(ranks$gene, kegg$gene))), rank_genes = nrow(ranks))
write.csv(coverage, file.path(out_path, "06_coverage.csv"), row.names = FALSE)
write.csv(data.frame(gene = downstream$gene, in_rank = downstream$gene %in% ranks$gene, GO_BP = downstream$gene %in% go_map$SYMBOL[go_map$ONTOLOGYALL == "BP"], GO_MF = downstream$gene %in% go_map$SYMBOL[go_map$ONTOLOGYALL == "MF"], GO_CC = downstream$gene %in% go_map$SYMBOL[go_map$ONTOLOGYALL == "CC"], KEGG = downstream$gene %in% kegg$gene), file.path(out_path, "07_downstream_coverage.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_path, "08_session.txt"))
write.csv(data.frame(path = c(full_path, bg_path, selected_path, gmt_path), md5 = unname(tools::md5sum(c(full_path, bg_path, selected_path, gmt_path)))), file.path(out_path, "09_input_hashes.csv"), row.names = FALSE)

for (category in c("BP", "MF", "CC", "KEGG")) {
  if (category == "KEGG") {
    term_gene <- unique(kegg[, c("term", "gene")])
    term_name <- data.frame(term = unique(term_gene$term), name = unique(term_gene$term))
  } else {
    sub <- go_map[go_map$ONTOLOGYALL == category, , drop = FALSE]
    term_gene <- unique(data.frame(term = sub$GOALL, gene = sub$SYMBOL))
    ids <- unique(term_gene$term)
    valid_ids <- intersect(ids, AnnotationDbi::keys(GO.db, keytype = "GOID"))
    missing_ids <- setdiff(ids, valid_ids)
    write.csv(data.frame(term = missing_ids), file.path(out_path, paste0(category, "_missing_go_names.csv")), row.names = FALSE)
    names_table <- AnnotationDbi::select(GO.db, keys = valid_ids, keytype = "GOID", columns = "TERM")
    term_name <- unique(data.frame(term = names_table$GOID, name = names_table$TERM))
    term_name <- rbind(term_name, data.frame(term = missing_ids, name = missing_ids))
  }
  matched <- term_gene[term_gene$gene %in% names(gene_list), , drop = FALSE]
  sizes <- table(matched$term)
  write.csv(data.frame(term = names(sizes), matched_genes = as.integer(sizes), eligible = as.integer(sizes) >= 10 & as.integer(sizes) <= 500), file.path(out_path, paste0(category, "_term_sizes.csv")), row.names = FALSE)
  if (smoke) {
    eligible_ids <- names(sizes)[as.integer(sizes) >= 10 & as.integer(sizes) <= 500]
    keep_ids <- head(sort(eligible_ids), 5L)
    term_gene <- term_gene[term_gene$term %in% keep_ids, , drop = FALSE]
    term_name <- term_name[term_name$term %in% keep_ids, , drop = FALSE]
  }
  set.seed(2026)
  result <- tryCatch(clusterProfiler::GSEA(geneList = gene_list, TERM2GENE = term_gene, TERM2NAME = term_name, pvalueCutoff = 1, pAdjustMethod = "BH", by = "fgsea", scoreType = "pos", BPPARAM = BiocParallel::SerialParam(), verbose = FALSE), error = identity)
  if (inherits(result, "error")) {
    writeLines(conditionMessage(result), file.path(out_path, paste0(category, "_error.txt")))
  } else if (is.null(result) || nrow(as.data.frame(result)) == 0) {
    writeLines("无可输出的通路；核对基因集大小与覆盖。", file.path(out_path, paste0(category, "_empty.txt")))
  } else {
    table_all <- as.data.frame(result)
    write.csv(table_all, file.path(out_path, paste0(category, "_all.csv")), row.names = FALSE)
    write.csv(table_all[!is.na(table_all$p.adjust) & table_all$p.adjust < 0.05, , drop = FALSE], file.path(out_path, paste0(category, "_BH_lt_0.05.csv")), row.names = FALSE)
  }
}
