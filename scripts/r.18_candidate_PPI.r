args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !args[1] %in% c("smoke", "full")) stop("smoke or full required")
out <- Sys.getenv("POINT18_OUTPUT_DIR")
if (!nzchar(out) || file.exists(out) || !dir.exists(dirname(out))) stop("new output directory required")
suppressPackageStartupMessages(library(data.table))
run <- "00_resources/bulk_inputs"
info <- file.path(run, "fig13_public/9606.protein.info.v12.0.txt.gz")
links <- file.path(run, "fig13_public/9606.protein.links.v12.0.txt.gz")
stopifnot(file.exists(info), file.exists(links))
genes <- fread("16_candidate_intersection/03.candidate_genes.csv")$symbol
stopifnot(length(genes) == 11L, !anyDuplicated(genes))
if (args[1] == "smoke") genes <- head(genes, 6L)
proteins <- fread(cmd = paste("gzip -dc", shQuote(info)), sep = "\t", showProgress = FALSE)
mapped <- proteins[preferred_name %in% genes, .(symbol = preferred_name, string_protein_id = get("#string_protein_id"))]
setorder(mapped, symbol, string_protein_id)
network <- fread(cmd = paste("gzip -dc", shQuote(links)), sep = " ", showProgress = FALSE)
network <- network[combined_score >= 150 & protein1 %in% mapped$string_protein_id & protein2 %in% mapped$string_protein_id]
network[, gene1 := mapped$symbol[match(protein1, mapped$string_protein_id)]]
network[, gene2 := mapped$symbol[match(protein2, mapped$string_protein_id)]]
network <- network[gene1 != gene2]
network[, gene_a := pmin(gene1, gene2)]
network[, gene_b := pmax(gene1, gene2)]
edges <- network[, .(combined_score = max(combined_score) / 1000), by = .(gene_a, gene_b)]
setorder(edges, gene_a, gene_b)
nodes <- data.table(symbol = genes)
nodes[, mapped_proteins := 0L]
for (i in seq_len(nrow(nodes))) nodes$mapped_proteins[i] <- sum(mapped$symbol == nodes$symbol[i])
nodes[, degree := 0L]
for (i in seq_len(nrow(nodes))) nodes$degree[i] <- sum(edges$gene_a == nodes$symbol[i] | edges$gene_b == nodes$symbol[i])
nodes[, isolated := ifelse(degree == 0, "True", "False")]
stopifnot(dir.create(out))
fwrite(mapped, file.path(out, "mapping.csv"), eol = "\r\n")
fwrite(edges, file.path(out, "edges.csv"), eol = "\r\n")
fwrite(nodes, file.path(out, "nodes.csv"), eol = "\r\n")
cat("COMPLETE", nrow(mapped), "mapped", nrow(edges), "edges\n")
