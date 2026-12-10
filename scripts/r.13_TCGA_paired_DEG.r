
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1 || !args[1] %in% c("smoke", "full")) stop("Usage: Rscript r.13_TCGA_paired_DEG.r smoke|full")
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(DESeq2))
setDTthreads(1)
options(mc.cores = 1L)
mode <- args[1]
out <- Sys.getenv("POINT13_OUTPUT_DIR", unset = "")
if (!nzchar(out) || file.exists(out) || !dir.exists(dirname(out))) stop("POINT13_OUTPUT_DIR must name a new directory")
if (!dir.create(out, recursive = FALSE, showWarnings = FALSE)) stop("cannot create output directory")
cat("STAGE manifest\n")
flush.console()
meta <- fread("00_resources/clinical/tcga_paired_manifest.csv",
    nThread = 1, data.table = FALSE, check.names = FALSE)
if (anyDuplicated(meta$file_id) || anyDuplicated(meta$sample) || any(meta$tumor_os_status !=
    "eligible_pending_expression_and_review") || any(meta$tumor_site_pending != FALSE)) stop("invalid clinical v2 eligibility or duplicate file/sample")
tabs <- table(meta$patient, meta$condition)
if (!all(c("Normal", "Tumor") %in% colnames(tabs)) || any(tabs[, c("Normal", "Tumor"), drop = FALSE] !=
    1) || nrow(tabs) != 47) stop("intended 47 pairs invalid")
patients <- sort(rownames(tabs))
if (mode == "smoke") {
    ready <- meta[meta$verified_existing == TRUE, , drop = FALSE]
    rt <- table(ready$patient, ready$condition)
    patients <- sort(rownames(rt)[rt[, "Normal"] == 1 & rt[, "Tumor"] == 1])
    if (length(patients) < 3)
        stop("fewer than 3 verified pairs")
    patients <- head(patients, 3)
}
meta <- meta[meta$patient %in% patients, , drop = FALSE]
meta <- meta[order(meta$patient, meta$condition), , drop = FALSE]
files <- file.path("raw", "TCGA_COAD_READ", paste0(meta$file_id, ".tsv"))
if (any(!file.exists(files))) stop("paired files missing")
sizes <- file.info(files)$size
hash <- unname(tools::md5sum(files))
if (any(sizes != as.numeric(meta$expected_size)) || any(hash != meta$expected_md5)) stop("file size or MD5 mismatch")
write.csv(data.frame(meta, actual_size = sizes, actual_md5 = hash), file.path(out, "input_file_checks.csv"),
    row.names = FALSE)
cat("STAGE counts input_files", length(files), "\n")
flush.console()
mat <- NULL
annotation <- NULL
for (i in seq_along(files)) {
    x <- fread(files[i], skip = 1, select = c("gene_id", "gene_name", "gene_type", "unstranded"),
        nThread = 1, data.table = FALSE, check.names = FALSE)
    x <- x[grepl("^ENSG[0-9]+(\\.[0-9]+)?$", x$gene_id), , drop = FALSE]
    if (anyDuplicated(x$gene_id) || anyNA(x$unstranded) || any(x$unstranded < 0) || any(x$unstranded !=
        floor(x$unstranded)))
        stop("invalid gene IDs or counts")
    current <- x[, c("gene_id", "gene_name", "gene_type")]
    if (is.null(annotation)) {
        annotation <- current
        mat <- matrix(0, nrow = nrow(x), ncol = length(files))
    } else if (!identical(annotation, current))
        stop("GENCODE gene annotation differs between input files")
    mat[, i] <- x$unstranded
}
rownames(mat) <- annotation$gene_id
colnames(mat) <- meta$sample
annotation$ensembl_unversioned <- sub("\\.[0-9]+$", "", annotation$gene_id)
if (anyDuplicated(annotation$ensembl_unversioned)) stop("version-stripped Ensembl collision")
symbol_n <- table(annotation$gene_name)
annotation$symbol_ambiguous <- is.na(annotation$gene_name) | !nzchar(annotation$gene_name) |
    symbol_n[annotation$gene_name] > 1
write.csv(annotation, file.path(out, "gene_annotation_full.csv"), row.names = FALSE)
write.csv(annotation[annotation$symbol_ambiguous, , drop = FALSE], file.path(out, "gene_symbol_ambiguous.csv"),
    row.names = FALSE)
keep <- rowSums(mat) >= 10
write.csv(data.frame(gene_id = rownames(mat), total_counts = rowSums(mat), included = keep),
    file.path(out, "gene_filter.csv"), row.names = FALSE)
mat <- mat[keep, , drop = FALSE]
meta$patient <- factor(meta$patient)
meta$condition <- factor(meta$condition, levels = c("Normal", "Tumor"))
rownames(meta) <- meta$sample
design <- model.matrix(~patient + condition, data = meta)
if (qr(design)$rank != ncol(design) || nrow(design) <= ncol(design)) stop("paired design rank invalid")
write.csv(data.frame(sample = rownames(meta), design, check.names = FALSE), file.path(out,
    "design.csv"), row.names = FALSE)
cat("STAGE DESeq2 patients", length(patients), "samples", ncol(mat), "full_genes", nrow(annotation),
    "filtered_genes", nrow(mat), "\n")
flush.console()
dds <- DESeqDataSetFromMatrix(countData = mat, colData = meta, design = ~patient + condition)
dds <- DESeq(dds, sfType = "poscounts", parallel = FALSE, quiet = TRUE)
r <- results(dds, contrast = c("condition", "Tumor", "Normal"))
tab <- data.frame(gene_id = rownames(r), baseMean = r$baseMean, log2FoldChange = r$log2FoldChange,
    lfcSE = r$lfcSE, stat = r$stat, pvalue = r$pvalue, padj = r$padj)
tab <- merge(tab, annotation, by = "gene_id", all.x = TRUE, sort = FALSE)
tab$primary_BH_FC1 <- !is.na(tab$padj) & tab$padj < 0.05 & abs(tab$log2FoldChange) > 1
tab$selection_version <- "primary_BH_FC1"
write.csv(tab, file.path(out, "deseq2_full_results.csv"), row.names = FALSE)
saveRDS(dds, file.path(out, "deseq2_fit.rds"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
cat("COMPLETE", mode, "patients", length(patients), "files", length(files), "full_genes", nrow(annotation),
    "filtered_genes", nrow(mat), "\n")
