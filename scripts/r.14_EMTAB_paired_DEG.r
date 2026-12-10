
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 0) stop("Usage: Rscript r.14_EMTAB_paired_DEG.r")
suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
options(mc.cores = 1L)
out <- Sys.getenv("POINT14_OUTPUT_DIR", unset = "")
if (!nzchar(out) || file.exists(out) || !dir.exists(dirname(out))) stop("POINT14_OUTPUT_DIR must name a new directory")
if (!dir.create(out, recursive = FALSE, showWarnings = FALSE)) stop("cannot create output directory")
cat("STAGE metadata\n")
flush.console()

meta <- fread("raw/E-MTAB-12862/E-MTAB-12862.sdrf.txt", nThread = 1, data.table = FALSE, check.names = FALSE)
meta <- data.frame(sample = meta[["Source Name"]], patient = meta[["Characteristics[individual]"]],
    site = meta[["Characteristics[sampling site]"]], stringsAsFactors = FALSE)
if (anyDuplicated(meta$sample) || any(!meta$site %in% c("neoplasm", "normal tissue"))) stop("invalid sample metadata")
meta$condition <- ifelse(meta$site == "neoplasm", "Tumor", "Normal")
pairs <- names(which(table(meta$patient, meta$condition)[, "Normal"] > 0 & table(meta$patient,
    meta$condition)[, "Tumor"] > 0))
if (length(pairs) < 3) stop("insufficient matched patients")
con <- gzfile("raw/E-MTAB-12862/CRC.SW.mRNA.count.txt.gz", "rt")
header <- strsplit(readLines(con, n = 1), "\t", fixed = TRUE)[[1]]
close(con)
if (anyDuplicated(header[-1]) || !all(meta$sample %in% header[-1])) stop("sample ID mismatch")
sel <- match(meta$sample, header)
d <- fread(cmd = "gzip -cd raw/E-MTAB-12862/CRC.SW.mRNA.count.txt.gz", select = c(1L, sel),
    data.table = FALSE, nThread = 1, check.names = FALSE)
ids <- as.character(d[[1]])
if (anyDuplicated(ids) || anyNA(ids)) stop("duplicated or invalid Ensembl genes")
mat <- as.matrix(d[, -1, drop = FALSE])
rm(d)
rownames(mat) <- ids
colnames(mat) <- meta$sample
if (anyNA(mat) || any(mat < 0) || any(mat != floor(mat))) stop("counts are not nonnegative integers")

write.csv(meta, file.path(out, "sample_metadata.csv"), row.names = FALSE)
write.csv(data.frame(ensembl = ids, total_counts = rowSums(mat), included = rowSums(mat) >=
    10), file.path(out, "gene_filter.csv"), row.names = FALSE)
for (branch in "paired") {
    use <- if (branch == "paired")
        meta$patient %in% pairs else rep(TRUE, nrow(meta))
    m <- meta[use, , drop = FALSE]
    y <- mat[, use, drop = FALSE]
    y <- y[rowSums(y) >= 10, , drop = FALSE]
    m$patient <- factor(m$patient)
    m$condition <- factor(m$condition, levels = c("Normal", "Tumor"))
    rownames(m) <- m$sample
    design_formula <- if (branch == "paired")
        ~patient + condition else ~condition
    design <- model.matrix(design_formula, data = m)
    if (qr(design)$rank != ncol(design) || nrow(design) <= ncol(design))
        stop("invalid design")
    write.csv(m, file.path(out, paste0(branch, "_metadata.csv")), row.names = FALSE)
    cat("STAGE deseq", branch, "samples", ncol(y), "genes", nrow(y), "\n")
    flush.console()
    dds <- DESeqDataSetFromMatrix(countData = y, colData = m, design = design_formula)
    dds <- DESeq(dds, sfType = "poscounts", parallel = FALSE, quiet = TRUE)
    r <- results(dds, contrast = c("condition", "Tumor", "Normal"))
    tab <- data.frame(ensembl = rownames(r), baseMean = r$baseMean, log2FoldChange = r$log2FoldChange,
        lfcSE = r$lfcSE, stat = r$stat, pvalue = r$pvalue, padj = r$padj)
    tab$primary_BH_FC1 <- !is.na(tab$padj) & tab$padj < 0.05 & abs(tab$log2FoldChange) > 1
    tab$selection_version <- "primary_BH_FC1"
    write.csv(tab, file.path(out, paste0(branch, "_full_results.csv")), row.names = FALSE)
    saveRDS(dds, file.path(out, paste0(branch, "_fit.rds")))
    cat("BRANCH_DONE", branch, "samples", ncol(y), "primary", sum(tab$primary_BH_FC1), "\n")
    flush.console()
}
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
cat("COMPLETE full", "samples", ncol(mat), "background_genes", length(ids), "paired_patients",
    length(unique(meta$patient[meta$patient %in% pairs])), "\n")
flush.console()
