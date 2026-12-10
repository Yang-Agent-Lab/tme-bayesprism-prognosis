
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || !args[1] %in% c("doublet", "figure_data", "harmony_diagnostics") || !args[2] %in% c("smoke", "full")) stop("Usage: doublet|figure_data|harmony_diagnostics smoke|full")
if (args[1] == "doublet") {
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(SingleCellExperiment))
suppressPackageStartupMessages(library(scDblFinder))
suppressPackageStartupMessages(library(BiocParallel))
set.seed(20261117)
setDTthreads(1)
options(mc.cores = 1L)
future::plan(future::sequential)
register(SerialParam())
mode <- args[2]
out <- Sys.getenv("POINT01_OUTPUT_DIR", unset = "")
if (!nzchar(out) || file.exists(out) || !dir.exists(dirname(out))) stop("POINT01_OUTPUT_DIR must name a new directory")
if (!dir.create(out, recursive = FALSE, showWarnings = FALSE)) stop("cannot create output directory")
cat("VERSION scDblFinder", as.character(packageVersion("scDblFinder")), "\n")
flush.console()
if (mode == "smoke") {
    a <- fread("raw/GSE132257/GSE132257_cell_annotation.txt.gz", data.table = FALSE, nThread = 1)
    con <- gzfile("raw/GSE132257/GSE132257_raw_UMI_count_matrix.txt.gz", "rt")
    h <- strsplit(readLines(con, n = 1), "\t", fixed = TRUE)[[1]][-1]
    close(con)
    a$matrix_barcode <- gsub("-", ".", a$Index, fixed = TRUE)
    if (anyDuplicated(h) || anyDuplicated(a$matrix_barcode) || !setequal(h, a$matrix_barcode))
        stop("barcode mapping mismatch")
    a <- a[match(h, a$matrix_barcode), , drop = FALSE]
    target <- names(sort(table(a$Sample), decreasing = TRUE))[1]
    keep <- head(which(a$Sample == target), 400)
    d <- fread(cmd = "gzip -cd raw/GSE132257/GSE132257_raw_UMI_count_matrix.txt.gz", select = c(1L,
        keep + 1L), data.table = FALSE, nThread = 1, check.names = FALSE, showProgress = FALSE)
    g <- d[[1]]
    if (anyDuplicated(g) || anyDuplicated(gsub("_", "-", g, fixed = TRUE)))
        stop("gene ID collision")
    m <- as.matrix(d[, -1, drop = FALSE])
    rm(d)
    if (anyNA(m) || any(m < 0) || any(m != floor(m)))
        stop("invalid counts")
    rownames(m) <- g
    colnames(m) <- paste0("GSE132257:", h[keep])
    s <- CreateSeuratObject(as(m, "dgCMatrix"), min.cells = 0, min.features = 0)
    cohort <- rep("GSE132257", length(keep))
    sample <- a$Sample[keep]
    original <- a$Index[keep]
} else {
    s <- readRDS("00_resources/working_cell_v1/joint_object.rds")
    s <- subset(s, cells = colnames(s)[s$cohort %in% c("GSE166555", "GSE132257")])
    cohort <- s$cohort
    sample <- s$sample
    original <- s$original_barcode
}
key <- paste(cohort, sample, sep = ":")
groups <- sort(unique(key))
counts <- GetAssayData(s, assay = "RNA", layer = "counts")
barcodes <- colnames(s)
manifest <- data.frame(index = seq_along(groups), capture = groups, n_cells = as.integer(table(factor(key,
    levels = groups))), stringsAsFactors = FALSE)
write.csv(manifest, file.path(out, "capture_manifest.csv"), row.names = FALSE)
for (i in seq_along(groups)) {
    ix <- which(key == groups[i])
    cat("STAGE doublet_capture", i, "of", length(groups), "capture", groups[i], "cells", length(ix),
        "\n")
    flush.console()
    if (length(ix) < 100) {
        write.csv(data.frame(barcode = barcodes[ix], original_barcode = original[ix], capture = groups[i],
            score = NA_real_, class = "not_evaluable_lt100"), file.path(out, sprintf("capture_%03d.csv",
            i)), row.names = FALSE)
        next
    }
    sce <- SingleCellExperiment(assays = list(counts = counts[, ix, drop = FALSE]))
    expected_dbr <- 0.008 * length(ix)/1000
    sce <- scDblFinder(sce, dbr = expected_dbr, BPPARAM = SerialParam(), verbose = TRUE)
    cd <- as.data.frame(colData(sce))
    if (!all(c("scDblFinder.score", "scDblFinder.class") %in% names(cd)))
        stop("missing scDblFinder outputs")
    write.csv(data.frame(barcode = barcodes[ix], original_barcode = original[ix], capture = groups[i],
        score = cd$scDblFinder.score, class = as.character(cd$scDblFinder.class)), file.path(out,
        sprintf("capture_%03d.csv", i)), row.names = FALSE)
    saveRDS(metadata(sce), file.path(out, sprintf("capture_%03d_metadata.rds", i)))
    threshold <- metadata(sce)$scDblFinder.threshold
    if (is.null(threshold) || length(threshold) != 1)
        threshold <- NA_real_
    write.csv(data.frame(capture = groups[i], n_cells = length(ix), n_doublet = sum(as.character(cd$scDblFinder.class) ==
        "doublet"), n_singlet = sum(as.character(cd$scDblFinder.class) == "singlet"), score_threshold = as.numeric(threshold),
        dbr_per_1000 = 0.008, expected_dbr = expected_dbr, rate_basis = "post_QC_retained_cells_not_original_capture"),
        file.path(out, sprintf("capture_%03d_summary.csv", i)), row.names = FALSE)
}
cat("COMPLETE", mode, "captures", length(groups), "\n")
flush.console()

} else if (args[1] == "figure_data") {
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(ggplot2))
mode <- args[2]
input <- Sys.getenv("POINT01_FIGURE_INPUT", unset = "00_resources/sc_inputs")
out <- Sys.getenv("POINT01_OUTPUT_DIR", unset = "")
if (!nzchar(out) || file.exists(out) || !dir.exists(dirname(out))) stop("POINT01_OUTPUT_DIR must name a new directory")
if (!dir.create(out, recursive = FALSE, showWarnings = FALSE)) stop("cannot create output directory")
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
base <- "00_resources/sc_inputs"
scores <- Sys.getenv("POINT01_SCORE_INPUT", unset = "00_resources/sc_inputs/patient_scores")
s <- readRDS("00_resources/working_cell_v1/joint_object.rds")
q <- fread(file.path(base, "joint_qc.csv"), nThread = 1)
q200 <- fread("00_resources/sc_inputs/GSE200997_cell_qc.csv", nThread = 1)
q200 <- q200[, .(barcode, cohort = "GSE200997", sample, condition, nCount = nCount_RNA, nFeature = nFeature_RNA,
    percent_mt)]
q200[, barcode := paste0("GSE200997_", barcode)]
q200_original_count <- nrow(q200)
q200_joint <- q[cohort == "GSE200997", barcode]
if (anyDuplicated(q200$barcode) || anyDuplicated(q200_joint) || !all(q200_joint %in% q200$barcode)) stop("GSE200997 QC barcode mapping mismatch")
if (mode == "smoke") q200 <- q200[barcode %in% q$barcode]
q <- rbindlist(list(q[cohort != "GSE200997"], q200), fill = TRUE)
decisions <- fread(file.path(input, "doublet_decisions.csv"), nThread = 1)
q$after_doublet <- q$barcode %in% decisions$barcode[!decisions$removed]
patient_prop <- fread(file.path(scores, "patient_proportions.csv"), nThread = 1)
patient_auc <- fread(file.path(scores, "patient_auc.csv"), nThread = 1)
label_table <- fread(file.path(input, "cell_revised_labels.csv"), nThread = 1)
cell_scores <- fread(file.path(scores, "cell_scores_human_v1.csv"), nThread = 1)
if (anyDuplicated(label_table$barcode) || anyDuplicated(cell_scores$barcode) || !setequal(colnames(s),
    label_table$barcode) || !setequal(colnames(s), cell_scores$barcode)) stop("object, label and score barcode sets differ")
if (any(s$celltype_candidate != label_table$revised_label[match(colnames(s), label_table$barcode)]) ||
    any(s$celltype_candidate != cell_scores$celltype[match(colnames(s), cell_scores$barcode)])) stop("object, label and score cell types differ")
prop_check <- patient_prop[, .(sum_proportion = sum(proportion)), by = .(cohort, patient, patient_status,
    condition)]
if (any(!is.finite(prop_check$sum_proportion)) || any(abs(prop_check$sum_proportion - 1) >
    1e-08)) stop("patient-condition proportions do not sum to one")
dec200 <- decisions[cohort == "GSE200997"]
if (anyDuplicated(dec200$barcode) || !setequal(dec200$barcode, q200_joint) || any(dec200$removed)) stop("GSE200997 decisions differ from post-QC cells")
retained200 <- sum(q$cohort == "GSE200997" & q$after_doublet)
removed200 <- sum(q$cohort == "GSE200997" & !q$after_doublet)
if (retained200 + removed200 != nrow(q200)) stop("GSE200997 counts not conserved")

write.csv(data.frame(mode = mode, q200_original = q200_original_count, q200_plotted = nrow(q200),
    q200_retained = retained200, q200_removed = removed200, patient_condition_groups = nrow(prop_check),
    barcode_label_match = TRUE), file.path(out, "data_integrity_checks.csv"), row.names = FALSE)
vf <- VariableFeaturePlot(s)$data
vf$gene <- rownames(vf)
write.csv(vf,file.path(out,"variable_feature_data_all_genes.csv"),row.names=FALSE)
write.csv(data.frame(total_genes=nrow(vf),zero_mean_genes=sum(vf$mean<=0),plotted_genes=sum(vf$mean>0),cells=ncol(s),zero_count_cells=sum(s$nCount_RNA==0)),file.path(out,"variable_feature_plot_coverage.csv"),row.names=FALSE)
pc <- data.frame(PC=seq_along(s[["pca"]]@stdev),variance=s[["pca"]]@stdev^2)
pc$variance_pct <- 100*pc$variance/sum(pc$variance)
pc$cumulative_pct <- cumsum(pc$variance_pct)
write.csv(pc,file.path(out,"pca_variance.csv"),row.names=FALSE)
cat("COMPLETE",mode,"cells",ncol(s),"genes",nrow(vf),"PC",nrow(pc),"\n")
} else {
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(RANN))
setDTthreads(1)
options(mc.cores = 1L)
future::plan(future::sequential)
set.seed(20261117)
mode <- args[2]
input <- Sys.getenv("HARMONY_INPUT_OVERRIDE", "00_resources/sc_inputs")
out <- Sys.getenv("POINT01_OUTPUT_DIR", unset = "")
if (!nzchar(out) || file.exists(out) || !dir.exists(dirname(out))) stop("POINT01_OUTPUT_DIR must name a new directory")
if (!dir.create(out, recursive = FALSE, showWarnings = FALSE)) stop("cannot create output directory")
cat("STAGE input\n")
flush.console()

x <- readRDS("00_resources/working_cell_v1/joint_object.rds")
pca <- Embeddings(x, "pca")[, 1:20, drop = FALSE]
harm <- Embeddings(x, "harmony")[, 1:20, drop = FALSE]
meta <- data.table(barcode = colnames(x), cohort = x$cohort, patient = x$patient, patient_status = x$patient_status,
    condition = x$condition, celltype = x$celltype_candidate)
results <- list()
q <- 0L
for (ct in sort(unique(meta$celltype))) {
    if (ct == "unknown")
        next
    idx <- which(meta$celltype == ct)
    if (length(idx) > 5000)
        idx <- sample(idx, 5000)
    if (length(idx) < 30)
        next
    cohort <- meta$cohort[idx]
    condition <- meta$condition[idx]
    if (length(unique(cohort)) < 2)
        next
    k <- min(21, length(idx))
    before_all <- RANN::nn2(pca[idx, , drop = FALSE], k = k, eps = 0.1)$nn.idx
    after_all <- RANN::nn2(harm[idx, , drop = FALSE], k = k, eps = 0.1)$nn.idx
    before <- matrix(NA_integer_, nrow = length(idx), ncol = k - 1L)
    after <- before
    for (j in seq_along(idx)) {
        before[j, ] <- head(before_all[j, before_all[j, ] != j], k - 1L)
        after[j, ] <- head(after_all[j, after_all[j, ] != j], k - 1L)
    }
    n <- length(idx)
    condition_evaluable <- length(unique(condition)) > 1
    b_cohort <- matrix(cohort[as.vector(before)] == rep(cohort, ncol(before)), nrow = n)
    a_cohort <- matrix(cohort[as.vector(after)] == rep(cohort, ncol(after)), nrow = n)
    b_cond <- matrix(condition[as.vector(before)] == rep(condition, ncol(before)), nrow = n)
    a_cond <- matrix(condition[as.vector(after)] == rep(condition, ncol(after)), nrow = n)
    if (!condition_evaluable) {
        b_cond[, ] <- NA
        a_cond[, ] <- NA
    }
    q <- q + 1L
    results[[q]] <- data.table(barcode = meta$barcode[idx], cohort = cohort, patient = meta$patient[idx],
        patient_status = meta$patient_status[idx], condition = condition, celltype = ct, k = k -
            1L, same_cohort_pca = rowMeans(b_cohort), same_cohort_harmony = rowMeans(a_cohort),
        same_condition_pca = rowMeans(b_cond), same_condition_harmony = rowMeans(a_cond))
}
if (!length(results)) stop("no eligible cell type with >=30 cells and >=2 cohorts")
z <- rbindlist(results)

fwrite(z, file.path(out, "cell_neighbour_metrics.csv"))
patient <- z[, .(n_sampled_cells = .N, same_cohort_pca = mean(same_cohort_pca), same_cohort_harmony = mean(same_cohort_harmony),
    same_condition_pca = mean(same_condition_pca), same_condition_harmony = mean(same_condition_harmony)),
    by = .(cohort, patient, patient_status, condition, celltype)]
fwrite(patient, file.path(out, "patient_neighbour_metrics.csv"))
per_patient <- patient[, .(same_cohort_pca = mean(same_cohort_pca), same_cohort_harmony = mean(same_cohort_harmony),
    same_condition_pca = mean(same_condition_pca), same_condition_harmony = mean(same_condition_harmony)),
    by = .(cohort, patient, patient_status, celltype)]
verified_patient <- per_patient[patient_status %in% c("author_annotation", "geo_and_author_match")]
if (!nrow(verified_patient)) {
    fwrite(data.table(celltype = character(), n_patients = integer(), interpretation = character()),
        file.path(out, "patient_equal_weight_mixing.csv"))
    cat("COMPLETE", mode, "confirmed_patient_summary_not_evaluable\n")
    quit(save = "no", status = 0L)
}
summary <- verified_patient[, .(n_patients = .N, same_cohort_pca = mean(same_cohort_pca), same_cohort_harmony = mean(same_cohort_harmony),
    same_condition_pca = mean(same_condition_pca), same_condition_harmony = mean(same_condition_harmony)),
    by = .(celltype)]
summary[, change_same_cohort := same_cohort_harmony - same_cohort_pca]
summary[, change_same_condition := same_condition_harmony - same_condition_pca]
summary[, interpretation := "confirmed patients only; descriptive; cohort imbalance, provisional labels and sampling can affect values"]
fwrite(summary, file.path(out, "patient_equal_weight_mixing.csv"))
cat("COMPLETE", mode, "cells", nrow(z), "types", length(unique(z$celltype)), "\n")
flush.console()

}
