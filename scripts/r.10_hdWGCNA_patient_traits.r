
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !args[1] %in% c("smoke", "full")) stop("usage: smoke|full; set HDWGCNA_OUTPUT_DIR to a new directory")
input <- file.path("00_resources", "sc_inputs", "hdwgcna", args[1], "hdwgcna_object.rds")
out <- Sys.getenv("HDWGCNA_OUTPUT_DIR", unset = "")
if (!nzchar(out) || file.exists(out) || !dir.exists(dirname(out))) stop("HDWGCNA_OUTPUT_DIR must name a new directory")
library(Seurat)
library(hdWGCNA)
library(data.table)
setDTthreads(1)
options(mc.cores = 1L)


if (!file.exists(input)) {
  stop("缺少原始输入对象")
}
if (!dir.create(out, recursive = FALSE, showWarnings = FALSE)) stop("cannot create output directory")
output_files <- file.path(out, c("capture_subcluster_means.csv", "patient_subcluster_means.csv",
                                "module_auc_patient_correlations.csv", "module_membership_with_kME.csv"))
if (any(file.exists(output_files))) {
  stop("输出文件已存在，拒绝覆盖")
}


s <- readRDS(input)
me <- as.data.frame(GetMEs(s, harmonized = TRUE, wgcna_name = "myeloid"))
if (anyDuplicated(rownames(me)) || !setequal(rownames(me), colnames(s))) {
  stop("模块特征值与细胞条形码不匹配")
}
me <- me[colnames(s), , drop = FALSE]
me$barcode <- rownames(me)
meta <- data.table(barcode = colnames(s), cohort = s$cohort, patient = s$patient,
                   patient_status = s$patient_status, sample = s$sample,
                   condition = s$condition, subcluster = as.character(s$seurat_clusters),
                   auc = s$thioctic_auc)
z <- merge(as.data.table(me), meta, by = "barcode", sort = FALSE)
cols <- setdiff(colnames(me), "barcode")
if (!length(cols)) {
  stop("没有模块特征值")
}
long <- melt(z, id.vars = c("barcode", "cohort", "patient", "patient_status", "sample", "condition", "subcluster", "auc"),
             measure.vars = cols, variable.name = "module", value.name = "eigengene")
capture <- long[, .(n_cells = .N, eigengene = mean(eigengene), auc = mean(auc)),
                by = .(cohort, patient, patient_status, sample, condition, subcluster, module)]
fwrite(capture, file.path(out, "capture_subcluster_means.csv"))

patient_sub <- capture[, .(eigengene = mean(eigengene), auc = mean(auc), n_captures = .N),
                       by = .(cohort, patient, patient_status, subcluster, module)]
fwrite(patient_sub, file.path(out, "patient_subcluster_means.csv"))


results <- data.table(cohort = character(), subcluster = character(), module = character(),
                      n_patients = integer(), rho = numeric(), p_value = numeric())
groups <- unique(patient_sub[, .(cohort, subcluster, module)])
for (i in seq_len(nrow(groups))) {
  co <- groups$cohort[i]
  sub <- groups$subcluster[i]
  mod <- groups$module[i]
  
  v <- patient_sub[cohort == co & subcluster == sub & module == mod &
                     patient_status %in% c("author_annotation", "geo_and_author_match")]
  rho <- NA_real_
  pval <- NA_real_
  if (nrow(v) >= 4 && length(unique(v$eigengene)) > 1 && length(unique(v$auc)) > 1) {
    test <- cor.test(v$eigengene, v$auc, method = "spearman", exact = FALSE)
    rho <- unname(test$estimate)
    pval <- test$p.value
  }
  results <- rbind(results, data.table(cohort = co, subcluster = sub, module = mod,
                                      n_patients = nrow(v), rho = rho, p_value = pval))
}
results[, p_BH := p.adjust(p_value, method = "BH"), by = .(cohort, subcluster)]

results[, passes_original := !is.na(rho) & !is.na(p_BH) & abs(rho) > 0.3 & p_BH < 0.05]
results[, statistical_unit := "confirmed patient; repeated captures averaged"]
fwrite(results, file.path(out, "module_auc_patient_correlations.csv"))


modules <- as.data.table(GetModules(s, wgcna_name = "myeloid"))
if (!"module" %in% names(modules)) {
  stop("缺少基因模块归属")
}
modules[, own_kME := NA_real_]
for (i in seq_len(nrow(modules))) {
  
  nm <- paste0("kME_", as.character(modules$module[i]))
  if (nm %in% names(modules)) {
    modules$own_kME[i] <- as.numeric(modules[[nm]][i])
  }
}
if (all(is.na(modules$own_kME))) {
  stop("模块 kME 字段不符合要求")
}
modules[, passes_kME := !is.na(own_kME) & own_kME > 0.2]
fwrite(modules, file.path(out, "module_membership_with_kME.csv"))
cat("COMPLETE cells", ncol(s), "module_rows", nrow(modules), "association_rows", nrow(results), "\n")
