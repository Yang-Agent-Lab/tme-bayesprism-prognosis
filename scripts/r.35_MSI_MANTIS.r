root <- '.'
args <- commandArgs(trailingOnly=TRUE)
out <- if (length(args)>0) args[1] else Sys.getenv('OUTPUT_DIR', file.path(root,'35_MSI_MANTIS'))
dir.create(out, recursive=TRUE, showWarnings=FALSE)
patient <- read.csv(Sys.getenv('INPUT_35_MSI_MANTIS_PATIENT_MANTIS_CSV', file.path(root,'35_MSI_MANTIS/patient_mantis.csv')), check.names=FALSE)
scores <- read.csv(Sys.getenv('INPUT_21_RISK_MODEL_TCGA_BULK_01_TCGA_RSF_PATIENT_SCORES_CSV', file.path(root,'21_risk_model_TCGA/Bulk/01.TCGA_rsf_patient_scores.csv')), check.names=FALSE)
stopifnot(!anyDuplicated(patient$patient_id), !anyDuplicated(scores$patient_id))
idx <- match(patient$patient_id, scores$patient_id)
stopifnot(!anyNA(idx), nrow(patient)==520, sum(scores$risk_group[idx]=='High')==173, sum(scores$risk_group[idx]=='Low')==347)
patient$risk_group <- scores$risk_group[idx]
write.csv(patient, file.path(out, 'patient_mantis.csv'), row.names=FALSE)
result <- expand.grid(risk_group=c('High','Low'), category=c('MANTIS <= 0.4','MANTIS > 0.4','0.4 < MANTIS <= 0.6'), stringsAsFactors=FALSE)
result$n <- 0L
result$group_total <- 0L
for (i in seq_len(nrow(result))) {
  x <- patient$mantis[patient$risk_group==result$risk_group[i]]
  result$group_total[i] <- length(x)
  if (i <= 2) result$n[i] <- sum(x <= 0.4, na.rm=TRUE)
  if (i >= 3 && i <= 4) result$n[i] <- sum(x > 0.4, na.rm=TRUE)
  if (i >= 5) result$n[i] <- sum(x > 0.4 & x <= 0.6, na.rm=TRUE)
}
stopifnot(!anyNA(patient$mantis))
result$percent <- 100 * result$n / result$group_total
write.csv(result, file.path(out, 'msi_risk_crosstab.csv'), row.names=FALSE)
files <- c('mantis_gene_tests.csv','cohort_flow.csv','patient_expression.csv')
input_dir <- Sys.getenv('INPUT_MANTIS_DIR', file.path(root, '35_MSI_MANTIS'))
stopifnot(all(file.exists(file.path(input_dir, files))))
if (normalizePath(input_dir) != normalizePath(out)) stopifnot(all(file.copy(file.path(input_dir, files), out, overwrite=FALSE)))
print(result)
