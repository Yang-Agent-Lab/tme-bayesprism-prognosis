



args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || !args[1] %in% c("score", "plot") || !args[2] %in% c("smoke", "full")) {
  stop("Usage: Rscript r.03_differential_cells_paired_plot.r score|plot smoke|full")
}

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

setDTthreads(4)
options(mc.cores = 4L)
future::plan(future::sequential)

subcmd <- args[1]
mode <- args[2]
root_dir <- getwd()

out_dir <- Sys.getenv("POINT03_OUTPUT_DIR", file.path(root_dir, "03_differential_cells"))
interm_dir <- Sys.getenv("POINT03_INTERMEDIATE_DIR", "")
allow_existing_out <- tolower(Sys.getenv("ALLOW_EXISTING_OUTPUT", "false")) == "true"

if (!nzchar(out_dir)) {
  stop("POINT03_OUTPUT_DIR must not be empty")
}
if (file.exists(out_dir) && !allow_existing_out) {
  stop("POINT03_OUTPUT_DIR already exists: ", out_dir)
}
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
}
if (nzchar(interm_dir) && !dir.exists(interm_dir)) {
  dir.create(interm_dir, recursive = TRUE, showWarnings = FALSE)
}

rds_path <- Sys.getenv(
  "POINT03_INPUT_RDS",
  file.path(root_dir, "00_resources", "working_cell_v1", "joint_object.rds")
)
labels_dir <- Sys.getenv("POINT03_LABELS_DIR", file.path(root_dir, "02_cell_annotation"))
cell_labels_csv <- file.path(labels_dir, "03.cell_revised_labels.csv")
cluster_labels_csv <- file.path(labels_dir, "04.cluster_revised_labels.csv")

if (!file.exists(cell_labels_csv) || !file.exists(cluster_labels_csv)) {
  stop("Annotation label tables not found under: ", labels_dir)
}

cat("STAGE load_inputs\n")
flush.console()
label_table <- fread(cell_labels_csv, nThread = 4)
cluster_support <- fread(cluster_labels_csv, nThread = 4)

if (subcmd == "score") {
  if (!file.exists(rds_path)) {
    stop("Input Seurat RDS not found: ", rds_path)
  }
  s <- readRDS(rds_path)
  if (mode == "smoke") {
    keep_idx <- integer(0)
    grp_keys <- unique(paste(s$cohort, s$condition, sep = "__"))
    for (gk in grp_keys) {
      idx_g <- which(paste(s$cohort, s$condition, sep = "__") == gk)
      if (length(idx_g) > 200L) {
        idx_g <- idx_g[seq_len(200L)]
      }
      keep_idx <- c(keep_idx, idx_g)
    }
    s <- subset(s, cells = colnames(s)[keep_idx])
    label_table <- label_table[barcode %in% colnames(s)]
  }

  if (anyDuplicated(label_table$barcode) || !setequal(colnames(s), label_table$barcode)) {
    stop("Annotation barcode table does not match Seurat object")
  }
  matched_idx <- match(colnames(s), label_table$barcode)
  cell_types <- as.character(label_table$revised_label[matched_idx])
  score <- as.numeric(s$thioctic_auc)
  if (length(score) != ncol(s) || anyNA(score) || any(!is.finite(score))) {
    stop("Missing or invalid TARGs AUCell scores in Seurat object")
  }

  z <- data.frame(
    barcode = colnames(s),
    cohort = as.character(s$cohort),
    patient = as.character(s$patient),
    patient_status = as.character(s$patient_status),
    sample = as.character(s$sample),
    condition = as.character(s$condition),
    celltype = cell_types,
    auc_human_v1 = score,
    stringsAsFactors = FALSE
  )

  
  ct <- as.data.frame(
    table(z$cohort, z$patient, z$patient_status, z$sample, z$condition, z$celltype),
    stringsAsFactors = FALSE
  )
  names(ct) <- c("cohort", "patient", "patient_status", "sample", "condition", "celltype", "n_cells")
  ct <- ct[ct$n_cells > 0, , drop = FALSE]
  sample_index <- unique(z[, c("cohort", "patient", "patient_status", "sample", "condition")])
  grid <- merge(sample_index, data.frame(celltype = sort(unique(z$celltype)), stringsAsFactors = FALSE), by = NULL)
  ct <- merge(grid, ct, by = c("cohort", "patient", "patient_status", "sample", "condition", "celltype"), all.x = TRUE)
  ct$n_cells[is.na(ct$n_cells)] <- 0L
  tot <- aggregate(n_cells ~ cohort + patient + patient_status + sample + condition, data = ct, sum)
  names(tot)[6] <- "total_cells"
  ct <- merge(ct, tot, by = c("cohort", "patient", "patient_status", "sample", "condition"))
  ct$proportion <- ct$n_cells / ct$total_cells

  sample_auc <- aggregate(auc_human_v1 ~ cohort + patient + patient_status + sample + condition + celltype, data = z, mean)

  
  patient_prop <- aggregate(proportion ~ cohort + patient + patient_status + condition + celltype, data = ct, mean)
  patient_auc <- aggregate(auc_human_v1 ~ cohort + patient + patient_status + condition + celltype, data = sample_auc, mean)
  prop_check <- aggregate(proportion ~ cohort + patient + patient_status + condition, data = patient_prop, sum)
  if (any(!is.finite(prop_check$proportion)) || any(abs(prop_check$proportion - 1) > 1e-08)) {
    stop("Patient-condition cell proportions do not sum to 1")
  }

  
  supported_labels <- unique(cluster_support$revised_label[
    cluster_support$n_confirmed_patients >= 2L & cluster_support$revised_label != "unknown"
  ])

  verified_prop <- patient_prop[
    patient_prop$patient_status %in% c("author_annotation", "geo_and_author_match") &
      patient_prop$celltype %in% supported_labels,
    ,
    drop = FALSE
  ]
  norm_p <- verified_prop[verified_prop$condition == "Normal", c("cohort", "patient", "celltype", "proportion")]
  tum_p <- verified_prop[verified_prop$condition == "Tumor", c("cohort", "patient", "celltype", "proportion")]
  paired_p <- merge(norm_p, tum_p, by = c("cohort", "patient", "celltype"), suffixes = c("_normal", "_tumor"))
  paired_p <- paired_p[order(paired_p$cohort, paired_p$celltype, paired_p$patient), ]

  tests_p <- unique(paired_p[, c("cohort", "celltype")])
  tests_p <- tests_p[order(tests_p$cohort, tests_p$celltype), ]
  tests_p$n_pairs <- integer(nrow(tests_p))
  tests_p$p_value <- rep(NA_real_, nrow(tests_p))
  tests_p$effect_median <- rep(NA_real_, nrow(tests_p))
  for (i in seq_len(nrow(tests_p))) {
    v <- paired_p[paired_p$cohort == tests_p$cohort[i] & paired_p$celltype == tests_p$celltype[i], , drop = FALSE]
    tests_p$n_pairs[i] <- nrow(v)
    tests_p$effect_median[i] <- median(v$proportion_tumor - v$proportion_normal)
    if (nrow(v) >= 3L && any(v$proportion_tumor != v$proportion_normal)) {
      tests_p$p_value[i] <- wilcox.test(v$proportion_tumor, v$proportion_normal, paired = TRUE, exact = FALSE)$p.value
    }
  }
  tests_p$p_BH <- p.adjust(tests_p$p_value, method = "BH")
  tests_p$selection_version <- rep("human_only_v1_schemeA", nrow(tests_p))

  
  tests_used <- tests_p[tests_p$cohort == "GSE166555", c("cohort", "celltype", "n_pairs", "p_value", "effect_median", "p_BH", "selection_version")]
  tests_used <- tests_used[order(tests_used$p_BH, tests_used$p_value, tests_used$celltype), ]
  write.csv(tests_used, file.path(out_dir, "03.tests_used.csv"), row.names = FALSE)

  
  if (nzchar(interm_dir)) {
    verified_auc <- patient_auc[
      patient_auc$patient_status %in% c("author_annotation", "geo_and_author_match") &
        patient_auc$celltype %in% supported_labels,
      ,
      drop = FALSE
    ]
    norm_a <- verified_auc[verified_auc$condition == "Normal", c("cohort", "patient", "celltype", "auc_human_v1")]
    tum_a <- verified_auc[verified_auc$condition == "Tumor", c("cohort", "patient", "celltype", "auc_human_v1")]
    paired_a <- merge(norm_a, tum_a, by = c("cohort", "patient", "celltype"), suffixes = c("_normal", "_tumor"))
    paired_a <- paired_a[order(paired_a$cohort, paired_a$celltype, paired_a$patient), ]

    tests_a <- unique(paired_a[, c("cohort", "celltype")])
    tests_a <- tests_a[order(tests_a$cohort, tests_a$celltype), ]
    tests_a$n_pairs <- integer(nrow(tests_a))
    tests_a$p_value <- rep(NA_real_, nrow(tests_a))
    tests_a$effect_median <- rep(NA_real_, nrow(tests_a))
    for (i in seq_len(nrow(tests_a))) {
      v <- paired_a[paired_a$cohort == tests_a$cohort[i] & paired_a$celltype == tests_a$celltype[i], , drop = FALSE]
      tests_a$n_pairs[i] <- nrow(v)
      tests_a$effect_median[i] <- median(v$auc_human_v1_tumor - v$auc_human_v1_normal)
      if (nrow(v) >= 3L && any(v$auc_human_v1_tumor != v$auc_human_v1_normal)) {
        tests_a$p_value[i] <- wilcox.test(v$auc_human_v1_tumor, v$auc_human_v1_normal, paired = TRUE, exact = FALSE)$p.value
      }
    }
    tests_a$p_BH <- p.adjust(tests_a$p_value, method = "BH")
    tests_a$selection_version <- rep("human_only_v1_schemeA", nrow(tests_a))

    fwrite(as.data.table(z), file.path(interm_dir, "cell_scores_human_v1.csv"))
    write.csv(ct, file.path(interm_dir, "sample_proportions.csv"), row.names = FALSE)
    write.csv(sample_auc, file.path(interm_dir, "sample_auc.csv"), row.names = FALSE)
    write.csv(prop_check, file.path(interm_dir, "patient_condition_proportion_checks.csv"), row.names = FALSE)
    write.csv(patient_prop, file.path(interm_dir, "patient_proportions.csv"), row.names = FALSE)
    write.csv(patient_auc, file.path(interm_dir, "patient_auc.csv"), row.names = FALSE)
    write.csv(paired_p, file.path(interm_dir, "paired_patient_proportions.csv"), row.names = FALSE)
    write.csv(tests_p, file.path(interm_dir, "paired_proportion_tests.csv"), row.names = FALSE)
    write.csv(paired_a, file.path(interm_dir, "paired_patient_auc.csv"), row.names = FALSE)
    write.csv(tests_a, file.path(interm_dir, "paired_auc_tests.csv"), row.names = FALSE)
  }

  cat("COMPLETE 03 score", mode, "supported_types", length(supported_labels), "gse166555_sig", sum(tests_used$p_BH < 0.05), "\n")
  flush.console()
} else {
  
  if (mode == "smoke") {
    keep_idx <- integer(0)
    grp_keys <- unique(paste(label_table$cohort, label_table$condition, sep = "__"))
    for (gk in grp_keys) {
      idx_g <- which(paste(label_table$cohort, label_table$condition, sep = "__") == gk)
      if (length(idx_g) > 200L) {
        idx_g <- idx_g[seq_len(200L)]
      }
      keep_idx <- c(keep_idx, idx_g)
    }
    label_table <- label_table[keep_idx]
  }

  z <- data.frame(
    cohort = as.character(label_table$cohort),
    patient = as.character(label_table$patient),
    patient_status = as.character(label_table$patient_status),
    sample = as.character(label_table$sample),
    condition = as.character(label_table$condition),
    celltype = as.character(label_table$revised_label),
    stringsAsFactors = FALSE
  )

  ct <- as.data.frame(
    table(z$cohort, z$patient, z$patient_status, z$sample, z$condition, z$celltype),
    stringsAsFactors = FALSE
  )
  names(ct) <- c("cohort", "patient", "patient_status", "sample", "condition", "celltype", "n_cells")
  ct <- ct[ct$n_cells > 0, , drop = FALSE]
  sample_index <- unique(z[, c("cohort", "patient", "patient_status", "sample", "condition")])
  grid <- merge(sample_index, data.frame(celltype = sort(unique(z$celltype)), stringsAsFactors = FALSE), by = NULL)
  ct <- merge(grid, ct, by = c("cohort", "patient", "patient_status", "sample", "condition", "celltype"), all.x = TRUE)
  ct$n_cells[is.na(ct$n_cells)] <- 0L
  tot <- aggregate(n_cells ~ cohort + patient + patient_status + sample + condition, data = ct, sum)
  names(tot)[6] <- "total_cells"
  ct <- merge(ct, tot, by = c("cohort", "patient", "patient_status", "sample", "condition"))
  ct$proportion <- ct$n_cells / ct$total_cells

  patient_prop <- aggregate(proportion ~ cohort + patient + patient_status + condition + celltype, data = ct, mean)
  prop_check <- aggregate(proportion ~ cohort + patient + patient_status + condition, data = patient_prop, sum)
  if (any(!is.finite(prop_check$proportion)) || any(abs(prop_check$proportion - 1) > 1e-08)) {
    stop("Patient-condition cell proportions do not sum to 1")
  }

  supported_labels <- unique(cluster_support$revised_label[
    cluster_support$n_confirmed_patients >= 2L & cluster_support$revised_label != "unknown"
  ])

  verified_prop <- patient_prop[
    patient_prop$patient_status %in% c("author_annotation", "geo_and_author_match") &
      patient_prop$celltype %in% supported_labels,
    ,
    drop = FALSE
  ]
  norm_p <- verified_prop[verified_prop$condition == "Normal", c("cohort", "patient", "celltype", "proportion")]
  tum_p <- verified_prop[verified_prop$condition == "Tumor", c("cohort", "patient", "celltype", "proportion")]
  paired_p <- merge(norm_p, tum_p, by = c("cohort", "patient", "celltype"), suffixes = c("_normal", "_tumor"))
  paired_p <- paired_p[order(paired_p$cohort, paired_p$celltype, paired_p$patient), ]

  tests_p <- unique(paired_p[, c("cohort", "celltype")])
  tests_p <- tests_p[order(tests_p$cohort, tests_p$celltype), ]
  tests_p$n_pairs <- integer(nrow(tests_p))
  tests_p$p_value <- rep(NA_real_, nrow(tests_p))
  tests_p$effect_median <- rep(NA_real_, nrow(tests_p))
  for (i in seq_len(nrow(tests_p))) {
    v <- paired_p[paired_p$cohort == tests_p$cohort[i] & paired_p$celltype == tests_p$celltype[i], , drop = FALSE]
    tests_p$n_pairs[i] <- nrow(v)
    tests_p$effect_median[i] <- median(v$proportion_tumor - v$proportion_normal)
    if (nrow(v) >= 3L && any(v$proportion_tumor != v$proportion_normal)) {
      tests_p$p_value[i] <- wilcox.test(v$proportion_tumor, v$proportion_normal, paired = TRUE, exact = FALSE)$p.value
    }
  }
  tests_p$p_BH <- p.adjust(tests_p$p_value, method = "BH")
  tests_p$selection_version <- rep("human_only_v1_schemeA", nrow(tests_p))

  values_166 <- paired_p[paired_p$cohort == "GSE166555", , drop = FALSE]
  tests_166 <- tests_p[tests_p$cohort == "GSE166555", , drop = FALSE]
  if (mode == "full") {
    if (nrow(tests_166) != 11L || !all(tests_166$n_pairs == 10L) || anyDuplicated(tests_166$celltype) || !all(is.finite(tests_166$p_BH))) {
      stop("GSE166555 paired proportion tests failed validation")
    }
    for (i in seq_len(nrow(tests_166))) {
      ct_i <- tests_166$celltype[i]
      sub_v <- values_166[values_166$celltype == ct_i, , drop = FALSE]
      if (nrow(sub_v) != 10L || abs(median(sub_v$proportion_tumor - sub_v$proportion_normal) - tests_166$effect_median[i]) >= 1e-10) {
        stop("Paired median difference mismatch for ", ct_i)
      }
    }
  }

  tests_out <- tests_166[order(tests_166$p_BH, tests_166$p_value, tests_166$celltype), c("cohort", "celltype", "n_pairs", "p_value", "effect_median", "p_BH", "selection_version")]
  write.csv(tests_out, file.path(out_dir, "03.tests_used.csv"), row.names = FALSE)
  cat("VERIFY_OK 03 plot", mode, nrow(tests_out), "celltypes sig=", sum(tests_out$p_BH < 0.05, na.rm = TRUE), "\n")
}
