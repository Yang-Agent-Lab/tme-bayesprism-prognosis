



suppressPackageStartupMessages({
  library(Seurat)
  library(CellChat)
  library(Matrix)
  library(future)
})

original_dir <- normalizePath(".")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !(args[1] %in% c("smoke", "full"))) {
  stop("用法: POINT08_OUTPUT_DIR=<新目录> Rscript r.08_cellchat.r <smoke|full>")
}
mode <- args[1]
output_dir <- Sys.getenv("POINT08_OUTPUT_DIR", unset = "")
if (!nzchar(output_dir)) {
  stop("必须通过环境变量 POINT08_OUTPUT_DIR 指定输出目录")
}
allow_existing_out <- tolower(Sys.getenv("ALLOW_EXISTING_OUTPUT", "false")) == "true"
if ((file.exists(output_dir) || dir.exists(output_dir)) && !allow_existing_out) {
  stop("输出目录已存在，拒绝覆盖")
}
out_sc <- file.path(output_dir, "SC")
dir.create(out_sc, recursive = TRUE, showWarnings = FALSE)
setwd(original_dir)


frozen_sc_dir <- Sys.getenv("CELLCHAT_FROZEN_SC_DIR", unset = file.path(original_dir, "08_cellchat", "SC"))
run_de_novo <- tolower(Sys.getenv("CELLCHAT_DE_NOVO", "false")) == "true"

coarse_levels <- c(
  "T_cell", "epithelial", "B_cell", "Plasma_cell", "myeloid",
  "Fibroblast", "Tuft_cell", "mural", "endothelial", "Mast_cell",
  "ILC"
)
coarse_partners <- setdiff(coarse_levels, "myeloid")

if (run_de_novo) {
  
  rds_path <- Sys.getenv("CELLCHAT_JOINT_RDS", file.path(original_dir, "00_resources", "working_cell_v1", "joint_object.rds"))
  labels_path <- Sys.getenv("CELLCHAT_LABELS_CSV", file.path(original_dir, "02_cell_annotation", "03.cell_revised_labels.csv"))
  inc_path <- Sys.getenv("CELLCHAT_INCLUSION_CSV", file.path(original_dir, "00_resources", "metadata", "capture_inclusion.csv"))
  cov_path <- Sys.getenv("CELLCHAT_COVERAGE_CSV", file.path(original_dir, "00_resources", "metadata", "scenic_patient_capture_cells.csv"))
  n_workers <- as.integer(Sys.getenv("CELLCHAT_WORKERS", "8"))

  seu <- readRDS(rds_path)
  labels_df <- read.csv(labels_path, stringsAsFactors = FALSE)
  stopifnot(!anyDuplicated(labels_df$barcode), setequal(colnames(seu), labels_df$barcode))

  inc <- read.csv(inc_path, stringsAsFactors = FALSE)
  cov <- read.csv(cov_path, stringsAsFactors = FALSE)
  ids166 <- sort(unique(inc$patient[inc$inclusion == "included"]))
  x132 <- cov[cov$cohort == "GSE132257" & cov$patient_status == "author_annotation", , drop = FALSE]
  tab132 <- table(x132$patient, x132$condition)
  ids132 <- rownames(tab132)[tab132[, "Normal"] > 0 & tab132[, "Tumor"] > 0]
  stopifnot(length(ids166) == 10L, length(ids132) == 2L)

  md <- seu@meta.data
  stopifnot(identical(rownames(md), colnames(seu)))
  groups_all <- as.character(labels_df$revised_label[match(colnames(seu), labels_df$barcode)])
  groups_all[is.na(groups_all) | groups_all == "unknown"] <- NA_character_

  rds_out_dir <- file.path(output_dir, "rds")
  dir.create(rds_out_dir, recursive = TRUE, showWarnings = FALSE)
  options(future.globals.maxSize = 8 * 1024^3)

  for (condition in c("Normal", "Tumor")) {
    keep <- md$condition == condition & (
      (md$cohort == "GSE166555" & md$patient_status == "geo_and_author_match" & md$patient %in% ids166) |
      (md$cohort == "GSE132257" & md$patient_status == "author_annotation" & md$patient %in% ids132)
    ) & !is.na(groups_all)

    cells <- rownames(md)[keep]
    grp <- groups_all[match(cells, rownames(md))]
    cnt <- table(grp)
    stopifnot(length(cnt) == 11L, all(cnt >= 10L))

    expr <- GetAssayData(seu, assay = "RNA", layer = "data")[, cells, drop = FALSE]
    meta <- data.frame(
      group = grp,
      samples = factor(as.character(md[cells, "sample"])),
      row.names = cells,
      stringsAsFactors = FALSE
    )

    future::plan("multisession", workers = n_workers)
    set.seed(TME)
    chat <- createCellChat(object = expr, meta = meta, group.by = "group")
    chat@DB <- CellChatDB.human
    chat <- subsetData(chat)
    chat <- identifyOverExpressedGenes(chat)
    chat <- identifyOverExpressedInteractions(chat)
    chat <- computeCommunProb(chat, nboot = if (mode == "smoke") 10L else 100L, seed.use = TME)
    chat <- filterCommunication(chat, min.cells = 10)
    chat <- computeCommunProbPathway(chat)
    chat <- aggregateNet(chat)
    future::plan("sequential")

    saveRDS(chat, file.path(rds_out_dir, paste0("cellchat_", condition, "_coarse.rds")))
    edges <- subsetCommunication(chat, thresh = 0.05)

    
    sig_expr <- chat@data.signaling
    gvec <- as.character(chat@idents)
    complex_db <- chat@DB$complex
    groups_sorted <- sort(unique(gvec))
    means <- matrix(NA_real_, nrow = nrow(sig_expr), ncol = length(groups_sorted),
                    dimnames = list(rownames(sig_expr), groups_sorted))
    for (g in groups_sorted) {
      means[, g] <- log2(1 + Matrix::rowMeans(expm1(sig_expr[, gvec == g, drop = FALSE])))
    }

    edges$ligand_log2mean_min <- NA_real_
    edges$receptor_log2mean_min <- NA_real_
    edges$ligand_subunits <- ""
    edges$receptor_subunits <- ""
    for (i in seq_len(nrow(edges))) {
      ligand <- as.character(edges$ligand[i])
      receptor <- as.character(edges$receptor[i])
      lg <- ligand
      rg <- receptor
      if (ligand %in% rownames(complex_db)) {
        lg <- as.character(unlist(complex_db[ligand, , drop = FALSE], use.names = FALSE))
      }
      if (receptor %in% rownames(complex_db)) {
        rg <- as.character(unlist(complex_db[receptor, , drop = FALSE], use.names = FALSE))
      }
      lg <- unique(lg[!is.na(lg) & nzchar(lg)])
      rg <- unique(rg[!is.na(rg) & nzchar(rg)])
      edges$ligand_subunits[i] <- paste(lg, collapse = ";")
      edges$receptor_subunits[i] <- paste(rg, collapse = ";")
      if (length(lg) > 0L && all(lg %in% rownames(means)) && as.character(edges$source[i]) %in% colnames(means)) {
        edges$ligand_log2mean_min[i] <- min(means[lg, as.character(edges$source[i])])
      }
      if (length(rg) > 0L && all(rg %in% rownames(means)) && as.character(edges$target[i]) %in% colnames(means)) {
        edges$receptor_log2mean_min[i] <- min(means[rg, as.character(edges$target[i])])
      }
    }

    edges$passes_mean <- !is.na(edges$ligand_log2mean_min) &
      !is.na(edges$receptor_log2mean_min) &
      edges$ligand_log2mean_min >= 0.1 &
      edges$receptor_log2mean_min >= 0.1
    fe <- edges[edges$passes_mean, , drop = FALSE]
    write.csv(fe, file.path(out_sc, paste0("Fig7_", condition, "_coarse_filtered_edges.csv")), row.names = FALSE)
  }
  source_sc_dir <- out_sc
} else {
  source_sc_dir <- frozen_sc_dir
}


for (condition in c("Normal", "Tumor")) {
  edge_path <- file.path(source_sc_dir, paste0("Fig7_", condition, "_coarse_filtered_edges.csv"))
  fe <- read.csv(edge_path, stringsAsFactors = FALSE, check.names = FALSE)
  stopifnot(
    all(fe$source %in% coarse_levels),
    all(fe$target %in% coarse_levels),
    all(fe$pval < 0.05),
    all(fe$ligand_log2mean_min >= 0.1),
    all(fe$receptor_log2mean_min >= 0.1),
    all(fe$passes_mean)
  )

  if (mode == "smoke") {
    fe <- head(fe, 40L)
  } else {
    expected_n <- if (condition == "Normal") 1102L else 1626L
    stopifnot(nrow(fe) == expected_n)
  }

  groups_sorted <- sort(coarse_levels)
  m_cnt <- table(factor(fe$source, levels = groups_sorted), factor(fe$target, levels = groups_sorted))
  m_wt <- xtabs(prob ~ factor(source, levels = groups_sorted) + factor(target, levels = groups_sorted), data = fe)
  stopifnot(sum(m_cnt) == nrow(fe))

  cnt_df <- data.frame(
    sender = groups_sorted,
    matrix(as.integer(m_cnt), nrow = length(groups_sorted), dimnames = list(groups_sorted, groups_sorted)),
    check.names = FALSE
  )
  wt_df <- data.frame(
    sender = groups_sorted,
    matrix(as.numeric(m_wt), nrow = length(groups_sorted), dimnames = list(groups_sorted, groups_sorted)),
    check.names = FALSE
  )

  if (normalizePath(out_sc, mustWork = FALSE) != normalizePath(source_sc_dir, mustWork = FALSE)) {
    write.csv(fe, file.path(out_sc, paste0("Fig7_", condition, "_coarse_filtered_edges.csv")), row.names = FALSE)
  }
  write.csv(cnt_df, file.path(out_sc, paste0("Fig7_", condition, "_coarse_counts.csv")), row.names = FALSE)
  write.csv(wt_df, file.path(out_sc, paste0("Fig7_", condition, "_coarse_weights.csv")), row.names = FALSE)

  num_cnt_name <- if (condition == "Normal") "03.Fig7_Normal_coarse_counts.csv" else "06.Fig7_Tumor_coarse_counts.csv"
  write.csv(cnt_df, file.path(out_sc, num_cnt_name), row.names = FALSE)

  net_edges <- as.data.frame(m_cnt, stringsAsFactors = FALSE)
  names(net_edges) <- c("source", "target", "count")
  net_edges$count <- as.integer(net_edges$count)
  num_net_name <- if (condition == "Normal") "09.Fig7_Normal_network_edges.csv" else "15.Fig7_Tumor_network_edges.csv"
  write.csv(net_edges, file.path(out_sc, num_net_name), row.names = FALSE)

  
  bubble_parts <- list()
  for (dir_tag in c("myeloid sends", "myeloid receives")) {
    if (dir_tag == "myeloid sends") {
      sub_e <- fe[fe$source == "myeloid" & fe$target != "myeloid", , drop = FALSE]
      partner_vec <- sub_e$target
    } else {
      sub_e <- fe[fe$target == "myeloid" & fe$source != "myeloid", , drop = FALSE]
      partner_vec <- sub_e$source
    }
    if (nrow(sub_e) == 0L) {
      next
    }
    sub_e$partner_tmp <- partner_vec
    ord_idx <- order(-sub_e$prob, sub_e$pval, sub_e$interaction_name_2, sub_e$partner_tmp)
    sub_e <- sub_e[ord_idx, , drop = FALSE]

    
    top_lr_vec <- character(0)
    top_prob_vec <- numeric(0)
    for (pt in coarse_partners) {
      hit <- which(sub_e$partner_tmp == pt)
      if (length(hit) > 0L) {
        top_lr_vec <- c(top_lr_vec, sub_e$interaction_name_2[hit[1]])
        top_prob_vec <- c(top_prob_vec, sub_e$prob[hit[1]])
      }
    }
    if (length(top_lr_vec) > 0L) {
      top_ord <- order(-top_prob_vec, top_lr_vec)
      chosen_lrs <- unique(top_lr_vec[top_ord])
    } else {
      chosen_lrs <- character(0)
    }

    all_lrs_ordered <- unique(sub_e$interaction_name_2)
    for (lr_cand in all_lrs_ordered) {
      if (length(chosen_lrs) >= 14L) {
        break
      }
      if (!(lr_cand %in% chosen_lrs)) {
        chosen_lrs <- c(chosen_lrs, lr_cand)
      }
    }

    sel_e <- sub_e[sub_e$interaction_name_2 %in% chosen_lrs, , drop = FALSE]
    sel_e$partner_tmp <- NULL
    sel_e$direction <- dir_tag
    sel_e$pair <- paste(sel_e$interaction_name_2, sel_e$source, sel_e$target, sep = " | ")
    bubble_parts[[length(bubble_parts) + 1L]] <- sel_e
  }

  bubble_df <- do.call(rbind, bubble_parts)
  rownames(bubble_df) <- NULL
  num_bub_name <- if (condition == "Normal") "12.Fig7_Normal_bubble_selected.csv" else "18.Fig7_Tumor_bubble_selected.csv"
  write.csv(bubble_df, file.path(out_sc, num_bub_name), row.names = FALSE)

  cat(sprintf("CELLCHAT_08_OK %s edges=%d total_weight=%.4f bubble_rows=%d\n",
              condition, nrow(fe), sum(fe$prob), nrow(bubble_df)))
}
