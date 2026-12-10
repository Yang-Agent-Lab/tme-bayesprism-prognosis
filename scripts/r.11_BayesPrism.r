












args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !(args[1] %in% c("smoke", "full"))) {
  stop("用法: Rscript --vanilla r.11_BayesPrism.r smoke|full")
}
mode <- args[1]
stage <- Sys.getenv("POINT11_STAGE")
if (!(stage %in% c("bayesprism", "wilcoxon"))) {
  stop("环境变量 POINT11_STAGE 必须为 bayesprism 或 wilcoxon")
}

PROJECT_ROOT <- "."
OUTPUT_DIR <- Sys.getenv("POINT11_OUTPUT_DIR")
if (!nzchar(OUTPUT_DIR) || !dir.exists(dirname(OUTPUT_DIR))) {
  stop("环境变量 POINT11_OUTPUT_DIR 必须提供有效父目录路径")
}
ARTIFACT_DIR <- Sys.getenv("POINT11_ARTIFACT_DIR")
if (!nzchar(ARTIFACT_DIR)) {
  ARTIFACT_DIR <- OUTPUT_DIR
}

if (stage == "bayesprism") {
  suppressPackageStartupMessages(library(BayesPrism))
  suppressPackageStartupMessages(library(DESeq2))
  suppressPackageStartupMessages(library(Matrix))

  INPUT_RDS <- Sys.getenv("POINT11_INPUT_RDS")
  if (!nzchar(INPUT_RDS)) {
    INPUT_RDS <- file.path(PROJECT_ROOT, "00_resources/bayesprism/verified_input_bundle.rds")
  }
  CELL_LABELS_CSV <- file.path(PROJECT_ROOT, "02_cell_annotation/03.cell_revised_labels.csv")

  PRISM_SEED <- 20261118L
  OUTLIER_CUT <- 0.01
  OUTLIER_FRACTION <- 0.1
  N_CORES <- if (mode == "smoke") 8L else 32L
  EXPECTED_SAMPLES <- if (mode == "smoke") 8L else 587L
  MIN_GENE_COUNT <- 10

  cat("开始时间(UTC)：", format(Sys.time(), tz = "UTC"), "\n")
  flush.console()

  if (as.character(packageVersion("BayesPrism")) != "2.2.2") {
    stop("BayesPrism 版本不是 2.2.2，与原分析不一致")
  }
  if (!file.exists(INPUT_RDS)) {
    stop("找不到输入文件 verified_input_bundle.rds")
  }
  if (!file.exists(CELL_LABELS_CSV)) {
    stop("找不到单细胞注释映射文件 02_cell_annotation/03.cell_revised_labels.csv")
  }
  if (file.exists(file.path(OUTPUT_DIR, "02.fraction_groups.csv"))) {
    stop("输出目录已有 02.fraction_groups.csv，为避免覆盖已停止")
  }

  
  x <- readRDS(INPUT_RDS)
  if (mode == "smoke") {
    x$samples <- x$samples[seq_len(8L), , drop = FALSE]
    x$mixture <- x$mixture[seq_len(8L), , drop = FALSE]
    x$bulk_counts <- x$bulk_counts[, seq_len(8L), drop = FALSE]
  }
  m <- x$refmeta
  s <- x$samples

  if (nrow(s) != EXPECTED_SAMPLES) {
    stop(paste0("样本数与预期不符：", nrow(s), " vs ", EXPECTED_SAMPLES))
  }
  if (anyDuplicated(s$patient) > 0L) {
    stop("样本表里有重复病人")
  }
  if (!identical(rownames(x$reference), m$cell_id)) {
    stop("参考矩阵行名与细胞注释不一致")
  }
  if (!identical(rownames(x$mixture), s$sample)) {
    stop("mixture 行名与样本表不一致")
  }
  if (!identical(colnames(x$bulk_counts), s$sample)) {
    stop("bulk 计数列名与样本表不一致")
  }
  if (x$assumption$key != "malignant") {
    stop("key 不是 malignant")
  }
  if (x$target_state != "myeloid_subcluster_1") {
    stop("目标状态不是 myeloid_subcluster_1")
  }

  cell_lab <- read.csv(CELL_LABELS_CSV, stringsAsFactors = FALSE)
  match_idx <- match(m$cell_id, cell_lab$barcode)
  if (any(is.na(match_idx))) {
    stop("参考矩阵细胞条形码未能与 03.cell_revised_labels.csv 完全匹配")
  }
  cl_for_ref <- as.character(cell_lab$cluster[match_idx])

  is_unk <- m$type == "unknown"
  if (sum(is_unk) != 11516L) {
    stop(paste0("原 unknown 细胞数与预期不符：", sum(is_unk)))
  }
  unk_clusters <- sort(unique(cl_for_ref[is_unk]))
  expected_unk_clusters <- sort(c("5", "10", "12", "16", "18", "19"))
  if (!identical(unk_clusters, expected_unk_clusters)) {
    stop("原 unknown 簇集合与方案 A 不一致")
  }

  
  drop_c19 <- is_unk & (cl_for_ref == "19")
  if (sum(drop_c19) != 2L) {
    stop(paste0("C19 细胞数不为 2：", sum(drop_c19)))
  }
  keep_cells <- !drop_c19

  m <- m[keep_cells, , drop = FALSE]
  ref_mat_full <- x$reference[keep_cells, , drop = FALSE]
  cl_keep <- cl_for_ref[keep_cells]
  is_unk_keep <- m$type == "unknown"

  unk_map <- c(
    "5" = "Plasma_cell",
    "10" = "Fibroblast",
    "12" = "Tuft_cell",
    "16" = "Mast_cell",
    "18" = "ILC"
  )
  mapped_labels <- unname(unk_map[cl_keep[is_unk_keep]])
  if (any(is.na(mapped_labels))) {
    stop("方案 A 重注映射产生 NA")
  }
  m$type[is_unk_keep] <- mapped_labels
  m$state[is_unk_keep] <- mapped_labels
  m$evidence[is_unk_keep] <- "schemeA_reannotated_from_unknown"

  if (sum(m$type == "unknown") != 0L || sum(m$state == "unknown") != 0L) {
    stop("参考矩阵中仍残余 unknown 细胞")
  }
  if (nrow(m) != 101233L || nrow(ref_mat_full) != 101233L) {
    stop(paste0("剔除 C19 后总细胞数应为 101233，实际为 ", nrow(m)))
  }
  if (!identical(rownames(ref_mat_full), m$cell_id)) {
    stop("过滤后参考矩阵行名与细胞注释不一致")
  }
  if (sum(m$type == "myeloid") != 3538L || sum(m$state == "myeloid_subcluster_1") != 701L) {
    stop("髓系或关键亚群细胞数发生异常变动")
  }
  if (sum(m$type == "malignant") != 2345L) {
    stop("恶性上皮参考细胞数发生异常变动")
  }
  if (length(unique(m$type)) != 12L) {
    stop(paste0("细胞大类数应为 12（方案 A 11 大类 + malignant），实际为 ", length(unique(m$type))))
  }
  if (length(unique(m$state)) != 29L) {
    stop(paste0("细胞状态数应为 29（10 单态大类 + 10 髓系亚群 + 9 恶性态），实际为 ", length(unique(m$state))))
  }
  if (!(x$target_state %in% m$state)) {
    stop("目标状态不在细胞注释里")
  }
  for (one_state in unique(m$state)) {
    types_of_state <- unique(m$type[m$state == one_state])
    if (length(types_of_state) != 1L) {
      stop(paste0("细胞状态 ", one_state, " 对应了多个细胞类型"))
    }
  }

  cat("参考矩阵细胞数：", nrow(m), "，大类数：", length(unique(m$type)),
      "，状态数：", length(unique(m$state)), "，unknown 数：", sum(m$type == "unknown"), "\n")
  print(sort(table(m$state)))
  flush.console()

  
  common <- intersect(intersect(colnames(ref_mat_full), colnames(x$mixture)), x$gene_map$symbol)
  map <- x$gene_map[match(common, x$gene_map$symbol), , drop = FALSE]
  if (length(common) <= 1000L) {
    stop("共有基因不足 1000 个")
  }
  mixture_common <- unname(as.matrix(x$mixture[, common, drop = FALSE]))
  bulk_common <- unname(t(as.matrix(x$bulk_counts[map$gene_id, , drop = FALSE])))
  if (!isTRUE(all.equal(mixture_common, bulk_common, check.attributes = FALSE, tolerance = 0))) {
    stop("mixture 与 bulk 计数不一致")
  }
  rm(mixture_common)
  rm(bulk_common)

  dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
  dir.create(ARTIFACT_DIR, recursive = TRUE, showWarnings = FALSE)
  write.csv(m, file.path(OUTPUT_DIR, "08.reference_cells.csv"), row.names = FALSE)
  write.csv(s, file.path(OUTPUT_DIR, "09.samples.csv"), row.names = FALSE)
  write.csv(map, file.path(OUTPUT_DIR, "06.matched_genes.csv"), row.names = FALSE)

  
  set.seed(PRISM_SEED)
  p <- new.prism(
    reference = ref_mat_full[, common, drop = FALSE],
    mixture = as.matrix(x$mixture[, common, drop = FALSE]),
    input.type = "count.matrix",
    cell.type.labels = m$type,
    cell.state.labels = m$state,
    key = x$assumption$key,
    outlier.cut = OUTLIER_CUT,
    outlier.fraction = OUTLIER_FRACTION
  )
  if (!identical(colnames(p@mixture), colnames(p@phi_cellState@phi))) {
    stop("prism 对象中 mixture 与细胞状态参考的基因不一致")
  }
  if (!identical(colnames(p@mixture), colnames(p@phi_cellType@phi))) {
    stop("prism 对象中 mixture 与细胞类型参考的基因不一致")
  }
  retention_df <- data.frame(
    symbol = common,
    retained = common %in% colnames(p@mixture),
    stringsAsFactors = FALSE
  )
  write.csv(retention_df, file.path(OUTPUT_DIR, "07.prism_gene_retention.csv"), row.names = FALSE)
  cat("Prism 保留基因数：", sum(retention_df$retained), " / ", nrow(retention_df), "\n")
  flush.console()

  
  cat("开始 run.prism，n.cores =", N_CORES, "，时间(UTC)：", format(Sys.time(), tz = "UTC"), "\n")
  flush.console()
  if (mode == "smoke") {
    bp <- run.prism(
      prism = p,
      n.cores = N_CORES,
      gibbs.control = list(chain.length = 20, burn.in = 10, thinning = 2, seed = 123)
    )
  } else {
    bp <- run.prism(
      prism = p,
      n.cores = N_CORES,
      gibbs.control = list(chain.length = 1000, burn.in = 500, thinning = 2, seed = 123)
    )
  }
  cat("run.prism 完成，时间(UTC)：", format(Sys.time(), tz = "UTC"), "\n")
  flush.console()
  saveRDS(bp, file.path(ARTIFACT_DIR, "bayesprism.rds"))

  
  states <- get.fraction(bp = bp, which.theta = "first", state.or.type = "state")
  types <- get.fraction(bp = bp, which.theta = "first", state.or.type = "type")
  if (!setequal(rownames(states), s$sample)) {
    stop("细胞状态占比的样本与样本表不一致")
  }
  if (!setequal(rownames(types), s$sample)) {
    stop("细胞类型占比的样本与样本表不一致")
  }
  if (!(x$target_state %in% colnames(states))) {
    stop("占比结果里没有目标状态")
  }
  states <- states[s$sample, , drop = FALSE]
  types <- types[s$sample, , drop = FALSE]
  if (!all(is.finite(states))) {
    stop("细胞状态占比出现非有限值")
  }
  if (!all(abs(rowSums(states) - 1) < 1e-5)) {
    stop("细胞状态占比每行之和不为 1")
  }
  if (!all(abs(rowSums(types) - 1) < 1e-5)) {
    stop("细胞类型占比每行之和不为 1")
  }
  for (one_type in unique(m$type)) {
    states_of_type <- unique(m$state[m$type == one_type])
    if (!(one_type %in% colnames(types))) {
      stop(paste0("占比结果里没有细胞类型 ", one_type))
    }
    if (!all(states_of_type %in% colnames(states))) {
      stop(paste0("占比结果里缺少细胞类型 ", one_type, " 的部分状态"))
    }
    if (!all(abs(rowSums(states[, states_of_type, drop = FALSE]) - types[, one_type]) < 1e-6)) {
      stop(paste0("细胞类型 ", one_type, " 的状态占比之和与类型占比不符"))
    }
  }
  write.csv(states, file.path(OUTPUT_DIR, "03.initial_state_rna_fractions.csv"))
  write.csv(types, file.path(OUTPUT_DIR, "04.initial_type_rna_fractions.csv"))

  
  v <- states[, x$target_state]
  med <- median(v)
  group <- ifelse(v > med, "High", ifelse(v < med, "Low", NA_character_))
  groups <- data.frame(
    sample = s$sample,
    patient = s$patient,
    fraction = v,
    median = med,
    group = group,
    stringsAsFactors = FALSE
  )
  write.csv(groups, file.path(OUTPUT_DIR, "02.fraction_groups.csv"), row.names = FALSE)
  if (sum(group == "High", na.rm = TRUE) < 3L || sum(group == "Low", na.rm = TRUE) < 3L) {
    stop("High 或 Low 组样本少于 3 个，未运行 DESeq2")
  }

  
  cat("开始整组织 DESeq2 差异计算，时间(UTC)：", format(Sys.time(), tz = "UTC"), "\n")
  flush.console()
  use <- which(!is.na(group))
  counts <- as.matrix(x$bulk_counts[, use, drop = FALSE])
  total_counts <- rowSums(counts)
  keep_genes <- total_counts >= MIN_GENE_COUNT
  write.csv(
    data.frame(
      gene_id = rownames(counts),
      total_counts = total_counts,
      included = keep_genes,
      stringsAsFactors = FALSE
    ),
    file.path(OUTPUT_DIR, "05.bulk_gene_filter.csv"),
    row.names = FALSE
  )
  counts <- counts[keep_genes, , drop = FALSE]
  coldata <- data.frame(
    group = factor(group[use], levels = c("Low", "High")),
    row.names = colnames(counts)
  )
  mm <- model.matrix(~group, coldata)
  if (qr(mm)$rank != ncol(mm) || nrow(mm) <= ncol(mm)) {
    stop("DESeq2 设计矩阵不满秩")
  }
  dds <- DESeqDataSetFromMatrix(countData = counts, colData = coldata, design = ~group)
  dds <- DESeq(dds, sfType = "poscounts", parallel = FALSE, quiet = TRUE)
  res_dds <- results(dds, contrast = c("group", "High", "Low"))
  tab_dds <- data.frame(gene_id = rownames(res_dds), as.data.frame(res_dds), row.names = NULL)
  tab_dds$BH_FC1 <- !is.na(tab_dds$padj) & tab_dds$padj < 0.05 & abs(tab_dds$log2FoldChange) > 1
  tab_dds$primary_rawP_FC1 <- !is.na(tab_dds$pvalue) & tab_dds$pvalue < 0.05 & abs(tab_dds$log2FoldChange) > 1
  write.csv(tab_dds, file.path(OUTPUT_DIR, "01.deseq2_full.csv"), row.names = FALSE)
  saveRDS(dds, file.path(ARTIFACT_DIR, "deseq2_fit.rds"))
  writeLines(capture.output(sessionInfo()), file.path(ARTIFACT_DIR, "sessionInfo_bayesprism.txt"))

  cat("COMPLETE bayesprism stage UTC:", format(Sys.time(), tz = "UTC"),
      "samples =", nrow(groups),
      "High =", sum(group == "High", na.rm = TRUE),
      "Low =", sum(group == "Low", na.rm = TRUE),
      "NA =", sum(is.na(group)),
      "DESeq2_genes =", nrow(tab_dds), "\n")
}

if (stage == "wilcoxon") {
  suppressPackageStartupMessages(library(BayesPrism))

  PRISM_DIR <- Sys.getenv("POINT11_PRISM_DIR")
  if (!nzchar(PRISM_DIR)) {
    PRISM_DIR <- OUTPUT_DIR
  }
  GRP_FILE <- file.path(PRISM_DIR, "02.fraction_groups.csv")
  if (!file.exists(GRP_FILE)) {
    GRP_FILE <- file.path(PRISM_DIR, "fraction_groups.csv")
  }
  BP_RDS <- file.path(ARTIFACT_DIR, "bayesprism.rds")
  if (!file.exists(GRP_FILE)) {
    stop(paste0("找不到分组文件：", GRP_FILE))
  }
  if (!file.exists(BP_RDS)) {
    stop(paste0("找不到 BayesPrism 对象：", BP_RDS))
  }
  if (file.exists(file.path(OUTPUT_DIR, "10.wilcoxon_all.csv"))) {
    stop("输出目录已有 10.wilcoxon_all.csv，为避免覆盖已停止")
  }

  dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
  dir.create(ARTIFACT_DIR, showWarnings = FALSE, recursive = TRUE)

  g <- read.csv(GRP_FILE, stringsAsFactors = FALSE)
  expected_n <- if (mode == "smoke") 8L else 587L
  if (nrow(g) != expected_n || anyDuplicated(g$sample) > 0L || anyDuplicated(g$patient) > 0L) {
    stop("分组表样本数或唯一性检查失败")
  }
  n_hi <- sum(g$group == "High", na.rm = TRUE)
  n_lo <- sum(g$group == "Low", na.rm = TRUE)
  n_med <- sum(is.na(g$group))
  if (n_hi < 3L || n_lo < 3L) {
    stop("High 或 Low 组人数不足 3")
  }

  bp <- readRDS(BP_RDS)
  z <- bp@posterior.initial.cellState@Z
  dn <- dimnames(z)
  if (length(dn) != 3L) {
    stop("后验表达矩阵 Z 不是三维数组")
  }
  sample_axis <- integer(0)
  state_axis <- integer(0)
  for (k in seq_len(3L)) {
    axis_names <- dn[[k]]
    if (is.null(axis_names) || anyDuplicated(axis_names) > 0L) {
      stop(paste0("第 ", k, " 维名称缺失或有重复"))
    }
    if (setequal(axis_names, g$sample)) {
      sample_axis <- c(sample_axis, k)
    }
    if (sum(axis_names == "myeloid_subcluster_1") == 1L) {
      state_axis <- c(state_axis, k)
    }
  }
  if (length(sample_axis) != 1L || length(state_axis) != 1L || sample_axis == state_axis) {
    stop("无法唯一确定样本轴与细胞状态轴")
  }
  gene_axis <- setdiff(seq_len(3L), c(sample_axis, state_axis))
  z <- aperm(z, c(sample_axis, gene_axis, state_axis))
  n_genes <- dim(z)[2]
  if (dim(z)[1] != nrow(g) || n_genes <= 1000L) {
    stop("后验表达矩阵 Z 维度异常")
  }
  state_pos <- match("myeloid_subcluster_1", dimnames(z)[[3]])
  z <- z[, , state_pos, drop = FALSE]
  dim(z) <- dim(z)[1:2]
  dimnames(z) <- dn[c(sample_axis, gene_axis)]
  if (!all(is.finite(z)) || !all(z >= 0) || anyDuplicated(rownames(z)) > 0L || anyDuplicated(colnames(z)) > 0L) {
    stop("亚群后验表达矩阵存在非有限值、负值或重复行列名")
  }
  z <- z[match(g$sample, rownames(z)), , drop = FALSE]
  if (!identical(rownames(z), g$sample)) {
    stop("亚群后验表达矩阵样本顺序未能对齐")
  }

  totals <- rowSums(z)
  if (!all(is.finite(totals)) || !all(totals > 0)) {
    stop("存在亚群后验总估计量为零或非有限的样本")
  }

  axis_df <- data.frame(
    sample = g$sample,
    patient = g$patient,
    group = g$group,
    fraction = g$fraction,
    total_estimate = totals,
    stringsAsFactors = FALSE
  )
  write.csv(axis_df, file.path(OUTPUT_DIR, "13.sample_axis_groups.csv"), row.names = FALSE)

  hi_mask <- !is.na(g$group) & g$group == "High"
  lo_mask <- !is.na(g$group) & g$group == "Low"
  med_mask <- is.na(g$group)
  med_vals <- totals[med_mask]
  med_min <- if (length(med_vals) > 0L) min(med_vals) else NA_real_
  med_med <- if (length(med_vals) > 0L) median(med_vals) else NA_real_
  med_max <- if (length(med_vals) > 0L) max(med_vals) else NA_real_

  tot_summary <- data.frame(
    group = c("all", "High", "Low", "median"),
    n = c(length(totals), n_hi, n_lo, n_med),
    min = c(min(totals), min(totals[hi_mask]), min(totals[lo_mask]), med_min),
    median = c(median(totals), median(totals[hi_mask]), median(totals[lo_mask]), med_med),
    max = c(max(totals), max(totals[hi_mask]), max(totals[lo_mask]), med_max),
    stringsAsFactors = FALSE
  )
  write.csv(tot_summary, file.path(OUTPUT_DIR, "12.total_estimate_summary.csv"), row.names = FALSE)

  cpm <- z / totals * 1e6
  hi <- which(hi_mask)
  lo <- which(lo_mask)
  if (mode == "smoke") {
    indices <- unique(c(
      seq_len(35L),
      which.max(colMeans(cpm[hi, , drop = FALSE])),
      which.max(colMeans(cpm[lo, , drop = FALSE])),
      which.max(colSums(cpm > 0))
    ))
    cpm <- cpm[, indices, drop = FALSE]
  }

  mh <- colMeans(cpm[hi, , drop = FALSE])
  ml <- colMeans(cpm[lo, , drop = FALSE])
  nh <- colSums(cpm[hi, , drop = FALSE] > 0)
  nl <- colSums(cpm[lo, , drop = FALSE] > 0)
  fc <- log2(mh / ml)
  p_vec <- rep(NA_real_, ncol(cpm))
  reason <- rep("tested", ncol(cpm))
  reason[mh == 0 & ml == 0] <- "both_zero"

  for (j in seq_len(ncol(cpm))) {
    a <- cpm[hi, j]
    b <- cpm[lo, j]
    if (min(c(a, b)) == max(c(a, b))) {
      if (reason[j] == "tested") {
        reason[j] <- "constant"
      }
      next
    }
    p_vec[j] <- wilcox.test(a, b, alternative = "two.sided", exact = FALSE, correct = TRUE)$p.value
  }

  adj <- p.adjust(p_vec, method = "BH")
  sel <- !is.na(p_vec) & p_vec < 0.05 & !is.na(fc) & abs(fc) > 1
  sgz <- xor(mh == 0, ml == 0)

  tab <- data.frame(
    gene = colnames(cpm),
    mean_CPM_High = mh,
    mean_CPM_Low = ml,
    log2FC = fc,
    high_nonzero = nh,
    low_nonzero = nl,
    single_group_zero = sgz,
    test_status = reason,
    p_value = p_vec,
    p_BH = adj,
    selected = sel,
    stringsAsFactors = FALSE
  )
  write.csv(tab, file.path(OUTPUT_DIR, "10.wilcoxon_all.csv"), row.names = FALSE, na = "NA")
  write.csv(tab[tab$selected, , drop = FALSE], file.path(OUTPUT_DIR, "11.wilcoxon_selected.csv"), row.names = FALSE, na = "NA")

  n_sel_finite <- sum(tab$selected & is.finite(tab$log2FC))
  n_sel_sgz <- sum(tab$selected & tab$single_group_zero)
  n_sel_up <- sum(tab$selected & is.finite(tab$log2FC) & tab$log2FC > 0)
  n_sel_down <- sum(tab$selected & is.finite(tab$log2FC) & tab$log2FC < 0)
  caption_line <- paste0(
    "Finite effects: ", format(n_sel_finite, big.mark = ","),
    " selected genes (", format(n_sel_up, big.mark = ","), " up, ",
    format(n_sel_down, big.mark = ","), " down; shown in volcano plot). ",
    "One-group-zero estimates: ", format(n_sel_sgz, big.mark = ","),
    " selected genes (excluded from finite volcano axes). ",
    "P < 0.05 and |log2FC| > 1; BH is not the selection criterion. ",
    "Expression is a BayesPrism posterior estimate, not direct single-cell measurement."
  )
  writeLines(caption_line, file.path(OUTPUT_DIR, "14.Fig10a_wilcoxon.caption.txt"))

  if (mode == "smoke") {
    k <- which(!is.na(p_vec))[1]
    a <- cpm[hi, k]
    b <- cpm[lo, k]
    combined <- c(a, b)
    ranks <- rank(combined)
    w_stat <- sum(ranks[seq_along(a)]) - length(a) * (length(a) + 1) / 2
    ties <- as.numeric(table(combined))
    sigma <- sqrt((length(a) * length(b) / 12) * ((length(combined) + 1) - sum(ties^3 - ties) / (length(combined) * (length(combined) - 1))))
    d_val <- w_stat - length(a) * length(b) / 2
    zstat <- (d_val - sign(d_val) * 0.5) / sigma
    manual_p <- min(1, 2 * pnorm(-abs(zstat)))
    if (!isTRUE(all.equal(unname(p_vec[k]), manual_p, tolerance = 1e-10))) {
      stop("手动 Wilcoxon 校验未通过")
    }
    cat("manual wilcoxon matched gene", colnames(cpm)[k], "p =", p_vec[k], "\n")
  }

  check <- read.csv(file.path(OUTPUT_DIR, "10.wilcoxon_all.csv"), stringsAsFactors = FALSE)
  if (nrow(check) != ncol(cpm) || !identical(check$gene, colnames(cpm))) {
    stop("写出后校验 10.wilcoxon_all.csv 失败")
  }
  writeLines(capture.output(sessionInfo()), file.path(ARTIFACT_DIR, "sessionInfo_wilcoxon.txt"))
  cat("COMPLETE wilcoxon", mode, "genes =", nrow(tab),
      "selected =", sum(tab$selected),
      "finite_selected =", n_sel_finite,
      "up =", n_sel_up, "down =", n_sel_down,
      "single_group_zero_selected =", n_sel_sgz,
      "untestable =", sum(is.na(tab$p_value)), "\n")
}
