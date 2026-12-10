


















library(Seurat)
library(Matrix)
library(scTenifoldKnk)
library(scTenifoldNet)
library(parallel)




PROJECT_ROOT <- '.'
INPUT_DIR <- file.path(PROJECT_ROOT, '00_resources/working_cell_v1')
INPUT_RDS <- file.path(INPUT_DIR, 'myeloid_subclusters.rds')
INPUT_META <- file.path(INPUT_DIR, 'cell_subclusters.csv')
OUTPUT_DIR <- Sys.getenv("POINT47_OUTPUT_DIR"); if (!nzchar(OUTPUT_DIR) || file.exists(OUTPUT_DIR) || !dir.exists(dirname(OUTPUT_DIR))) stop("new output directory required")
mode <- commandArgs(trailingOnly = TRUE)[1]; if (!mode %in% c("smoke", "full")) stop("smoke or full required")




RANDOM_SEED <- 2026
KO_GENE <- 'GPX3'
EXPECTED_CELLS <- 3538
QC_MT_THRESHOLD <- 0.1
QC_MIN_LIBRARY <- 1000
QC_MIN_CELLS <- 25
NET_NUMBER <- if (mode == "smoke") 2L else 10L
NET_CELLS <- if (mode == "smoke") 100L else 500L
NET_COMPONENTS <- 3
NET_SCALE <- TRUE
NET_SYMMETRIC <- FALSE
NET_QUANTILE <- 0.9
TD_K <- 3
TD_MAX_ITER <- 1000
TD_MAX_ERROR <- 1e-5
TD_DECIMAL <- 3
STRICT_LAMBDA <- 0
MA_DIM <- 2

MA_CORES <- 4

NETWORK_PROCESSES <- if (mode == "smoke") 2L else 10L

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
cat('开始时间(UTC)：', format(Sys.time(), tz = 'UTC'), '\n')





x <- readRDS(INPUT_RDS)
m <- read.csv(INPUT_META, stringsAsFactors = FALSE)
if (nrow(m) != EXPECTED_CELLS) {
  stop('细胞注释行数不是 3538，请检查输入文件')
}
if (anyDuplicated(m$barcode) > 0) {
  stop('细胞注释里有重复 barcode')
}
if (!all(m$barcode %in% colnames(x))) {
  stop('细胞注释里有 barcode 不在 Seurat 对象中')
}
counts <- GetAssayData(x, assay = 'RNA', slot = 'counts')[, m$barcode, drop = FALSE]
if (!identical(colnames(counts), m$barcode)) {
  stop('计数矩阵列顺序与细胞注释不一致')
}
if (anyDuplicated(rownames(counts)) > 0) {
  stop('计数矩阵有重复基因名')
}
if (!(KO_GENE %in% rownames(counts))) {
  stop('计数矩阵里找不到 GPX3')
}
if (!all(counts@x >= 0)) {
  stop('计数矩阵出现负值')
}
if (!all(counts@x == floor(counts@x))) {
  stop('计数矩阵出现非整数')
}

rm(x)
invisible(gc())


set.seed(RANDOM_SEED)
input_n <- ncol(counts)
input_genes <- nrow(counts)
input_positive <- sum(counts[KO_GENE, ] > 0)






qc <- scTenifoldKnk:::scQC(counts, mtThreshold = QC_MT_THRESHOLD, minLSize = QC_MIN_LIBRARY)
m <- m[match(colnames(qc), m$barcode), ]
if (anyNA(m$barcode)) {
  stop('QC 后的细胞在注释表里找不到')
}
if (!identical(colnames(qc), m$barcode)) {
  stop('QC 后细胞顺序与注释不一致')
}
keep_gene <- Matrix::rowSums(qc != 0) >= QC_MIN_CELLS
qc <- qc[keep_gene, , drop = FALSE]
if (!(KO_GENE %in% rownames(qc))) {
  stop('基因过滤后 GPX3 被去掉了')
}
if (ncol(qc) < NET_CELLS) {
  stop('QC 后细胞数少于 500')
}
if (anyDuplicated(rownames(qc)) > 0) {
  stop('QC 后有重复基因名')
}
if (mode == "smoke") qc <- qc[c(KO_GENE, head(setdiff(rownames(qc), KO_GENE), 299L)), , drop = FALSE]
qc_positive <- sum(qc[KO_GENE, ] > 0)
gene_number <- nrow(qc)

qinfo <- data.frame(
  mode = 'full_parallel',
  seed = RANDOM_SEED,
  input_cells = input_n,
  input_genes = input_genes,
  input_gpx3_positive = input_positive,
  qc_cells = ncol(qc),
  qc_genes = gene_number,
  qc_gpx3_positive = qc_positive,
  patient_identifiers = length(unique(m$patient)),
  source_supported_identifiers = length(unique(m$patient[m$patient_status %in% c('author_annotation', 'geo_and_author_match')])),
  subclusters = length(unique(m$subcluster)),
  raw_10_network_double_GiB = as.double(gene_number)^2 * NET_NUMBER * 8 / 1024^3
)
write.csv(qinfo, file.path(OUTPUT_DIR, 'qc_summary.csv'), row.names = FALSE)
write.csv(data.frame(gene = rownames(qc)), file.path(OUTPUT_DIR, 'valid_gene_background.csv'), row.names = FALSE)
write.csv(m, file.path(OUTPUT_DIR, 'retained_cell_metadata.csv'), row.names = FALSE)
write.csv(as.data.frame(table(cohort = m$cohort, subcluster = m$subcluster, condition = m$condition)), file.path(OUTPUT_DIR, 'subcluster_counts.csv'), row.names = FALSE)
cat('QC 完成：', ncol(qc), '个细胞，', gene_number, '个基因，GPX3 阳性', qc_positive, '个\n')




memline <- grep('^MemAvailable:', readLines('/proc/meminfo'), value = TRUE)
available_gib <- as.numeric(gsub('[^0-9]', '', memline)) / 1024^2
estimate_gib <- qinfo$raw_10_network_double_GiB * 3
write.csv(data.frame(available_memory_GiB = available_gib, raw_tensor_GiB = qinfo$raw_10_network_double_GiB, planning_factor = 3, planning_GiB = estimate_gib), file.path(OUTPUT_DIR, 'memory_precheck.csv'), row.names = FALSE)
if (!is.finite(available_gib)) {
  stop('读不到服务器可用内存，未启动模型')
}
if (estimate_gib > available_gib * 0.5) {
  stop('可用内存余量不足，未启动模型')
}







sample_matrices <- vector('list', NET_NUMBER)
sample_cells <- vector('list', NET_NUMBER)
for (net_id in seq_len(NET_NUMBER)) {
  picked <- sample(x = seq_len(ncol(qc)), size = NET_CELLS, replace = TRUE)
  sub_matrix <- as.matrix(qc[, picked])
  sub_matrix <- sub_matrix[apply(sub_matrix, 1, sum) > 0, ]
  sample_cells[[net_id]] <- picked
  sample_matrices[[net_id]] <- sub_matrix
  cat('网络', net_id, '：抽到', length(unique(picked)), '个不同细胞，参与建网的基因', nrow(sub_matrix), '个\n')
}
saveRDS(sample_cells, file.path(OUTPUT_DIR, 'network_sampled_cell_index.rds'))






cat('开始并行建网络，进程数', NETWORK_PROCESSES, '，时间(UTC)：', format(Sys.time(), tz = 'UTC'), '\n')
network_results <- mclapply(
  sample_matrices,
  scTenifoldNet::pcNet,
  nComp = NET_COMPONENTS,
  scaleScores = NET_SCALE,
  symmetric = NET_SYMMETRIC,
  q = NET_QUANTILE,
  priorNetwork = NULL,
  verbose = TRUE,
  nCores = 1,
  mc.cores = NETWORK_PROCESSES,
  mc.preschedule = FALSE
)
cat('网络构建结束，时间(UTC)：', format(Sys.time(), tz = 'UTC'), '\n')


gene_list <- rownames(qc)
wt_networks <- vector('list', NET_NUMBER)
for (net_id in seq_len(NET_NUMBER)) {
  one_network <- network_results[[net_id]]
  if (!inherits(one_network, 'dgCMatrix')) {
    print(one_network)
    stop(paste0('第 ', net_id, ' 个网络构建失败，上面是子进程返回的报错'))
  }
  full_network <- matrix(data = 0, nrow = gene_number, ncol = gene_number)
  rownames(full_network) <- gene_list
  colnames(full_network) <- gene_list
  full_network[rownames(one_network), colnames(one_network)] <- as.matrix(one_network)
  wt_networks[[net_id]] <- as(full_network, 'dgCMatrix')
}
rm(network_results)
rm(full_network)
invisible(gc())

saveRDS(wt_networks, file.path(OUTPUT_DIR, 'wt_networks_10.rds'))





cat('开始张量分解，时间(UTC)：', format(Sys.time(), tz = 'UTC'), '\n')
tensor_result <- scTenifoldNet::tensorDecomposition(xList = wt_networks, K = TD_K, maxError = TD_MAX_ERROR, maxIter = TD_MAX_ITER, nDecimal = TD_DECIMAL)
wt <- tensor_result$X
wt <- scTenifoldKnk:::strictDirection(wt, lambda=STRICT_LAMBDA)
wt <- as.matrix(wt)
diag(wt) <- 0
wt <- t(wt)
rm(tensor_result)
rm(wt_networks)
invisible(gc())




ko <- wt
ko[KO_GENE, ] <- 0




cat('开始流形对齐，时间(UTC)：', format(Sys.time(), tz = 'UTC'), '\n')
ma <- scTenifoldNet::manifoldAlignment(wt, ko, d = MA_DIM, nCores = MA_CORES)
dr <- scTenifoldKnk:::dRegulation(ma, KO_GENE)


fit <- list()
fit$tensorNetworks$WT <- Matrix(wt)
fit$tensorNetworks$KO <- Matrix(ko)
fit$manifoldAlignment <- ma
fit$diffRegulation <- dr




wt_matrix <- fit$tensorNetworks$WT
ko_matrix <- fit$tensorNetworks$KO
if (!identical(dimnames(wt_matrix), dimnames(ko_matrix))) {
  stop('WT 与 KO 网络的基因名不一致')
}
ko_row <- match(KO_GENE, rownames(wt_matrix))
changed_other <- wt_matrix[-ko_row, , drop = FALSE] - ko_matrix[-ko_row, , drop = FALSE]
other_max <- max(abs(changed_other))
diagnostic <- data.frame(
  target = KO_GENE,
  original_outgoing_nonzero = sum(wt_matrix[KO_GENE, ] != 0),
  knockout_outgoing_nonzero = sum(ko_matrix[KO_GENE, ] != 0),
  other_max_abs_difference = other_max,
  workers = MA_CORES,
  network_processes = NETWORK_PROCESSES
)
write.csv(diagnostic, file.path(OUTPUT_DIR, 'network_diagnostic.csv'), row.names = FALSE)
write.csv(dr, file.path(OUTPUT_DIR, 'differential_regulation_all.csv'), row.names = FALSE)


keep <- is.finite(dr$Z) & is.finite(dr$p.adj) & abs(dr$Z) > 2 & dr$p.adj < 0.05
selected <- dr[keep, ]
selected <- selected[order(selected$p.adj, -abs(selected$Z), selected$gene), ]
write.csv(selected, file.path(OUTPUT_DIR, 'differential_regulation_selected.csv'), row.names = FALSE)
write.csv(head(selected, 20), file.path(OUTPUT_DIR, 'differential_regulation_top20.csv'), row.names = FALSE)
saveRDS(fit, file.path(OUTPUT_DIR, 'scTenifoldKnk_fit.rds'))

if (diagnostic$original_outgoing_nonzero <= 0) {
  stop('野生型网络中 GPX3 没有出边，敲除无意义')
}
if (diagnostic$knockout_outgoing_nonzero != 0) {
  stop('敲除后 GPX3 仍有出边')
}
if (diagnostic$other_max_abs_difference != 0) {
  stop('敲除改动了 GPX3 以外的边')
}

writeLines(c(
  'scTenifoldKnk 1.0.3 / scTenifoldNet 1.4；参数与原 gpx3_knockout.R full 分支一致。',
  '官方内部 scQC 后显式执行 qc_minCells = 25，再以 qc = FALSE 等价流程计算。',
  '10 个网络的细胞抽样与原包顺序相同，pcNet 编译后端在 10 个进程中并行；其余步骤逐行照抄 scTenifoldKnk()。',
  '敲除复用同一野生型网络，GPX3 出边整行置零；阈值 |Z| > 2 且 BH < 0.05。',
  capture.output(warnings()),
  capture.output(sessionInfo())
), file.path(OUTPUT_DIR, 'diagnostics.txt'))
cat('全部完成，时间(UTC)：', format(Sys.time(), tz = 'UTC'), '\n')
