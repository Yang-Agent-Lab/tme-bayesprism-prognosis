


suppressPackageStartupMessages(library(survival))


args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || !args[[1]] %in% c("smoke", "full")) {
  stop("用法: Rscript --vanilla r.19c_cox_ph_plot.r smoke|full NEW_OUTPUT_DIR")
}
mode <- args[[1]]
out_dir <- args[[2]]
if (file.exists(out_dir) || dir.exists(out_dir)) {
  stop("输出目录已存在，拒绝覆盖")
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

root_dir <- getwd()


fits <- readRDS(file.path(root_dir, "19_cox_lasso/13.ph_objects_reproduced.rds"))
ph_tbl <- read.csv(file.path(root_dir, "19_cox_lasso/07.cox_ph_all.csv"), stringsAsFactors = FALSE)
selected <- c("COLEC12", "GPX3", "IGF1")
stopifnot(identical(names(fits), selected))

for (g in selected) {
  ref_p <- ph_tbl$ph_p[ph_tbl$symbol == g]
  obj_p <- unname(fits[[g]]$table[1, "p"])
  stopifnot(length(ref_p) == 1L, abs(ref_p - obj_p) < 1e-12)
}


png(
  filename = file.path(out_dir, "Fig14b.png"),
  width = 1713,
  height = 1620,
  res = 300,
  pointsize = 12,
  type = "cairo"
)
par(mfrow = c(3, 1), oma = c(0.4, 2.5, 0.3, 0.3))
par(
  cex = 1,
  mar = c(3.1, 3.6, 1.8, 0.8),
  mgp = c(1.8, 0.55, 0),
  cex.axis = 0.75,
  cex.lab = 0.75,
  cex.main = 0.85,
  las = 1
)
for (g in selected) {
  plot(
    fits[[g]],
    var = 1,
    main = g,
    xlab = "Time (days)",
    ylab = "",
    col = "#1f2937"
  )
  abline(h = 0, col = "grey60", lty = 2)
}
mtext(
  text = "Scaled Schoenfeld residuals",
  side = 2,
  outer = TRUE,
  line = 0.6,
  cex = 0.75,
  las = 0
)
dev.off()


pdf(
  file = file.path(out_dir, "Fig14b.pdf"),
  width = 5.71,
  height = 5.4,
  pointsize = 12,
  family = "sans",
  useDingbats = FALSE
)
par(mfrow = c(3, 1), oma = c(0.4, 2.5, 0.3, 0.3))
par(
  cex = 1,
  mar = c(3.1, 3.6, 1.8, 0.8),
  mgp = c(1.8, 0.55, 0),
  cex.axis = 0.75,
  cex.lab = 0.75,
  cex.main = 0.85,
  las = 1
)
for (g in selected) {
  plot(
    fits[[g]],
    var = 1,
    main = g,
    xlab = "Time (days)",
    ylab = "",
    col = "#1f2937"
  )
  abline(h = 0, col = "grey60", lty = 2)
}
mtext(
  text = "Scaled Schoenfeld residuals",
  side = 2,
  outer = TRUE,
  line = 0.6,
  cex = 0.75,
  las = 0
)
dev.off()

cat("PLOT_OK", mode, "Frozen PH objects verified:", paste(selected, collapse = ", "), "\n")
