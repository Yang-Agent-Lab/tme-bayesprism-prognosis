library(ggplot2)
args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) args[1] else "./46_molecular_dynamics"
dirs <- c("analysis_COLEC12_COLEC12_NATAMYCIN", "analysis_GPX3_GPX3_PERAMIVIR")
labels <- c("COLEC12-Natamycin", "GPX3-Peramivir")
files <- c("rmsd.xvg", "rmsf.xvg", "sasa_total.xvg", "hbond_num.xvg")
outputs <- c("01.RMSD_plot", "02.RMSF_plot", "03.SASA_plot", "04.hbonds_plot")
xlabels <- c("Time (ns)", "Residue", "Time (ps)", "Time (ps)")
ylabels <- c("RMSD (nm)", "RMSF (nm)", "SASA (nm^2)", "Hydrogen bonds")
if (any(file.exists(file.path(root, paste0(rep(outputs, each = 2), rep(c(".png", ".pdf"), 4)))))) stop("输出图已存在，请传入新的输出目录")
for (i in seq_along(files)) {
  a_lines <- readLines(file.path(root, dirs[1], files[i]), warn = FALSE)
  b_lines <- readLines(file.path(root, dirs[2], files[i]), warn = FALSE)
  a <- read.table(text = a_lines[!grepl("^\\s*[@#]", a_lines)], fill = TRUE)[, 1:2]
  b <- read.table(text = b_lines[!grepl("^\\s*[@#]", b_lines)], fill = TRUE)[, 1:2]
  names(a) <- names(b) <- c("x", "y")
  a$group <- labels[1]
  b$group <- labels[2]
  dat <- rbind(a, b)
  dat$x <- as.numeric(dat$x)
  dat$y <- as.numeric(dat$y)
  p <- ggplot(dat, aes(x = x, y = y, colour = group)) + geom_line(linewidth = 0.3) + labs(x = xlabels[i], y = ylabels[i], colour = NULL) + theme_bw() + theme(legend.position = "top")
  ggsave(file.path(root, paste0(outputs[i], ".png")), p, width = 7, height = 5, dpi = 600)
  ggsave(file.path(root, paste0(outputs[i], ".pdf")), p, width = 7, height = 5)
}
