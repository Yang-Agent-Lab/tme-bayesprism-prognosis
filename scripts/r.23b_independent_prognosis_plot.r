


suppressPackageStartupMessages({
  library(survival)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("用法: Rscript --vanilla r.23b_independent_prognosis_plot.r NEW_OUTPUT_DIR")
}
out_dir <- args[[1]]
if (!dir.exists(out_dir)) stop("输出目录不存在")
bulk_out <- file.path(out_dir, "Bulk")
dir.create(bulk_out, recursive = TRUE, showWarnings = FALSE)

root_dir <- getwd()
tbl_root <- out_dir
rds_root <- out_dir

term_labels <- c(
  rsf_per_10 = "Risk score (per 10 points)",
  age_per_10y = "Age (per 10 years)",
  sexmale = "Male vs female",
  stageII = "Stage II vs I",
  stageIII = "Stage III vs I",
  stageIV = "Stage IV vs I"
)


for (model in c("univariate", "adjusted", "selected")) {
  csv_name <- if (model == "univariate") "univariate_terms.csv" else paste0(model, "_cox.csv")
  d <- read.csv(file.path(tbl_root, csv_name), stringsAsFactors = FALSE)
  d$term <- factor(d$term, levels = rev(d$term))
  d$plabel <- ifelse(d$p < 0.001, "<0.001", sprintf("%.3f", d$p))
  xmax <- max(d$high95) * 1.7
  xmin <- min(d$low95) * 0.8

  p <- ggplot(d, aes(x = HR, y = term)) +
    geom_vline(xintercept = 1, linetype = 2, color = "grey50") +
    geom_errorbarh(aes(xmin = low95, xmax = high95), height = 0.18, linewidth = 0.45) +
    geom_point(size = 2, color = "#2B5C8F") +
    geom_text(aes(x = xmax, label = plabel), size = 3.1, hjust = 1) +
    scale_y_discrete(labels = term_labels) +
    scale_x_log10(limits = c(xmin, xmax * 1.08)) +
    labs(x = "Hazard ratio (95% CI)                                      P", y = NULL) +
    theme_classic(base_size = 9) +
    theme(
      axis.text = element_text(size = 9),
      plot.margin = margin(8, 12, 8, 8)
    )

  for (ext in c("png", "pdf")) {
    out_file <- file.path(bulk_out, paste0(model, "_forest.", ext))
    ggsave(
      out_file,
      plot = p,
      width = 5.71,
      height = 3.8,
      dpi = 600,
      device = if (ext == "pdf") cairo_pdf else "png"
    )
  }
}


for (model in c("adjusted", "selected")) {
  fit <- readRDS(file.path(rds_root, paste0(model, "_cox.rds")))
  ph <- cox.zph(fit)
  n_terms <- nrow(ph$table) - 1L
  for (i in seq_len(n_terms)) {
    term_name <- rownames(ph$table)[[i]]
    for (ext in c("png", "pdf")) {
      out_file <- file.path(bulk_out, paste0(model, "_ph_", term_name, ".", ext))
      if (ext == "png") {
        png(out_file, width = 5.71, height = 3.8, units = "in", res = 600)
      } else {
        cairo_pdf(out_file, width = 5.71, height = 3.8)
      }
      par(cex = 0.95, cex.axis = 1, cex.lab = 1, mar = c(4.5, 5, 2.5, 1))
      plot(ph[i], main = paste(model, term_name), cex.main = 1)
      dev.off()
    }
  }
}

for (term_name in c("rsf_per_10", "age_per_10y", "sex", "stage")) {
  fit <- readRDS(file.path(rds_root, paste0("univariate_", term_name, ".rds")))
  ph <- cox.zph(fit)
  for (ext in c("png", "pdf")) {
    out_file <- file.path(bulk_out, paste0("univariate_ph_", term_name, ".", ext))
    if (ext == "png") png(out_file, width = 5.71, height = 3.8, units = "in", res = 600) else cairo_pdf(out_file, width = 5.71, height = 3.8)
    plot(ph[1], main = paste("univariate", term_name))
    dev.off()
  }
}
cat("POINT23B_PLOT_OK\n")
