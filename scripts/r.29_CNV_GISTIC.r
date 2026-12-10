library(ggplot2)
root <- "."
args <- commandArgs(trailingOnly=TRUE)
default_out <- file.path(normalizePath(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1]))), "29_CNV_GISTIC/Bulk")
out <- if (length(args) && nzchar(args[1])) args[1] else Sys.getenv("OUTPUT_DIR", unset=default_out)
if (!nzchar(out)) out <- default_out
s <- read.csv(file.path(root, "21_risk_model_TCGA/Bulk/01.TCGA_rsf_patient_scores.csv"))
d <- read.csv(file.path(root, "00_resources/bulk_inputs/patient_cnv_fraction.csv"))
stopifnot(nrow(s) == 587, !anyDuplicated(s$patient_id), !anyDuplicated(d$patient_id), sum(s$risk_group == "High") == 187, sum(s$risk_group == "Low") == 400)
d$risk_group <- NULL
idx <- match(d$patient_id, s$patient_id)
d <- d[!is.na(idx), ]
idx <- idx[!is.na(idx)]
stopifnot(all(d$sample_id == s$sample_id[idx]))
d$risk_group <- s$risk_group[idx]
d$rsf_score <- s$rsf_score[idx]
write.csv(d, file.path(out, "patient_cnv_fraction.csv"), row.names = FALSE)
write.csv(data.frame(risk_patients = nrow(s), cnv_patients = nrow(d), high_n = sum(d$risk_group == "High"), low_n = sum(d$risk_group == "Low")), file.path(out, "cohort_flow.csv"), row.names = FALSE)
metrics <- c("gain_fraction", "loss_fraction")
tests <- data.frame(metric = metrics, high_n = sum(d$risk_group == "High"), low_n = sum(d$risk_group == "Low"), high_median = NA_real_, low_median = NA_real_, p = NA_real_)
long <- data.frame(group = character(), metric = character(), value = numeric())
for (i in seq_along(metrics)) {
  v <- d[[metrics[i]]]
  tests$high_median[i] <- median(v[d$risk_group == "High"], na.rm = TRUE)
  tests$low_median[i] <- median(v[d$risk_group == "Low"], na.rm = TRUE)
  tests$p[i] <- wilcox.test(v[d$risk_group == "High"], v[d$risk_group == "Low"], exact = FALSE)$p.value
  long <- rbind(long, data.frame(group = d$risk_group, metric = metrics[i], value = v))
}
tests$padj <- p.adjust(tests$p, method = "BH")
write.csv(tests, file.path(out, "wilcoxon_cnv.csv"), row.names = FALSE)
long$group <- factor(long$group, levels = c("Low", "High"))
p <- ggplot(long, aes(group, value, fill = group)) + geom_violin(trim = TRUE) + geom_boxplot(width = 0.15, outlier.size = 0.2) + facet_wrap(~metric) + scale_fill_manual(values = c(Low = "#376DA5", High = "#BD6A25")) + labs(x = "", y = "Fraction of common gene loci", fill = "Risk group") + theme_classic()
png(file.path(out, "Fig21b_GISTIC.png"), width = 8, height = 5, units = "in", res = 600, type = "cairo")
print(p)
dev.off()
cairo_pdf(file.path(out, "Fig21b_GISTIC.pdf"), width = 8, height = 5)
print(p)
dev.off()
