library(randomForestSRC)
library(survival)
library(survminer)
library(timeROC)
library(ggplot2)
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args) >= 1) args[1] else "22_risk_external_validation/Bulk"
model_path <- if (length(args) >= 2) args[2] else "21_risk_model_TCGA/Bulk/rsf_fit.rds"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
ext <- read.csv("22_risk_external_validation/Bulk/inputs/GSE17537_patient_scores.csv", check.names = FALSE)
fit <- readRDS(model_path)
ext$rsf_score <- predict(fit, newdata = ext)$predicted
times <- c(365.25, 1095.75, 1826.25)
roc <- timeROC(T = ext$os_days, delta = ext$event, marker = ext$rsf_score, cause = 1, weighting = "marginal", times = times)
cut <- surv_cutpoint(ext, time = "os_days", event = "event", variables = "rsf_score")$cutpoint$cutpoint[1]
ext$risk_group <- factor(ifelse(ext$rsf_score > cut, "High", "Low"), levels = c("Low", "High"))
med <- median(ext$rsf_score, na.rm = TRUE)
ext$median_group <- factor(ifelse(ext$rsf_score > med, "High", "Low"), levels = c("Low", "High"))
sd_best <- survdiff(Surv(os_days, event) ~ risk_group, data = ext)
sd_median <- survdiff(Surv(os_days, event) ~ median_group, data = ext)
p_best <- pchisq(sd_best$chisq, df = length(sd_best$n) - 1, lower.tail = FALSE)
p_median <- pchisq(sd_median$chisq, df = length(sd_median$n) - 1, lower.tail = FALSE)
write.csv(data.frame(year = c(1, 3, 5), days = times, AUC = roc$AUC), file.path(out, "01.GSE17537_timeROC.csv"), row.names = FALSE)
write.csv(ext, file.path(out, "02.GSE17537_rsf_patient_scores.csv"), row.names = FALSE)
write.csv(data.frame(n = nrow(ext), cutpoint = cut, logrank_p = p_best, median_cutpoint = med, median_logrank_p = p_median, auc_1y = roc$AUC[1], auc_3y = roc$AUC[2], auc_5y = roc$AUC[3]), file.path(out, "03.GSE17537_rsf_summary.csv"), row.names = FALSE)
roc_data <- data.frame(FP = as.vector(roc$FP), TP = as.vector(roc$TP), year = rep(c("1 year", "3 years", "5 years"), each = nrow(roc$FP)))
labels <- paste0(c("1 year", "3 years", "5 years"), " (AUC = ", sprintf("%.3f", roc$AUC), ")")
roc_plot <- ggplot(roc_data, aes(FP, TP, colour = year)) + geom_line(linewidth = 0.8, na.rm = TRUE) + geom_abline(linetype = "dashed", colour = "grey60") + scale_colour_manual(values = c("#3478b9", "#df8631", "#8052a4"), labels = labels) + labs(x = "False positive rate", y = "True positive rate", colour = NULL) + coord_equal() + theme_classic() + theme(legend.position = c(0.72, 0.22))
km <- survfit(Surv(os_days, event) ~ risk_group, data = ext)
p_text <- if (p_best < 0.001) "Log-rank P < 0.001" else paste0("Log-rank P = ", signif(p_best, 3))
km_plot <- ggsurvplot(km, data = ext, risk.table = FALSE, palette = c("#3478b9", "#d84a4a"), legend.title = "Risk", legend.labs = c("Low", "High"), legend = "top", pval = p_text, xlab = "Time (days)", ylab = "Survival probability", ggtheme = theme_classic())$plot
for (i in seq_along(c("GSE17537_ROC", "GSE17537_KM"))) {
  name <- c("GSE17537_ROC", "GSE17537_KM")[i]
  plot <- list(roc_plot, km_plot)[[i]]
  ggsave(file.path(out, paste0(name, ".png")), plot = plot, width = 5.6, height = 5, dpi = 600, device = "png")
  ggsave(file.path(out, paste0(name, ".pdf")), plot = plot, width = 5.6, height = 5, device = cairo_pdf)
}
