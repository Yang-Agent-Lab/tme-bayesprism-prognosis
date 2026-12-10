
library(survival)
library(rms)
library(timeROC)
mode <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(mode %in% c('smoke', 'full'))
root <- Sys.getenv('POINT23_OUTPUT_DIR')
out <- Sys.getenv("POINT24_OUTPUT_DIR"); if (!nzchar(out) || !dir.exists(out)) stop("output directory required")
d <- read.csv(file.path(root, 'patient_clinical_join.csv'))
d$stage <- factor(d$stage, levels = c('I', 'II', 'III', 'IV'))
d <- d[complete.cases(d[, c('rsf_per_10', 'age_per_10y', 'stage')]), ]
if (mode == 'smoke') {
  keep <- integer()
  for (level in levels(d$stage)) {
    keep <- c(keep, head(which(d$stage == level & d$event == 1), 10), head(which(d$stage == level & d$event == 0), 10))
  }
  keep <- c(keep, tail(order(d$os_days), 15))
  d <- d[unique(keep), ]
}
stopifnot(length(unique(d$event)) == 2, all(levels(d$stage) %in% as.character(d$stage)))

spec <- read.csv(file.path(root, 'selected_cox.csv'))
uni <- read.csv(file.path(root, 'univariate_terms.csv'))
uniph <- read.csv(file.path(root, 'univariate_ph.csv'))
adjph <- read.csv(file.path(root, 'selected_ph.csv'))
stopifnot(uni$p[uni$term == 'rsf_per_10'] < 0.05, spec$p[spec$term == 'rsf_per_10'] < 0.05, uniph$p[uniph$model == 'rsf_per_10' & uniph$term == 'rsf_per_10'] > 0.05, adjph$p[adjph$term == 'rsf_per_10'] > 0.05)
label(d$rsf_per_10) <- 'Risk score (per 10 points)'
label(d$age_per_10y) <- 'Age (10 years)'
label(d$stage) <- 'Pathological stage'
dd <- datadist(d)
options(datadist = 'dd')
fit <- cph(Surv(os_days, event) ~ rsf_per_10 + age_per_10y + stage, data = d, x = TRUE, y = TRUE, surv = TRUE, time.inc = 365.25)
saveRDS(fit, file.path(out, 'nomogram_cox.rds'))
write.csv(data.frame(n = nrow(d), events = sum(d$event), variables = 'rsf_per_10, age_per_10y, stage', risk_score_in_model = TRUE), file.path(out, 'nomogram_model_flow.csv'), row.names = FALSE)
survfun <- Survival(fit)
lp_grid <- seq(-10, 10, length.out = 20001)
surv_1 <- approxfun(lp_grid, as.vector(survfun(times = 365.25, lp = lp_grid)), rule = 2)
surv_3 <- approxfun(lp_grid, as.vector(survfun(times = 1095.75, lp = lp_grid)), rule = 2)
surv_5 <- approxfun(lp_grid, as.vector(survfun(times = 1826.25, lp = lp_grid)), rule = 2)
nom <- nomogram(fit, lp = TRUE, fun = list(surv_1, surv_3, surv_5), funlabel = c('1-year survival', '3-year survival', '5-year survival'), fun.at = list(c(0.5, 0.7, 0.85, 0.95), c(0.2, 0.4, 0.6, 0.8, 0.9), c(0.1, 0.3, 0.5, 0.7, 0.9)))
for (ext in c('png','pdf')) {
  if (ext == 'png') png(file.path(out, 'nomogram.png'), width = 9, height = 5, units = 'in', res = 600) else cairo_pdf(file.path(out, 'nomogram.pdf'), width = 9, height = 5)
  plot(nom)
  dev.off()
}
grid <- expand.grid(rsf_per_10 = median(d$rsf_per_10), age_per_10y = seq(4, 9), stage = factor(c('I', 'II', 'III', 'IV'), levels = c('I', 'II', 'III', 'IV')))
for (t in c(365.25, 1095.75, 1826.25)) {
  grid[[paste0('survival_', t, '_days')]] <- as.vector(survest(fit, newdata = grid, times = t)$surv)
}
write.csv(grid, file.path(out, 'nomogram_survival_lookup.csv'), row.names = FALSE)

at <- c(365.25, 1095.75, 1826.25)
years <- c(1, 3, 5)
B <- 100
m <- max(10, floor(nrow(d) / 5))
if (mode == 'smoke') B <- 5
if (mode == 'smoke') m <- 10
set.seed(2026)
lp <- as.vector(predict(fit, newdata = d, type = 'lp'))
roc <- timeROC(T = d$os_days, delta = d$event, marker = lp, cause = 1, weighting = 'marginal', times = at, iid = FALSE)
roc_table <- data.frame(year = years, days = at, auc = roc$AUC, events_by_time = 0, at_risk = 0)
for (i in seq_along(at)) {
  t <- at[i]
  roc_table$events_by_time[i] <- sum(d$event == 1 & d$os_days <= t)
  roc_table$at_risk[i] <- sum(d$os_days >= t)
  fit_time <- cph(Surv(os_days, event) ~ rsf_per_10 + age_per_10y + stage, data = d, x = TRUE, y = TRUE, surv = TRUE, time.inc = t)
  stopifnot(max(abs(coef(fit_time) - coef(fit))) < 1e-8)
  cal <- calibrate(fit_time, cmethod = 'KM', method = 'boot', u = t, m = m, B = B)
  write.csv(as.matrix(unclass(cal)), file.path(out, paste0('calibration_', years[i], 'y.csv')))
  for (ext in c('png','pdf')) {
    fn <- file.path(out, paste0('calibration_', years[i], 'y.', ext))
    if (ext == 'png') png(fn, width = 6, height = 5, units = 'in', res = 600) else cairo_pdf(fn, width = 6, height = 5)
    plot(cal, xlab = 'Predicted survival', ylab = 'Observed survival', subtitles = FALSE)
    abline(0, 1, lty = 2)
    dev.off()
  }
  pred <- 1 - as.vector(survest(fit, newdata = d, times = t)$surv)
  thresholds <- seq(0.05, 0.5, by = 0.01)
  curves <- data.frame(threshold = thresholds, model = NA_real_, treat_all = NA_real_, treat_none = 0, n_selected = 0, na_reason = '')
  km_all <- survfit(Surv(os_days, event) ~ 1, data = d)
  s_all <- summary(km_all, times = t, extend = FALSE)$surv
  if (length(s_all) == 1) curves$treat_all <- 1 - s_all - s_all * thresholds / (1 - thresholds)
  for (j in seq_along(thresholds)) {
    high <- pred >= thresholds[j]
    curves$n_selected[j] <- sum(high)
    if (sum(high) == 0) curves$model[j] <- 0
    if (sum(high) > 0) {
      km_high <- survfit(Surv(os_days, event) ~ 1, data = d[high, ])
      s_high <- summary(km_high, times = t, extend = FALSE)$surv
      if (length(s_high) == 1) curves$model[j] <- mean(high) * (1 - s_high - s_high * thresholds[j] / (1 - thresholds[j]))
      if (length(s_high) == 0) curves$na_reason[j] <- 'selected follow-up ends before time point'
    }
  }
  write.csv(curves, file.path(out, paste0('decision_curve_', years[i], 'y.csv')), row.names = FALSE)
  for (ext in c('png','pdf')) {
    fn <- file.path(out, paste0('decision_curve_', years[i], 'y.', ext))
    if (ext == 'png') png(fn, width = 6, height = 5, units = 'in', res = 600) else cairo_pdf(fn, width = 6, height = 5)
    matplot(curves$threshold, curves[, c('model', 'treat_all', 'treat_none')], type = 'l', lty = 1, lwd = 2, col = c('#bd473f', '#376da5', 'black'), xlab = 'Threshold probability', ylab = 'Net benefit')
    legend('topright', legend = c('Model', 'Treat all', 'Treat none'), col = c('#bd473f', '#376da5', 'black'), lwd = 2, bty = 'n')
    dev.off()
  }
}
write.csv(roc_table, file.path(out, 'nomogram_time_roc.csv'), row.names = FALSE)
for (ext in c('png','pdf')) {
if (ext == 'png') png(file.path(out, 'nomogram_time_roc.png'), width = 6, height = 5, units = 'in', res = 600) else cairo_pdf(file.path(out, 'nomogram_time_roc.pdf'), width = 6, height = 5)
plot(roc, time = at[1], col = '#376da5', lwd = 2, title = FALSE)
plot(roc, time = at[2], col = '#bd473f', lwd = 2, add = TRUE)
plot(roc, time = at[3], col = '#52965c', lwd = 2, add = TRUE)
abline(0, 1, lty = 2, col = 'grey')
legend('bottomright', legend = paste(c('1 year', '3 years', '5 years'), 'AUC', round(roc$AUC, 3)), col = c('#376da5', '#bd473f', '#52965c'), lwd = 2, bty = 'n')
dev.off()
}
writeLines(c(paste('seed', 2026), paste('bootstrap_requested', B), paste('calibration_group_size', m), 'DCA: subgroup Kaplan-Meier death probability at each threshold; net benefit = fraction high * [1-S(t) - S(t)*threshold/(1-threshold)].', 'Apparent training cohort; risk score included.', capture.output(warnings()), capture.output(sessionInfo())), file.path(out, 'nomogram_diagnostics.txt'))
