
library(survival)
library(jsonlite)
mode <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(mode %in% c('smoke', 'full'))
root <- '.'
run <- file.path(root, '00_resources/clinical')
out <- Sys.getenv("POINT23_OUTPUT_DIR"); if (!nzchar(out) || !dir.exists(out)) stop("output directory required")
score <- read.csv(file.path(root, '21_risk_model_TCGA/Bulk/01.TCGA_rsf_patient_scores.csv'), check.names = FALSE)
clinical <- read.csv(file.path(root, '00_resources/clinical/clinical_eligibility.csv'), check.names = FALSE, stringsAsFactors = FALSE)
gdc <- fromJSON(file.path(run, 'gdc_demographic.json'), flatten = TRUE)$data$hits
stopifnot(nrow(score) == 587, sum(score$event) == 120, !anyDuplicated(score$patient_id), !anyDuplicated(score$sample_id))
stopifnot(!anyDuplicated(gdc$submitter_id))
key <- paste(clinical$patient, clinical$sample, sep = '|')
stopifnot(!anyDuplicated(key))
idx <- match(paste(score$patient_id, score$sample_id, sep = '|'), key)
stopifnot(!anyNA(idx))
clinical <- clinical[idx, ]
sex_idx <- match(score$patient_id, gdc$submitter_id)
stopifnot(!anyNA(sex_idx))
stopifnot(all(score$os_days == clinical$os_days_v2), all(score$event == clinical$os_event_v2))
stopifnot(all(score$os_days > 0), all(score$event %in% c(0, 1)))

age <- suppressWarnings(as.numeric(clinical$age_at_diagnosis_days)) / 365.25
sex <- gdc$demographic.sex_at_birth[sex_idx]
sex[!sex %in% c('female', 'male')] <- NA
stage_raw <- toupper(trimws(clinical$stage))
stage <- rep(NA_character_, length(stage_raw))
stage[grepl('^STAGE I([ABC])?$', stage_raw)] <- 'I'
stage[grepl('^STAGE II([ABC])?$', stage_raw)] <- 'II'
stage[grepl('^STAGE III([ABC])?$', stage_raw)] <- 'III'
stage[grepl('^STAGE IV([ABC])?$', stage_raw)] <- 'IV'
d <- data.frame(patient_id = score$patient_id, sample_id = score$sample_id, os_days = score$os_days, event = score$event, rsf_score = score$rsf_score, risk_group = score$risk_group, rsf_per_10 = score$rsf_score / 10, age_per_10y = age / 10, sex = factor(sex, levels = c('female', 'male')), stage = factor(stage, levels = c('I', 'II', 'III', 'IV')))
stopifnot(sum(d$risk_group == 'High') == 187, sum(d$risk_group == 'Low') == 400)
write.csv(data.frame(variable = c('risk','age','sex_at_birth','stage','grade'), missing = c(sum(is.na(d$rsf_score)), sum(is.na(d$age_per_10y)), sum(is.na(d$sex)), sum(is.na(d$stage)), nrow(d)), note = c('per 10 points', 'per 10 years, age days / 365.25', 'female reference', 'AJCC I reference; subspecific stages collapsed', 'GDC diagnosis grade unavailable')), file.path(out, 'missingness.csv'), row.names = FALSE)
write.csv(d, file.path(out, 'patient_clinical_join.csv'), row.names = FALSE)
if (mode == 'smoke') {
  keep <- integer()
  for (level in levels(d$stage)) {
    keep <- c(keep, head(which(d$stage == level & d$event == 1), 5), head(which(d$stage == level & d$event == 0), 5))
  }
  d <- d[unique(keep), ]
}
stopifnot(length(unique(d$event)) == 2, length(unique(d$risk_group)) == 2, all(levels(d$stage) %in% as.character(d$stage)))

variables <- c('rsf_per_10', 'age_per_10y', 'sex', 'stage')
rows <- list()
tests <- list()
phrows <- list()
for (v in variables) {
  use <- !is.na(d[[v]])
  x <- d[use, ]
  formula <- reformulate(v, response = 'Surv(os_days, event)')
  fit <- coxph(formula, data = x, ties = 'efron', x = TRUE, y = TRUE, model = TRUE)
  sm <- summary(fit)
  ph <- cox.zph(fit)
  co <- sm$coefficients
  ci <- sm$conf.int
  rows[[v]] <- data.frame(variable = v, term = rownames(co), n = nrow(x), events = sum(x$event), HR = ci[, 'exp(coef)'], low95 = ci[, 'lower .95'], high95 = ci[, 'upper .95'], p = co[, 'Pr(>|z|)'], row.names = NULL)
  tests[[v]] <- data.frame(variable = v, n = nrow(x), events = sum(x$event), joint_p = unname(sm$logtest['pvalue']), ph_p = ph$table[1, 'p'])
  phrows[[v]] <- data.frame(model = v, term = rownames(ph$table), ph$table, row.names = NULL)
  saveRDS(fit, file.path(out, paste0('univariate_', v, '.rds')))
}
univ <- do.call(rbind, rows)
test <- do.call(rbind, tests)
write.csv(univ, file.path(out, 'univariate_terms.csv'), row.names = FALSE)
write.csv(test, file.path(out, 'univariate_joint_tests.csv'), row.names = FALSE)
write.csv(do.call(rbind, phrows), file.path(out, 'univariate_ph.csv'), row.names = FALSE)

selected <- test$variable[test$joint_p < 0.05 & test$ph_p > 0.05]
write.csv(data.frame(variable = test$variable, selected = test$variable %in% selected), file.path(out, 'selected_variables.csv'), row.names = FALSE)
if (length(selected)) {
  use <- complete.cases(d[, selected, drop = FALSE])
  selected_data <- d[use, ]
  selected_formula <- reformulate(selected, response = 'Surv(os_days, event)')
  selected_fit <- coxph(selected_formula, data = selected_data, ties = 'efron', x = TRUE, y = TRUE, model = TRUE)
  saveRDS(selected_fit, file.path(out, 'selected_cox.rds'))
  ph <- cox.zph(selected_fit)
  write.csv(data.frame(term = rownames(ph$table), ph$table, row.names = NULL), file.path(out, 'selected_ph.csv'), row.names = FALSE)
  sm <- summary(selected_fit)
  write.csv(data.frame(term = rownames(sm$coefficients), HR = sm$conf.int[, 'exp(coef)'], low95 = sm$conf.int[, 'lower .95'], high95 = sm$conf.int[, 'upper .95'], p = sm$coefficients[, 'Pr(>|z|)'], row.names = NULL), file.path(out, 'selected_cox.csv'), row.names = FALSE)
  write.csv(data.frame(n = nrow(selected_data), events = sum(selected_data$event), variables = paste(selected, collapse = ', ')), file.path(out, 'selected_model_flow.csv'), row.names = FALSE)
}
use <- complete.cases(d[, c('rsf_per_10', 'age_per_10y', 'sex', 'stage')])
adj_data <- d[use, ]
adj_fit <- coxph(Surv(os_days, event) ~ rsf_per_10 + age_per_10y + sex + stage, data = adj_data, ties = 'efron', x = TRUE, y = TRUE, model = TRUE)
sm <- summary(adj_fit)
ph <- cox.zph(adj_fit)
write.csv(data.frame(term = rownames(sm$coefficients), HR = sm$conf.int[, 'exp(coef)'], low95 = sm$conf.int[, 'lower .95'], high95 = sm$conf.int[, 'upper .95'], p = sm$coefficients[, 'Pr(>|z|)'], row.names = NULL), file.path(out, 'adjusted_cox.csv'), row.names = FALSE)
write.csv(data.frame(term = rownames(ph$table), ph$table, row.names = NULL), file.path(out, 'adjusted_ph.csv'), row.names = FALSE)
write.csv(data.frame(n = nrow(adj_data), events = sum(adj_data$event), excluded = nrow(d) - nrow(adj_data)), file.path(out, 'adjusted_model_flow.csv'), row.names = FALSE)
saveRDS(adj_fit, file.path(out, 'adjusted_cox.rds'))

write.csv(as.data.frame(table(stage = d$stage, event = d$event, useNA = 'ifany')), file.path(out, 'stage_event_counts.csv'), row.names = FALSE)
write.csv(as.data.frame(table(sex = d$sex, event = d$event, useNA = 'ifany')), file.path(out, 'sex_event_counts.csv'), row.names = FALSE)
writeLines(c(paste('mode', mode), paste('patients', nrow(d)), paste('events', sum(d$event)), paste('selected', paste(selected, collapse = ',')), capture.output(warnings()), capture.output(sessionInfo())), file.path(out, 'diagnostics.txt'))
