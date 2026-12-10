
library(jsonlite)
mode <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(mode %in% c('smoke', 'full'))
run <- './00_resources/bulk_inputs/protein_domain'
out <- Sys.getenv("POINT42_OUTPUT_DIR"); if (!nzchar(out) || file.exists(out) || !dir.exists(dirname(out))) stop("new output directory required"); if (!dir.create(out)) stop("cannot create output")
cohort_all <- unlist(fromJSON(file.path(run, 'cbio_sequenced.json'), simplifyVector = FALSE)$sampleIds)
stopifnot(length(cohort_all) == 534, !anyDuplicated(cohort_all))
score <- read.csv('./21_risk_model_TCGA/Bulk/01.TCGA_rsf_patient_scores.csv')
stopifnot(nrow(score) == 587, !anyDuplicated(score$patient_id), !anyDuplicated(substr(score$sample_id, 1, 15)))
cohort <- intersect(cohort_all, substr(score$sample_id, 1, 15))
genes <- c('COLEC12', 'GPX3')
ids <- c('81035', '2878')
old_prot <- c('NP_569057.1', 'NP_002075.2')
new_prot <- c('NP_569057.2', 'NP_002075.2')
old_rna <- c('NM_130386.2', 'NM_002084.3')
if (mode == 'smoke') {
  genes <- genes[1]
  ids <- ids[1]
  old_prot <- old_prot[1]
  new_prot <- new_prot[1]
  old_rna <- old_rna[1]
}

summary <- data.frame()
for (i in seq_along(genes)) {
  gene <- genes[i]
  u <- fromJSON(file.path(run, paste0('uniprot_', gene, '.json')), simplifyVector = FALSE)$results[[1]]
  canonical <- u$sequence$value
  old <- paste(readLines(file.path(run, paste0(old_prot[i], '.fasta')))[-1], collapse = '')
  new <- paste(readLines(file.path(run, paste0(new_prot[i], '.fasta')))[-1], collapse = '')
  stopifnot(nchar(old) == nchar(new), identical(new, canonical))
  differences <- which(strsplit(old, '')[[1]] != strsplit(new, '')[[1]])
  domains <- data.frame(gene = character(), accession = character(), name = character(), start = integer(), end = integer(), source = character())
  for (v in u$features) {
    if (v$type == 'Domain') domains <- rbind(domains, data.frame(gene = gene, accession = u$primaryAccession, name = v$description, start = v$location$start$value, end = v$location$end$value, source = 'UniProt'))
  }
  pfam <- fromJSON(file.path(run, paste0('interpro_pfam_', u$primaryAccession, '.json')), simplifyVector = FALSE)$results
  for (entry in pfam) {
    for (protein in entry$proteins) {
      for (location in protein$entry_protein_locations) {
        for (fragment in location$fragments) {
          domains <- rbind(domains, data.frame(gene = gene, accession = u$primaryAccession, name = paste(entry$metadata$accession, entry$metadata$name), start = fragment$start, end = fragment$end, source = 'InterPro Pfam'))
        }
      }
    }
  }
  write.csv(domains, file.path(out, paste0(gene, '_domains.csv')), row.names = FALSE)
  plot_domains <- domains[domains$source == 'UniProt', ]
  if (!nrow(plot_domains)) plot_domains <- domains[domains$source == 'InterPro Pfam', ]
  dat <- fromJSON(file.path(run, paste0('cbio_mutations_', ids[i], '.json')), simplifyVector = TRUE)
  stopifnot(all(dat$ncbiBuild == 'GRCh37'), all(dat$sampleId %in% cohort_all), all(dat$refseqMrnaId == old_rna[i]))
  dat <- dat[dat$sampleId %in% cohort, ]
  if (mode == 'smoke') dat <- head(dat, 5)
  
  event <- dat[, c('sampleId', 'patientId', 'proteinChange', 'mutationType', 'ncbiBuild', 'refseqMrnaId', 'proteinPosStart', 'proteinPosEnd', 'chr', 'startPosition', 'endPosition', 'referenceAllele', 'variantAllele')]
  event$position_text <- suppressWarnings(as.integer(sub('^[A-Z]([0-9]+).*$', '\\1', event$proteinChange)))
  event$aa_text <- substr(event$proteinChange, 1, 1)
  event$aa_old <- NA_character_
  event$aa_canonical <- NA_character_
  event$mapping_status <- 'unmapped'
  for (j in seq_len(nrow(event))) {
    pos <- event$position_text[j]
    if (is.finite(pos) && pos >= 1 && pos <= nchar(canonical)) {
      event$aa_old[j] <- substr(old, pos, pos)
      event$aa_canonical[j] <- substr(canonical, pos, pos)
      if (event$aa_text[j] == event$aa_old[j] && event$aa_text[j] == event$aa_canonical[j] && pos == event$proteinPosStart[j]) event$mapping_status[j] <- 'verified_at_position'
      if (event$aa_text[j] == event$aa_old[j] && event$aa_text[j] == event$aa_canonical[j] && pos != event$proteinPosStart[j]) event$mapping_status[j] <- 'position_field_disagrees'
    }
  }
  write.csv(event, file.path(out, paste0(gene, '_mutation_mapping.csv')), row.names = FALSE)
  verified <- event[event$mapping_status == 'verified_at_position', ]
  frequency <- as.data.frame(table(verified$position_text))
  frequency$position <- as.integer(as.character(frequency$Var1))
  
  svg(file.path(out, paste0(gene, '_protein_mutations.svg')), width = 10, height = 4, family = 'Noto Serif CJK SC')
  ymax <- max(c(frequency$Freq, 1))
  plot(c(1, nchar(canonical)), c(-0.7, ymax + 0.8), type = 'n', xlab = 'Canonical protein position (amino acids)', ylab = 'Events at position', main = paste(gene, u$primaryAccession))
  abline(h = 0, col = 'grey50')
  if (nrow(plot_domains)) {
    for (j in seq_len(nrow(plot_domains))) {
      rect(plot_domains$start[j], -0.5, plot_domains$end[j], -0.1, col = '#a4bfd0', border = '#376da5')
      text((plot_domains$start[j] + plot_domains$end[j]) / 2, -0.3, labels = j, cex = 0.55)
    }
    legend('topleft', legend = paste(seq_len(nrow(plot_domains)), plot_domains$name, paste0('(', plot_domains$start, '-', plot_domains$end, ')')), bty = 'n', cex = 0.55)
  }
  if (nrow(frequency)) {
    segments(frequency$position, 0, frequency$position, frequency$Freq, col = '#bd473f')
    points(frequency$position, frequency$Freq, pch = 21, bg = '#bd473f', cex = 1.1)
  }
  dev.off()
  summary <- rbind(summary, data.frame(gene = gene, accession = u$primaryAccession, canonical_length = nchar(canonical), study_sequenced = length(cohort_all), matched_risk_primary_code = length(cohort), risk_patients_unmatched = nrow(score) - length(cohort), event_records = nrow(event), affected_patients = length(unique(event$patientId)), mapped_events = nrow(verified), not_mapped = nrow(event) - nrow(verified), old_new_sequence_differences = paste(differences, collapse = ',')))
}
write.csv(summary, file.path(out, 'summary.csv'), row.names = FALSE)
writeLines(c('Source: cBioPortal COADREAD TCGA PanCancer Atlas 2018 mutation profile and sequenced sample list; tumour genome GRCh37. Matched to frozen cohort by patient and 15-character primary tumour code; vial identity unavailable.', 'UniProt reviewed human canonical protein and NCBI RefSeq protein version comparison; no patient-specific project data sent.', 'Only events whose protein text position matches structured start and both old and canonical amino acids are plotted.', 'COLEC12 NP_569057.1 vs NP_569057.2 differs at residue 522; one event has inconsistent reported start and is retained as not mapped.', 'UniProt GPX3 has no Domain feature; InterPro Pfam PF00255 residues 40-153 is used in the GPX3 plot and both sources are retained in domain tables.', 'Font Noto Serif CJK SC.'), file.path(out, 'limitations.txt'))
