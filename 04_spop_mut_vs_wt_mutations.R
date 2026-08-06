source(file.path("R", "utils.R"))

suppressPackageStartupMessages({
  library(dplyr)
})

alterations <- read_alterations(panel_only = TRUE)

mut_ids <- mutant_samples(alterations, gene = SUBTYPE_GENE)

spop_mut <- filter(alterations,  SAMPLE_ID %in% mut_ids)
spop_wt  <- filter(alterations, !SAMPLE_ID %in% mut_ids)

message(sprintf("%s-MUT: %d samples", SUBTYPE_GENE, n_distinct(spop_mut$SAMPLE_ID)))
message(sprintf("%s-WT:  %d samples", SUBTYPE_GENE, n_distinct(spop_wt$SAMPLE_ID)))

overall <- gene_freq_comparison(
  spop_mut, spop_wt,
  label1 = paste0(SUBTYPE_GENE, "_MUT"),
  label2 = paste0(SUBTYPE_GENE, "_WT")
)

overall_co_alterations <- overall %>%
  filter(GENE != SUBTYPE_GENE) %>%
  copy_comparison_attrs(overall)

nominally_significant <- overall_co_alterations %>%
  filter(p_value < ALPHA) %>%
  copy_comparison_attrs(overall)

message(sprintf("Co-altered genes with p < %.2f: %d",
                ALPHA, nrow(nominally_significant)))
message(sprintf("Co-altered genes with q < %.2f: %d",
                ALPHA, sum(overall_co_alterations$q_value < ALPHA, na.rm = TRUE)))

stage_comparison <- function(stage_label, stage_pattern_match) {
  subset <- alterations[stage_pattern_match, , drop = FALSE]
  mut <- filter(subset,  SAMPLE_ID %in% mut_ids)
  wt  <- filter(subset, !SAMPLE_ID %in% mut_ids)

  if (n_distinct(mut$SAMPLE_ID) == 0 || n_distinct(wt$SAMPLE_ID) == 0) {
    message(sprintf("Skipping %s: one group is empty.", stage_label))
    return(NULL)
  }

  gene_freq_comparison(
    mut, wt,
    label1 = paste0(SUBTYPE_GENE, "_MUT"),
    label2 = paste0(SUBTYPE_GENE, "_WT")
  ) %>%
    filter(GENE != SUBTYPE_GENE)
}

is_met <- grepl(METASTATIC_PATTERN, alterations$DIAGNOSIS, ignore.case = TRUE)

primary_result    <- stage_comparison("primary",    !is_met)
metastatic_result <- stage_comparison("metastatic",  is_met)

sheets <- list(
  all_samples           = overall_co_alterations,
  nominally_significant = nominally_significant
)
if (!is.null(primary_result))    sheets$primary_only    <- primary_result
if (!is.null(metastatic_result)) sheets$metastatic_only <- metastatic_result

write_table(sheets, "figure3_spop_mut_vs_wt_gene_frequencies.xlsx")

saveRDS(
  nominally_significant,
  file.path(TABLE_DIR, "spop_mut_vs_wt_nominal_hits.rds")
)
