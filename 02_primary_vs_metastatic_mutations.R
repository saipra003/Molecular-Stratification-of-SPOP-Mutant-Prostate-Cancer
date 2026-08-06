source(file.path("R", "utils.R"))

suppressPackageStartupMessages({
  library(dplyr)
})

alterations <- read_alterations(panel_only = TRUE)

stages <- split_by_stage(alterations)

stage_comparison <- gene_freq_comparison(
  stages$metastatic,
  stages$primary,
  label1 = "metastatic",
  label2 = "primary"
)

diff_col <- attr(stage_comparison, "diff_column")

nominally_significant <- stage_comparison %>%
  filter(p_value < ALPHA, .data[[diff_col]] > 0) %>%
  copy_comparison_attrs(stage_comparison)

n_either_direction <- sum(stage_comparison$p_value < ALPHA)

message(sprintf("Genes with p < %.2f, metastatic-enriched: %d",
                ALPHA, nrow(nominally_significant)))
message(sprintf("Genes with p < %.2f in either direction:  %d",
                ALPHA, n_either_direction))
message(sprintf("Genes with q < %.2f: %d",
                ALPHA, sum(stage_comparison$q_value < ALPHA, na.rm = TRUE)))
message(sprintf("BH family size (>= %g%% in either group): %d",
                FDR_MIN_PERCENT, attr(stage_comparison, "fdr_family_n")))

write_table(
  list(
    all_genes             = stage_comparison,
    nominally_significant = nominally_significant
  ),
  "supp_table1_primary_vs_metastatic_gene_frequencies.xlsx"
)

# The gene list below is the input to 03_beta_binomial_stage_enrichment.R and
# to the Figure 1 dot plot in 05_frequency_dot_plots.R.
saveRDS(
  nominally_significant,
  file.path(TABLE_DIR, "primary_vs_metastatic_nominal_hits.rds")
)
