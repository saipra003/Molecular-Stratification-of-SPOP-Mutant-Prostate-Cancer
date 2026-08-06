source(file.path("R", "utils.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

alterations <- read_alterations(panel_only = TRUE)

AGE_COL <- intersect(c("Age at Collection", "AGE_AT_COLLECTION", "AGE"),
                     names(alterations))[1]

demographics <- alterations %>%
  group_by(SAMPLE_ID) %>%
  summarise(
    RACE      = first(na.omit(RACE)),
    ETHNICITY = first(na.omit(ETHNICITY)),
    .groups   = "drop"
  )

cohort <- alterations %>%
  distinct(SAMPLE_ID, .data[[AGE_COL]], DIAGNOSIS) %>%
  left_join(demographics, by = "SAMPLE_ID") %>%
  mutate(
    RACE      = replace_na(RACE, "Unknown"),
    ETHNICITY = replace_na(ETHNICITY, "Unknown"),
    RACE      = if_else(RACE %in% c("Not Reported", "None of the Above"),
                        "Unknown", RACE),
    STAGE     = if_else(grepl(METASTATIC_PATTERN, DIAGNOSIS, ignore.case = TRUE),
                        "Metastatic", "Primary")
  )

stopifnot(!any(duplicated(cohort$SAMPLE_ID)))

n_total <- nrow(cohort)
message(sprintf("Cohort size: %d samples.", n_total))

AGE_BREAKS <- c(0, 55, 65, 75, Inf)
# Bins are half-open on the right (right = FALSE): a patient aged exactly 55
# falls in the second bin. Labels are written to make that unambiguous.
AGE_LABELS <- c("<55", "55-64", "65-74", ">=75")

cohort <- cohort %>%
  mutate(AGE_GROUP = cut(.data[[AGE_COL]],
                         breaks = AGE_BREAKS,
                         labels = AGE_LABELS,
                         right  = FALSE))

age_summary <- cohort %>%
  group_by(STAGE) %>%
  summarise(
    n            = n(),
    median_age   = median(.data[[AGE_COL]], na.rm = TRUE),
    q1_age       = quantile(.data[[AGE_COL]], 0.25, na.rm = TRUE),
    q3_age       = quantile(.data[[AGE_COL]], 0.75, na.rm = TRUE),
    .groups      = "drop"
  )

age_group_summary <- cohort %>%
  count(STAGE, AGE_GROUP, name = "n") %>%
  group_by(STAGE) %>%
  mutate(percent = round(n / sum(n) * 100, 1)) %>%
  ungroup()

count_with_percent <- function(data, variable, denominator = nrow(data)) {
  data %>%
    count(.data[[variable]], name = "n") %>%
    mutate(percent = round(n / denominator * 100, 1)) %>%
    rename(category = 1) %>%
    mutate(variable = variable, .before = 1)
}

race_overall      <- count_with_percent(cohort, "RACE")
ethnicity_overall <- count_with_percent(cohort, "ETHNICITY")

race_by_stage <- cohort %>%
  count(STAGE, RACE, name = "n") %>%
  group_by(STAGE) %>%
  mutate(percent = round(n / sum(n) * 100, 1)) %>%
  ungroup()

spop_ids <- mutant_samples(alterations, gene = SUBTYPE_GENE)

cohort <- cohort %>%
  mutate(SPOP_STATUS = if_else(SAMPLE_ID %in% spop_ids, "SPOP-MUT", "SPOP-WT"))

n_mut <- sum(cohort$SPOP_STATUS == "SPOP-MUT")
n_wt  <- sum(cohort$SPOP_STATUS == "SPOP-WT")
message(sprintf("SPOP-MUT: %d   SPOP-WT: %d", n_mut, n_wt))

spop_by_race <- cohort %>%
  count(RACE, SPOP_STATUS, name = "n") %>%
  pivot_wider(names_from = SPOP_STATUS, values_from = n, values_fill = 0)

# Fisher's exact test
MIN_CATEGORY_SIZE <- 10

spop_by_race <- spop_by_race %>%
  mutate(total = `SPOP-MUT` + `SPOP-WT`) %>%
  rowwise() %>%
  mutate(
    p_value = if (total >= MIN_CATEGORY_SIZE) {
      fisher.test(matrix(
        c(`SPOP-MUT`,          `SPOP-WT`,
          n_mut - `SPOP-MUT`,  n_wt - `SPOP-WT`),
        nrow = 2
      ))$p.value
    } else {
      NA_real_
    }
  ) %>%
  ungroup() %>%
  mutate(
    percent_of_SPOP_MUT = round(`SPOP-MUT` / n_mut * 100, 1),
    percent_of_SPOP_WT  = round(`SPOP-WT`  / n_wt  * 100, 1)
  )

GENE_COUNT_BREAKS <- c(0, 1, 2, 5, 10, 20, Inf)
GENE_COUNT_LABELS <- c("1", "2", "3-5", "6-10", "11-20", ">20")

genes_per_sample <- alterations %>%
  distinct(SAMPLE_ID, GENE) %>%
  count(SAMPLE_ID, name = "n_genes") %>%
  mutate(bin = cut(n_genes,
                   breaks = GENE_COUNT_BREAKS,
                   labels = GENE_COUNT_LABELS))

genes_per_sample_summary <- genes_per_sample %>%
  count(bin, name = "n_samples") %>%
  mutate(percent = round(n_samples / sum(n_samples) * 100, 1))

message(sprintf("Median altered genes per sample: %.1f",
                median(genes_per_sample$n_genes)))

# write table to output
