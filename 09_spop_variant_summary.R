source(file.path("R", "utils.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
})

alterations <- read_alterations(panel_only = TRUE)

PROTEIN_COL <- intersect(c("HGVSPFULL", "HGVSP", "PROTEIN_CHANGE"),
                         names(alterations))[1]

if (is.na(PROTEIN_COL)) {
  stop("No protein-change column found (expected HGVSPFULL).", call. = FALSE)
}

AA_THREE_TO_ONE <- c(
  Ala = "A", Arg = "R", Asn = "N", Asp = "D", Cys = "C",
  Gln = "Q", Glu = "E", Gly = "G", His = "H", Ile = "I",
  Leu = "L", Lys = "K", Met = "M", Phe = "F", Pro = "P",
  Ser = "S", Thr = "T", Trp = "W", Tyr = "Y", Val = "V",
  Ter = "*", Sec = "U", Pyl = "O"
)

to_short_protein_change <- function(x) {
  out <- str_remove(x, "^p\\.")
  for (three in names(AA_THREE_TO_ONE)) {
    out <- str_replace_all(out, fixed(three), AA_THREE_TO_ONE[[three]])
  }
  str_trim(out)
}

spop_variants <- alterations %>%
  filter(GENE == SUBTYPE_GENE) %>%
  filter(!is.na(.data[[PROTEIN_COL]]), .data[[PROTEIN_COL]] != "") %>%
  mutate(Protein_Change = to_short_protein_change(.data[[PROTEIN_COL]])) %>%
  distinct(SAMPLE_ID, Protein_Change, .keep_all = TRUE) %>%
  transmute(Hugo_Symbol = GENE, Protein_Change)

message(sprintf("%s variants: %d (%d distinct)",
                SUBTYPE_GENE,
                nrow(spop_variants),
                n_distinct(spop_variants$Protein_Change)))

recurrence <- spop_variants %>%
  count(Hugo_Symbol, Protein_Change, name = "n_samples") %>%
  arrange(desc(n_samples), Protein_Change)

VARIANT_CLASS_PATTERNS <- c(
  "Missense"    = "missense",
  "Frameshift"  = "frameshift",
  "Splice site" = "splice",
  "Copy number" = "copy number",
  "Stop gain"   = "stop",
  "In-frame"    = "inframe"
)

DESCRIPTION_COL <- intersect(c("VARIANTDESCRIPTION", "VARIANT_DESCRIPTION"),
                             names(alterations))[1]

if (!is.na(DESCRIPTION_COL)) {
  classify <- function(x) {
    result <- rep("Other", length(x))
    for (label in names(VARIANT_CLASS_PATTERNS)) {
      hit <- str_detect(str_to_lower(x), VARIANT_CLASS_PATTERNS[[label]])
      result[hit & result == "Other"] <- label
    }
    result[is.na(x)] <- "Other"
    result
  }

  variant_classes <- alterations %>%
    filter(GENE == SUBTYPE_GENE) %>%
    mutate(variant_class = classify(.data[[DESCRIPTION_COL]])) %>%
    distinct(SAMPLE_ID, variant_class) %>%
    count(variant_class, name = "n") %>%
    mutate(percent = round(n / sum(n) * 100, 1)) %>%
    arrange(desc(n))
} else {
  variant_classes <- NULL
}

mapper_path <- file.path(TABLE_DIR,
                         "figure2_spop_variants_for_mutationmapper.txt")
readr::write_tsv(spop_variants, mapper_path)
message("Wrote ", mapper_path)

sheets <- list(recurrence = recurrence)
if (!is.null(variant_classes)) sheets$variant_classes <- variant_classes

write_table(sheets, "figure2_spop_variant_summary.xlsx")
