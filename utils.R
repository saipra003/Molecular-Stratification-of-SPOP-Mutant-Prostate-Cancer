# -----------------------------------------------------------------------------
# R/utils.R
#
# Shared helper functions used across the analysis scripts.
# Source this file (which itself sources config.R) at the top of every script.
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(tidyverse)
  library(readr)
})

if (!exists("PROJECT_ROOT")) {
  source(file.path(Sys.getenv("SPOP_PROJECT_ROOT", unset = "."), "config.R"))
}

set.seed(SEED)


#' Read the long-format genomic alteration table
#'
#' Applies the optional sample-id filter from `SAMPLE_ID_FILE` and, when
#' `panel_only = TRUE`, restricts to rows generated on the tissue panel assay.
#'
#' @param path Path to the alteration table (CSV or Excel).
#' @param panel_only Restrict to rows whose assay code matches PANEL_ASSAY_CODE.
#' @param apply_eligibility Apply the cohort eligibility rule (one specimen per
#'   patient). Leave TRUE so that every script analyses the same cohort.
#' @return A tibble with at least SAMPLE_ID, GENE, DIAGNOSIS and TEST_CODE.
read_alterations <- function(path = ALTERATIONS_FILE, panel_only = TRUE,
                             apply_eligibility = APPLY_ELIGIBILITY_FILTER) {

  if (!file.exists(path)) {
    stop(
      "Alteration table not found at '", path, "'.\n",
      "See data/README.md for the expected schema and for how to obtain the ",
      "controlled-access source data.",
      call. = FALSE
    )
  }

  data <- if (grepl("\\.xlsx?$", path, ignore.case = TRUE)) {
    readxl::read_excel(path)
  } else {
    readr::read_csv(path, show_col_types = FALSE)
  }

  data <- normalise_sample_column(data)

  ids <- read_sample_ids()
  if (length(ids) > 0) {
    data <- dplyr::filter(data, SAMPLE_ID %in% ids)
  }

  if (panel_only && "TEST_CODE" %in% names(data)) {
    data <- dplyr::filter(data, grepl(PANEL_ASSAY_CODE, TEST_CODE))
  }

  if (apply_eligibility) {
    data <- apply_eligibility_filter(data)
  }

  data
}


#' Apply the manuscript's cohort eligibility rule
#'
#' Eligibility requires a single documented diagnosis and a single panel assay
#' per patient, so that each patient contributes exactly one specimen. Samples
#' with more than one distinct (collection age, diagnosis) pair represent
#' repeat testing and are dropped.
#'
#' This is applied centrally in `read_alterations()` rather than in individual
#' scripts, so that every analysis in the repository operates on one and the
#' same cohort. Without it, a patient with both a primary and a metastatic
#' specimen would be counted in both arms of the stage comparison, breaking the
#' independence assumption of Fisher's exact test.
apply_eligibility_filter <- function(data) {

  age_col <- intersect(c("Age at Collection", "AGE_AT_COLLECTION", "AGE"),
                       names(data))

  keys <- c("SAMPLE_ID", "DIAGNOSIS", age_col[1])
  keys <- keys[!is.na(keys) & keys %in% names(data)]

  if (length(keys) < 2) {
    warning(
      "Cannot apply the eligibility filter: DIAGNOSIS and an age column are ",
      "both required. Proceeding without it.",
      call. = FALSE
    )
    return(data)
  }

  specimens <- dplyr::distinct(data, dplyr::across(dplyr::all_of(keys)))

  repeat_tested <- specimens %>%
    dplyr::count(SAMPLE_ID) %>%
    dplyr::filter(n > 1) %>%
    dplyr::pull(SAMPLE_ID)

  if (length(repeat_tested) > 0) {
    message(sprintf(
      "Eligibility filter: excluding %d sample(s) with repeat testing or more than one diagnosis.",
      length(repeat_tested)
    ))
  }

  dplyr::filter(data, !SAMPLE_ID %in% repeat_tested)
}


#' Rename whichever sample-identifier column is present to SAMPLE_ID
#'
#' Source extracts have used several names for the de-identified specimen key.
#' This keeps the analysis code independent of that choice.
normalise_sample_column <- function(data) {
  candidates <- c("SAMPLE_ID", "ANONID", "SampleID", "sample_id", "PATIENT_ID")
  hit <- intersect(candidates, names(data))
  if (length(hit) == 0) {
    stop(
      "No sample-identifier column found. Expected one of: ",
      paste(candidates, collapse = ", "),
      call. = FALSE
    )
  }
  names(data)[names(data) == hit[1]] <- "SAMPLE_ID"
  data
}


#' Read the optional sample-id allow-list
#'
#' Returns `character(0)` when the file is absent, empty, or contains only the
#' commented placeholder rows shipped with this repository.
read_sample_ids <- function(path = SAMPLE_ID_FILE) {
  if (!file.exists(path)) return(character(0))
  ids <- readLines(path, warn = FALSE)
  ids <- trimws(ids)
  ids <- ids[nzchar(ids) & !startsWith(ids, "#")]
  ids
}


#' Identify samples carrying at least one alteration in a given gene
#'
#' Subgroup membership is derived from the data rather than from a stored list
#' of identifiers, so no sample identifiers are hard-coded anywhere.
#'
#' @param data Alteration table from `read_alterations()`.
#' @param gene Gene symbol defining the mutant subgroup.
#' @return Character vector of SAMPLE_ID values.
mutant_samples <- function(data, gene = SUBTYPE_GENE) {
  unique(data$SAMPLE_ID[data$GENE == gene])
}


#' Split an alteration table into primary and metastatic specimens
#'
#' @return A named list with elements `primary` and `metastatic`.
split_by_stage <- function(data, pattern = METASTATIC_PATTERN) {
  is_met <- grepl(pattern, data$DIAGNOSIS, ignore.case = TRUE)
  list(primary = data[!is_met, , drop = FALSE],
       metastatic = data[is_met, , drop = FALSE])
}

gene_freq_comparison <- function(df1, df2,
                                 label1, label2,
                                 p_adjust_method = P_ADJUST_METHOD,
                                 min_percent = FDR_MIN_PERCENT) {

  df1 <- dplyr::distinct(df1, SAMPLE_ID, GENE)
  df2 <- dplyr::distinct(df2, SAMPLE_ID, GENE)

  n1 <- dplyr::n_distinct(df1$SAMPLE_ID)
  n2 <- dplyr::n_distinct(df2$SAMPLE_ID)

  counts1 <- dplyr::count(df1, GENE, name = "n_altered_1")
  counts2 <- dplyr::count(df2, GENE, name = "n_altered_2")

  tbl <- dplyr::full_join(counts1, counts2, by = "GENE") %>%
    tidyr::replace_na(list(n_altered_1 = 0, n_altered_2 = 0))

  tbl$p_value <- vapply(seq_len(nrow(tbl)), function(i) {
    a <- tbl$n_altered_1[i]
    b <- tbl$n_altered_2[i]
    stats::fisher.test(matrix(c(a, b, n1 - a, n2 - b), nrow = 2))$p.value
  }, numeric(1))

  tbl <- tbl %>%
    dplyr::mutate(
      freq_1    = n_altered_1 / n1 * 100,
      freq_2    = n_altered_2 / n2 * 100,
      freq_diff = freq_1 - freq_2
    )

  in_family <- tbl$freq_1 >= min_percent | tbl$freq_2 >= min_percent

  tbl$q_value <- NA_real_
  if (any(in_family)) {
    tbl$q_value[in_family] <- stats::p.adjust(tbl$p_value[in_family],
                                              method = p_adjust_method)
  }

  tbl <- dplyr::arrange(tbl, p_value)

  diff_col <- sprintf("percent_difference_%s_minus_%s", label1, label2)

  names(tbl) <- c(
    "GENE",
    sprintf("n_altered_%s", label1),
    sprintf("n_altered_%s", label2),
    "p_value",
    sprintf("percent_%s", label1),
    sprintf("percent_%s", label2),
    diff_col,
    "q_value"
  )

  attr(tbl, "group_sizes")  <- stats::setNames(c(n1, n2), c(label1, label2))
  attr(tbl, "fdr_family_n") <- sum(in_family)
  attr(tbl, "diff_column")  <- diff_col

  message(sprintf(
    "  %s (n = %d) vs %s (n = %d): %d genes tested, %d in the BH family (>= %g%% in either group)",
    label1, n1, label2, n2, nrow(tbl), sum(in_family), min_percent
  ))

  tbl
}

copy_comparison_attrs <- function(to, from) {
  for (a in c("group_sizes", "fdr_family_n", "diff_column")) {
    attr(to, a) <- attr(from, a)
  }
  to
}

map_ensembl_to_symbol <- function(ensembl_ids) {
  ensembl_ids <- sub("\\.[0-9]+$", "", ensembl_ids)
  mart <- biomaRt::useDataset("hsapiens_gene_ensembl",
                              biomaRt::useMart("ensembl"))
  mapping <- biomaRt::getBM(
    filters    = "ensembl_gene_id",
    attributes = c("ensembl_gene_id", "hgnc_symbol"),
    values     = ensembl_ids,
    mart       = mart
  )
  data.frame(
    EnsemblID = ensembl_ids,
    hgncID    = mapping$hgnc_symbol[match(ensembl_ids, mapping$ensembl_gene_id)],
    stringsAsFactors = FALSE
  )
}

build_count_matrix <- function(metadata, counts_dir = COUNTS_DIR) {

  if (!dir.exists(counts_dir)) {
    stop(
      "Count directory not found at '", counts_dir, "'.\n",
      "Set SPOP_COUNTS_DIR or COUNTS_DIR in config.R. See data/README.md.",
      call. = FALSE
    )
  }

  read_one <- function(library_id) {
    path <- file.path(counts_dir, paste0(library_id, COUNTS_FILE_SUFFIX))
    vroom::vroom(path, skip = 1, show_col_types = FALSE) %>%
      dplyr::select(dplyr::contains("Geneid"), dplyr::contains("bam")) %>%
      data.table::data.table()
  }

  counts <- read_one(metadata$LIBRARY_ID[1])
  for (i in seq_len(nrow(metadata))[-1]) {
    counts <- merge(counts, read_one(metadata$LIBRARY_ID[i]), by = "Geneid")
  }

  mat <- as.data.frame(counts)
  rownames(mat) <- mat$Geneid
  mat$Geneid <- NULL
  colnames(mat) <- metadata$SAMPLE_ID

  mat[is.na(mat)] <- 0

  as.matrix(mat)
}

available_libraries <- function(metadata, counts_dir = COUNTS_DIR) {
  present <- sub("\\..*$", "", list.files(counts_dir))
  dplyr::filter(metadata, LIBRARY_ID %in% present)
}

write_table <- function(x, filename) {
  path <- file.path(TABLE_DIR, filename)
  if (grepl("\\.xlsx$", filename)) {
    writexl::write_xlsx(x, path)
  } else {
    readr::write_csv(x, path)
  }
  message("Wrote ", path)
  invisible(path)
}

save_figure <- function(plot, filename, width = 8, height = 5, dpi = 300) {
  path <- file.path(FIGURE_DIR, filename)
  ggplot2::ggsave(path, plot = plot, width = width, height = height, dpi = dpi)
  message("Wrote ", path)
  invisible(path)
}
