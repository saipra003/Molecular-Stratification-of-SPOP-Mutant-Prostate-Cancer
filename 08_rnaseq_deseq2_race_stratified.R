source(file.path("R", "utils.R"))

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(ggplot2)
  library(writexl)
})

RACE_GROUPS <- list(
  AA = c("Black or African American"),
  CA = c("White")
)

MIN_SAMPLES_PER_CLASS <- 3

if (!file.exists(RNASEQ_METADATA_FILE)) {
  stop(
    "RNA-seq metadata not found at '", RNASEQ_METADATA_FILE, "'.\n",
    "See data/README.md for the expected schema.",
    call. = FALSE
  )
}

metadata <- readr::read_csv(RNASEQ_METADATA_FILE, show_col_types = FALSE) %>%
  normalise_sample_column() %>%
  filter(!is.na(CLASS), !is.na(LIBRARY_ID), !is.na(RACE)) %>%
  distinct(SAMPLE_ID, .keep_all = TRUE) %>%
  available_libraries()

run_stratum <- function(label, race_values) {

  message("\n=== Stratum: ", label, " ===")

  coldata <- metadata %>%
    filter(RACE %in% race_values) %>%
    arrange(CLASS)

  coldata$CLASS <- droplevels(factor(coldata$CLASS))

  class_counts <- table(coldata$CLASS)
  print(class_counts)

  if (nlevels(coldata$CLASS) != 2 || !"WT" %in% levels(coldata$CLASS)) {
    message("Skipping ", label,
            ": CLASS must have exactly two levels, one of them 'WT'.")
    return(invisible(NULL))
  }

  if (length(class_counts) < 2 || any(class_counts < MIN_SAMPLES_PER_CLASS)) {
    message("Skipping ", label, ": fewer than ", MIN_SAMPLES_PER_CLASS,
            " samples in at least one class.")
    return(invisible(NULL))
  }

  count_matrix <- build_count_matrix(coldata)
  stopifnot(identical(colnames(count_matrix), coldata$SAMPLE_ID))

  dds <- DESeqDataSetFromMatrix(
    countData = count_matrix,
    colData   = coldata,
    design    = ~ CLASS
  )

  keep <- rowSums(counts(dds) >= MIN_COUNT) >= MIN_SAMPLES
  message(sprintf("Genes before filtering: %d; after: %d", nrow(dds), sum(keep)))
  dds <- dds[keep, ]

  dds$CLASS <- relevel(dds$CLASS, ref = "WT")
  dds <- DESeq(dds)

  contrast_name <- paste0("CLASS_", setdiff(levels(dds$CLASS), "WT"), "_vs_WT")
  stopifnot(contrast_name %in% resultsNames(dds))
  res <- results(dds, name = contrast_name)

  res_df <- as.data.frame(res) %>%
    tibble::rownames_to_column("EnsemblID") %>%
    mutate(EnsemblID = sub("\\.[0-9]+$", "", EnsemblID))

  annotation <- map_ensembl_to_symbol(res_df$EnsemblID)

  res_df <- res_df %>%
    left_join(annotation, by = "EnsemblID") %>%
    relocate(hgncID) %>%
    arrange(pvalue)

  write_table(res_df, sprintf("deseq2_%s_spop_mut_vs_wt.xlsx", tolower(label)))

  normalised <- as.data.frame(counts(dds, normalized = TRUE)) %>%
    tibble::rownames_to_column("Gene")
  readr::write_tsv(
    normalised,
    file.path(TABLE_DIR,
              sprintf("normalised_counts_%s.tsv", tolower(label)))
  )

  # Figure 5A-B: heatmap of the top differentially expressed genes.
  plot_top_gene_heatmap(dds, res_df, coldata, label)

  invisible(res_df)
}

N_TOP_GENES <- 50

plot_top_gene_heatmap <- function(dds, res_df, coldata, label) {

  if (!requireNamespace("ComplexHeatmap", quietly = TRUE)) {
    message("ComplexHeatmap not installed; skipping heatmap for ", label, ".")
    return(invisible(NULL))
  }

    top <- res_df %>%
    filter(!is.na(padj), padj < ALPHA,
           !is.na(log2FoldChange), abs(log2FoldChange) >= LFC_THRESHOLD) %>%
    arrange(padj) %>%
    head(N_TOP_GENES)

  message(sprintf("%s: %d gene(s) meet padj < %.2f and |log2FC| >= %.1f",
                  label, nrow(top), ALPHA, LFC_THRESHOLD))

  if (nrow(top) == 0) {
    message("No genes meet the Figure 5 criteria; skipping heatmap for ",
            label, ".")
    return(invisible(NULL))
  }

  vsd <- DESeq2::vst(dds, blind = FALSE)
  mat <- SummarizedExperiment::assay(vsd)
  rownames(mat) <- sub("\\.[0-9]+$", "", rownames(mat))
  mat <- mat[rownames(mat) %in% top$EnsemblID, , drop = FALSE]
  mat <- t(scale(t(mat)))

  # Label rows with gene symbols where available.
  symbols <- top$hgncID[match(rownames(mat), top$EnsemblID)]
  rownames(mat) <- ifelse(is.na(symbols) | symbols == "",
                          rownames(mat), symbols)

  annotation <- ComplexHeatmap::HeatmapAnnotation(
    Class = coldata$CLASS[match(colnames(mat), coldata$SAMPLE_ID)]
  )

  path <- file.path(FIGURE_DIR,
                    sprintf("figure5_%s_top_deg_heatmap.png", tolower(label)))
  png(path, width = 8, height = 10, units = "in", res = 300)
  ComplexHeatmap::draw(
    ComplexHeatmap::Heatmap(
      mat,
      name                = "z-score",
      top_annotation      = annotation,
      show_column_names   = FALSE,
      row_names_gp        = grid::gpar(fontsize = 7),
      column_title        = sprintf("%s: top %d DEGs", label, nrow(mat))
    )
  )
  dev.off()
  message("Wrote ", path)
}

for (label in names(RACE_GROUPS)) {
  run_stratum(label, RACE_GROUPS[[label]])
}

message("\nTo run pathway enrichment on a stratum, pass its result table to ",
        "script 07, e.g.\n",
        "  Rscript R/07_pathway_enrichment.R ",
        file.path(TABLE_DIR, "deseq2_aa_spop_mut_vs_wt.xlsx"), " figure5_aa")
