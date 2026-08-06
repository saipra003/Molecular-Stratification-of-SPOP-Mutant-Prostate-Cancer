source(file.path("R", "utils.R"))

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(ggplot2)
  library(writexl)
})

if (!file.exists(RNASEQ_METADATA_FILE)) {
  stop(
    "RNA-seq metadata not found at '", RNASEQ_METADATA_FILE, "'.\n",
    "See data/README.md for the expected schema.",
    call. = FALSE
  )
}

coldata <- readr::read_csv(RNASEQ_METADATA_FILE, show_col_types = FALSE) %>%
  normalise_sample_column() %>%
  filter(!is.na(CLASS), !is.na(LIBRARY_ID)) %>%
  distinct(SAMPLE_ID, .keep_all = TRUE) %>%
  available_libraries() %>%
  arrange(CLASS)

coldata$CLASS <- droplevels(factor(coldata$CLASS))

# The contrast below assumes exactly two classes. Fail loudly rather than
# silently testing the wrong coefficient.
if (nlevels(coldata$CLASS) != 2) {
  stop("CLASS must have exactly two levels; found: ",
       paste(levels(coldata$CLASS), collapse = ", "), call. = FALSE)
}
if (!"WT" %in% levels(coldata$CLASS)) {
  stop("CLASS must use 'WT' for the reference group (see data/README.md); ",
       "found: ", paste(levels(coldata$CLASS), collapse = ", "), call. = FALSE)
}

message(sprintf("RNA-seq samples: %d", nrow(coldata)))
print(table(coldata$CLASS))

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
message("Contrast: ", contrast_name)

res <- results(dds, name = contrast_name)

res_shrunk <- lfcShrink(dds, coef = contrast_name, type = "apeglm", res = res)

to_df <- function(r) {
  as.data.frame(r) %>%
    tibble::rownames_to_column("EnsemblID") %>%
    mutate(EnsemblID = sub("\\.[0-9]+$", "", EnsemblID))
}

res_df    <- to_df(res)
shrunk_df <- to_df(res_shrunk) %>%
  select(EnsemblID, log2FoldChange_shrunk = log2FoldChange)

annotation <- map_ensembl_to_symbol(res_df$EnsemblID)

res_df <- res_df %>%
  left_join(shrunk_df, by = "EnsemblID") %>%
  left_join(annotation, by = "EnsemblID") %>%
  relocate(hgncID) %>%
  arrange(pvalue)

volcano_data <- res_df %>%
  filter(!is.na(padj), !is.na(log2FoldChange)) %>%
  mutate(status = case_when(
    padj < ALPHA & log2FoldChange >=  LFC_THRESHOLD ~ "Up in MUT",
    padj < ALPHA & log2FoldChange <= -LFC_THRESHOLD ~ "Down in MUT",
    TRUE                                            ~ "Not significant"
  ))

message(sprintf("Differentially expressed (padj < %.2f, |log2FC| >= %.1f): %d up, %d down",
                ALPHA, LFC_THRESHOLD,
                sum(volcano_data$status == "Up in MUT"),
                sum(volcano_data$status == "Down in MUT")))

volcano <- ggplot(volcano_data,
                  aes(x = log2FoldChange, y = -log10(padj), colour = status)) +
  geom_point(alpha = 0.6, size = 1) +
  geom_vline(xintercept = c(-LFC_THRESHOLD, LFC_THRESHOLD),
             linetype = "dashed", colour = "grey50") +
  geom_hline(yintercept = -log10(ALPHA),
             linetype = "dashed", colour = "grey50") +
  labs(
    x      = expression(log[2]~"fold change (MUT vs WT)"),
    y      = expression(-log[10]~"adjusted p-value"),
    colour = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

save_figure(volcano, "figure4A_volcano_spop_mut_vs_wt.png",
            width = 7, height = 6)

write_table(res_df, "deseq2_spop_mut_vs_wt.xlsx")

# Normalised counts, used downstream for GSEA and for the heatmaps in Figure 5.
normalised_counts <- as.data.frame(counts(dds, normalized = TRUE)) %>%
  tibble::rownames_to_column("Gene")

readr::write_tsv(
  normalised_counts,
  file.path(TABLE_DIR, "normalised_counts_spop_mut_vs_wt.tsv")
)
message("Wrote ", file.path(TABLE_DIR, "normalised_counts_spop_mut_vs_wt.tsv"))