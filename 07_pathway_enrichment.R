source(file.path("R", "utils.R"))

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(DOSE)
  library(ggplot2)
  library(readxl)
  library(writexl)
})

args <- commandArgs(trailingOnly = TRUE)

input_file    <- if (length(args) >= 1) args[1] else
  file.path(TABLE_DIR, "deseq2_spop_mut_vs_wt.xlsx")
output_prefix <- if (length(args) >= 2) args[2] else "figure4_spop_mut_vs_wt"

if (!file.exists(input_file)) {
  stop(
    "DESeq2 result not found at '", input_file, "'.\n",
    "Run R/06_rnaseq_deseq2_spop_mut_vs_wt.R first, or pass a result file ",
    "as the first argument.",
    call. = FALSE
  )
}

message("Input:  ", input_file)
message("Prefix: ", output_prefix)

res <- readxl::read_excel(input_file)

ranked <- res %>%
  dplyr::filter(!is.na(log2FoldChange), !is.na(EnsemblID)) %>%
  dplyr::distinct(EnsemblID, .keep_all = TRUE)

gene_list <- ranked$log2FoldChange
names(gene_list) <- ranked$EnsemblID
gene_list <- sort(gene_list, decreasing = TRUE)

message(sprintf("Ranked gene list: %d genes", length(gene_list)))

MIN_GS_SIZE     <- 3
MAX_GS_SIZE     <- 800
SHOW_CATEGORIES <- 10

gse_go <- clusterProfiler::gseGO(
  geneList      = gene_list,
  ont           = "ALL",
  keyType       = "ENSEMBL",
  nPerm         = 10000,
  minGSSize     = MIN_GS_SIZE,
  maxGSSize     = MAX_GS_SIZE,
  pvalueCutoff  = ALPHA,
  verbose       = TRUE,
  OrgDb         = org.Hs.eg.db,
  pAdjustMethod = "none",
  seed          = TRUE
)

if (nrow(gse_go@result) > 0) {
  write_table(as.data.frame(gse_go@result),
              paste0(output_prefix, "_gsea_go.xlsx"))

  go_plot <- enrichplot::dotplot(gse_go,
                                 showCategory = SHOW_CATEGORIES,
                                 split = ".sign") +
    facet_grid(. ~ .sign) +
    ggtitle(sprintf("GO: top %d enriched gene sets", SHOW_CATEGORIES))

  save_figure(go_plot, paste0(output_prefix, "_gsea_go_dotplot.png"),
              width = 10, height = 8)
} else {
  message("No GO gene sets passed the significance cutoff.")
}

id_map <- clusterProfiler::bitr(
  names(gene_list),
  fromType = "ENSEMBL",
  toType   = "ENTREZID",
  OrgDb    = org.Hs.eg.db
)
id_map <- id_map[!duplicated(id_map$ENSEMBL), ]
id_map <- id_map[!duplicated(id_map$ENTREZID), ]

mapped <- merge(ranked, id_map, by.x = "EnsemblID", by.y = "ENSEMBL")

kegg_gene_list <- mapped$log2FoldChange
names(kegg_gene_list) <- mapped$ENTREZID
kegg_gene_list <- sort(na.omit(kegg_gene_list), decreasing = TRUE)

message(sprintf("KEGG gene list: %d genes (%d lost to identifier mapping)",
                length(kegg_gene_list),
                length(gene_list) - length(kegg_gene_list)))

gse_kegg <- clusterProfiler::gseKEGG(
  geneList      = kegg_gene_list,
  organism      = "hsa",
  nPerm         = 10000,
  minGSSize     = MIN_GS_SIZE,
  maxGSSize     = MAX_GS_SIZE,
  pvalueCutoff  = ALPHA,
  pAdjustMethod = "none",
  keyType       = "ncbi-geneid",
  seed          = TRUE
)

if (nrow(gse_kegg@result) > 0) {
  write_table(as.data.frame(gse_kegg@result),
              paste0(output_prefix, "_gsea_kegg.xlsx"))

  kegg_plot <- enrichplot::dotplot(gse_kegg,
                                   showCategory = SHOW_CATEGORIES,
                                   split = ".sign") +
    facet_grid(. ~ .sign) +
    ggtitle(sprintf("KEGG: top %d enriched pathways", SHOW_CATEGORIES))

  save_figure(kegg_plot, paste0(output_prefix, "_gsea_kegg_dotplot.png"),
              width = 10, height = 8)
} else {
  message("No KEGG pathways passed the significance cutoff.")
}