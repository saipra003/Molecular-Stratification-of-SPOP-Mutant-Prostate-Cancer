source(file.path("R", "utils.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

frequency_dot_plot <- function(comparison,
                               group1, group2,
                               display1 = group1, display2 = group2,
                               x_limits = NULL) {

  if (nrow(comparison) == 0) {
    message("Nothing to plot: the comparison table is empty.")
    return(NULL)
  }

  col1 <- paste0("percent_", group1)
  col2 <- paste0("percent_", group2)
  diff_col <- attr(comparison, "diff_column")
  if (is.null(diff_col) || !diff_col %in% names(comparison)) {
    diff_col <- grep("^percent_difference", names(comparison), value = TRUE)[1]
  }

  long <- comparison %>%
    select(GENE, all_of(c(col1, col2)), all_of(diff_col)) %>%
    pivot_longer(
      cols      = all_of(c(col1, col2)),
      names_to  = "GROUP",
      values_to = "PERCENT"
    ) %>%
    mutate(GROUP = factor(
      if_else(GROUP == col1, display1, display2),
      levels = c(display1, display2)
    ))

  # Order genes by the size of the difference so the largest gaps read first.
  gene_order <- comparison %>%
    arrange(.data[[diff_col]]) %>%
    pull(GENE)
  long$GENE <- factor(long$GENE, levels = gene_order)

  endpoints <- long %>%
    group_by(GENE) %>%
    arrange(PERCENT, .by_group = TRUE) %>%
    mutate(side = if_else(row_number() == 1, "left", "right")) %>%
    ungroup()

  if (is.null(x_limits)) {
    span <- range(long$PERCENT, na.rm = TRUE)
    pad  <- diff(span) * 0.15 + 2
    x_limits <- c(span[1] - pad, span[2] + pad)
  }

  ggplot(long, aes(x = PERCENT, y = GENE)) +
    geom_line(aes(group = GENE), colour = "grey40") +
    geom_point(aes(colour = GROUP), size = 2) +
    geom_text(
      data = filter(endpoints, side == "right"),
      aes(colour = GROUP, label = paste0(round(PERCENT), "%")),
      size = 3, hjust = -0.4, show.legend = FALSE
    ) +
    geom_text(
      data = filter(endpoints, side == "left"),
      aes(colour = GROUP, label = paste0(round(PERCENT), "%")),
      size = 3, hjust = 1.4, show.legend = FALSE
    ) +
    scale_x_continuous(limits = x_limits) +
    labs(x = "Alteration frequency (%)", y = NULL) +
    theme_minimal() +
    theme(
      legend.title      = element_blank(),
      legend.position   = "bottom",
      legend.direction  = "horizontal",
      axis.line         = element_line(colour = "black"),
      panel.grid.major  = element_blank(),
      panel.grid.minor  = element_blank(),
      panel.border      = element_blank(),
      panel.background  = element_blank(),
      axis.text.y       = element_text(face = "bold", colour = "black"),
      axis.text.x       = element_text(colour = "black")
    ) +
    guides(colour = guide_legend(override.aes = list(size = 3)))
}

stage_hits_path <- file.path(TABLE_DIR, "primary_vs_metastatic_nominal_hits.rds")

if (file.exists(stage_hits_path)) {
  stage_hits <- readRDS(stage_hits_path)
  sizes      <- attr(stage_hits, "group_sizes")

  p_stage <- frequency_dot_plot(
    stage_hits,
    group1   = "metastatic",
    group2   = "primary",
    display1 = sprintf("Metastatic (n = %s)", sizes[["metastatic"]]),
    display2 = sprintf("Primary (n = %s)",    sizes[["primary"]])
  )

  if (!is.null(p_stage)) {
    save_figure(p_stage, "figure1_primary_vs_metastatic_dotplot.png",
                width = 8, height = 7)
  }
} else {
  message("Skipping Figure 1: run R/02_primary_vs_metastatic_mutations.R first.")
}

# SPOP-MUT versus SPOP-WT

spop_hits_path <- file.path(TABLE_DIR, "spop_mut_vs_wt_nominal_hits.rds")

if (file.exists(spop_hits_path)) {
  spop_hits <- readRDS(spop_hits_path)
  sizes     <- attr(spop_hits, "group_sizes")

  mut_label <- paste0(SUBTYPE_GENE, "_MUT")
  wt_label  <- paste0(SUBTYPE_GENE, "_WT")

  p_spop <- frequency_dot_plot(
    spop_hits,
    group1   = mut_label,
    group2   = wt_label,
    display1 = sprintf("%s-MUT (n = %s)", SUBTYPE_GENE, sizes[[mut_label]]),
    display2 = sprintf("%s-WT (n = %s)",  SUBTYPE_GENE, sizes[[wt_label]])
  )

  if (!is.null(p_spop)) {
    save_figure(p_spop, "figure3_spop_mut_vs_wt_dotplot.png",
                width = 8, height = 7)
  }
} else {
  message("Skipping Figure 3: run R/04_spop_mut_vs_wt_mutations.R first.")
}
