source(file.path("R", "utils.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(aod)
})

alterations <- read_alterations(panel_only = TRUE)
stages      <- split_by_stage(alterations)

n_met <- n_distinct(stages$metastatic$SAMPLE_ID)
n_pri <- n_distinct(stages$primary$SAMPLE_ID)

message(sprintf("Metastatic n = %d, primary n = %d", n_met, n_pri))

# Genes tested: those reaching nominal significance in the Fisher screen.
hits_path <- file.path(TABLE_DIR, "primary_vs_metastatic_nominal_hits.rds")
if (!file.exists(hits_path)) {
  stop("Run R/02_primary_vs_metastatic_mutations.R first.", call. = FALSE)
}
genes <- readRDS(hits_path)$GENE

if (length(genes) == 0) {
  message("No genes reached nominal significance in script 02; nothing to model.")
  write_table(
    tibble(GENE = character(), n_altered_met = integer(),
           n_altered_primary = integer(), estimate = numeric(),
           std_error = numeric(), p_value = numeric(),
           fisher_p_value = numeric(), note = character()),
    "supp_table2_beta_binomial_stage_enrichment.xlsx"
  )
  # `quit` would kill run_all.R, so stop the script here without erroring.
  invisible(NULL)
} else {

message(sprintf("Fitting beta-binomial models for %d gene(s).", length(genes)))

count_altered <- function(data, gene) {
  n_distinct(data$SAMPLE_ID[data$GENE == gene])
}

extract_fixed_coefficients <- function(fit) {

  candidates <- list(
    function() suppressWarnings(summary(fit)@Coef),
    function() suppressWarnings(summary(fit)@FixedCoef),
    function() suppressWarnings(fit@Coef)
  )

  for (get in candidates) {
    coefs <- tryCatch(get(), error = function(e) NULL)
    if (is.matrix(coefs) && ncol(coefs) >= 4 && !is.null(rownames(coefs))) {
      return(coefs)
    }
  }

  warning(
    "Could not extract fixed-effect coefficients from the betabin fit. ",
    "Check the installed version of 'aod'.",
    call. = FALSE
  )
  NULL
}

fit_beta_binomial <- function(gene) {

  mutated <- c(count_altered(stages$metastatic, gene),
               count_altered(stages$primary,    gene))
  total   <- c(n_met, n_pri)
  group   <- factor(c("Met", "Primary"), levels = c("Met", "Primary"))

  model_data <- data.frame(mutated = mutated, total = total, group = group)

  fit <- tryCatch(
    suppressWarnings(
      aod::betabin(cbind(mutated, total - mutated) ~ group,
                   random = ~ 1,
                   data   = model_data)
    ),
    error = function(e) NULL
  )

  if (is.null(fit)) {
    return(tibble(
      GENE              = gene,
      n_altered_met     = mutated[1],
      n_altered_primary = mutated[2],
      estimate          = NA_real_,
      std_error         = NA_real_,
      p_value           = NA_real_,
      fisher_p_value    = stats::fisher.test(
                            matrix(c(mutated[1], mutated[2],
                                     total[1] - mutated[1],
                                     total[2] - mutated[2]), nrow = 2)
                          )$p.value,
      note              = "model failed to fit; use fisher_p_value"
    ))
  }

  coefs <- extract_fixed_coefficients(fit)

  term <- paste0("group", levels(group)[2])

  row <- if (!is.null(coefs) && term %in% rownames(coefs)) {
    coefs[term, , drop = FALSE]
  } else {
    NULL
  }

  separated <- any(mutated == 0 | mutated == total)

  tibble(
    GENE              = gene,
    n_altered_met     = mutated[1],
    n_altered_primary = mutated[2],
    estimate          = if (is.null(row)) NA_real_ else row[1, 1],
    std_error         = if (is.null(row)) NA_real_ else row[1, 2],
    p_value           = if (is.null(row) || separated) NA_real_ else row[1, 4],
    fisher_p_value    = stats::fisher.test(
                          matrix(c(mutated[1], mutated[2],
                                   total[1] - mutated[1],
                                   total[2] - mutated[2]), nrow = 2)
                        )$p.value,
    note              = if (separated) {
      "non-estimable: complete separation; use fisher_p_value"
    } else {
      NA_character_
    }
  )
}

results <- bind_rows(lapply(genes, fit_beta_binomial)) %>%
  arrange(p_value)

n_sep <- sum(grepl("separation", results$note))
if (n_sep > 0) {
  message(sprintf(
    "%d gene(s) show complete separation; beta-binomial p reported as NA, Fisher p supplied.",
    n_sep
  ))
}


write_table(results, "supp_table2_beta_binomial_stage_enrichment.xlsx")

}  
