# Central configuration and parameter provenance for trp-islet-pipeline
suppressPackageStartupMessages({
  library(tidyverse)
  if (requireNamespace("conflicted", quietly = TRUE)) {
    conflicted::conflicts_prefer(dplyr::filter, dplyr::select, dplyr::lag, .quiet = TRUE)
  }
})

CFG <- list(
  samples_csv     = "samples.csv",
  long_tpm_csv    = "results/trp_isoform_tpm_long.csv",
  de_dtu_csv      = "results/trp_isoform_donor_adjusted_DE_and_DTU.csv",
  struct_csv      = "results/trp_top_isoforms_gencode_v49_structure.csv",
  out_dir         = "results",
  fig_dir         = "results/publication_figures",
  min_mean_tpm    = 0.1,    # [PROJECT] baseline expression threshold
  strict_mean_tpm = 0.5,    # [PROJECT] sensitivity sweep threshold
  pseudocount     = 0.01,   # [PROJECT] log2(TPM + c) offset
  fdr_cutoff      = 0.05,   # [PAPER/PROJECT] Benjamini-Hochberg FDR
  dpi             = 300,
  colors = list(
    alpha   = "#D95F02",
    beta    = "#1B9E77",
    nominal = "#7570B3",
    ns      = "grey72",
    truseq  = "#7570B3",
    ovation = "#E7298A"
  )
)
dir.create(CFG$fig_dir, showWarnings = FALSE, recursive = TRUE)
