#!/usr/bin/env Rscript
# Step 5: Import per-sample Salmon quant.sf files into a single isoform x sample
# TPM matrix, annotated with gene symbol / gene biotype.
#
# Usage:
#   Rscript 05_import_quantify.R samples.csv salmon_quant_dir ref_dir output_rds

suppressPackageStartupMessages({
  library(tidyverse)
  library(tximport)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Usage: Rscript 05_import_quantify.R samples.csv salmon_quant_dir ref_dir output_rds")
}

samples_csv <- args[1]
quant_dir   <- args[2]
ref_dir     <- args[3]
output_rds  <- args[4]

samples <- read_csv(samples_csv, show_col_types = FALSE) %>%
  filter(!is.na(sample_id))

quant_files <- file.path(quant_dir, samples$sample_id, "quant.sf")
names(quant_files) <- samples$sample_id

missing <- quant_files[!file.exists(quant_files)]
if (length(missing) > 0) {
  warning("Missing quant.sf for: ", paste(names(missing), collapse = ", "))
  samples <- samples[file.exists(quant_files), ]
  quant_files <- quant_files[file.exists(quant_files)]
}

gtf_files <- list.files(ref_dir, pattern = "\\.gtf\\.gz$", full.names = TRUE)
if (length(gtf_files) == 0) {
  stop("No GTF found in ", ref_dir, " — did Step 3 finish downloading it?")
}
gtf_file <- gtf_files[1]

suppressPackageStartupMessages(library(rtracklayer))
gtf <- import(gtf_file)
gtf_df <- as.data.frame(gtf)

# Support both GENCODE (gene_type / transcript_type) and Ensembl (gene_biotype / transcript_biotype)
if (!"gene_biotype" %in% names(gtf_df) && "gene_type" %in% names(gtf_df)) {
  gtf_df$gene_biotype <- gtf_df$gene_type
}
if (!"transcript_biotype" %in% names(gtf_df) && "transcript_type" %in% names(gtf_df)) {
  gtf_df$transcript_biotype <- gtf_df$transcript_type
}

tx2gene <- gtf_df %>%
  filter(type == "transcript") %>%
  transmute(
    TXNAME             = transcript_id,
    GENEID             = gene_id,
    gene_symbol        = gene_name,
    transcript_name    = transcript_name,
    gene_biotype       = gene_biotype,
    transcript_biotype = transcript_biotype
  ) %>%
  distinct()

txi <- tximport(
  quant_files,
  type = "salmon",
  txOut = TRUE,
  countsFromAbundance = "no"
)

tpm_mat <- as.data.frame(txi$abundance) %>%
  rownames_to_column("TXNAME") %>%
  mutate(
    TXNAME_clean     = str_remove(TXNAME, "\\|.*$"),
    TXNAME_noversion = str_remove(TXNAME_clean, "\\.\\d+$")
  ) %>%
  left_join(
    tx2gene %>% mutate(TXNAME_noversion = str_remove(TXNAME, "\\.\\d+$")),
    by = "TXNAME_noversion", suffix = c("", "_gtf")
  )

result <- list(
  tpm_matrix    = tpm_mat,
  samples       = samples,
  tx2gene       = tx2gene,
  counts_matrix = as.data.frame(txi$counts) %>% rownames_to_column("TXNAME")
)

saveRDS(result, output_rds)

message("Saved isoform TPM matrix (", nrow(tpm_mat), " transcripts x ",
        nrow(samples), " samples) to ", output_rds)
