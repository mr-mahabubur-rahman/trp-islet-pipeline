#!/usr/bin/env Rscript
# Step 8: Extract GENCODE v49 structural annotations (exons, CDS, biotypes) for top TRP isoforms
#         and perform TruSeq vs. Ovation stratified sensitivity analysis + reproducibility export.

suppressPackageStartupMessages({
  library(tidyverse)
})

gtf_path <- "/tmp/top_trp_gtf.tsv"
long_csv <- "results/trp_isoform_tpm_long.csv"
de_csv   <- "results/trp_isoform_donor_adjusted_DE_and_DTU.csv"
out_dir  <- "results"

de_res <- read_csv(de_csv, show_col_types = FALSE)
top_tx <- de_res %>%
  filter(FDR_donor_adj < 0.05 | p_value_donor_adj < 0.05) %>%
  pull(TXNAME)

cat("=== 1. Extracting GENCODE v49 Structural Details for Top TRP Isoforms ===\n")
# Parse GTF attributes for target transcripts
gtf_lines <- read_lines(gtf_path)
gtf_lines <- gtf_lines[!str_starts(gtf_lines, "#")]

# Keep lines matching any top transcript ID
pattern <- paste(gsub("\\.", "\\\\.", top_tx), collapse = "|")
matched <- gtf_lines[str_detect(gtf_lines, pattern)]

parse_attr <- function(attr_str, key) {
  m <- str_match(attr_str, paste0(key, ' "([^"]+)"'))
  m[, 2]
}

gtf_df <- tibble(raw = matched) %>%
  separate(raw, into = c("seqname", "source", "feature", "start", "end", "score", "strand", "frame", "attr"),
           sep = "\t", convert = TRUE) %>%
  mutate(
    TXNAME          = parse_attr(attr, "transcript_id"),
    transcript_name = parse_attr(attr, "transcript_name"),
    gene_symbol     = parse_attr(attr, "gene_name"),
    transcript_type = parse_attr(attr, "transcript_type"),
    tag             = parse_attr(attr, "tag"),
    length_bp       = end - start + 1
  ) %>%
  filter(TXNAME %in% top_tx)

struct_summary <- gtf_df %>%
  group_by(TXNAME, transcript_name, gene_symbol, transcript_type, seqname, strand) %>%
  summarise(
    tx_span_bp     = sum(length_bp[feature == "transcript"]),
    exon_count     = sum(feature == "exon"),
    exonic_len_bp  = sum(length_bp[feature == "exon"]),
    cds_exon_count = sum(feature == "CDS"),
    cds_len_bp     = sum(length_bp[feature == "CDS"]),
    protein_aa     = ifelse(cds_len_bp > 0, floor(cds_len_bp / 3), 0),
    tags           = paste(unique(na.omit(tag)), collapse = "; "),
    .groups = "drop"
  ) %>%
  left_join(
    de_res %>% select(TXNAME, mean_alpha, mean_beta, donor_adj_log2FC, delta_IF_alpha_minus_beta, FDR_donor_adj),
    by = "TXNAME"
  ) %>%
  arrange(FDR_donor_adj)

write_csv(struct_summary, file.path(out_dir, "trp_top_isoforms_gencode_v49_structure.csv"))

struct_summary %>%
  select(transcript_name, gene_symbol, transcript_type, exon_count, exonic_len_bp, protein_aa, FDR_donor_adj) %>%
  as.data.frame() %>%
  print(row.names = FALSE, digits = 3)

cat("\n=== 2. Stratified Sensitivity Check: TruSeq vs. Ovation Batches ===\n")
samples <- read_csv("samples.csv", show_col_types = FALSE)
df_long <- read_csv(long_csv, show_col_types = FALSE) %>%
  left_join(samples %>% select(sample_id, prep_method), by = "sample_id") %>%
  filter(TXNAME %in% (de_res %>% filter(FDR_donor_adj < 0.05) %>% pull(TXNAME)))

batch_check <- df_long %>%
  group_by(transcript_name, gene_symbol, prep_method, cell_type) %>%
  summarise(mean_TPM = mean(TPM), .groups = "drop") %>%
  pivot_wider(names_from = c(prep_method, cell_type), values_from = mean_TPM) %>%
  mutate(
    TruSeq_log2FC  = log2((TruSeq_alpha + 0.01) / (TruSeq_beta + 0.01)),
    Ovation_log2FC = log2((Ovation_alpha + 0.01) / (Ovation_beta + 0.01)),
    Direction_Consistent = sign(TruSeq_log2FC) == sign(Ovation_log2FC)
  )

write_csv(batch_check, file.path(out_dir, "trp_fdr05_batch_sensitivity_check.csv"))
print(as.data.frame(batch_check), row.names = FALSE, digits = 3)

cat("\n=== 3. Saving R Session Info for Reproducibility ===\n")
writeLines(capture.output(sessionInfo()), file.path(out_dir, "R_sessionInfo.txt"))
cat("Saved structural summary, batch check, and R_sessionInfo.txt to results/\n")
