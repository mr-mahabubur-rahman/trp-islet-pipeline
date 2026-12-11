#!/usr/bin/env Rscript
# Step 6: Filter to TRP channel superfamily isoforms, compare alpha- vs beta-cell
# expression per isoform, and reproduce Figure-2-style TPM plots from
# Matos, Andersson & Islam (2022).
#
# Usage:
#   Rscript 06_trp_analysis.R data/tpm_matrix.rds results/
#
# Requires: tidyverse, ggplot2, pheatmap

suppressPackageStartupMessages({
  library(tidyverse)
  library(pheatmap)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript 06_trp_analysis.R tpm_matrix.rds output_dir")
}

tpm_rds    <- args[1]
output_dir <- args[2]
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

data <- readRDS(tpm_rds)
tpm_mat <- data$tpm_matrix
samples <- data$samples

## ---- 1. Define the TRP channel gene superfamily ----
## Human TRP channels fall into six subfamilies: TRPC, TRPV, TRPM, TRPA, TRPP,
## TRPML (gene symbol prefix MCOLN). Adjust/extend this list as needed —
## this covers all annotated human TRP channel genes.
trp_gene_symbols <- c(
  # TRPC (canonical)
  "TRPC1", "TRPC3", "TRPC4", "TRPC5", "TRPC6", "TRPC7",
  # TRPV (vanilloid)
  "TRPV1", "TRPV2", "TRPV3", "TRPV4", "TRPV5", "TRPV6",
  # TRPM (melastatin)
  "TRPM1", "TRPM2", "TRPM3", "TRPM4", "TRPM5", "TRPM6", "TRPM7", "TRPM8",
  # TRPA (ankyrin)
  "TRPA1",
  # TRPP (polycystin)
  "PKD1", "PKD2", "PKD2L1", "PKD2L2",
  # TRPML (mucolipin)
  "MCOLN1", "MCOLN2", "MCOLN3"
)

trp_data <- tpm_mat %>%
  filter(gene_symbol %in% trp_gene_symbols) %>%
  filter(!is.na(transcript_name))

if (nrow(trp_data) == 0) {
  stop("No TRP channel transcripts found — check gene_symbol annotation in tpm_matrix.rds")
}

## ---- 2. Reshape to long format: one row per (isoform, sample) ----
sample_cols <- samples$sample_id

trp_long <- trp_data %>%
  select(TXNAME, transcript_name, gene_symbol, all_of(sample_cols)) %>%
  pivot_longer(cols = all_of(sample_cols), names_to = "sample_id", values_to = "TPM") %>%
  left_join(samples %>% select(sample_id, cell_type), by = "sample_id")

write_csv(trp_long, file.path(output_dir, "trp_isoform_tpm_long.csv"))

## ---- 3. Alpha vs beta differential expression per isoform ----
## Small n (6 alpha, 7 beta) -> nonparametric Wilcoxon rank-sum test is
## appropriate; report fold-change (mean TPM ratio) alongside p-value.
de_results <- trp_long %>%
  group_by(TXNAME, transcript_name, gene_symbol) %>%
  summarise(
    mean_alpha = mean(TPM[cell_type == "alpha"], na.rm = TRUE),
    mean_beta  = mean(TPM[cell_type == "beta"], na.rm = TRUE),
    log2FC_alpha_vs_beta = log2((mean_alpha + 0.01) / (mean_beta + 0.01)),
    p_value = tryCatch(
      wilcox.test(
        TPM[cell_type == "alpha"],
        TPM[cell_type == "beta"]
      )$p.value,
      error = function(e) NA_real_
    ),
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
  arrange(p_adj)

write_csv(de_results, file.path(output_dir, "trp_isoform_differential_expression.csv"))

message("Top differentially expressed TRP isoforms (alpha vs beta):")
print(head(de_results, 15))

## ---- 4. Per-isoform TPM boxplots (Figure 2 style), one file per gene ----
plot_dir <- file.path(output_dir, "isoform_plots")
dir.create(plot_dir, showWarnings = FALSE)

for (g in unique(trp_long$gene_symbol)) {
  gene_data <- trp_long %>% filter(gene_symbol == g)

  p <- ggplot(gene_data, aes(x = transcript_name, y = TPM, fill = cell_type)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7, position = position_dodge(0.8)) +
    geom_jitter(aes(color = cell_type), position = position_dodge(0.8), size = 1.5) +
    labs(
      title = paste0(g, " isoform expression: alpha- vs beta-cells"),
      x = "Isoform", y = "TPM"
    ) +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  ggsave(
    filename = file.path(plot_dir, paste0(g, "_isoform_TPM.png")),
    plot = p, width = 7, height = 5, dpi = 150
  )
}

## ---- 5. Heatmap of all significant TRP isoforms (padj < 0.05) ----
sig_tx <- de_results %>% filter(!is.na(p_adj) & p_adj < 0.05) %>% pull(TXNAME)

if (length(sig_tx) >= 2) {
  mat_for_heatmap <- trp_data %>%
    filter(TXNAME %in% sig_tx) %>%
    select(transcript_name, all_of(sample_cols)) %>%
    column_to_rownames("transcript_name") %>%
    as.matrix() %>%
    log2(. + 1)

  annotation_col <- samples %>%
    column_to_rownames("sample_id") %>%
    select(cell_type)

  png(file.path(output_dir, "trp_significant_isoforms_heatmap.png"),
      width = 1200, height = 900, res = 150)
  pheatmap(
    mat_for_heatmap,
    annotation_col = annotation_col,
    scale = "row",
    main = "Significant TRP isoforms (log2 TPM, row z-score), alpha vs beta"
  )
  dev.off()
} else {
  message("Fewer than 2 significant isoforms (padj < 0.05) — skipping heatmap")
}

message("Done. Results written to ", output_dir)
