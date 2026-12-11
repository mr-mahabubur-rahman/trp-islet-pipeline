#!/usr/bin/env Rscript
# Step 7: Donor-paired & covariate-adjusted TRP isoform differential expression,
#         Isoform Usage Fraction (DTU), and publication heatmap.

suppressPackageStartupMessages({
  library(tidyverse)
  library(pheatmap)
})

long_csv   <- "results/trp_isoform_tpm_long.csv"
output_dir <- "results"

df_long <- read_csv(long_csv, show_col_types = FALSE) %>%
  mutate(
    donor = str_extract(sample_id, "\\d+$"),
    log2_tpm = log2(TPM + 0.01)
  )

# Filter to expressed TRP isoforms (mean TPM >= 0.1 in at least one cell type)
expr_tx <- df_long %>%
  group_by(TXNAME, transcript_name, gene_symbol, cell_type) %>%
  summarise(mean_tpm = mean(TPM), .groups = "drop") %>%
  pivot_wider(names_from = cell_type, values_from = mean_tpm, names_prefix = "mean_") %>%
  filter(mean_alpha >= 0.1 | mean_beta >= 0.1)

df_expr <- df_long %>%
  semi_join(expr_tx, by = "TXNAME")

# Build isoform x sample log2(TPM + 0.01) matrix
sample_meta <- read_csv("samples.csv", show_col_types = FALSE) %>% mutate(donor = str_extract(sample_id, "\\d+$")) %>%
  distinct(sample_id, cell_type, donor, prep_method) %>%
  arrange(cell_type, donor)

mat <- df_expr %>%
  select(TXNAME, sample_id, log2_tpm) %>%
  pivot_wider(names_from = sample_id, values_from = log2_tpm) %>%
  column_to_rownames("TXNAME") %>%
  as.matrix()
mat <- mat[, sample_meta$sample_id]

# 1. Fixed-effects donor-blocked linear model (~ donor + cell_type) with empirical Bayes moderation
design <- model.matrix(~ factor(donor) + factor(cell_type, levels = c("beta", "alpha")), data = sample_meta)
fit <- lm.fit(design, t(mat))
coef_idx <- ncol(design)
beta_hat <- fit$coefficients[coef_idx, ]
df_resid <- fit$df.residual
s2 <- colSums(fit$residuals^2) / df_resid

# Empirical Bayes variance shrinkage (Smyth 2004)
log_s2 <- log(pmax(s2, 1e-8))
e_log_s2 <- mean(log_s2)
var_log_s2 <- max(var(log_s2) - trigamma(df_resid / 2), 0.01)
d0 <- 2 * trigamma(var_log_s2)
if (!is.finite(d0) || d0 > 1e4) d0 <- 1e4
s0_sq <- exp(e_log_s2 - digamma(df_resid / 2) + log(df_resid / 2))
s2_post <- (d0 * s0_sq + df_resid * s2) / (d0 + df_resid)

cov_unscaled <- chol2inv(qr.R(fit$qr))[coef_idx, coef_idx]
se_post <- sqrt(s2_post * cov_unscaled)
t_mod <- beta_hat / se_post
p_mod <- 2 * pt(-abs(t_mod), df = d0 + df_resid)

# 2. Paired donor mean log2FC across the 6 complete donors (01, 03, 04, 05, 06, 07)
paired_donors <- c("01", "03", "04", "05", "06", "07")
paired_summary <- df_expr %>%
  filter(donor %in% paired_donors) %>%
  select(TXNAME, donor, cell_type, log2_tpm) %>%
  pivot_wider(names_from = cell_type, values_from = log2_tpm) %>%
  group_by(TXNAME) %>%
  summarise(
    paired_log2FC_alpha_vs_beta = mean(alpha - beta),
    paired_t_p = tryCatch(t.test(alpha, beta, paired = TRUE)$p.value, error = function(e) NA_real_),
    .groups = "drop"
  )

# 3. Isoform Usage Fraction (IF = Isoform TPM / Total Gene TPM) for DTU
dtu_summary <- df_long %>%
  group_by(gene_symbol, sample_id, cell_type, donor) %>%
  mutate(
    gene_tpm = sum(TPM),
    isoform_fraction = ifelse(gene_tpm > 0.5, TPM / gene_tpm, NA_real_)
  ) %>%
  ungroup() %>%
  semi_join(expr_tx, by = "TXNAME") %>%
  group_by(TXNAME, cell_type) %>%
  summarise(mean_IF = mean(isoform_fraction, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = cell_type, values_from = mean_IF, names_prefix = "IF_") %>%
  mutate(delta_IF_alpha_minus_beta = IF_alpha - IF_beta)

# Combine all results
res <- expr_tx %>%
  mutate(
    donor_adj_log2FC = beta_hat[TXNAME],
    moderated_t = t_mod[TXNAME],
    p_value_donor_adj = p_mod[TXNAME],
    FDR_donor_adj = p.adjust(p_value_donor_adj, method = "BH")
  ) %>%
  left_join(paired_summary, by = "TXNAME") %>%
  left_join(dtu_summary, by = "TXNAME") %>%
  arrange(p_value_donor_adj)

write_csv(res, file.path(output_dir, "trp_isoform_donor_adjusted_DE_and_DTU.csv"))

cat("\n=== Top 20 TRP Isoforms (Donor-Blocked Moderated Linear Model) ===\n")
res %>%
  select(transcript_name, gene_symbol, mean_alpha, mean_beta, donor_adj_log2FC,
         delta_IF_alpha_minus_beta, p_value_donor_adj, FDR_donor_adj) %>%
  head(20) %>%
  as.data.frame() %>%
  print(row.names = FALSE, digits = 3)

cat("\nSignificant isoforms at FDR < 0.05:", sum(res$FDR_donor_adj < 0.05, na.rm = TRUE), "\n")
cat("Significant isoforms at FDR < 0.10:", sum(res$FDR_donor_adj < 0.10, na.rm = TRUE), "\n")

# 4. Generate publication heatmap of top differentially expressed isoforms (FDR < 0.10 or top 20)
sig_df <- res %>% filter(FDR_donor_adj < 0.10)
if (nrow(sig_df) < 5) sig_df <- head(res, 20)

hm_mat <- mat[sig_df$TXNAME, ]
rownames(hm_mat) <- sig_df$transcript_name

ann_col <- sample_meta %>%
  select(sample_id, Cell_Type = cell_type, Prep_Method = prep_method, Donor = donor) %>%
  column_to_rownames("sample_id")

ann_colors <- list(
  Cell_Type = c(alpha = "#D95F02", beta = "#1B9E77"),
  Prep_Method = c(TruSeq = "#7570B3", Ovation = "#E7298A")
)

png("results/publication_figures/Figure_2_TRP_Isoforms_Heatmap.png", width = 2550, height = 2100, res = 300)
pheatmap(
  hm_mat,
  scale = "row",
  annotation_col = ann_col,
  annotation_colors = ann_colors,
  cluster_cols = TRUE,
  cluster_rows = TRUE,
  fontsize_row = 9,
  fontsize_col = 10,
  fontsize = 11, main = "Differentially Expressed TRP Channel Isoforms\n(Human Pancreatic Alpha vs. Beta Cells)"
)
dev.off()
cat("Saved heatmap to results/trp_significant_isoforms_heatmap.png\n")
