#!/usr/bin/env Rscript
# Step 10: TruSeq vs Ovation Cohort Meta-Analysis, Method Sensitivity Sweep, & Vector PDF Export

source("scripts/00_config.R")
suppressPackageStartupMessages({
  library(grid)
  library(pheatmap)
})

samples <- read_csv(CFG$samples_csv, show_col_types = FALSE) %>%
  mutate(donor = str_extract(sample_id, "\\d+$"))
long_df <- read_csv(CFG$long_tpm_csv, show_col_types = FALSE) %>%
  left_join(samples %>% select(sample_id, prep_method, donor), by = "sample_id") %>%
  mutate(log2_tpm = log2(TPM + CFG$pseudocount))
de_res  <- read_csv(CFG$de_dtu_csv, show_col_types = FALSE)

# 1. Within-Platform Cohort DE (TruSeq vs Ovation) + Inverse-Variance & Fisher Meta-Analysis
calc_cohort_stats <- function(df, cohort_name) {
  sub <- df %>% filter(prep_method == cohort_name, TXNAME %in% de_res$TXNAME)
  sub %>%
    group_by(TXNAME, transcript_name, gene_symbol) %>%
    summarise(
      n_a = sum(cell_type == "alpha"),
      n_b = sum(cell_type == "beta"),
      m_a = mean(log2_tpm[cell_type == "alpha"]),
      m_b = mean(log2_tpm[cell_type == "beta"]),
      v_a = var(log2_tpm[cell_type == "alpha"]),
      v_b = var(log2_tpm[cell_type == "beta"]),
      log2FC = m_a - m_b,
      se = sqrt(pmax(v_a / n_a + v_b / n_b, 1e-4)),
      p_val = tryCatch(t.test(log2_tpm[cell_type == "alpha"], log2_tpm[cell_type == "beta"])$p.value,
                       error = function(e) 1.0),
      .groups = "drop"
    ) %>%
    mutate(p_val = ifelse(is.na(p_val), 1.0, pmax(p_val, 1e-16))) %>%
    rename_with(~ paste0(cohort_name, "_", .x), c(log2FC, se, p_val)) %>%
    select(TXNAME, transcript_name, gene_symbol, starts_with(cohort_name))
}

ts_df <- calc_cohort_stats(long_df, "TruSeq")
ov_df <- calc_cohort_stats(long_df, "Ovation")

meta_df <- ts_df %>%
  inner_join(ov_df, by = c("TXNAME", "transcript_name", "gene_symbol")) %>%
  mutate(
    w_ts = 1 / (TruSeq_se^2),
    w_ov = 1 / (Ovation_se^2),
    meta_log2FC = (w_ts * TruSeq_log2FC + w_ov * Ovation_log2FC) / (w_ts + w_ov),
    meta_se     = sqrt(1 / (w_ts + w_ov)),
    meta_z      = meta_log2FC / meta_se,
    meta_p      = 2 * pnorm(-abs(meta_z)),
    meta_FDR    = p.adjust(meta_p, method = "BH"),
    fisher_stat = -2 * (log(TruSeq_p_val) + log(Ovation_p_val)),
    fisher_p    = pchisq(fisher_stat, df = 4, lower.tail = FALSE),
    fisher_FDR  = p.adjust(fisher_p, method = "BH"),
    concordant  = sign(TruSeq_log2FC) == sign(Ovation_log2FC)
  ) %>%
  arrange(meta_p)

write_csv(meta_df, file.path(CFG$out_dir, "trp_platform_meta_analysis.csv"))

# 2. Sensitivity Summary Table across 4 Analytical Frameworks
wilcox_df <- read_csv("results/trp_isoform_differential_expression.csv", show_col_types = FALSE)
strict_tx <- de_res %>% filter(mean_alpha >= CFG$strict_mean_tpm | mean_beta >= CFG$strict_mean_tpm) %>%
  mutate(FDR_strict = p.adjust(p_value_donor_adj, method = "BH"))

sens_summary <- tibble(
  Framework = c(
    "1. Unblocked Wilcoxon (Baseline)",
    "2. Donor-Blocked Moderated LM (Primary)",
    "3. TruSeq + Ovation Inverse-Variance Meta",
    "4. Strict Expression Filter (TPM >= 0.5)"
  ),
  Isoforms_Tested = c(nrow(wilcox_df), nrow(de_res), nrow(meta_df), nrow(strict_tx)),
  Hits_FDR_05 = c(
    sum(wilcox_df$p_adj < 0.05, na.rm = TRUE),
    sum(de_res$FDR_donor_adj < 0.05, na.rm = TRUE),
    sum(meta_df$meta_FDR < 0.05, na.rm = TRUE),
    sum(strict_tx$FDR_strict < 0.05, na.rm = TRUE)
  ),
  Top_Hits = c(
    "None (n=6 vs 7 Wilcoxon ceiling: p_adj=0.097)",
    paste(de_res %>% filter(FDR_donor_adj < 0.05) %>% pull(transcript_name), collapse = ", "),
    paste(meta_df %>% filter(meta_FDR < 0.05) %>% pull(transcript_name), collapse = ", "),
    paste(strict_tx %>% filter(FDR_strict < 0.05) %>% pull(transcript_name), collapse = ", ")
  )
)
write_csv(sens_summary, file.path(CFG$out_dir, "trp_method_sensitivity_summary.csv"))
cat("\n=== Method Sensitivity Summary ===\n")
print(as.data.frame(sens_summary), row.names = FALSE)

# 3. Forest Plot of Cohort-Stratified & Meta-Analyzed Effect Sizes (Top 10 Isoforms)
forest_df <- meta_df %>%
  head(10) %>%
  select(transcript_name, TruSeq_log2FC, TruSeq_se, Ovation_log2FC, Ovation_se, meta_log2FC, meta_se) %>%
  pivot_longer(-transcript_name, names_to = c("Cohort", ".value"), names_sep = "_") %>%
  mutate(
    Cohort = recode(Cohort, meta = "Meta-Analysis (Pooled)"),
    Cohort = factor(Cohort, levels = c("Meta-Analysis (Pooled)", "Ovation", "TruSeq")),
    transcript_name = factor(transcript_name, levels = rev(unique(meta_df$transcript_name[1:10])))
  )

p_forest <- ggplot(forest_df, aes(x = log2FC, y = transcript_name, color = Cohort)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(xmin = log2FC - 1.96 * se, xmax = log2FC + 1.96 * se), orientation = "y",
                 width = 0.25, position = position_dodge(width = 0.6)) +
  geom_point(size = 2.6, position = position_dodge(width = 0.6)) +
  scale_color_manual(values = c("TruSeq" = CFG$colors$truseq,
                                "Ovation" = CFG$colors$ovation,
                                "Meta-Analysis (Pooled)" = "#1B9E77")) +
  labs(
    title = "Cross-Platform Meta-Analysis of Top TRP Isoforms (TruSeq vs. Ovation)",
    subtitle = "Points = log2FC (Alpha / Beta); bars = 95% confidence intervals",
    x = "log2 Fold Change (Alpha vs. Beta)", y = NULL, color = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

ggsave(file.path(CFG$fig_dir, "Figure_S1_Meta_Forest.png"), p_forest, width = 8.5, height = 5.5, dpi = CFG$dpi)
ggsave(file.path(CFG$fig_dir, "Figure_S1_Meta_Forest.pdf"), p_forest, width = 8.5, height = 5.5, useDingbats = FALSE)
cat("Saved 300 DPI PNG and editable Vector PDF to results/publication_figures/\n")
