#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(tidyverse)
  library(grid)
})

de_res  <- read_csv("results/trp_isoform_donor_adjusted_DE_and_DTU.csv", show_col_types = FALSE)
long_df <- read_csv("results/trp_isoform_tpm_long.csv", show_col_types = FALSE)
samples <- read_csv("samples.csv", show_col_types = FALSE)

volc_df <- de_res %>%
  mutate(
    sig = case_when(
      FDR_donor_adj < 0.05 & donor_adj_log2FC < 0 ~ "Beta (FDR < 0.05)",
      FDR_donor_adj < 0.05 & donor_adj_log2FC > 0 ~ "Alpha (FDR < 0.05)",
      p_value_donor_adj < 0.05 ~ "Nominal (p < 0.05)",
      TRUE ~ "NS"
    ),
    lbl = ifelse(FDR_donor_adj < 0.05 | transcript_name %in% c("TRPM4-208", "TRPV4-205", "TRPC7-201"), transcript_name, ""),
    nudge_y = case_when(
      transcript_name == "TRPM4-208" ~ 0.38,
      transcript_name == "TRPV4-205" ~ 0.22,
      transcript_name == "TRPC7-201" ~ -0.22,
      TRUE ~ 0.16
    ),
    nudge_x = case_when(
      transcript_name == "TRPM3-202" ~ 0.5,
      transcript_name == "TRPC4-206" ~ -0.4,
      TRUE ~ 0
    )
  )

pA <- ggplot(volc_df, aes(donor_adj_log2FC, -log10(FDR_donor_adj), color = sig)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey45") +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey60") +
  geom_point(size = 2.3) +
  geom_text(aes(label = lbl, x = donor_adj_log2FC + nudge_x, y = -log10(FDR_donor_adj) + nudge_y),
            size = 2.9, fontface = "bold", show.legend = FALSE) +
  scale_x_continuous(limits = c(-9.5, 6.8)) +
  scale_y_continuous(limits = c(0, 4.1)) +
  scale_color_manual(values = c("Beta (FDR < 0.05)" = "#1B9E77", "Alpha (FDR < 0.05)" = "#D95F02", "Nominal (p < 0.05)" = "#7570B3", "NS" = "grey72")) +
  labs(title = "A. Donor-Adjusted TRP Isoform DE", x = "Donor-Adjusted log2FC (Alpha / Beta)", y = "-log10(BH FDR)", color = NULL) +
  theme_bw(base_size = 11) + theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

fdr_tx <- de_res %>% filter(FDR_donor_adj < 0.05) %>% pull(TXNAME)
slope_df <- long_df %>%
  filter(TXNAME %in% fdr_tx) %>%
  left_join(samples %>% select(sample_id, prep_method), by = "sample_id") %>%
  mutate(
    donor = str_extract(sample_id, "\\d+$"),
    cell = factor(cell_type, levels = c("beta", "alpha"), labels = c("Beta", "Alpha")),
    tx = factor(transcript_name, levels = c("TRPM3-202", "TRPM3-218", "TRPM3-212", "TRPC4-206"))
  )

pB <- ggplot(slope_df, aes(cell, TPM, group = donor)) +
  geom_line(aes(linetype = prep_method), color = "grey55") +
  geom_point(aes(color = cell, shape = prep_method), size = 3) +
  facet_wrap(~ tx, scales = "free_y", ncol = 2) +
  scale_color_manual(values = c("Beta" = "#1B9E77", "Alpha" = "#D95F02")) +
  labs(title = "B. Paired Donor Expression (FDR < 0.01)", x = NULL, y = "TPM", color = "Cell", shape = "Prep", linetype = "Prep") +
  theme_bw(base_size = 11) + theme(legend.position = "bottom", plot.title = element_text(face = "bold"), strip.text = element_text(face = "bold"))

comp_df <- long_df %>%
  filter(gene_symbol == "TRPM3") %>%
  group_by(cell_type, transcript_name) %>%
  summarise(m = mean(TPM), .groups = "drop") %>%
  group_by(cell_type) %>%
  mutate(pct = 100 * m / sum(m), grp = ifelse(pct >= 6, transcript_name, "Other (<6%)")) %>%
  group_by(cell_type, grp) %>%
  summarise(pct = sum(pct), .groups = "drop") %>%
  mutate(cell = factor(cell_type, levels = c("beta", "alpha"), labels = c("Beta", "Alpha")))

pC <- ggplot(comp_df, aes(cell, pct, fill = grp)) +
  geom_col(width = 0.55, color = "white", linewidth = 0.35) +
  scale_fill_brewer(palette = "Set3") +
  labs(title = "C. TRPM3 Isoform Repertoire", x = NULL, y = "Share of TRPM3 Pool (%)", fill = "Isoform") +
  theme_bw(base_size = 11) + theme(plot.title = element_text(face = "bold"))

pdf("results/publication_figures/Figure_1_TRP_Isoforms_Composite.pdf", width = 12, height = 8.67, useDingbats = FALSE)
grid.newpage()
pushViewport(viewport(layout = grid.layout(2, 2, widths = unit(c(1.05, 1.15), "null"))))
print(pA, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
print(pC, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
print(pB, vp = viewport(layout.pos.row = 1:2, layout.pos.col = 2))
dev.off()
cat("Saved polished results/Figure_TRP_Isoforms_Composite.png\n")
