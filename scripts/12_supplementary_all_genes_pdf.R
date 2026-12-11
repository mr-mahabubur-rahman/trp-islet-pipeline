#!/usr/bin/env Rscript
source("scripts/00_config.R")

long_df <- read_csv(CFG$long_tpm_csv, show_col_types = FALSE) %>%
  mutate(cell_label = factor(cell_type, levels = c("alpha", "beta"), labels = c("Alpha", "Beta")))

genes <- sort(unique(long_df$gene_symbol))

pdf(file.path(CFG$fig_dir, "Supplementary_File_S1_All_TRP_Gene_Boxplots.pdf"), width = 9.5, height = 5.5, useDingbats = FALSE)
for (g in genes) {
  sub <- long_df %>% filter(gene_symbol == g)
  p <- ggplot(sub, aes(x = transcript_name, y = TPM, fill = cell_label)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.75, width = 0.65, position = position_dodge(width = 0.75)) +
    geom_point(aes(color = cell_label), size = 2, position = position_dodge(width = 0.75)) +
    scale_fill_manual(values = c("Alpha" = CFG$colors$alpha, "Beta" = CFG$colors$beta)) +
    scale_color_manual(values = c("Alpha" = "#8C3B00", "Beta" = "#0E5A43")) +
    labs(
      title = paste0(g, " Isoform Expression in Human Pancreatic Alpha vs. Beta Cells (GENCODE v49)"),
      x = "GENCODE v49 Transcript Isoform", y = "Expression (TPM)", fill = "Cell Type", color = "Cell Type"
    ) +
    theme_bw(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 40, hjust = 1),
      plot.title = element_text(face = "bold"),
      panel.grid.minor = element_blank()
    )
  print(p)
}
dev.off()
cat("Saved 28-page color-matched PDF to results/publication_figures/Supplementary_File_S1_All_TRP_Gene_Boxplots.pdf\n")
