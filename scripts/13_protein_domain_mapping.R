#!/usr/bin/env Rscript
# ==============================================================================
# Script 13: Functional Protein Domain Mapping onto Top TRP Isoforms
# Maps UniProt/InterPro structural domains (MHR/Ankyrin, S1-S4, S5-Pore-S6,
# TRP Helix, Coiled-Coil) onto TRPM3-202, TRPM3-218, TRPM3-212, and TRPC4-206
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
})

source("scripts/00_config.R")

cat("=== Running Script 13: Protein Domain Architecture Mapping ===\n")

# 1. Define isoform protein lengths & structural domain coordinates (aa)
# Based on UniProt Q9HCF6 (TRPM3) and Q9UBN4 (TRPC4) & GENCODE v49 CDS spans
isoform_meta <- tribble(
  ~isoform,     ~gene,   ~cell_bias,       ~aa_len, ~fdr_label,
  "TRPM3-202",  "TRPM3", "Beta-enriched",  1711,    "log2FC = -8.11, FDR = 2.3e-4",
  "TRPM3-218",  "TRPM3", "Beta-enriched",  1719,    "log2FC = -6.75, FDR = 0.0081",
  "TRPM3-212",  "TRPM3", "Truncated (Beta/Alpha)", 275, "log2FC = -2.76, FDR = 0.0081 (Truncated)",
  "TRPC4-206",  "TRPC4", "Alpha-enriched",  977,    "log2FC = +5.32, FDR = 0.0081"
)

domains_df <- tribble(
  ~isoform,     ~domain,                        ~start_aa, ~end_aa, ~category,
  # TRPM3-202 (1,711 aa - Full-length pore-forming channel)
  "TRPM3-202",  "N-Terminal MHR1-4 Domains",    115,       745,     "N-Terminal Regulatory",
  "TRPM3-202",  "S1-S4 Sensor Domain",          770,       945,     "Transmembrane (S1-S4)",
  "TRPM3-202",  "S5-Pore-S6 Ion Channel Pore",  955,       1095,    "Ion-Conducting Pore (S5-P-S6)",
  "TRPM3-202",  "TRP Box Helix",                1105,      1130,    "TRP Signature Motif",
  "TRPM3-202",  "Coiled-Coil Tetramerization",  1210,      1285,    "Assembly / Coiled-Coil",

  # TRPM3-218 (1,719 aa - Full-length pore-forming channel)
  "TRPM3-218",  "N-Terminal MHR1-4 Domains",    115,       753,     "N-Terminal Regulatory",
  "TRPM3-218",  "S1-S4 Sensor Domain",          778,       953,     "Transmembrane (S1-S4)",
  "TRPM3-218",  "S5-Pore-S6 Ion Channel Pore",  963,       1103,    "Ion-Conducting Pore (S5-P-S6)",
  "TRPM3-218",  "TRP Box Helix",                1113,      1138,    "TRP Signature Motif",
  "TRPM3-218",  "Coiled-Coil Tetramerization",  1218,      1293,    "Assembly / Coiled-Coil",

  # TRPM3-212 (275 aa - C-terminally truncated; retains only N-terminal MHR1/2)
  "TRPM3-212",  "Partial N-Terminal MHR1/2",    115,       275,     "N-Terminal Regulatory",

  # TRPC4-206 (977 aa - Full-length canonical receptor-operated channel)
  "TRPC4-206",  "Ankyrin Repeats (ANK1-4)",     35,        235,     "N-Terminal Regulatory",
  "TRPC4-206",  "S1-S4 Sensor Domain",          365,       515,     "Transmembrane (S1-S4)",
  "TRPC4-206",  "S5-Pore-S6 Ion Channel Pore",  525,       625,     "Ion-Conducting Pore (S5-P-S6)",
  "TRPC4-206",  "TRP Box Helix",                632,       655,     "TRP Signature Motif",
  "TRPC4-206",  "CIRB / Coiled-Coil Domain",    695,       785,     "Assembly / Coiled-Coil"
)

# 2. Save Domain Retention Audit Table
domain_audit <- isoform_meta %>%
  mutate(
    has_S1_S4      = isoform %in% c("TRPM3-202", "TRPM3-218", "TRPC4-206"),
    has_Pore_S5_S6 = isoform %in% c("TRPM3-202", "TRPM3-218", "TRPC4-206"),
    has_TRP_Box    = isoform %in% c("TRPM3-202", "TRPM3-218", "TRPC4-206"),
    has_CoiledCoil = isoform %in% c("TRPM3-202", "TRPM3-218", "TRPC4-206"),
    predicted_channel_competence = if_else(
      has_Pore_S5_S6 & has_CoiledCoil,
      "Pore-forming, tetramerization-competent channel subunit",
      "Pore-deficient N-terminal fragment (non-conducting)"
    )
  )

write_csv(domain_audit, "results/tables/trp_isoform_protein_domain_audit.csv")

# 3. Generate Figure 4: Protein Domain Architecture & Pore Competence
domain_colors <- c(
  "N-Terminal Regulatory"         = "#4E79A7",
  "Transmembrane (S1-S4)"         = "#F28E2B",
  "Ion-Conducting Pore (S5-P-S6)" = "#E15759",
  "TRP Signature Motif"           = "#76B7B2",
  "Assembly / Coiled-Coil"        = "#59A14F"
)

plot_df <- domains_df %>%
  left_join(isoform_meta, by = "isoform") %>%
  mutate(isoform = factor(isoform, levels = rev(isoform_meta$isoform)))

backbone_df <- isoform_meta %>%
  mutate(isoform = factor(isoform, levels = rev(isoform_meta$isoform)))

p_domains <- ggplot() +
  # Full protein length backbone bar
  geom_segment(
    data = backbone_df,
    aes(x = 1, xend = aa_len, y = isoform, yend = isoform),
    color = "grey35", linewidth = 2.2
  ) +
  # Dashed ghost line showing missing pore/C-terminal region for truncated TRPM3-212
  geom_segment(
    data = filter(backbone_df, isoform == "TRPM3-212"),
    aes(x = 275, xend = 1719, y = isoform, yend = isoform),
    color = "#E15759", linetype = "dashed", linewidth = 0.9
  ) +
  annotate(
    "text", x = 1000, y = which(levels(backbone_df$isoform) == "TRPM3-212") + 0.24,
    label = "Missing S1-S6 Transmembrane Pore, TRP Box & Coiled-Coil (-1,444 aa)",
    color = "#B02A37", fontface = "italic", size = 3.2
  ) +
  # Colored functional domain blocks
  geom_rect(
    data = plot_df,
    aes(
      xmin = start_aa, xmax = end_aa,
      ymin = as.numeric(isoform) - 0.22,
      ymax = as.numeric(isoform) + 0.22,
      fill = category
    ),
    color = "white", linewidth = 0.4
  ) +
  # Amino acid length & statistical annotation at C-terminus
  geom_text(
    data = backbone_df,
    aes(
      x = aa_len + 35, y = isoform,
      label = paste0(aa_len, " aa\n(", fdr_label, ")")
    ),
    hjust = 0, size = 3.1, color = "grey15", lineheight = 0.95
  ) +
  scale_fill_manual(values = domain_colors, name = "Functional Domain") +
  scale_x_continuous(
    limits = c(0, 2320),
    breaks = seq(0, 1800, by = 300),
    expand = c(0.01, 0)
  ) +
  labs(
    title = "Functional Protein Domain Architecture of Significant Human Islet TRP Isoforms",
    subtitle = "Beta-enriched TRPM3-202/218 and alpha-enriched TRPC4-206 retain full S1-S6 pore & assembly domains; TRPM3-212 lacks the pore",
    x = "Amino Acid Position (N-terminus -> C-terminus)",
    y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 13.5),
    plot.subtitle = element_text(color = "grey30", size = 10.5),
    axis.text.y = element_text(face = "bold", size = 11, color = "black"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 10)
  ) +
  guides(fill = guide_legend(nrow = 2))

ggsave("results/publication_figures/Figure_4_TRP_Protein_Domain_Architecture.pdf",
       p_domains, width = 12, height = 5.6)
ggsave("results/publication_figures/Figure_4_TRP_Protein_Domain_Architecture.png",
       p_domains, width = 12, height = 5.6, dpi = 300)

cat("Saved Figure_4_TRP_Protein_Domain_Architecture.(pdf|png) and results/tables/trp_isoform_protein_domain_audit.csv\n")
