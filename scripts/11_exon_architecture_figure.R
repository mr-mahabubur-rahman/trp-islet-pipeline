#!/usr/bin/env Rscript
source("scripts/00_config.R")

tx_order <- c("TRPM3-218", "TRPM3-202", "TRPM3-212", "TRPC4-206", "TRPV4-205")
tx_labels <- c(
  "TRPM3-218" = "TRPM3-218 (Beta, FDR = 0.008)\nprotein_coding | 26 exons | 1,719 aa",
  "TRPM3-202" = "TRPM3-202 (Beta, FDR = 0.0002)\nprotein_coding | 25 exons | 1,711 aa",
  "TRPM3-212" = "TRPM3-212 (Beta, FDR = 0.008)\nprotein_coding (truncated) | 9 exons | 275 aa",
  "TRPC4-206" = "TRPC4-206 (Alpha, FDR = 0.008)\nprotein_coding | 11 exons | 977 aa",
  "TRPV4-205" = "TRPV4-205 (Alpha, p = 0.024)\nnonsense_mediated_decay | 16 exons | 552 aa"
)

gtf_raw <- read_tsv("/tmp/fig3_gtf.tsv", col_names = c("chr","src","feat","start","end","score","strand","frame","attr"), show_col_types = FALSE) %>%
  filter(feat %in% c("exon", "CDS")) %>%
  mutate(tx_name = str_match(attr, 'transcript_name "([^"]+)"')[, 2]) %>%
  filter(tx_name %in% tx_order)

# Normalize each transcript to its own 5' -> 3' span (0 to 1) with minimum visible exon width (0.006)
norm_df <- gtf_raw %>%
  group_by(tx_name) %>%
  mutate(
    t_min = min(start),
    t_max = max(end),
    t_len = pmax(t_max - t_min, 1),
    s_raw = ifelse(strand == "+", (start - t_min) / t_len, (t_max - end) / t_len),
    e_raw = ifelse(strand == "+", (end - t_min) / t_len, (t_max - start) / t_len),
    mid   = (s_raw + e_raw) / 2,
    half_w = pmax((e_raw - s_raw) / 2, 0.0035),
    xmin  = pmax(0, mid - half_w),
    xmax  = pmin(1, mid + half_w)
  ) %>%
  ungroup() %>%
  mutate(
    y_idx = match(tx_name, rev(tx_order)),
    enrichment = ifelse(str_detect(tx_name, "TRPM3"), "Beta-Enriched", "Alpha-Enriched")
  )

y_breaks <- 1:5
y_names  <- tx_labels[rev(tx_order)]

p_arch <- ggplot(norm_df) +
  geom_segment(data = tibble(y = 1:5), aes(x = 0, xend = 1, y = y, yend = y), color = "grey65", linewidth = 0.7) +
  geom_rect(data = filter(norm_df, feat == "exon"),
            aes(xmin = xmin, xmax = xmax, ymin = y_idx - 0.14, ymax = y_idx + 0.14, fill = enrichment),
            alpha = 0.35, color = NA) +
  geom_rect(data = filter(norm_df, feat == "CDS"),
            aes(xmin = xmin, xmax = xmax, ymin = y_idx - 0.27, ymax = y_idx + 0.27, fill = enrichment),
            color = NA) +
  scale_fill_manual(values = c("Beta-Enriched" = CFG$colors$beta, "Alpha-Enriched" = CFG$colors$alpha)) +
  scale_y_continuous(breaks = y_breaks, labels = y_names, limits = c(0.5, 5.5)) +
  scale_x_continuous(labels = scales::percent_format(), expand = expansion(mult = c(0.02, 0.03))) +
  labs(
    title = "GENCODE v49 Exon & Coding Sequence (CDS) Architecture",
    subtitle = "Tall dark bars = coding exons (CDS); thin light bars = UTRs (oriented 5' to 3' per transcript)",
    x = "Relative Transcript Span (5' -> 3')", y = NULL, fill = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "bottom",
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 10),
    panel.grid.minor = element_blank()
  )

ggsave(file.path(CFG$fig_dir, "Figure_3_TRP_Exon_CDS_Architecture.png"), p_arch, width = 10.5, height = 5.6, dpi = CFG$dpi)
ggsave(file.path(CFG$fig_dir, "Figure_3_TRP_Exon_CDS_Architecture.pdf"), p_arch, width = 10.5, height = 5.6, useDingbats = FALSE)
cat("Saved polished Figure_3_TRP_Exon_CDS_Architecture.{png,pdf}\n")
