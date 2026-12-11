# Isoform-Resolved Transcriptomic Profiling of Human Pancreatic Islet TRP Channels (`trp-islet-pipeline`)

Reproducible transcript-level quantification and donor-blocked differential expression pipeline profiling all **28 human transient receptor potential (TRP) channel genes** (226 GENCODE v49 isoforms) in FACS-purified human pancreatic $\alpha$ ($n = 6$) and $\beta$ ($n = 7$) cells (`GSE67543`).

## Key Findings
- **Donor-Blocked Modeling (`~ donor + cell_type`):** Resolves four TRP channel isoforms at $\text{FDR} < 0.01$ (`TRPM3-202`, `TRPM3-218`, and `TRPM3-212` enriched in $\beta$ cells; `TRPC4-206` enriched in $\alpha$ cells).
- **Isoform Repertoire & Coding Architecture:** Full-length pore-forming **TRPM3-202** ($1,711\ \text{aa}$) and **TRPM3-218** ($1,719\ \text{aa}$) account for $36.5\%$ of the $\beta$-cell *TRPM3* pool, whereas $\alpha$-cell **TRPV4-205** ($552\ \text{aa}$) is annotated as `nonsense_mediated_decay` in GENCODE v49.
- **Cross-Platform Robustness:** $100\%$ directional concordance across Illumina `TruSeq` (Donors 01–03) and NuGEN `Ovation` (Donors 04–07) libraries and invariance under a $\ge 0.5\ \text{TPM}$ expression cutoff.

## Repository Structure
- `scripts/00_config.R` – Centralized thresholds, Okabe-Ito color palettes, and namespace preferences
- `scripts/01`–`06` – SRA download, FastQC/MultiQC, decoy-aware Salmon GENCODE v49 indexing & quantification, and TPM matrix assembly
- `scripts/07_donor_paired_and_dtu.R` – Donor-blocked empirical Bayes linear model, $\Delta\text{IF}$ isoform usage fractions, and clustered heatmap (`Figure 2`)
- `scripts/08_structure_and_batch_check.R` – GENCODE v49 exon/CDS structure extraction and `TruSeq` vs. `Ovation` directional concordance
- `scripts/09_composite_figure.R` – Multi-panel composite figure (`Figure 1`)
- `scripts/10_sensitivity_and_meta.R` – Cross-platform inverse-variance meta-analysis and 4-way sensitivity audit (`Figure S1`)
- `scripts/11_exon_architecture_figure.R` – GENCODE v49 exon & CDS architecture schematic (`Figure 3`)
- `scripts/12_supplementary_all_genes_pdf.R` – 28-gene isoform expression compendium (`Supplementary File S1`)
- `results/publication_figures/` – High-resolution (`300 DPI PNG`) and editable vector (`PDF`) publication figures
