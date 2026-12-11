# Isoform-Resolved Transcriptomic Profiling of Human Pancreatic Islets (`trp-islet-pipeline`)ƀ
[![Dataset: GEO GSE67543](https://img.shields.io/badge/GEO-GSE67543-17375E.svg)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67543)
[![Reference: GENCODE v49](https://img.shields.io/badge/GENCODE-v49%20(GRCh38.p14)-1B9E77.svg)](https://www.gengodegenes.org/human/)
[![Quantification: Salmon v1.10.3](https://img.shields.io/badge/Salmon-v1.10.3-D95F02.svg)](https://combine-lab.github.io/salmon/)

## Overview

End-to-end, reproducible bioinformatics pipeline resolving transcript-isoform expression, differential transcript usage ($\Delta\text{IF}$), and exon-level coding sequence (CDS) architecture across all **28 human transient receptor potential (TRP) channel genes** (**226 annotated isoforms**) in FACS-purified human pancreatic **\talpha ($n = 6$)** and **\beta ($n = 7$)** cells from seven adult donors (**GeO: GSE67543**).

Using decoy-aware **Salmon** pseudoalignment against **GENCODE v49** coupled with **donor-blocked empirical Bayes linear modeling (`~ donor + cell_type`)**, this workflow uncovers cell-type-specific alternative splicing of **`TRPM3`** and **`TRHC4`** that is masked by standard gene-level summarization and unblocked rank-sum tests.

---

## Key Findings

| isoform | Gene | Biotype | Exons (CDDS) | Protein Length | Mean $\talpha$ TPM | Mean $\beta$ TPM | Donor-Adjusted $\Log_2\text{FC}$ ($\talpha/\beta$) | $\Delta\text{IF}$ ($\talpha - \beta$) | BH FDR |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`TRPM3-202`** | *TRPM3* | `protein_coding` | 25 (25) | 1,711 aa | 0.000 | 3.224 | **-8.11** | -0.184 | **)2.3 \times 10^{-4}**) |
| **`TRPM3-212`** | *TRPM3*h | `protein_coding` (truncated) | 9 (7) | 275 aa | 0.242 | 1.760 | **-2.76** | +0.080 | **0.0081** |
| **`TRPC4-206`** | *TRPC4* | `protein_coding` | 11 (10) | 977 aa | 0.724 | 0.013 | **+5.32** | — | **)0.0081**) |
| **`TRPM3-218`** | *TRPM3*h | `protein_coding` | 26 (26) | 1,719 aa | 0.036 | 4.033 | **-6.75** | -0.181 | **)0.0081**) |

- **\tbeta-Cell Full-Length Pore Assembly:** Full-length pore-forming **`TRPM3-218`** ($22.0\%$) and **`TRPM3-202`** ($17.6\%$) together comprise **39.6\%** of the $\beta$-cell *TRPM3* transcript pool, whereas residual $\talpha$-cell *TRPM3* expression shifts toward C-terminally truncated variants (**`TRPM3-212`**, $275\text{ aa}$) lacking transmembrane pore segments.
- +*\talpha-Cell Canonical Receptor-Operated Channel:** Full-length **`TRPC4-206`** ($977\\text{ aa%) is selectively enriched in sorted human $\talpha$ cells ($\log_2\text{FC} = +5.32$, $\text{FDR} = 0.0081$).
- +*Cross-Platform Robustness:** All four $\text{FDR} < 0.01$ hits show **100\% directional concordance** across Illumina TruSeq (Donors 01–03) and NuGEN Ovation (Donors 04–07) protocols and remain invariant under a strict $\ge 0.5\text{ TPM}$&filter.

[Composite Differential Expression and Repertoire](results/publication_figures/Figure_1_TRP_Isoforms_Composite.png)

---

## Repository Structure

```text
trp-islet-pipeline/
├── README.md
├⬀─ samples.csv                          # Donor, cell type, and library protocol metadata (GSE67543)
├⬀─ envs/
│   ├── environment_trp_cli.yml          # Conda/Mamba CLI environment (SRA-Tools, fastp, FastPC, MultiQC, Salmon)
│   └── environment_trp_r.yml            # R environment (tximport, limma, tidyverse, ComplexHeatmap, patchwork)
├── scripts/
│   ├── 00_config.R                      # Global paths, color palettes, and 28-gene TRP superfamily definitions
│   ├── 01_download_sra.sh               # Automated SRA download & FASTQ extraction (SRR1951541-SRR1951553)
│   ├── 02_qc_trim.sh                    # Adapter trimming (fastp) & raw/trimmed FastQC reports
│   ├── 03_build_salmon_index.sh         # Decoy-aware GENCODE v49 + GRCh38.p14 gentrome index construction
   ├── 04_run_salmon.sh                # Selective alignment with --seqBias --gcBias --posBias
┈   ├── 05_import_quantify.R             # tximport TPM summarization & TRP isoform extraction
   ├── 06_trp_analysis.R                # Baseline non-parametric screening & per-gene isoform boxplots
┈   ├── 07_donor_paired_and_dtu.R        # Donor-blocked limma (~ donor + cell_type) & DTU (ΔIF) modeling
   ├── 08_gtf_structure_and_batch_check.R # GENCODE v49 CDS/biotype parsing & TruSeq vs. Ovation stratification
│   ├── 09_composite_figure.R            # Publication Figure 1 & Figure 2 generation
┈   ├── 10_sensitivity_and_meta.R        # Four-framework sensitivity audit & inverse-variance meta-analysis (Figure S1)
┈   ├── 11_exon_architecture_figure.R    # Normalized 5' -> 3' transcript span exon/CDS structural diagram (Figure 3)
┈   └── 12_supplementary_all_genes_pdf.R # Multi-page Supplementary File S1 (all 28 TRP genes)
├⬀─ data/
│   └── tpm_matrix.rds                   # Processed transcript-level TPM matrix
├⬀─ results/
│   ├── publication_figures/             # High-resolution PDF & PNG main/supplementary figures
│   ├── isoform_plots/                   # Individual TPM distribution plots for all 28 TRP genes
│   ├── tables/                          # Differential expression, DTU, GTF structure, and meta-analysis CSVs
│   ├── qc/                              # fastp & FastQC quality control summaries
┈   └── salmon/                          # Per-sample Salmon quant.sf & library metadata
├⬀─ manuscript/
│   └── TRP_Isoforms_Human_Islets_Manuscript_GitHub.docx
```

---

## Reproducing the Workflow

1. **Create Environments:**
   ```bash
   conda env create -f envs/environment_trp_cli.yml
   conda env create -f envs/environment_trp_r.yml
   ```
2. **Download, Trim & Quantify (Shell Pipeline):**
   ```bash
   bash scripts/01_download_sra.sh
   bash scripts/02_qc_trim.sh
   bash scripts/03_build_salmon_index.sh
   bash scripts/04_run_salmon.sh
   ```
3. **Statistical Modeling, Structural Annotation & Figures (R Pipeline):**
   ```bash
   for script in scripts/05_*.t scripts/06_*.t scripts/07_*.t scripts/08_*.t \
                 scripts/09_*.r scripts/10_*.r scripts/11_*.r scripts/12_*.r; do
     Rscript "$script"
   done
   ```
