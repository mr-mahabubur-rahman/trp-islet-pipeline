# Isoform-Resolved Transcriptomic Profiling of Human Pancreatic Islets Reveals Cell-Type-Specific Splicing of *TRPM3* and *TRPC4* Channels

**Mahabubur Rahman$^{1,*}$**

$^1$Molecular Diagnostic Next-Generation Sequencing (NGS) Laboratory, Bangladesh Institute of Research and Rehabilitation in Diabetes, Endocrine and Metabolic Disorders (BIRDEM), Dhaka, Bangladesh

$^*$**Corresponding author:** Mahabubur Rahman (BIRDEM Molecular Diagnostic NGS Laboratory, Dhaka, Bangladesh) | GitHub: [https://github.com/mr-mahabubur-rahman](https://github.com/mr-mahabubur-rahman)

> **Dataset & Code Repository:** GEO Accession `GSE67543` (FACS-sorted human $\alpha$-cells, $n = 6$; $\beta$-cells, $n = 7$; $7$ adult donors) | Reference: GENCODE v49 (`GRCh38.p14`) | Superfamily Scope: $28$ TRP Genes ($226$ Transcripts) | Repository: [https://github.com/mr-mahabubur-rahman/trp-islet-pipeline](https://github.com/mr-mahabubur-rahman/trp-islet-pipeline)

---

## Abstract

**Background:** Transient receptor potential (TRP) cation channels regulate membrane depolarization, intracellular calcium ($\text{Ca}^{2+}$) oscillations, and hormone exocytosis in pancreatic endocrine cells. Although gene-level expression of TRP channels has been surveyed in human islets, alternative splicing generates structurally distinct channel isoforms—ranging from full-length pore-forming tetramers to truncated or nonsense-mediated decay (NMD) transcripts—that cannot be resolved by standard gene-level quantification.

**Methods:** We re-analyzed paired-end RNA sequencing libraries from fluorescence-activated cell sorting (FACS)-purified human pancreatic $\alpha$ ($n = 6$) and $\beta$ ($n = 7$) cells across seven donors (GEO accession `GSE67543`; Illumina TruSeq and NuGEN Ovation protocols) by pseudoaligning reads with Salmon against the human GENCODE v49 reference transcriptome (`GRCh38.p14`). Across all $28$ human TRP superfamily genes ($226$ annotated transcripts), $130$ expressed isoforms ($\ge 0.1\ \text{TPM}$ in at least one cell type) were evaluated using a donor-blocked empirical Bayes moderated linear model (`~ donor + cell_type`), differential transcript usage ($\Delta\text{IF}$) modeling, exon-level coding sequence (CDS) structural annotation, and cross-platform inverse-variance meta-analysis.

**Results:** Accounting for paired inter-donor baseline variability identified four TRP channel isoforms exceeding genome-wide significance ($\text{FDR} < 0.01$), whereas unblocked rank-sum testing yielded zero hits ($\min \text{FDR} = 0.097$). Three *TRPM3* splice variants were strongly enriched in $\beta$ cells: full-length pore-forming `TRPM3-202` ($25$ exons, $1,711\ \text{aa}$; $3.224$ vs. $0.000\ \text{TPM}$, donor-adjusted $\log_2\text{FC} = -8.11$, $\text{FDR} = 2.3 \times 10^{-4}$), full-length `TRPM3-218` ($26$ exons, $1,719\ \text{aa}$; $4.033$ vs. $0.036\ \text{TPM}$, $\log_2\text{FC} = -6.75$, $\text{FDR} = 0.0081$), and C-terminally truncated `TRPM3-212` ($9$ exons, $275\ \text{aa}$; $1.760$ vs. $0.242\ \text{TPM}$, $\log_2\text{FC} = -2.76$, $\text{FDR} = 0.0081$). Conversely, `TRPC4-206` ($11$ exons, $977\ \text{aa}$) was significantly enriched in $\alpha$ cells ($0.724$ vs. $0.013\ \text{TPM}$, $\log_2\text{FC} = +5.32$, $\text{FDR} = 0.0081$). Isoform repertoire analysis revealed a structural switch within *TRPM3*: full-length `TRPM3-218` ($22.0\%$) and `TRPM3-202` ($17.6\%$) together accounted for $39.6\%$ of the mean $\beta$-cell *TRPM3* transcript pool ($\Delta\text{IF}_{\alpha-\beta} = -0.181$ and $-0.184$, respectively), whereas residual $\alpha$-cell *TRPM3* transcripts consisted predominantly of shorter variants. Furthermore, GENCODE v49 structural annotation distinguished full-length protein-coding $\alpha$-cell candidates (`TRPC7-201`, $746\ \text{aa}$) from $5^{\prime}$-incomplete fragments (`TRPM4-208`, $50\ \text{aa}$, `mRNA_start_NF`) and nominal NMD transcripts (`TRPV4-205`, $552\ \text{aa}$, nominal $p = 0.024$). All four $\text{FDR} < 0.01$ hits exhibited $100\%$ directional concordance across TruSeq and Ovation library preparations and remained invariant under a stricter $\ge 0.5\ \text{TPM}$ expression cutoff.

**Conclusions:** Human pancreatic $\beta$ and $\alpha$ cells express distinct, structurally divergent TRP channel splice isoforms rather than simply scaling total gene abundance. Resolving transcript-level architecture with updated reference annotations separates functional pore-forming channels from truncated and NMD transcripts, providing an isoform-specific map for targeted electrophysiological and pharmacological studies in human islets.

**Keywords:** Pancreatic islets; Beta cells; Alpha cells; Transient receptor potential channels; *TRPM3*; *TRPC4*; Alternative splicing; Transcript isoform quantification; RNA-seq

---

## 1. Introduction

Glucose homeostasis relies on coordinated, reciprocal hormone secretion from pancreatic islet endocrine cells: insulin release from $\beta$ cells during hyperglycemia and glucagon secretion from $\alpha$ cells during hypoglycemia [1, 2]. Both cell types operate as electrically excitable secretory units in which metabolic coupling closes ATP-sensitive potassium ($\text{K}_{\text{ATP}}$) channels, depolarizes the plasma membrane, and triggers voltage-gated $\text{Ca}^{2+}$ influx and granule exocytosis [1, 3]. However, $\text{K}_{\text{ATP}}$ closure alone cannot sustain the depolarizing background conductance required for rhythmic electrical bursting, implicating non-selective cation channels of the transient receptor potential (TRP) superfamily as critical pacemakers of islet excitability [4–6].

The mammalian TRP superfamily comprises $28$ genes grouped into six subfamilies—canonical (*TRPC*), vanilloid (*TRPV*), melastatin (*TRPM*), polycystin (*TRPP*/*PKD*), mucolipin (*MCOLN*), and ankyrin (*TRPA*)—that assemble into homo- or heterotetrameric cation channels gated by thermal, mechanical, lipid, and neurosteroid cues [7, 8]. Within pancreatic $\beta$ cells, *TRPM2*, *TRPM3*, *TRPM4*, *TRPM5*, and *TRPV1*–*TRPV4* have been implicated in glucose-stimulated insulin secretion (GSIS), incretin potentiation, and pregnenolone sulfate (PS)-evoked $\text{Ca}^{2+}$ entry [5, 9–12]. In contrast, the TRP channel repertoire of human $\alpha$ cells remains far less defined, despite evidence that store-operated and receptor-operated $\text{Ca}^{2+}$ entry pathways regulate glucagon release [13, 14].

A major limitation of prior transcriptomic surveys of human islets is their reliance on gene-level read summarization [15, 16]. Human TRP genes undergo extensive alternative splicing that alters N-terminal ankyrin/melastatin homology domains, transmembrane pore loops, C-terminal coiled-coil tetramerization motifs, or reading frame integrity [17, 18]. For instance, *TRPM3* generates dozens of splice variants differing in pore selectivity ($\text{Ca}^{2+}$-permeable vs. monovalent-selective) and ligand sensitivity, alongside C-terminally truncated isoforms lacking the transmembrane channel domain entirely [17, 19]. Similarly, alternative splicing of *TRPC4* modulates calmodulin/$\text{IP}_3$-receptor inhibitory binding domains [20], while many annotated TRP transcripts represent non-coding or nonsense-mediated decay (NMD) species. Collapsing all exons into a single gene-level count obscures whether cell-type differences reflect functional channel assembly or non-productive transcription.

To establish an isoform-resolved atlas of the human islet TRP channelome, we re-analyzed high-depth paired-end RNA sequencing (RNA-seq) data from FACS-purified human pancreatic $\alpha$ and $\beta$ cells (`GSE67543`; Blodgett et al., 2015) [15] using decoy-aware Salmon pseudoalignment against the updated GENCODE v49 human transcriptome [21]. By combining donor-blocked empirical Bayes linear modeling, differential transcript usage (DTU) analysis, exon-level coding sequence (CDS) mapping, and cross-platform sensitivity auditing, we uncover a striking cell-type-specific splicing switch in *TRPM3* and *TRPC4* that distinguishes human $\beta$ and $\alpha$ cells.

---

## 2. Materials and Methods

### 2.1 Dataset Acquisition and Donor Cohort Design
Paired-end RNA-seq FASTQ files for FACS-sorted human pancreatic $\alpha$ and $\beta$ cells were retrieved from the NCBI Gene Expression Omnibus (GEO) under accession `GSE67543` (Sequence Read Archive accession `SRP056835`) [15]. The adult cohort comprises $13$ endocrine cell libraries isolated from seven non-diabetic human organ donors (Donors `01`–`07`): six sorted $\alpha$-cell samples (`alpha_01`, `alpha_03`, `alpha_04`, `alpha_05`, `alpha_06`, `alpha_07`) and seven sorted $\beta$-cell samples (`beta_01` through `beta_07`), providing six complete within-donor $\alpha$–$\beta$ pairs (Donors `01` and `03`–`07`) plus an unpaired $\beta$-cell sample (`beta_02`). Libraries were prepared using two distinct cDNA synthesis protocols: Illumina TruSeq RNA Sample Preparation (Donors `01`–`03`) and NuGEN Ovation RNA-Seq System V2 (Donors `04`–`07`), sequenced as paired-end reads on an Illumina HiSeq platform.

### 2.2 Quality Control and Decoy-Aware Transcript Quantification
Raw sequencing reads were inspected using FastQC (`v0.12.1`) and aggregated with MultiQC (`v1.21`) to verify base call quality, adapter removal, and paired-end read integrity. Transcript-level quantification was performed using Salmon (`v1.10.3`) [21] against the human GENCODE v49 reference transcriptome (`GRCh38.p14`) [22]. To prevent spurious read assignment from unannotated intronic or intergenic sequences, a decoy-aware gentrome index was constructed by concatenating the GENCODE v49 transcript FASTA with the full `GRCh38` primary assembly genome as decoys ($k$-mer length $= 31$). Selective alignment was executed with sequence-specific, fragment-level GC, and positional bias correction enabled (`--seqBias --gcBias --posBias --validateMappings`). Transcript-level transcripts per million (TPM) matrices and effective read counts were imported into R (`v4.4`) via `tximport` [23].

### 2.3 TRP Superfamily Curation and Expression Filtering
All $28$ human TRP channel genes were extracted from the GENCODE v49 gene transfer format (GTF) annotation across all six subfamilies: *TRPC1*, *TRPC3*–*TRPC7* ($6$ genes; *TRPC2* is a human pseudogene); *TRPV1*–*TRPV6* ($6$ genes); *TRPM1*–*TRPM8* ($8$ genes); *PKD1*, *PKD2*, *PKD2L1*, *PKD2L2* ($4$ genes); *MCOLN1*–*MCOLN3* ($3$ genes); and *TRPA1* ($1$ gene). This yielded $226$ annotated transcript isoforms. To avoid zero-inflation artifacts while retaining cell-type-restricted splice variants, primary differential expression modeling evaluated all $130$ isoforms exhibiting a mean abundance $\ge 0.1\ \text{TPM}$ in either $\alpha$ or $\beta$ cells. A stricter sensitivity threshold of $\ge 0.5\ \text{TPM}$ ($84$ isoforms) was evaluated in parallel.

### 2.4 Donor-Blocked Differential Expression and Isoform Usage (DTU) Modeling
Because inter-donor variability in human islet preparations frequently exceeds cell-type expression differences, we compared two statistical frameworks:
1. An unblocked two-sided Wilcoxon rank-sum test across all $226$ isoforms.
2. A donor-blocked empirical Bayes moderated linear model implemented in `limma` [24] on $\log_2(\text{TPM} + 0.01)$ values using the additive design matrix `~ donor + cell_type` across the $130$ expressed isoforms.

Modeling donor as a fixed blocking factor isolates within-donor $\alpha$-versus-$\beta$ expression shifts while retaining statistical leverage from all $13$ samples. Multiple-testing correction was applied via the Benjamini–Hochberg false discovery rate (FDR), with $\text{FDR} < 0.01$ defining high-confidence hits and nominal $p < 0.05$ highlighting candidate trends.

To assess relative isoform switching independent of total gene-level transcription, isoform fractions were calculated within each gene $g$ for samples with total gene expression $> 0.1\ \text{TPM}$:

$$\text{IF}_{i,s} = \frac{\text{TPM}_{i,s}}{\sum_{j \in g} \text{TPM}_{j,s}}$$

Differential transcript usage was quantified as:

$$\Delta\text{IF} = \overline{\text{IF}}_{\alpha} - \overline{\text{IF}}_{\beta}$$

### 2.5 GENCODE v49 Exon Structure Extraction and Cross-Platform Meta-Analysis
Exon coordinates, coding sequence (CDS) exon counts, predicted polypeptide lengths (amino acids), transcript biotypes (`protein_coding` vs. `nonsense_mediated_decay`), and GENCODE support tags (`basic`, `RNA_Seq_supported_only`, `mRNA_start_NF`) were parsed directly from the GENCODE v49 GTF file. To verify that library preparation chemistry did not confound cell-type differences, donor-blocked $\log_2$ fold changes and standard errors were estimated separately within the TruSeq (Donors `01`–`03`) and Ovation (Donors `04`–`07`) strata and combined via inverse-variance weighted fixed-effects meta-analysis and Fisher's combined probability test.

---

## 3. Results

### 3.1 Baseline TRP Channel Isoform Landscape Across Human Islets
Across all $28$ human TRP genes ($226$ GENCODE v49 transcripts), $130$ isoforms exceeded the $\ge 0.1\ \text{TPM}$ expression threshold in sorted $\alpha$ or $\beta$ cells (Supplementary File S1). High-abundance constitutive expression ($\text{mean} > 5\ \text{TPM}$ in both cell types) was anchored by specific dominant splice variants within the polycystin, melastatin, vanilloid, and mucolipin subfamilies: `PKD2L2-207` (mean $58.63\ \text{TPM}$ in $\alpha$ vs. $37.05\ \text{TPM}$ in $\beta$ cells), `PKD1-201` ($28.05$ vs. $17.56\ \text{TPM}$), `PKD1-235` ($27.31$ vs. $21.85\ \text{TPM}$), `TRPM7-210` ($16.01$ vs. $12.63\ \text{TPM}$), `TRPM4-213` ($13.37$ vs. $7.76\ \text{TPM}$), `TRPM7-204` ($10.97$ vs. $10.46\ \text{TPM}$), `PKD2-201` ($8.10$ vs. $7.36\ \text{TPM}$), `TRPV1-211` ($5.43$ vs. $7.06\ \text{TPM}$), and `TRPM6-201` ($7.43$ vs. $4.82\ \text{TPM}$). Conversely, *TRPA1*, *TRPC3*, *TRPM1*, *TRPM2*, *PKD2L1*, and *TRPV5* exhibited negligible baseline expression ($< 0.5\ \text{TPM}$ median across all isoforms) in healthy adult islets.

### 3.2 Donor-Blocked Modeling Uncovers Four High-Confidence TRP Isoforms
When analyzed with an unblocked two-sided Wilcoxon rank-sum test across unpaired group medians, zero isoforms reached statistical significance after Benjamini–Hochberg correction ($\min \text{FDR} = 0.126$ among top isoforms; global minimum $\text{FDR} = 0.097$), reflecting substantial inter-donor baseline spread and the discrete $p$-value floor of small-sample rank tests ($n = 6$ vs. $7$).

In contrast, explicitly accounting for paired donor structure via the donor-blocked empirical Bayes linear model (`~ donor + cell_type`) resolved four TRP channel isoforms exceeding genome-wide significance at $\text{FDR} < 0.01$ (**Figure 1A**, **Table 1**):

* **`TRPM3-202` (`ENST00000357533.7`, $\beta$-enriched):** Absent in all six $\alpha$-cell libraries (mean $0.000\ \text{TPM}$) versus robust expression across all seven $\beta$-cell libraries (mean $3.224\ \text{TPM}$), yielding a donor-adjusted $\log_2\text{FC} = -8.11$ (moderated $t = -22.75$, $p = 1.77 \times 10^{-6}$, $\text{FDR} = 0.00023$).
* **`TRPM3-212` (`ENST00000396283.5`, $\beta$-enriched):** Expressed at $0.242\ \text{TPM}$ in $\alpha$ cells versus $1.760\ \text{TPM}$ in $\beta$ cells (donor-adjusted $\log_2\text{FC} = -2.76$, moderated $t = -9.03$, $p = 2.08 \times 10^{-4}$, $\text{FDR} = 0.00811$).
* **`TRPC4-206` (`ENST00000379705.8`, $\alpha$-enriched):** Enriched in $\alpha$ cells (mean $0.724\ \text{TPM}$) relative to near-absent expression in $\beta$ cells (mean $0.013\ \text{TPM}$; donor-adjusted $\log_2\text{FC} = +5.32$, moderated $t = +8.88$, $p = 2.26 \times 10^{-4}$, $\text{FDR} = 0.00811$).
* **`TRPM3-218` (`ENST00000677713.2`, $\beta$-enriched):** Expressed at $0.036\ \text{TPM}$ in $\alpha$ cells versus $4.033\ \text{TPM}$ in $\beta$ cells (donor-adjusted $\log_2\text{FC} = -6.75$, moderated $t = -8.70$, $p = 2.50 \times 10^{-4}$, $\text{FDR} = 0.00811$).

Paired within-donor slopegraphs confirmed that all six paired donors (Donors `01` and `03`–`07`) exhibited strictly concordant directional shifts between sorted $\alpha$ and $\beta$ cells for all four $\text{FDR} < 0.01$ isoforms (**Figure 1B**). Seven additional isoforms reached nominal significance ($p < 0.05$; $\text{FDR} = 0.128\text{–}0.288$), including four supplementary $\beta$-enriched *TRPM3* transcripts (`TRPM3-217`, `TRPM3-221`, `TRPM3-227`, `TRPM3-226`) and three $\alpha$-enriched candidates (`TRPM4-208`, `TRPV4-205`, `TRPC7-201`). Unsupervised hierarchical clustering of the top differentially expressed isoforms cleanly segregated all $7$ $\beta$-cell libraries from all $6$ $\alpha$-cell libraries regardless of donor identity or library preparation method (**Figure 2**).

**Table 1.** Top differentially expressed human TRP channel isoforms between sorted pancreatic $\alpha$ ($n = 6$) and $\beta$ ($n = 7$) cells (GENCODE v49).

| Isoform | Gene | Biotype | Exons (CDS) | Protein | $\alpha$ TPM | $\beta$ TPM | $\log_2\text{FC}$ ($\alpha/\beta$) | $\Delta\text{IF}$ ($\alpha-\beta$) | BH FDR |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`TRPM3-202`** | *TRPM3* | `protein_coding` | $25\ (25)$ | $1,711\ \text{aa}$ | $0.000$ | $3.224$ | **$-8.11$** | $-0.184$ | **$0.00023$** |
| **`TRPM3-212`** | *TRPM3* | `protein_coding` | $9\ (7)$ | $275\ \text{aa}$ | $0.242$ | $1.760$ | **$-2.76$** | $+0.080$ | **$0.00811$** |
| **`TRPC4-206`** | *TRPC4* | `protein_coding` | $11\ (10)$ | $977\ \text{aa}$ | $0.724$ | $0.013$ | **$+5.32$** | — | **$0.00811$** |
| **`TRPM3-218`** | *TRPM3* | `protein_coding` | $26\ (26)$ | $1,719\ \text{aa}$ | $0.036$ | $4.033$ | **$-6.75$** | $-0.181$ | **$0.00811$** |
| `TRPM3-217` | *TRPM3* | `protein_coding` | $27\ (25)$ | $1,184\ \text{aa}$ | $0.000$ | $0.332$ | $-4.48$ | $-0.018$ | $0.12771$ |
| `TRPM3-221` | *TRPM3* | `protein_coding` | $27\ (24)$ | $1,172\ \text{aa}$ | $0.018$ | $0.653$ | $-4.06$ | $-0.027$ | $0.21817$ |
| `TRPM3-227` | *TRPM3* | `protein_coding` | $9\ (5)$ | $238\ \text{aa}$ | $0.057$ | $0.711$ | $-4.52$ | $-0.005$ | $0.21817$ |
| `TRPM3-226` | *TRPM3* | `NMD` | $20\ (5)$ | $216\ \text{aa}$ | $0.026$ | $1.404$ | $-4.52$ | $-0.043$ | $0.21817$ |
| `TRPM4-208` | *TRPM4* | `protein_coding`$^*$ | $2\ (2)$ | $50\ \text{aa}$ | $3.569$ | $0.591$ | $+4.44$ | $+0.084$ | $0.28780$ |
| `TRPV4-205` | *TRPV4* | `NMD` | $16\ (9)$ | $552\ \text{aa}$ | $0.747$ | $0.000$ | $+4.41$ | $+0.548$ | $0.28780$ |
| `TRPC7-201` | *TRPC7* | `protein_coding` | $10\ (10)$ | $746\ \text{aa}$ | $0.577$ | $0.000$ | $+4.18$ | — | $0.28780$ |

*Note:* `NMD` = `nonsense_mediated_decay`; $^*$`TRPM4-208` carries the GENCODE `mRNA_start_NF` ($5^{\prime}$-incomplete) tag. Bold rows denote $\text{FDR} < 0.01$.

![Figure 1](results/publication_figures/Figure_1_TRP_Isoforms_Composite.png)

**Figure 1.** Donor-blocked differential expression and isoform repertoire remodeling of TRP channels in sorted human pancreatic $\alpha$ ($n = 6$) and $\beta$ ($n = 7$) cells. **(A)** Volcano plot of donor-adjusted $\log_2$ fold change ($\alpha / \beta$) versus $-\log_{10}(\text{BH FDR})$ across $130$ expressed GENCODE v49 TRP isoforms. **(B)** Paired within-donor expression trajectories across Donors `01` and `03`–`07` for the four $\text{FDR} < 0.01$ isoforms (solid lines = NuGEN Ovation; dashed lines = Illumina TruSeq). **(C)** Proportional composition of the *TRPM3* transcript pool in $\beta$ versus $\alpha$ cells.

![Figure 2](results/publication_figures/Figure_2_TRP_Isoforms_Heatmap.png)

**Figure 2.** Unsupervised hierarchical clustering heatmap of top differentially expressed TRP channel isoforms across all $13$ sorted human islet samples (row-scaled $\log_2[\text{TPM} + 0.01]$ $z$-scores). Top annotation bars indicate donor identity (Donors `01`–`07`), cDNA library protocol (Illumina TruSeq vs. NuGEN Ovation), and sorted endocrine cell type ($\alpha$ vs. $\beta$).

### 3.3 Cell-Type-Specific Isoform Repertoire Remodeling and Structural Divergence
Evaluating fractional isoform usage ($\Delta\text{IF}$) and mean gene-pool share demonstrated that $\beta$-cell *TRPM3* enrichment reflects a major shift in relative splice-variant composition rather than uniform scaling of all *TRPM3* transcripts (**Figure 1C**). Within $\beta$ cells, full-length pore-forming `TRPM3-218` ($22.0\%$ of mean *TRPM3* TPM; $\text{IF}_{\beta} = 0.221$) and `TRPM3-202` ($17.6\%$; $\text{IF}_{\beta} = 0.184$) together accounted for $39.6\%$ of total *TRPM3* abundance, producing strong negative $\Delta\text{IF}_{\alpha-\beta}$ shifts ($-0.181$ and $-0.184$, respectively), followed by `TRPM3-212` ($9.6\%$), `TRPM3-230` ($7.8\%$), and NMD-tagged `TRPM3-226` ($7.7\%$). In contrast, residual low-level *TRPM3* expression in $\alpha$ cells shifted proportionally toward `TRPM3-230` ($31.0\%$), C-terminally truncated `TRPM3-212` ($18.0\%$, $\Delta\text{IF}_{\alpha-\beta} = +0.080$), `TRPM3-209` ($12.1\%$), and `TRPM3-219` ($10.9\%$).

GENCODE v49 exon and CDS structure mapping further clarified the functional coding capacity of each candidate transcript (**Figure 3**). In $\beta$ cells, `TRPM3-218` ($26$ coding exons, $1,719\ \text{aa}$) and `TRPM3-202` ($25$ coding exons, $1,711\ \text{aa}$) encode full-length channel subunits spanning the N-terminal melastatin homology regions, all six transmembrane segments ($\text{S1}$–$\text{S6}$), the ion-conducting pore loop, and the C-terminal coiled-coil domain. Conversely, `TRPM3-212` ($9$ exons, $7$ coding exons, $275\ \text{aa}$) terminates prematurely within the N-terminal cytosolic region and lacks the entire transmembrane pore module. Among $\alpha$-cell-enriched transcripts, `TRPC4-206` ($11$ exons, $10$ coding exons, $977\ \text{aa}$) and nominal candidate `TRPC7-201` ($10$ coding exons, $746\ \text{aa}$, $p = 0.024$) encode intact multi-exon channel proteins, whereas `TRPV4-205` ($16$ exons, $9$ coding exons, $552\ \text{aa}$, $p = 0.024$) is annotated as `nonsense_mediated_decay` due to five trailing non-coding $3^{\prime}$ exons downstream of its premature stop codon, and `TRPM4-208` ($2$ exons, $50\ \text{aa}$, $p = 0.021$) carries an `mRNA_start_NF` ($5^{\prime}$-incomplete) tag.

![Figure 3](results/publication_figures/Figure_3_TRP_Exon_CDS_Architecture.png)

**Figure 3.** GENCODE v49 exon and coding sequence (CDS) architecture of key cell-type-enriched TRP channel isoforms oriented $5^{\prime}$ to $3^{\prime}$ along normalized transcript spans. Tall dark bars denote coding exons (CDS); thin light bars denote untranslated regions (UTRs).

### 3.4 Cross-Platform Concordance and Methodological Sensitivity Audit
Because `GSE67543` combines two cDNA library protocols—Illumina TruSeq (Donors `01`–`03`) and NuGEN Ovation (Donors `04`–`07`)—we performed stratified platform checks and a four-framework sensitivity audit (**Table 2**, **Figure S1**). All four $\text{FDR} < 0.01$ isoforms exhibited $100\%$ directional concordance across both platforms: `TRPM3-202` ($\log_2\text{FC} = -8.57$ in TruSeq vs. $-8.13$ in Ovation), `TRPM3-218` ($-6.55$ vs. $-6.16$), `TRPM3-212` ($-2.67$ vs. $-2.90$), and `TRPC4-206` ($+2.09$ vs. $+5.97$). Inverse-variance fixed-effects meta-analysis across both strata recovered all four primary hits among $18$ isoforms reaching $\text{meta-FDR} < 0.05$. Furthermore, tightening the baseline abundance threshold from $\ge 0.1\ \text{TPM}$ ($130$ isoforms) to $\ge 0.5\ \text{TPM}$ ($84$ isoforms) yielded the exact same four significant isoforms at $\text{FDR} < 0.01$.

**Table 2.** Sensitivity audit across statistical modeling frameworks and expression filtering thresholds.

| Analytical Framework | Isoforms Tested | Hits ($\text{FDR} < 0.05$) | Key Findings / Top Hits |
| :--- | :---: | :---: | :--- |
| 1. Unblocked Wilcoxon (Baseline) | $226$ | $0$ | None ($n = 6$ vs. $7$ rank-sum floor: $\min \text{FDR} = 0.097$) |
| 2. Donor-Blocked Moderated LM (Primary) | $130$ | $4$ | `TRPM3-202`, `TRPM3-212`, `TRPC4-206`, `TRPM3-218` (all $\text{FDR} < 0.01$) |
| 3. TruSeq + Ovation Inverse-Variance Meta | $130$ | $18$ | Recovers all 4 primary hits + `TRPV4-205`, `TRPC7-201`, `TRPM5-203` |
| 4. Strict Expression Filter ($\text{TPM} \ge 0.5$) | $84$ | $4$ | Invariant: `TRPM3-202`, `TRPM3-212`, `TRPC4-206`, `TRPM3-218` |

![Supplementary Figure S1](results/publication_figures/Figure_S1_Meta_Forest.png)

**Supplementary Figure S1.** Cross-platform inverse-variance fixed-effects meta-analysis forest plot comparing Illumina TruSeq (Donors `01`–`03`), NuGEN Ovation (Donors `04`–`07`), and pooled $\log_2$ fold change estimates ($\alpha$ vs. $\beta$; points = $\log_2\text{FC}$, horizontal bars = $95\%$ confidence intervals) across top TRP channel isoforms.

---

## 4. Discussion

By resolving the human islet TRP channelome at individual transcript resolution, this study demonstrates that pancreatic $\beta$ and $\alpha$ cells establish distinct cation-channel architectures through cell-type-selective alternative splicing rather than simple gene-level transcriptional scaling. Two principal biological insights emerge from our donor-blocked analysis.

First, human $\beta$ cells selectively assemble full-length pore-forming *TRPM3* channels via coordinated enrichment of `TRPM3-218` ($1,719\ \text{aa}$) and `TRPM3-202` ($1,711\ \text{aa}$), which together comprise nearly $40\%$ of the $\beta$-cell *TRPM3* transcript pool while remaining virtually undetectable in $\alpha$ cells. *TRPM3* functions as a polymodal $\text{Ca}^{2+}$-permeable channel activated by the neurosteroid pregnenolone sulfate (PS), nifedipine, and heat, and pharmacological activation of *TRPM3* depolarizes $\beta$ cells, activates voltage-gated $\text{Ca}^{2+}$ channels, and amplifies glucose-induced insulin secretion [10, 17]. Crucially, *TRPM3* splicing governs both pore permeability and regulatory domain inclusion: whereas `TRPM3-218` and `TRPM3-202` retain the complete transmembrane pore and C-terminal interaction domains, the residual *TRPM3* transcripts detected in $\alpha$ cells are heavily skewed toward C-terminally truncated variants such as `TRPM3-212` ($275\ \text{aa}$), which lack transmembrane segments and are incapable of forming conducting pores on their own [19]. Consequently, gene-level *TRPM3* counts substantially overestimate functional *TRPM3* channel capacity in $\alpha$ cells.

Second, human $\alpha$ cells exhibit specific enrichment of full-length `TRPC4-206` ($977\ \text{aa}$, $\text{FDR} = 0.0081$), accompanied by a nominal trend for full-length `TRPC7-201` ($746\ \text{aa}$, $p = 0.024$). Canonical *TRPC4* channels form receptor-operated, $\text{G}_{q/11}$- and $\text{G}_{i/o}$-coupled $\text{Ca}^{2+}$-permeable tetramers that sustain membrane depolarization downstream of paracrine and autonomic GPCR signaling [8, 20]. Because $\alpha$ cells rely on low-threshold depolarizing currents and store/receptor-operated $\text{Ca}^{2+}$ entry to trigger glucagon exocytosis at low glucose concentrations [2, 13], $\alpha$-cell-restricted `TRPC4-206` represents an attractive candidate mediator of glucagonotropic excitability. Equally important, exon-level structural auditing prevented misinterpretation of nominal $\alpha$-cell hits `TRPV4-205` (annotated as an NMD substrate in GENCODE v49) and `TRPM4-208` (a $5^{\prime}$-incomplete $50\ \text{aa}$ fragment), underscoring the necessity of integrating GENCODE biotype and CDS metadata into isoform-level pipelines.

Methodologically, our results highlight the critical importance of paired donor blocking in human islet transcriptomics. Human cadaveric islet preparations exhibit wide inter-individual variation driven by donor age, BMI, cold ischemia time, and isolation stress [15, 16]. Unblocked non-parametric testing failed to detect a single significant TRP isoform across $226$ transcripts, whereas modeling donor as a blocking covariate isolated consistent within-donor $\alpha$–$\beta$ differences that replicated with $100\%$ directional concordance across Illumina TruSeq and NuGEN Ovation protocols.

Several limitations warrant consideration. First, while bulk RNA-seq of FACS-purified endocrine cells provides superior splice-junction read depth compared to droplet-based single-cell RNA-seq, the cohort size ($n = 7$ donors) limits statistical power for moderately abundant isoforms such as `TRPC7-201` and `TRPM5-203`. Second, steady-state mRNA abundance does not directly measure surface channel density or heterotetrameric subunit stoichiometry; targeted long-read cDNA sequencing, isoform-specific riboprobes, and patch-clamp electrophysiology using selective *TRPM3* (e.g., isosakuranetin) and *TRPC4* (e.g., Pico145/HC-070) modulators in sorted human islet cells will be essential to validate functional channel currents.

---

## 5. Conclusions and Data Availability

Human pancreatic $\beta$ and $\alpha$ cells express distinct, structurally divergent TRP channel splice isoforms. $\beta$ cells preferentially express full-length pore-forming `TRPM3-202` and `TRPM3-218` alongside truncated `TRPM3-212`, whereas $\alpha$ cells selectively enrich full-length `TRPC4-206`. Integrating donor-blocked linear modeling with GENCODE v49 exon-level structural annotation separates functional channel subunits from truncated and NMD transcripts, offering a high-resolution framework for dissecting cell-type-specific $\text{Ca}^{2+}$ signaling in human islets.

**Data & Code Availability:** Raw sequencing data are publicly available from NCBI GEO under accession `GSE67543`. Processed isoform TPM matrices, donor-blocked differential expression and DTU tables, GENCODE v49 structural annotations, complete $28$-gene isoform expression boxplots (Supplementary File S1), and reproducible R/shell pipeline scripts are archived on GitHub at [https://github.com/mr-mahabubur-rahman/trp-islet-pipeline](https://github.com/mr-mahabubur-rahman/trp-islet-pipeline).

---

## References

1. Rorsman P, Ashcroft FM. Pancreatic $\beta$-cell electrical activity and insulin secretion: of mice and men. *Physiol Rev*. 2018;98(1):117–214.
2. Gylfe E, Gilon P. Glucose regulation of glucagon secretion. *Diabetes Res Clin Pract*. 2014;103(1):1–10.
3. Ashcroft FM, Rorsman P. $\text{K}_{\text{ATP}}$ channels and islet hormone secretion: new insights and controversies. *Nat Rev Endocrinol*. 2013;9(11):660–669.
4. Jacobson DA, Philipson LH. TRP channels of the pancreatic beta cell. *Handb Exp Pharmacol*. 2007;(179):409–424.
5. Uchida K, Tominaga M. The role of thermosensitive TRP (thermoTRP) channels in insulin secretion. *Endocr J*. 2011;58(12):1021–1028.
6. Islam MS. TRP channels of islets. *Adv Exp Med Biol*. 2011;704:811–830.
7. Venkatachalam K, Montell C. TRP channels. *Annu Rev Biochem*. 2007;76:387–417.
8. Nilius B, Owsianik G. The transient receptor potential family of ion channels. *Genome Biol*. 2011;12(3):218.
9. Togashi K, Hara Y, Tominaga T, et al. TRPM2 activation by cyclic ADP-ribose at body temperature is involved in insulin secretion. *EMBO J*. 2006;25(9):1804–1815.
10. Wagner TF, Loch S, Lambert S, et al. Transient receptor potential M3 channels are ionotropic steroid receptors in pancreatic $\beta$ cells. *Nat Cell Biol*. 2008;10(12):1421–1430.
11. Marigo V, Courtois K, Baes M, et al. TRPM4 impacts on $\text{Ca}^{2+}$ signals during agonist-induced insulin secretion in pancreatic $\beta$-cells. *Mol Cell Endocrinol*. 2009;299(2):194–203.
12. Prawitt D, Monteilh-Zoller MK, Brixel L, et al. TRPM5 is a transient $\text{Ca}^{2+}$-activated cation channel responding to rapid changes in $[\text{Ca}^{2+}]_i$. *Proc Natl Acad Sci U S A*. 2003;100(25):15166–15171.
13. Liu YJ, Vieira E, Gylfe E. A store-operated mechanism determines the activity of the electrically excitable glucagon-secreting pancreatic $\alpha$-cell. *Cell Calcium*. 2004;35(4):357–365.
14. Briant L, Salehi A, Vergari E, Zhang Q, Rorsman P. Glucagon secretion from pancreatic $\alpha$-cells. *Ups J Med Sci*. 2016;121(2):113–119.
15. Blodgett DM, Nowosielska A, Afik S, et al. Novel observations from next-generation RNA sequencing of highly purified human adult and fetal islet cell subsets. *Diabetes*. 2015;64(9):3172–3181.
16. Segerstolpe Å, Palasantza A, Eliasson P, et al. Single-cell transcriptome profiling of human pancreatic islets in health and type 2 diabetes. *Cell Metab*. 2016;24(4):593–607.
17. Oberwinkler J, Lis A, Giehl KM, Flockerzi V, Philipp SE. Alternative splicing switches the divalent cation selectivity of TRPM3 channels. *J Biol Chem*. 2005;280(23):22540–22548.
18. Vázquez E, Valverde MA. A review of TRP channels splicing. *Semin Cell Dev Biol*. 2006;17(6):607–617.
19. Frühwald J, Camacho Londoño J, Dembla S, et al. Alternative splicing of a protein domain indispensable for function of transient receptor potential melastatin 3 (TRPM3) ion channels. *J Biol Chem*. 2012;287(44):36663–36672.
20. Tang J, Lin Y, Zhang Z, et al. Identification of common binding sites for calmodulin and inositol 1,4,5-trisphosphate receptors on the carboxyl termini of trp channels. *J Biol Chem*. 2001;276(24):21303–21310.
21. Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C. Salmon provides fast and bias-aware quantification of transcript expression. *Nat Methods*. 2017;14(4):417–419.
22. Frankish A, Diekhans M, Jungreis I, et al. GENCODE 2021. *Nucleic Acids Res*. 2021;49(D1):D916–D923.
23. Soneson C, Love MI, Robinson MD. Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences. *F1000Research*. 2015;4:1521.
24. Ritchie ME, Phipson B, Wu D, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Res*. 2015;43(7):e47.