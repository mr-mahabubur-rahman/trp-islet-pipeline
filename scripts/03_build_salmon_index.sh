#!/usr/bin/env bash
# Step 3: Download Ensembl GRCh38 cDNA transcriptome and build a Salmon index
# for isoform-level quantification.
#
# Usage: bash 03_build_salmon_index.sh output_ref_dir [ensembl_release]
#
# Requires: salmon, wget/curl, gzip

set -euo pipefail

REFDIR="${1:?Usage: $0 output_ref_dir [ensembl_release]}"
RELEASE="${2:-110}"   # pick an Ensembl release matching your annotation needs

mkdir -p "$REFDIR"
cd "$REFDIR"

CDNA_FASTA="Homo_sapiens.GRCh38.cdna.all.fa.gz"
NCRNA_FASTA="Homo_sapiens.GRCh38.ncrna.fa.gz"
GENOME_FASTA="Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"

echo ">>> Downloading Ensembl release $RELEASE cDNA + ncRNA (transcriptome) and genome (for decoys)"
wget -c "https://ftp.ensembl.org/pub/release-${RELEASE}/fasta/homo_sapiens/cdna/${CDNA_FASTA}"
wget -c "https://ftp.ensembl.org/pub/release-${RELEASE}/fasta/homo_sapiens/ncrna/${NCRNA_FASTA}"
wget -c "https://ftp.ensembl.org/pub/release-${RELEASE}/fasta/homo_sapiens/dna/${GENOME_FASTA}"

echo ">>> Also grabbing the GTF for transcript-to-gene mapping (used in Step 5)"
wget -c "https://ftp.ensembl.org/pub/release-${RELEASE}/gtf/homo_sapiens/Homo_sapiens.GRCh38.${RELEASE}.gtf.gz"

echo ">>> Building genome decoy file (recommended for Salmon selective alignment)"
grep "^>" <(zcat "$GENOME_FASTA") | cut -d " " -f 1 | sed -e 's/>//g' > decoys.txt

echo ">>> Concatenating transcriptome (cDNA + ncRNA) + genome for decoy-aware index"
cat "$CDNA_FASTA" "$NCRNA_FASTA" "$GENOME_FASTA" > gentrome.fa.gz

echo ">>> Building Salmon index (isoform-resolved)"
salmon index \
    -t gentrome.fa.gz \
    -d decoys.txt \
    -i salmon_index \
    -k 31 \
    -p 4

echo "Done. Salmon index is in $REFDIR/salmon_index"
echo "Transcript-to-gene GTF is at $REFDIR/Homo_sapiens.GRCh38.${RELEASE}.gtf.gz"
