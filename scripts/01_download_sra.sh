#!/usr/bin/env bash
# Step 1: Download FASTQ files for the adult alpha/beta islet samples in GSE67543
#
# Usage: bash 01_download_sra.sh samples.csv output_fastq_dir
#
# Requires: sra-tools (prefetch, fasterq-dump)

set -euo pipefail

SAMPLES_CSV="${1:?Usage: $0 samples.csv output_fastq_dir}"
OUTDIR="${2:?Usage: $0 samples.csv output_fastq_dir}"

mkdir -p "$OUTDIR"

# Skip header, iterate over rows
tail -n +2 "$SAMPLES_CSV" | while IFS=, read -r sample_id gsm_id srr_id cell_type age sex layout prep; do
    if [[ -z "$srr_id" || "$srr_id" == "SRR_FILL_IN" ]]; then
        echo "WARNING: skipping $sample_id — no SRR id set in samples.csv" >&2
        continue
    fi

    echo ">>> Downloading $sample_id ($srr_id, $cell_type)"

    # Prefetch the SRA object, then convert to gzipped FASTQ
    prefetch "$srr_id" -O "$OUTDIR"

    fasterq-dump "$OUTDIR/$srr_id/$srr_id.sra" \
        --split-files \
        --outdir "$OUTDIR" \
        --threads 4

    # Rename to sample_id-based filenames and gzip
    if [[ -f "$OUTDIR/${srr_id}_1.fastq" ]]; then
        # paired-end
        mv "$OUTDIR/${srr_id}_1.fastq" "$OUTDIR/${sample_id}_R1.fastq"
        mv "$OUTDIR/${srr_id}_2.fastq" "$OUTDIR/${sample_id}_R2.fastq"
        gzip -f "$OUTDIR/${sample_id}_R1.fastq" "$OUTDIR/${sample_id}_R2.fastq"
    elif [[ -f "$OUTDIR/${srr_id}.fastq" ]]; then
        # single-end
        mv "$OUTDIR/${srr_id}.fastq" "$OUTDIR/${sample_id}.fastq"
        gzip -f "$OUTDIR/${sample_id}.fastq"
    else
        echo "ERROR: no FASTQ output found for $srr_id" >&2
    fi

    rm -rf "${OUTDIR:?}/${srr_id}"
done

echo "Done. FASTQ files are in $OUTDIR"
