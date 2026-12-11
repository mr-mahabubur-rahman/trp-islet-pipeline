#!/usr/bin/env bash
# Step 2: FastQC + fastp trimming/QC for downloaded FASTQ files
#
# Usage: bash 02_qc_trim.sh input_fastq_dir output_trimmed_dir
#
# Requires: fastqc, fastp, multiqc

set -euo pipefail

INDIR="${1:?Usage: $0 input_fastq_dir output_trimmed_dir}"
OUTDIR="${2:?Usage: $0 input_fastq_dir output_trimmed_dir}"

mkdir -p "$OUTDIR" "$OUTDIR/fastqc_raw" "$OUTDIR/fastqc_trimmed"

echo ">>> Running FastQC on raw reads"
fastqc "$INDIR"/*.fastq.gz --outdir "$OUTDIR/fastqc_raw" -t 4

# Handle paired-end samples (files named *_R1.fastq.gz / *_R2.fastq.gz)
for r1 in "$INDIR"/*_R1.fastq.gz; do
    [[ -e "$r1" ]] || continue
    base=$(basename "$r1" _R1.fastq.gz)
    r2="$INDIR/${base}_R2.fastq.gz"

    echo ">>> Trimming paired-end sample: $base"
    fastp \
        -i "$r1" -I "$r2" \
        -o "$OUTDIR/${base}_R1.trim.fastq.gz" -O "$OUTDIR/${base}_R2.trim.fastq.gz" \
        --detect_adapter_for_pe \
        --json "$OUTDIR/${base}.fastp.json" \
        --html "$OUTDIR/${base}.fastp.html" \
        --thread 4
done

# Handle single-end samples (files named *.fastq.gz without _R1/_R2)
for se in "$INDIR"/*.fastq.gz; do
    [[ -e "$se" ]] || continue
    base=$(basename "$se" .fastq.gz)
    # skip files already handled as paired-end
    [[ "$base" == *_R1 || "$base" == *_R2 ]] && continue

    echo ">>> Trimming single-end sample: $base"
    fastp \
        -i "$se" \
        -o "$OUTDIR/${base}.trim.fastq.gz" \
        --json "$OUTDIR/${base}.fastp.json" \
        --html "$OUTDIR/${base}.fastp.html" \
        --thread 4
done

echo ">>> Running FastQC on trimmed reads"
fastqc "$OUTDIR"/*.trim.fastq.gz --outdir "$OUTDIR/fastqc_trimmed" -t 4

echo ">>> Aggregating QC with MultiQC"
multiqc "$OUTDIR" -o "$OUTDIR/multiqc"

echo "Done. Trimmed FASTQ + QC reports are in $OUTDIR"
