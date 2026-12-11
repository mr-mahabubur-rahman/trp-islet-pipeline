#!/usr/bin/env bash
# Step 4: Quantify each sample at the isoform level with Salmon (--validateMappings)
#
# Usage: bash 04_run_salmon.sh samples.csv trimmed_fastq_dir salmon_index_dir output_quant_dir

set -euo pipefail

SAMPLES_CSV="${1:?Usage: $0 samples.csv trimmed_fastq_dir salmon_index_dir output_quant_dir}"
TRIMDIR="${2:?}"
INDEX="${3:?}"
OUTDIR="${4:?}"

mkdir -p "$OUTDIR"

tail -n +2 "$SAMPLES_CSV" | while IFS=, read -r sample_id gsm_id srr_id cell_type age sex layout prep; do
    [[ -z "$sample_id" ]] && continue

    r1="$TRIMDIR/${sample_id}_R1.trim.fastq.gz"
    r2="$TRIMDIR/${sample_id}_R2.trim.fastq.gz"
    se="$TRIMDIR/${sample_id}.trim.fastq.gz"

    if [[ -f "$r1" && -f "$r2" ]]; then
        echo ">>> Quantifying paired-end sample: $sample_id"
        salmon quant \
            -i "$INDEX" \
            -l A \
            -1 "$r1" -2 "$r2" \
            -p 4 \
            --validateMappings \
            --gcBias \
            --numBootstraps 30 \
            -o "$OUTDIR/$sample_id"
    elif [[ -f "$se" ]]; then
        echo ">>> Quantifying single-end sample: $sample_id"
        salmon quant \
            -i "$INDEX" \
            -l A \
            -r "$se" \
            -p 4 \
            --validateMappings \
            --numBootstraps 30 \
            -o "$OUTDIR/$sample_id"
    else
        echo "WARNING: no trimmed FASTQ found for $sample_id, skipping" >&2
    fi
done

echo "Done. Per-sample Salmon quant.sf files are in $OUTDIR/<sample_id>/quant.sf"
