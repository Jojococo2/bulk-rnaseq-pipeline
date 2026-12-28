#!/usr/bin/env bash
set -euo pipefail

CONFIG_FILE="${1:-config/config.sh}"
source "$CONFIG_FILE"

BAM_DIR="${RESULTS_DIR}/bam"
mkdir -p "$BAM_DIR"

if [[ ! -f "${HISAT2_INDEX}.1.ht2" && ! -f "${HISAT2_INDEX}.1.ht2l" ]]; then
    echo "ERROR: HISAT2 index not found at prefix: $HISAT2_INDEX" >&2
    exit 1
fi

HISAT2_EXTRA_ARGS=()
if [[ "${IS_BACTERIAL}" == "true" ]]; then
    echo "Bacterial mode enabled: passing --no-spliced-alignment to HISAT2"
    HISAT2_EXTRA_ARGS+=(--no-spliced-alignment)
fi

SORT_THREADS=$(( THREADS > 2 ? 2 : 1 ))

while IFS=, read -r sample_id condition read1 read2; do
    sample_id="${sample_id%$'\r'}"
    read2="${read2%$'\r'}"
    [[ -z "$sample_id" ]] && continue

    trim1="${TRIM_DIR}/${sample_id}_R1.trimmed.fastq.gz"
    out_bam="${BAM_DIR}/${sample_id}.sorted.bam"
    summary_file="${BAM_DIR}/${sample_id}.align_summary.txt"

    if [[ -n "$read2" ]]; then
        trim2="${TRIM_DIR}/${sample_id}_R2.trimmed.fastq.gz"
        echo "Aligning paired-end sample: $sample_id"
        hisat2 \
            -p "$THREADS" \
            -x "$HISAT2_INDEX" \
            "${HISAT2_EXTRA_ARGS[@]}" \
            -1 "$trim1" -2 "$trim2" \
            --summary-file "$summary_file" \
            | samtools sort -@ "$SORT_THREADS" -m 512M -o "$out_bam" -
    else
        echo "Aligning single-end sample: $sample_id"
        hisat2 \
            -p "$THREADS" \
            -x "$HISAT2_INDEX" \
            "${HISAT2_EXTRA_ARGS[@]}" \
            -U "$trim1" \
            --summary-file "$summary_file" \
            | samtools sort -@ "$SORT_THREADS" -m 512M -o "$out_bam" -
    fi

    echo "Indexing BAM: $out_bam"
    samtools index -@ "$SORT_THREADS" "$out_bam"
done < <(tail -n +2 "$SAMPLES_FILE")

echo "Alignment complete. Sorted BAMs written to: $BAM_DIR"
