#!/usr/bin/env bash
set -euo pipefail

CONFIG_FILE="${1:-config/config.sh}"
source "$CONFIG_FILE"

BAM_DIR="${RESULTS_DIR}/bam"
COUNTS_DIR="${RESULTS_DIR}/counts"
mkdir -p "$COUNTS_DIR"

if [[ ! -f "$GTF_FILE" ]]; then
    echo "ERROR: Annotation file not found: $GTF_FILE" >&2
    exit 1
fi

BAM_FILES=()
MODE=""
while IFS=, read -r sample_id condition read1 read2; do
    sample_id="${sample_id%$'\r'}"
    read2="${read2%$'\r'}"
    [[ -z "$sample_id" ]] && continue

    bam="${BAM_DIR}/${sample_id}.sorted.bam"
    if [[ ! -f "$bam" ]]; then
        echo "ERROR: Missing sorted BAM for sample '$sample_id': $bam" >&2
        exit 1
    fi
    BAM_FILES+=("$bam")

    row_mode=$([[ -n "$read2" ]] && echo "PE" || echo "SE")
    if [[ -z "$MODE" ]]; then
        MODE="$row_mode"
    elif [[ "$MODE" != "$row_mode" ]]; then
        echo "ERROR: Mixed single-end and paired-end samples detected in $SAMPLES_FILE" >&2
        exit 1
    fi
done < <(tail -n +2 "$SAMPLES_FILE")

PE_ARGS=()
if [[ "$MODE" == "PE" ]]; then
    PE_ARGS+=(-p --countReadPairs)
fi

OUT_FILE="${COUNTS_DIR}/gene_counts.txt"
echo "Running featureCounts (${MODE} mode) on ${#BAM_FILES[@]} BAM file(s)..."
featureCounts \
    -T "$THREADS" \
    -s "$STRANDEDNESS" \
    -t "$FEATURE_TYPE" \
    -g "$ATTRIBUTE_ID" \
    -a "$GTF_FILE" \
    "${PE_ARGS[@]}" \
    -o "$OUT_FILE" \
    "${BAM_FILES[@]}"

echo "Quantification complete. Count matrix: $OUT_FILE"
