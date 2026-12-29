#!/usr/bin/env bash
set -euo pipefail

CONFIG_FILE="${1:-config/config.sh}"
source "$CONFIG_FILE"

OUT_FASTQC="${RESULTS_DIR}/qc/raw_fastqc"
OUT_MULTIQC="${RESULTS_DIR}/qc/raw_multiqc"
mkdir -p "$OUT_FASTQC" "$OUT_MULTIQC"

FASTQ_FILES=()
while IFS=, read -r sample_id condition read1 read2; do
    sample_id="${sample_id%$'\r'}"
    read1="${read1%$'\r'}"
    read2="${read2%$'\r'}"
    [[ -z "$sample_id" ]] && continue

    if [[ ! -f "$read1" ]]; then
        echo "ERROR: Missing read1 file for sample '$sample_id':$read1" >&2
        exit 1
    fi
    FASTQ_FILES+=("$read1")

    if [[ -n "$read2" ]]; then
        if [[ ! -f "$read2" ]]; then
            echo "ERROR: Missing read2 file for sample '$sample_id':$read2" >&2
            exit 1
        fi
        FASTQ_FILES+=("$read2")
    fi
done < <(tail -n +2 "$SAMPLES_FILE")

if [[ ${#FASTQ_FILES[@]} -eq 0 ]]; then
    echo "ERROR: No FASTQ files found in $SAMPLES_FILE" >&2
    exit 1
fi

echo "Running FastQC on ${#FASTQ_FILES[@]} raw FASTQ file(s)..."
fastqc -t "$THREADS" --outdir "$OUT_FASTQC" "${FASTQ_FILES[@]}"

echo "Aggregating raw QC metrics with MultiQC..."
multiqc "$OUT_FASTQC" -o "$OUT_MULTIQC" --force

echo "Raw QC complete. Report: ${OUT_MULTIQC}/multiqc_report.html"
