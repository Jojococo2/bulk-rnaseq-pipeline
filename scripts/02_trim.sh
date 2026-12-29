#!/usr/bin/env bash
set -euo pipefail

CONFIG_FILE="${1:-config/config.sh}"
source "$CONFIG_FILE"

FASTP_DIR="${RESULTS_DIR}/qc/fastp"
OUT_FASTQC="${RESULTS_DIR}/qc/trimmed_fastqc"
OUT_MULTIQC="${RESULTS_DIR}/qc/trimmed_multiqc"
mkdir -p "$TRIM_DIR" "$FASTP_DIR" "$OUT_FASTQC" "$OUT_MULTIQC"

TRIMMED_FILES=()
while IFS=, read -r sample_id condition read1 read2; do
    sample_id="${sample_id%$'\r'}"
    read1="${read1%$'\r'}"
    read2="${read2%$'\r'}"
    [[ -z "$sample_id" ]] && continue

    out1="${TRIM_DIR}/${sample_id}_R1.trimmed.fastq.gz"
    if [[ -n "$read2" ]]; then
        out2="${TRIM_DIR}/${sample_id}_R2.trimmed.fastq.gz"
        echo "Trimming paired-end sample: $sample_id"
        fastp \
            -i "$read1" -I "$read2" \
            -o "$out1" -O "$out2" \
            --detect_adapter_for_pe \
            --length_required "$MIN_READ_LEN" \
            --thread "$THREADS" \
            --html "${FASTP_DIR}/${sample_id}.fastp.html" \
            --json "${FASTP_DIR}/${sample_id}.fastp.json"
        TRIMMED_FILES+=("$out1" "$out2")
    else
        echo "Trimming single-end sample: $sample_id"
        fastp \
            -i "$read1" \
            -o "$out1" \
            --length_required "$MIN_READ_LEN" \
            --thread "$THREADS" \
            --html "${FASTP_DIR}/${sample_id}.fastp.html" \
            --json "${FASTP_DIR}/${sample_id}.fastp.json"
        TRIMMED_FILES+=("$out1")
    fi
done < <(tail -n +2 "$SAMPLES_FILE")

echo "Running FastQC on trimmed reads..."
fastqc -t "$THREADS" --outdir "$OUT_FASTQC" "${TRIMMED_FILES[@]}"

echo "Aggregating post-trim QC with MultiQC..."
multiqc "$FASTP_DIR" "$OUT_FASTQC" -o "$OUT_MULTIQC" --force

echo "Trimming & post-trim QC complete. Report: ${OUT_MULTIQC}/multiqc_report.html"
