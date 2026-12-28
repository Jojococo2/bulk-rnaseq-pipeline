#!/usr/bin/env bash
set -euo pipefail

CONFIG_FILE="config/config.sh"
START_STEP=1

while [[ $# -gt 0 ]]; do
    case "$1" in
        --config)
            CONFIG_FILE="$2"
            shift 2
            ;;
        --from)
            START_STEP="$2"
            shift 2
            ;;
        -h|--help)
            echo "Usage: bash run_pipeline.sh [--config config/config.sh] [--from 1-5]"
            exit 0
            ;;
        *)
            echo "Unknown option: $1" >&2
            exit 1
            ;;
    esac
done

source "$CONFIG_FILE"

log() {
    echo ""
    echo "========================================"
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"
    echo "========================================"
}

if (( START_STEP <= 1 )); then
    log "Step 1/5: Raw Read Quality Control (FastQC + MultiQC)"
    bash scripts/01_qc.sh "$CONFIG_FILE"
fi

if (( START_STEP <= 2 )); then
    log "Step 2/5: Adapter Trimming & Post-Trim QC (fastp + FastQC + MultiQC)"
    bash scripts/02_trim.sh "$CONFIG_FILE"
fi

if (( START_STEP <= 3 )); then
    log "Step 3/5: Alignment & Coordinate Sorting (HISAT2 | samtools sort)"
    bash scripts/03_align.sh "$CONFIG_FILE"
fi

if (( START_STEP <= 4 )); then
    log "Step 4/5: Gene-Level Quantification (featureCounts)"
    bash scripts/04_quantify.sh "$CONFIG_FILE"
fi

if (( START_STEP <= 5 )); then
    log "Step 5/5: Differential Expression & Visualization (DESeq2)"
    Rscript scripts/05_deseq2.R \
        "${RESULTS_DIR}/counts/gene_counts.txt" \
        "$SAMPLES_FILE" \
        "${RESULTS_DIR}/deseq2" \
        "$PADJ_CUTOFF" \
        "$LFC_CUTOFF"
fi

log "Pipeline finished! Check outputs inside: ${RESULTS_DIR}/"
