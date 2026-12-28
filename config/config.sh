#!/usr/bin/env bash
# Central configuration for the modular bulk RNA-seq pipeline

# Compute resources (safe default for laptops; raise on workstations/HPC)
THREADS=4

# Input metadata and directories
SAMPLES_FILE="config/samples.csv"
RAW_DIR="data/raw"
TRIM_DIR="data/trimmed"
RESULTS_DIR="results"

# Reference genome index prefix (without .1.ht2) and annotation file
HISAT2_INDEX="data/ref/genome_index"
GTF_FILE="data/ref/annotation.gtf"

# Trimming (fastp)
MIN_READ_LEN=36

# Alignment & quantification settings
# Set IS_BACTERIAL=true to pass --no-spliced-alignment to HISAT2
IS_BACTERIAL=false

# featureCounts strandedness: 0 = unstranded, 1 = stranded, 2 = reversely stranded
STRANDEDNESS=0

# Annotation feature type and grouping attribute
# Eukaryotes (GTF): FEATURE_TYPE="exon", ATTRIBUTE_ID="gene_id"
# Bacteria (GFF3/GTF): adjust to match your annotation (e.g., "CDS" or "gene", "locus_tag" or "ID")
FEATURE_TYPE="exon"
ATTRIBUTE_ID="gene_id"

# Differential expression thresholds (DESeq2)
PADJ_CUTOFF=0.05
LFC_CUTOFF=1.0
