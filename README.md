# Modular Bulk RNA-seq Pipeline

A reproducible, laptop-friendly bulk RNA-seq analysis workflow built for Linux/Ubuntu (including WSL2). It takes raw FASTQ reads through quality control, adapter trimming, alignment, gene-level quantification, and differential expression analysis in R.

## Workflow Overview

```mermaid
flowchart LR
    A[Raw FASTQ] --> B[FastQC + MultiQC]
    B --> C[fastp Trimming]
    C --> D[HISAT2 + samtools sort]
    D --> E[featureCounts]
    E --> F[DESeq2 + Plots]
```

| Step | Script | Tool(s) | Main Output |
|---|---|---|---|
| 1. Raw QC | `scripts/01_qc.sh` | FastQC, MultiQC | Raw read quality reports |
| 2. Trimming | `scripts/02_trim.sh` | fastp, MultiQC | Clean FASTQs + trimming stats |
| 3. Alignment | `scripts/03_align.sh` | HISAT2, samtools | Coordinate-sorted BAM + BAI index |
| 4. Quantification | `scripts/04_quantify.sh` | featureCounts (`subread`) | Gene-level count matrix |
| 5. Diff. Expression | `scripts/05_deseq2.R` | DESeq2, ggplot2, pheatmap | DEG table, PCA, volcano plot, heatmap |

## Design Highlights

- **Disk-safe alignment:** Streams HISAT2 output directly into `samtools sort` so large uncompressed `.sam` files are never written to disk.
- **Config-driven:** All paths, CPU threads, strandedness, and organism flags live in `config/config.sh` and `config/samples.csv`.
- **Eukaryote & prokaryote support:** Toggle `IS_BACTERIAL=true` in `config/config.sh` to disable spliced alignment in HISAT2 for bacterial datasets.
- **Reproducible environment:** Exact dependencies are captured in `environment.yml` (Conda).

## Repository Structure

```text
bulk-rnaseq-pipeline/
├── config/
│   ├── config.sh          # Paths, threads, reference files, flags
│   └── samples.csv        # Sample IDs, conditions, FASTQ locations
├── scripts/
│   ├── 01_qc.sh
│   ├── 02_trim.sh
│   ├── 03_align.sh
│   ├── 04_quantify.sh
│   └── 05_deseq2.R
├── run_pipeline.sh        # Master script calling steps 01–05
├── docs/images/           # Exported summary plots for README
├── data/                  # Local only (gitignored)
├── results/               # Local only (gitignored)
├── environment.yml
├── .gitignore
└── LICENSE
```

## Quick Start

### 1. Clone the repository

```bash
git clone [https://github.com/jojococo2/bulk-rnaseq-pipeline.git](https://github.com/jojococo2/bulk-rnaseq-pipeline.git)
cd bulk-rnaseq-pipeline
```

### 2. Create the Conda environment

```bash
conda env create -f environment.yml
conda activate rnaseq
```

### 3. Configure your inputs

1. Place raw `.fastq.gz` files in `data/raw/` and reference files (HISAT2 index + GTF/GFF annotation) in `data/ref/`.
2. Update `config/samples.csv` with your sample IDs, conditions, and FASTQ paths.
3. Review thread count, strandedness, and feature settings in `config/config.sh`.

### 4. Run the full pipeline

```bash
bash run_pipeline.sh
```

## Key Outputs

Results are written to `results/` (ignored by Git to keep the repo lightweight):
- `results/qc/` — FastQC and MultiQC HTML reports (raw and post-trim)
- `results/bam/` — Sorted, indexed `.bam` files and alignment summaries
- `results/counts/` — Raw gene-level count matrix from `featureCounts`
- `results/deseq2/` — Differential expression table plus PCA, volcano, and heatmap figures

## License

Released under the [MIT License](LICENSE).
