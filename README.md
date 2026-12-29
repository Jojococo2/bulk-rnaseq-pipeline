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
| 5. Diff. Expression | `scripts/05_deseq2.R` | DESeq2, ggplot2, pheatmap | DEG tables, PCA, volcano plot, heatmap |

## Design Highlights

- **Disk-safe alignment:** Streams HISAT2 output directly into `samtools sort`, avoiding large uncompressed `.sam` files on disk.
- **Config-driven:** Paths, CPU threads, strandedness, DE cutoffs, and organism flags live in `config/config.sh` and `config/samples.csv`.
- **Eukaryote & prokaryote support:** Toggle `IS_BACTERIAL=true` in `config/config.sh` to pass `--no-spliced-alignment` to HISAT2 for bacterial datasets, and adjust `FEATURE_TYPE` / `ATTRIBUTE_ID` to match your annotation.
- **Reproducible Conda environment:** Core CLI and R dependencies are captured in `environment.yml` (`conda-forge`, `bioconda`, `defaults`), and FastQC uses `--outdir` for compatibility with FastQC v0.13.0 and standard FastQC releases.
- **WSL2/laptop tested:** Runs safely with `THREADS=4` on 7.6 GiB RAM (best suited for synthetic checks, bacterial genomes, or compact eukaryotic genomes like yeast).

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
├── docs/images/           # Validation plots embedded in README
├── data/                  # Local only (gitignored)
├── results/               # Local only (gitignored)
├── environment.yml
├── .gitignore
└── LICENSE
```

## Quick Start

### 1. Clone the repository

```bash
git clone [https://github.com/Jojococo2/bulk-rnaseq-pipeline.git](https://github.com/Jojococo2/bulk-rnaseq-pipeline.git)
cd bulk-rnaseq-pipeline
```

### 2. Create the Conda environment

```bash
conda env create -f environment.yml
conda activate rnaseq
```

### 3. Configure your inputs and reference index

1. Place raw `.fastq.gz` files in `data/raw/`, plus your reference FASTA and GTF/GFF annotation in `data/ref/`.
2. Build the HISAT2 index (adjust `-p` to match your CPU limit):
   ```bash
   hisat2-build -p 4 data/ref/genome.fa data/ref/genome_index
   ```
3. Update `config/samples.csv` with your `sample_id,condition,read1,read2` entries (leave `read2` empty for single-end data).
4. Review `THREADS`, `IS_BACTERIAL`, `STRANDEDNESS`, `FEATURE_TYPE`, `ATTRIBUTE_ID`, `PADJ_CUTOFF`, and `LFC_CUTOFF` in `config/config.sh`.

### 4. Run the full pipeline

```bash
bash run_pipeline.sh
```

## Validation Run (Synthetic Smoke Test)

To verify every stage end-to-end before downloading large public datasets, the pipeline was tested on a miniature synthetic paired-end dataset generated locally on **Ubuntu/WSL2** (`7.6 GiB` RAM, `THREADS=4`):

- **Dataset design:** 1,100 genes on a 660 kb synthetic chromosome (`60` up-regulated and `60` down-regulated at ~5× fold change, `980` background genes), `4` paired-end 75 bp samples (`ctrl_1`, `ctrl_2`, `treat_1`, `treat_2`), ~20.7K–21.0K read pairs per sample (~19 MB `data/` and ~26 MB `results/` after execution).
- **Verified tool versions:** FastQC `v0.13.0`, fastp `1.4.0`, MultiQC `v1.35`, DESeq2 `1.50.2`, pheatmap `1.0.13` (alongside HISAT2, samtools, `subread`/featureCounts, and ggplot2 from `environment.yml`).

> **Note:** These figures verify script execution, file routing, and statistical directionality—the `100.00%` alignment rate and `0` unassigned reads reflect error-free synthetic input rather than biological sequencing data.

| Stage | Observed Smoke-Test Result |
|---|---|
| **fastp + MultiQC (post-trim)** | `99.3%–99.6%` PF reads, `5.5%–5.7%` duplication, `49.0%–50.1%` GC, `0.6%–0.8%` adapter |
| **HISAT2 alignment** | `100.00%` overall alignment rate across all 4 samples |
| **featureCounts** | `21,014` (`ctrl_1`), `20,897` (`ctrl_2`), `20,717` (`treat_1`), `20,852` (`treat_2`) assigned (`0` unassigned) |
| **DESeq2 (`padj < 0.05`, `|LFC| > 1.0`)** | `1,100` tested genes; `105` significant (`52` up, `53` down; `control` set as reference level) |

### Quality Control (MultiQC — Post-Trim)

![fastp Filtered Reads](docs/images/filter_reads.png)
![FastQC Sequence Quality Histograms](docs/images/sequence_quality_histograms.png)
![FastQC Status Checks](docs/images/status_check.png)

### Differential Expression (DESeq2)

![PCA Plot](docs/images/pca_plot.png)
![Volcano Plot](docs/images/volcano_plot.png)
![Top Genes Heatmap](docs/images/heatmap_top_genes.png)

## Key Outputs

Results are written to `results/` (ignored by Git to keep the repo lightweight):

- `results/qc/raw_multiqc/multiqc_report.html` & `results/qc/trimmed_multiqc/multiqc_report.html` — Aggregated FastQC/`fastp` HTML reports
- `results/bam/` — Coordinate-sorted `.sorted.bam`, `.bai` index files, and `*.align_summary.txt`
- `results/counts/` — `gene_counts.txt` and `gene_counts.txt.summary` from `featureCounts`
- `results/deseq2/` — `deseq2_results_all.csv`, `deseq2_results_significant.csv`, `normalized_counts.csv`, `pca_plot.png`, `volcano_plot.png`, and `heatmap_top_genes.png`

## Limitations & Planned Improvements

- End-to-end validation so far uses synthetic data; benchmarking on a compact real public dataset (such as bacterial or *S. cerevisiae* RNA-seq) is the recommended next step to showcase realistic QC curves and biological fold changes.
- Full human (`GRCh38`/`hg38`) HISAT2 indexing and alignment typically exceed laptop RAM limits (~7.6 GiB) and should be run on a workstation or HPC environment.

## License

Released under the [MIT License](LICENSE).
