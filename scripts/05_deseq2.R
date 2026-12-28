#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) {
  stop("Usage: 05_deseq2.R <gene_counts.txt> <samples.csv> <out_dir> <padj_cutoff> <lfc_cutoff>")
}

counts_file <- args[1]
samples_file <- args[2]
out_dir <- args[3]
padj_cutoff <- as.numeric(args[4])
lfc_cutoff <- as.numeric(args[5])

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(pheatmap)
})

# Load featureCounts matrix and drop the 5 annotation columns
raw_df <- read.delim(counts_file, comment.char = "#", check.names = FALSE, row.names = 1)
count_mat <- as.matrix(raw_df[, -(1:5), drop = FALSE])
colnames(count_mat) <- sub("\\.sorted\\.bam$", "", basename(colnames(count_mat)))

# Load sample metadata and align column order
samples <- read.csv(samples_file, stringsAsFactors = FALSE)
if (!all(samples$sample_id %in% colnames(count_mat))) {
  missing <- setdiff(samples$sample_id, colnames(count_mat))
  stop("Missing count columns for sample(s): ", paste(missing, collapse = ", "))
}
count_mat <- count_mat[, samples$sample_id, drop = FALSE]
rownames(samples) <- samples$sample_id

samples$condition <- factor(samples$condition)
if (nlevels(samples$condition) < 2) {
  stop("At least 2 conditions are required in samples.csv for DESeq2.")
}
if ("control" %in% levels(samples$condition)) {
  samples$condition <- relevel(samples$condition, ref = "control")
}

ref_level <- levels(samples$condition)[1]
test_level <- levels(samples$condition)[2]
message("Running DESeq2 contrast: ", test_level, " vs ", ref_level)

dds <- DESeqDataSetFromMatrix(
  countData = round(count_mat),
  colData = samples,
  design = ~ condition
)

# Filter out very low-count genes
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]
message("Genes retained after filtering (rowSums >= 10): ", nrow(dds))

dds <- DESeq(dds)

# Export normalized counts
norm_counts <- counts(dds, normalized = TRUE)
write.csv(norm_counts, file.path(out_dir, "normalized_counts.csv"))

# Differential expression results
res <- results(dds, contrast = c("condition", test_level, ref_level))
res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)
res_df <- res_df[order(res_df$padj, na.last = TRUE), ]
res_df <- res_df[, c("gene_id", setdiff(colnames(res_df), "gene_id"))]

write.csv(res_df, file.path(out_dir, "deseq2_results_all.csv"), row.names = FALSE)

sig_df <- res_df[!is.na(res_df$padj) &
                 res_df$padj < padj_cutoff &
                 abs(res_df$log2FoldChange) >= lfc_cutoff, ]
write.csv(sig_df, file.path(out_dir, "deseq2_results_significant.csv"), row.names = FALSE)
message("Significant DEGs (padj < ", padj_cutoff, ", |LFC| >= ", lfc_cutoff, "): ", nrow(sig_df))

# Variance-stabilizing transform (safe fallback for small gene counts)
if (nrow(dds) >= 1000 && sum(rowMeans(norm_counts) > 5) >= 1000) {
  vsd <- vst(dds, blind = TRUE)
} else {
  vsd <- varianceStabilizingTransformation(dds, blind = TRUE)
}

# 1. PCA Plot
pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))

p_pca <- ggplot(pca_data, aes(x = PC1, y = PC2, color = condition, label = name)) +
  geom_point(size = 4, alpha = 0.9) +
  geom_text(vjust = -0.9, size = 3.2, show.legend = FALSE) +
  xlab(paste0("PC1: ", percent_var[1], "% variance")) +
  ylab(paste0("PC2: ", percent_var[2], "% variance")) +
  ggtitle(paste0("PCA Plot (", test_level, " vs ", ref_level, ")")) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(out_dir, "pca_plot.png"), plot = p_pca, width = 7, height = 5, dpi = 300)

# 2. Volcano Plot
volc_df <- res_df[!is.na(res_df$log2FoldChange) & !is.na(res_df$padj), ]
volc_df$neg_log10_padj <- -log10(pmax(volc_df$padj, 1e-300))
volc_df$status <- "Not Significant"
volc_df$status[volc_df$padj < padj_cutoff & volc_df$log2FoldChange >= lfc_cutoff] <- "Up"
volc_df$status[volc_df$padj < padj_cutoff & volc_df$log2FoldChange <= -lfc_cutoff] <- "Down"
volc_df$status <- factor(volc_df$status, levels = c("Up", "Down", "Not Significant"))

p_volc <- ggplot(volc_df, aes(x = log2FoldChange, y = neg_log10_padj, color = status)) +
  geom_point(alpha = 0.65, size = 1.6) +
  scale_color_manual(values = c("Up" = "#D64545", "Down" = "#2B6CB0", "Not Significant" = "grey65")) +
  geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed", color = "grey35") +
  geom_hline(yintercept = -log10(padj_cutoff), linetype = "dashed", color = "grey35") +
  labs(
    title = paste0("Volcano Plot: ", test_level, " vs ", ref_level),
    x = expression(log[2]("Fold Change")),
    y = expression(-log[10]("adjusted p-value")),
    color = "Status"
  ) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(out_dir, "volcano_plot.png"), plot = p_volc, width = 7, height = 5.5, dpi = 300)

# 3. Top Genes Heatmap (top 30 by padj; falls back to most variable genes)
vsd_mat <- assay(vsd)
ranked_genes <- res_df$gene_id[!is.na(res_df$padj)]
if (length(ranked_genes) >= 2) {
  top_genes <- head(ranked_genes, 30)
  hm_title <- paste0("Top ", length(top_genes), " Genes by Adjusted p-value")
} else {
  gene_vars <- apply(vsd_mat, 1, var)
  top_genes <- names(sort(gene_vars, decreasing = TRUE))[seq_len(min(30, nrow(vsd_mat)))]
  hm_title <- paste0("Top ", length(top_genes), " Most Variable Genes")
}

hm_mat <- vsd_mat[top_genes, , drop = FALSE]
hm_mat <- hm_mat[apply(hm_mat, 1, var) > 0, , drop = FALSE]

if (nrow(hm_mat) >= 2) {
  anno_col <- data.frame(Condition = samples$condition, row.names = samples$sample_id)
  pheatmap(
    hm_mat,
    scale = "row",
    annotation_col = anno_col,
    show_rownames = (nrow(hm_mat) <= 40),
    main = hm_title,
    filename = file.path(out_dir, "heatmap_top_genes.png"),
    width = 7,
    height = 7
  )
} else {
  message("Skipping heatmap: fewer than 2 variable genes available.")
}

message("DESeq2 analysis complete. Outputs saved to: ", out_dir)
