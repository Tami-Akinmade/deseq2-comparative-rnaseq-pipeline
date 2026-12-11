# Comparative Differential Gene Expression (DESeq2) Pipeline

A command-line R pipeline for quality control, statistical filtering, cross-condition comparison, and visualization of RNA-seq differential gene expression (DESeq2) results.

## Overview

This tool inputs two tab-separated (.tsv) DESeq2 result tables representing distinct experimental conditions, validates data integrity, classifies differentially expressed genes (DEGs), identifies overlapping transcriptional responses, and exports summary statistics alongside publication-ready plots.

## Key Features

• Defensive Input Validation & QC: Verifies command-line arguments and file paths, enforces numeric coercion, handles non-finite (Inf/NaN) and missing (NA) values, and validates minimum dataset dimensions before downstream processing.

• Significance Classification: Categorizes genes using standard thresholds (padj \< 0.05 and log2FoldChange \> 1) into Upregulated, Downregulated, and Not Significant groups.

• Cross-Condition Comparative Analysis: Merges significant gene sets across both conditions to identify shared (concordant and discordant) vs. condition-specific transcriptional shifts.

• Diagnostic & Comparative Visualization: Automatically generates and exports P-value histograms, Volcano plots, MA plots, a hierarchically clustered heatmap of the top 20 overlapping DEGs, and a cross-condition log2(FC) correlation scatter plot.

## Prerequisites & Installation

• R (\>= 4.2.0)

• Required R packages listed in requirements.txt: • dplyr, ggplot2, tibble, readr, magrittr, pheatmap, RColorBrewer, ggrepel, gridExtra

Install all required packages from an R console before running the pipeline:

``` r
packages <- readLines("requirements.txt")
install.packages(setdiff(packages, rownames(installed.packages())))
```

## Input Format

Both input files must be tab-separated (.tsv) tables containing the following columns:

gene_id : Unique gene or transcript identifier

baseMean : Mean of normalized counts across all samples

log2FoldChange : log2 fold change between treatment and control

lfcSE : Standard error of the log2 fold change estimate

pvalue : Wald test raw p-value

padj : Benjamini–Hochberg adjusted p-value

## Usage

Run the pipeline from the command line by passing two .tsv files as positional arguments:

``` bash
Rscript script.R path/to/condition1.deseq2.results.tsv path/to/condition2.deseq2.results.tsv
```

## Outputs

All outputs are automatically written to a newly created DESeq_Counts_Results/ directory:

## Summary & Ranked Tables (.csv)

• file_1_summary.csv & file_2_summary.csv — Descriptive statistics (mean, median, SD, min, max) across all numeric DESeq2 metrics.

• file_1_DeSeq_counts.csv & file_2_DeSeq_counts.csv — Gene counts stratified by regulation status (Upregulated, Downregulated, Not Significant).

• arranged_Sig_file1.csv & arranged_Sig_file2.csv — Significant DEGs ranked by adjusted p-value (padj).

• overlapping_sig_genes.csv — Merged table of genes significantly differentially expressed in both conditions.

## Diagnostic & Comparative Plots (.pdf)

• histogram_file_1.pdf & histogram_file_2.pdf — Raw p-value distributions for model calibration assessment.

• file_1_Volcanoplot_genestatus.pdf & file_2_Volcanoplot_genestatus.pdf — Volcano plots highlighting significance and fold-change thresholds.

• MA_plot_file1.pdf & MA_plot_file2.pdf — MA plots comparing expression magnitude log{10)baseMean against log2FoldChange.

• DEG_heatmap.pdf — Hierarchically clustered heatmap of the top 20 overlapping DEGs across both conditions.

• comparison_scatterplot.pdf — Cross-condition log2FoldChange comparison categorizing shared vs. condition-specific DEGs.
