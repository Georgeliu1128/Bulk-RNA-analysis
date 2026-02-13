# Bulk-RNA-analysis

# Bulk RNA‑seq Analysis of Mouse iWAT and iBAT
Table Of Contents \
-[Introduction](#introduction) \
-[Project Overview](#project_overview) \
-[Pipeline Steps](#pipeline_steps) \
-[Visualization Outputs](#visualization_outputs) \
-[Pathway ananlysis by gsea](#Pathway_ananlysis_by_gsea) \
-[Citations](#citations) \

## Introduction
This repository contains a complete, reproducible bulk RNA‑seq workflow for mouse inguinal white adipose tissue (iWAT) and interscapular brown adipose tissue (iBAT). The dataset includes multiple biological conditions — control, knockout, and cold exposure — with replicates for each group.

The pipeline performs:

Splice‑aware alignment with STAR

Gene‑level quantification with featureCounts

Differential expression with DESeq2

Visualization: PCA, sample distance heatmap, volcano plots, and MA plots

This README assumes you already have the scripts; it documents the project clearly for collaborators and future users.

## Project Overview
Tissues
iWAT — inguinal white adipose tissue
iBAT — interscapular brown adipose tissue

Conditions
Control (c1, c2, c3)
Knockout (ko_c replicates)
Cold exposure (cold1, cold2, cold3)

## Pipeline Steps

1. Alignment with STAR

2. Quantification with featureCounts

3. Differential Expression with DESeq2

## Visualization Outputs
1. PCA Plot
Shows global sample relationships and separation by tissue/condition.

2. MA Plot
Shows log2 fold change vs mean expression

3. Volcano Plot
Highlights significantly up‑ and down‑regulated genes

4. Heatmap
Shows the top 100 significant genes 

## Pathway ananlysis by gsea
After identifying differentially expressed genes with DESeq2, the next step is to understand which biological pathways are activated or suppressed in iWAT and iBAT under different conditions (control, knockout, cold exposure).
This pipeline uses GSEA (Gene Set Enrichment Analysis) to interpret transcriptome‑wide changes.
GSEA is particularly useful for adipose tissue because it highlights coordinated changes in:
Thermogenesis
Mitochondrial metabolism
Lipid oxidation
Beige adipocyte activation
Inflammatory pathways
UCP1‑related programs
1.Preparing Ranked Gene Lists
ranked the DEGs for gsea

2.Running GSEA (GSEA‑CLI) with  MSigDB gene sets
Outputs include:

NES (normalized enrichment score)

FDR q‑values

Enrichment plots

Leading‑edge gene subsets

3. Visualizing GSEA Results
Enrichment Plots
Generated automatically by GSEA‑CLI.

NES Barplots (R)


## Citations
STAR
[Dobin A et al. STAR: ultrafast universal RNA-seq aligner. Bioinformatics (2013).](https://doi.org/10.1093/bioinformatics/bts635)

featureCounts
[Liao Y, Smyth GK, Shi W. featureCounts: an efficient general-purpose read summarization program. Bioinformatics (2014).](https://doi.org/10.1093/bioinformatics/btt656)

DESeq2
[Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology (2014).](https://doi.org/10.1186/s13059-014-0550-8)

GSEA
[Subramanian A, Tamayo P, Mootha VK, et al. Gene set enrichment analysis: A knowledge‑based approach for interpreting genome‑wide expression profiles. PNAS (2005).](https://doi.org/10.1073/pnas.0506580102)





