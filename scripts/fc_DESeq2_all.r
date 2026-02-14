#!/usr/bin/env Rscript

#.libPaths("/nfs/yaofss2/data/shared/Software/R/x86_64-pc-linux-gnu-library/4.4")
.libPaths("/nfs/yaofss2/data/shared/Software/R_libs/4.4")
rm(list = ls())

library(DESeq2)
library(tidyverse)
library(ggplot2)
library(pheatmap)
library(EnhancedVolcano)
library(readxl)

date <- format(Sys.Date(),"%y%m%d")
sample_path <- "/home/zliu9/zliu9/TDP43/yu_rna/Partek_UMD-Yu-p159_4-14-2020_Gene_counts male mice on chow.xlsx"
out_dir <- "/home/zliu9/zliu9/TDP43/yu_rna/output"

# Create directory if missing
if(!dir.exists(out_dir)){
  dir.create(out_dir, recursive = TRUE)
}

add_deg_color <- function(res){
  df <- as.data.frame(res)
  df$gene <- rownames(df)

  df$deg_color <- case_when(
    !is.na(df$padj) & df$padj < 0.05 & df$log2FoldChange > 1 ~ "up",
    !is.na(df$padj) & df$padj < 0.05 & df$log2FoldChange < -1 ~ "down",
    TRUE ~ "ns"
  )

  df
}

deg_colors <- c(
  "up" = "red",
  "down" = "blue",
  "ns" = "grey70"
)



# ============================================================
#  Universal PDF saver (HPC‑safe)
# ============================================================
save_pdf <- function(filename, expr, width = 10, height = 8){
  date <- format(Sys.Date(), "%y%m%d")
  filename <- paste0(filename, "_", date, ".pdf")

  fullpath <- file.path(out_dir, filename)
  pdf(fullpath, width = width, height = height)
  print(expr)
  dev.off()
}


# Disable all rasterization globally
options(bitmapType = "cairo")                 # harmless even if cairo missing
options(pheatmap.use_raster = FALSE)          # pheatmap fix


# ============================================================
#  PCA Plot (vector‑only)
# ============================================================
plot_pca_custom <- function(dds, ntop = 500){
  vsd <- vst(dds, blind = TRUE)
  rv <- rowVars(assay(vsd))
  select <- order(rv, decreasing = TRUE)[1:ntop]
  pca <- prcomp(t(assay(vsd)[select, ]))
  percentVar <- pca$sdev^2 / sum(pca$sdev^2)

  df <- data.frame(PC1 = pca$x[,1],
                   PC2 = pca$x[,2],
                   colData(vsd))

  ggplot(df, aes(PC1, PC2, color = genotype, shape = temperature)) +
    geom_point(size = 4, raster = FALSE) +   # force vector mode
    labs(
      x = paste0("PC1: ", round(percentVar[1] * 100), "%"),
      y = paste0("PC2: ", round(percentVar[2] * 100), "%")
    ) +
    theme_bw(base_size = 14)
}


# ============================================================
#  Heatmap (force non‑raster)
# ============================================================
plot_heatmap <- function(dds, res, n = 50){
  df <- add_deg_color(res)

  valid <- df[!is.na(df$padj), ]
  if(nrow(valid) < 2){
    return(ggplot() + ggtitle("Not enough DEGs for heatmap"))
  }

  topgenes <- rownames(valid)[order(valid$padj)][1:min(n, nrow(valid))]

  if(length(topgenes) < 2){
    return(ggplot() + ggtitle("Not enough genes to cluster"))
  }

  vsd <- vst(dds, blind = TRUE)
  mat <- assay(vsd)[topgenes, ]
  mat <- mat - rowMeans(mat)

  ann <- as.data.frame(colData(dds)[, c("genotype","temperature","tissue")])
  ann$sample <- rownames(ann)
  rownames(ann) <- ann$sample
  ann$sample <- NULL

  pheatmap(
    mat,
    annotation_col = ann,
    show_rownames = FALSE,   # <‑‑ no gene labels
    fontsize_row = 6,
    clustering_distance_rows = "correlation",
    clustering_distance_cols = "correlation",
    cluster_cols = FALSE,
    use_raster = FALSE
  )
}



# ============================================================
#  Volcano Plot (vector‑only)
# ============================================================
plot_volcano <- function(res, title){
  df <- add_deg_color(res)

  ggplot(df, aes(x = log2FoldChange, y = -log10(padj), color = deg_color)) +
    geom_point(size = 2, alpha = 0.8) +
    scale_color_manual(values = deg_colors) +

    # --- Add cutoff lines ---
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
    geom_vline(xintercept = 1, linetype = "dashed", color = "black") +
    geom_vline(xintercept = -1, linetype = "dashed", color = "black") +
    # -------------------------

    theme_bw(base_size = 14) +
    labs(
      title = title,
      x = "log2 Fold Change",
      y = "-log10(padj)"
    ) +
    theme(
      legend.title = element_blank()
    )
}

#MA plot
plot_ma <- function(res, title){
  df <- add_deg_color(res)

  ggplot(df, aes(x = baseMean, y = log2FoldChange, color = deg_color)) +
    geom_point(size = 2, alpha = 0.8) +
    scale_color_manual(values = deg_colors) +

    # cutoff line
    geom_hline(yintercept = 0, linetype = "dashed", color = "black") +

    scale_x_log10() +   # MA plots always use log scale for baseMean
    theme_bw(base_size = 14) +
    labs(
      title = title,
      x = "Mean expression (baseMean, log10 scale)",
      y = "log2 Fold Change"
    ) +
    theme(
      legend.title = element_blank()
    )
}


# ============================================================
#  Batch plotting engine (PDF‑only)
# ============================================================
batch_plot <- function(dds_subset, res_list, prefix){

  # PCA once per tissue
  save_pdf(
    paste0(prefix, "_PCA.pdf"),
    plot_pca_custom(dds_subset)
  )

  # Loop through contrasts
  for(name in names(res_list)){
    res <- res_list[[name]]

    # Volcano
    save_pdf(
      paste0(prefix, "_", name, "_volcano.pdf"),
      plot_volcano(res, paste(prefix, name))
    )

    #MA plot
    # MA plot
    save_pdf(
      paste0(prefix, "_", name, "_MA.pdf"),
      plot_ma(res, paste(prefix, name))
    )


    # Heatmap
    save_pdf(
      paste0(prefix, "_", name, "_heatmap.pdf"),
      plot_heatmap(dds_subset, res)
    )
  }
}

# save table function
save_deg_tables <- function(res_list, prefix, out_dir){
  
  for(name in names(res_list)){
    res <- as.data.frame(res_list[[name]])
    res$gene <- rownames(res)

    # Output directory for this contrast
    subdir <- file.path(out_dir, paste0(prefix, "_", name))
    if(!dir.exists(subdir)) dir.create(subdir, recursive = TRUE)

    #Save full results
    write_tsv(res, file.path(subdir, "DESeq2_full.tsv"))

    #  Significant DEGs (padj < 0.05)
    sig <- res %>% filter(!is.na(padj) & padj < 0.05)
    write_tsv(sig, file.path(subdir, "DESeq2_sig.tsv"))

    #  Upregulated (log2FC > 0)
    up <- sig %>% filter(log2FoldChange > 0)
    write_tsv(up, file.path(subdir, "DESeq2_up.tsv"))

    #  Downregulated (log2FC < 0)
    down <- sig %>% filter(log2FoldChange < 0)
    write_tsv(down, file.path(subdir, "DESeq2_down.tsv"))
  }
}




# Load Excel file
df <- read_excel(sample_path)

# Annotation columns that should NOT go into the count matrix
annot_cols <- c(
  "Chromosome",
  "Start",
  "Stop",
  "Strand",
  "Gene Symbol",
  "gene_biotype",
  "gene_name",
  "gene_source",
  "gene_version"
)

# Set rownames using the gene symbol column
df$`Gene Symbol` <- make.unique(df$`Gene Symbol`)

# Remove annotation columns
count_mat <- df %>% select(-all_of(annot_cols))

# Convert all columns to numeric (Excel sometimes imports as text) 
count_mat <- as.data.frame(lapply(count_mat, as.numeric))

# Replace NA with 0 
count_mat[is.na(count_mat)] <- 0

# Convert to integer (DESeq2 requires integer counts) 
count_mat <- as.data.frame(lapply(count_mat, as.integer))

# Convert to matrix
count_mat <- as.matrix(count_mat)

rownames(count_mat) <- df$`Gene Symbol`



# ============================================================
#  Build metadata
# ============================================================
samples <- colnames(count_mat)
meta <- data.frame(sample = samples)

meta$tissue <- sub("_.*", "", samples)
tmp <- sub("^[^_]+_", "", samples)

meta$genotype <- ifelse(grepl("^ko", tmp), "KO", "WT")
meta$temperature <- ifelse(grepl("cold", tmp), "cold", "room")
meta$rep <- gsub(".*([0-9]+)$", "\\1", samples)

rownames(meta) <- samples

# ============================================================
#  DESeq2 main model
# ============================================================
dds <- DESeqDataSetFromMatrix(
  countData = count_mat,
  colData = meta,
  design = ~ tissue + genotype + temperature

)

colData(dds) |> as.data.frame() |> head()
table(dds$tissue)
table(dds$genotype)
table(dds$temperature)
table(dds$tissue, dds$genotype, dds$temperature)


dds <- dds[rowSums(counts(dds)) > 10, ]
dds <- DESeq(dds)

#  Tissue-specific DESeq2 objects
# iWAT
dds_iwat <- dds[, dds$tissue == "iwat"]
design(dds_iwat) <- ~ genotype + temperature
dds_iwat <- DESeq(dds_iwat)

# iBAT
dds_ibat <- dds[, dds$tissue == "ibat"]
design(dds_ibat) <- ~ genotype + temperature
dds_ibat <- DESeq(dds_ibat)


#  CONTRASTS (iWAT)
# 4 condition model FIRST
dds_iwat4 <- dds_iwat
dds_iwat4$group <- factor(paste0(dds_iwat4$genotype, "_", dds_iwat4$temperature))
design(dds_iwat4) <- ~ group
dds_iwat4 <- DESeq(dds_iwat4)

res_iwat_KOcold_vs_KOroom  <- results(dds_iwat4, contrast=c("group","KO_cold","KO_room"))
res_iwat_KOroom_vs_WTroom  <- results(dds_iwat4, contrast=c("group","KO_room","WT_room"))
res_iwat_KOcold_vs_WTroom  <- results(dds_iwat4, contrast=c("group","KO_cold","WT_room"))

#Pairwise models (room only, cold only, WT only)
# KO vs WT at room
dds_iwat_room <- dds_iwat[, dds_iwat$temperature == "room"]
design(dds_iwat_room) <- ~ genotype
dds_iwat_room <- DESeq(dds_iwat_room)
res_iwat_KO_vs_WTroom <- results(dds_iwat_room, contrast=c("genotype","KO","WT"))

# WT cold vs WT room
dds_iwat_WT <- dds_iwat[, dds_iwat$genotype == "WT"]
design(dds_iwat_WT) <- ~ temperature
dds_iwat_WT <- DESeq(dds_iwat_WT)
res_iwat_WTcold_vs_WTroom <- results(dds_iwat_WT, contrast=c("temperature","cold","room"))

# KO cold vs WT cold
dds_iwat_cold <- dds_iwat[, dds_iwat$temperature == "cold"]
design(dds_iwat_cold) <- ~ genotype
dds_iwat_cold <- DESeq(dds_iwat_cold)
res_iwat_KOcold_vs_WTcold <- results(dds_iwat_cold, contrast=c("genotype","KO","WT"))



#  CONTRASTS (iBAT)
#4‑condition model FIRST
dds_ibat4 <- dds_ibat
dds_ibat4$group <- factor(paste0(dds_ibat4$genotype, "_", dds_ibat4$temperature))
design(dds_ibat4) <- ~ group
dds_ibat4 <- DESeq(dds_ibat4)

res_ibat_KOcold_vs_KOroom  <- results(dds_ibat4, contrast=c("group","KO_cold","KO_room"))
res_ibat_KOroom_vs_WTroom  <- results(dds_ibat4, contrast=c("group","KO_room","WT_room"))
res_ibat_KOcold_vs_WTroom  <- results(dds_ibat4, contrast=c("group","KO_cold","WT_room"))

#Pairwise models
# KO vs WT at room
dds_ibat_room <- dds_ibat[, dds_ibat$temperature == "room"]
design(dds_ibat_room) <- ~ genotype
dds_ibat_room <- DESeq(dds_ibat_room)
res_ibat_KO_vs_WTroom <- results(dds_ibat_room, contrast=c("genotype","KO","WT"))

# WT cold vs WT room
dds_ibat_WT <- dds_ibat[, dds_ibat$genotype == "WT"]
design(dds_ibat_WT) <- ~ temperature
dds_ibat_WT <- DESeq(dds_ibat_WT)
res_ibat_WTcold_vs_WTroom <- results(dds_ibat_WT, contrast=c("temperature","cold","room"))

# KO cold vs WT cold
dds_ibat_cold <- dds_ibat[, dds_ibat$temperature == "cold"]
design(dds_ibat_cold) <- ~ genotype
dds_ibat_cold <- DESeq(dds_ibat_cold)
res_ibat_KOcold_vs_WTcold <- results(dds_ibat_cold, contrast=c("genotype","KO","WT"))


# ============================================================
#  Build result lists for batch plotting
# ============================================================
res_list_iwat <- list(
  KO_vs_WT_room = res_iwat_KO_vs_WTroom,
  WTcold_vs_WTroom = res_iwat_WTcold_vs_WTroom,
  KOcold_vs_WTcold = res_iwat_KOcold_vs_WTcold,
  KOcold_vs_KOroom = res_iwat_KOcold_vs_KOroom,
  KOroom_vs_WTroom = res_iwat_KOroom_vs_WTroom,
  KOcold_vs_WTroom = res_iwat_KOcold_vs_WTroom
)

res_list_ibat <- list(
  KO_vs_WT_room = res_ibat_KO_vs_WTroom,
  WTcold_vs_WTroom = res_ibat_WTcold_vs_WTroom,
  KOcold_vs_WTcold = res_ibat_KOcold_vs_WTcold,
  KOcold_vs_KOroom = res_ibat_KOcold_vs_KOroom,
  KOroom_vs_WTroom = res_ibat_KOroom_vs_WTroom,
  KOcold_vs_WTroom = res_ibat_KOcold_vs_WTroom
)

# ============================================================
# 11. RUN AUTOMATED PLOTTING
# ============================================================
save_deg_tables(res_list_iwat, "iWAT", out_dir)
save_deg_tables(res_list_ibat, "iBAT", out_dir)

batch_plot(dds_iwat, res_list_iwat, "iWAT")
batch_plot(dds_ibat, res_list_ibat, "iBAT")
