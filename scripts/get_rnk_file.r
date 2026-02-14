#!/usr/bin/env Rscript
.libPaths("/nfs/yaofss2/data/shared/Software/R/x86_64-pc-linux-gnu-library/4.4")
rm(list = ls())

#load library

library(dplyr)
library(tidyr)
library(readr)
library(org.Hs.eg.db)
source("/home/zliu9/zliu9/Scripts/util_func.r")

# Set data paths
file_dir <- "/home/zliu9/zliu9/TDP43/yu_rna/output"
rnk_dir  <- "/home/zliu9/zliu9/TDP43/yu_rna/prernk_files/"

#if out_dir does not exist then creat
dir.create(rnk_dir, recursive = TRUE, showWarnings = FALSE) 


# read files
files <- list.files(
  path = file_dir,
  pattern = "DESeq2_sig.tsv$",
  recursive = TRUE,
  full.names = TRUE
)


for(f in files){

  # subdirectory name = pre_idx
  pre_idx <- basename(dirname(f))

  # read DESeq2_sig.tsv
  df <- read_tsv(f, show_col_types = FALSE)

  # must contain gene + stat
  if(!all(c("gene", "stat") %in% colnames(df))){
    message("Skipping ", f, " because gene/stat columns missing")
    next
  }

  # rank by stat (descending)
  df_ranked <- df %>%
    dplyr::arrange(desc(stat)) %>%
    dplyr::select(gene, stat)

  # output file
  out_file <- file.path(rnk_dir, paste0(pre_idx, ".rnk"))

  # write without header
  write.table(
    df_ranked,
    file = out_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )

  message("Saved: ", out_file)
}

