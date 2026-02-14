#!/usr/bin/env Rscript
.libPaths("/nfs/yaofss2/data/shared/Software/R/x86_64-pc-linux-gnu-library/4.4")
rm(list = ls())

library(ggplot2)
library(dplyr)
library(tidyr)
library(readr)
library(stringr)
library(forcats)
library(tibble)
library(purrr)
library(fs)

date <- format(Sys.Date(), "%y%m%d")

base_dir <- "/home/zliu9/zliu9/TDP43/yu_rna/prernk_files/gsea_output"
out_dir  <- "/home/zliu9/zliu9/TDP43/yu_rna/prernk_files/gsea_figures"

files <- list.files(
  path = base_dir,
  pattern = "gsea_report_for_na_.*\\.tsv$",
  full.names = TRUE,
  recursive = TRUE
)

results <- map_df(files, function(f) {

  df <- read_tsv(f, show_col_types = FALSE)

  num_cols <- c("SIZE", "ES", "NES", "NOM p-val", "FDR q-val", 
                "FWER p-val", "RANK AT MAX")

  df <- df %>%
    mutate(across(all_of(num_cols), ~ suppressWarnings(as.numeric(.x))))

  rel_path <- strsplit(sub(base_dir, "", dirname(f)), "/")[[1]]
  clean_path <- rel_path[rel_path != ""]

  lib_name <- clean_path[1]
  second_subdir <- if (length(clean_path) >= 2) clean_path[2] else NA

  direction <- case_when(
    str_detect(basename(f), "pos") ~ "pos",
    str_detect(basename(f), "neg") ~ "neg",
    TRUE ~ "unknown"
  )

  df <- df %>%
    mutate(
      file = f,
      library = lib_name,
      comparation = second_subdir,
      direction = direction
    )

  sig_pathway <- df %>%
  filter(`FDR q-val` < 0.05) %>%
  arrange(desc(abs(NES))) %>%   # sort by strongest enrichment
  slice_head(n = 20)            # keep top 20 only


  out_path <- file.path(out_dir, lib_name)
  
  if(!dir.exists(out_path)){
    dir.create(out_path, recursive = TRUE)
  }

  bar_plot <- ggplot(sig_pathway, aes(x = NES, y = reorder(NAME, abs(NES)), fill = NES)) +
    geom_bar(stat = "identity") +
    scale_fill_gradient(low = "lightblue", high = "darkblue") +
    labs(title = paste0(second_subdir, "_", lib_name, "_", direction),
         x = "Normalized Enrichment Score (NES)",
         y = "Gene Set") +
    theme_minimal()

  out_file_pdf <- paste0(second_subdir, "_", lib_name, "_", direction, ".bar.pdf")

  ggsave(
    file.path(out_path, out_file_pdf),
    bar_plot,
    width = 12,
    height = 6,
    dpi = 600
  )

  df
})


sig_path <- results |>
  filter(`FDR q-val` < 0.05) |>
  group_by(library, comparation, direction) |>
  summarise(n_sets = n(), .groups = "drop")

# output file paths
out_results <- file.path(base_dir, paste0("all_pathways_", date, ".tsv"))
out_sig <- file.path(base_dir, paste0("significant_pathway_summary_",date, ".tsv"))

# save full results
write_tsv(results, out_results)
write_tsv(sig_path, out_sig)
cat("Saved all pathway results to:\n", out_results, "\n")


