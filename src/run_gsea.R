#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(fgsea)
  library(msigdbr)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)

input_file <- ifelse(length(args) >= 1, args[1], "data/stats/deseq2/deseq_results.csv")
out_dir <- ifelse(length(args) >= 2, args[2], "data/stats/gsea")
species <- ifelse(length(args) >= 3, args[3], "Mus musculus")
msig_category <- ifelse(length(args) >= 4, args[4], "H")
min_size <- ifelse(length(args) >= 5, as.integer(args[5]), 15)
max_size <- ifelse(length(args) >= 6, as.integer(args[6]), 500)

if (!file.exists(input_file)) {
  stop(sprintf("Input file not found: %s", input_file))
}

if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

message("Reading DESeq2 results from: ", input_file)
res <- fread(input_file)

required_cols <- c("ensembl_id", "gene_symbol", "stat")
missing_cols <- setdiff(required_cols, colnames(res))
if (length(missing_cols) > 0) {
  stop(sprintf("Missing required columns: %s", paste(missing_cols, collapse = ", ")))
}

# Use DESeq2 Wald statistic as ranking metric (recommended)
ranks_df <- res %>%
  filter(!is.na(stat), !is.na(gene_symbol), gene_symbol != "") %>%
  group_by(gene_symbol) %>%
  summarize(stat = mean(stat), .groups = "drop") %>%
  arrange(desc(stat))

if (nrow(ranks_df) < 100) {
  stop("Too few ranked genes after filtering. Check DESeq2 results and gene IDs.")
}

ranks <- ranks_df$stat
names(ranks) <- ranks_df$gene_symbol

message("Building MSigDB gene sets: species=", species, ", category=", msig_category)
msig <- msigdbr(species = species, category = msig_category)
pathways <- split(msig$gene_symbol, msig$gs_name)

message("Running fgsea...")
set.seed(42)
fgsea_res <- fgsea(
  pathways = pathways,
  stats = ranks,
  minSize = min_size,
  maxSize = max_size,
  eps = 0
)

fgsea_res <- fgsea_res %>%
  as_tibble() %>%
  arrange(padj, desc(abs(NES)))

fwrite(fgsea_res, file.path(out_dir, "gsea_fgsea_all_pathways.csv"))

sig_res <- fgsea_res %>% filter(padj < 0.05)
fwrite(sig_res, file.path(out_dir, "gsea_fgsea_significant_pathways.csv"))

message("Total pathways tested: ", nrow(fgsea_res))
message("Significant pathways (padj < 0.05): ", nrow(sig_res))

# Plot top up/down pathways by NES
plot_df <- fgsea_res %>%
  filter(!is.na(padj)) %>%
  mutate(direction = ifelse(NES > 0, "Up in responder", "Up in non-responder")) %>%
  group_by(direction) %>%
  slice_max(order_by = abs(NES), n = 10, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(NES)

if (nrow(plot_df) > 0) {
  p <- ggplot(plot_df, aes(x = reorder(pathway, NES), y = NES, fill = direction)) +
    geom_col() +
    coord_flip() +
    theme_bw(base_size = 11) +
    labs(
      title = "Top enriched pathways (fgsea)",
      x = "Pathway",
      y = "Normalized Enrichment Score (NES)"
    )

  ggsave(file.path(out_dir, "gsea_top_pathways_barplot.png"), p, width = 10, height = 7, dpi = 300)
}

message("Done. Outputs written to: ", out_dir)
