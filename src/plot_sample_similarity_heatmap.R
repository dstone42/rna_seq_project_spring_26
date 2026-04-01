#!/usr/bin/env Rscript

# Create a sample-to-sample similarity heatmap from STAR raw gene counts.
#
# Standard choice used here:
#   - Library-size normalization to CPM
#   - log2(CPM + 1) transform
#   - Pearson correlation between samples
#   - Heatmap values are correlation coefficients (r)
#
# Usage:
#   Rscript src/plot_sample_similarity_heatmap.R \
#     data/stats/star_raw_counts_unstranded.tsv \
#     data/SraRunTable.csv \
#     vis/sample_similarity/sample_similarity_pearson_logcpm.png

args <- commandArgs(trailingOnly = TRUE)

counts_path <- if (length(args) >= 1) args[1] else "data/stats/star_raw_counts_unstranded.tsv"
meta_path <- if (length(args) >= 2) args[2] else "data/SraRunTable.csv"
out_png <- if (length(args) >= 3) args[3] else "vis/sample_similarity/sample_similarity_pearson_logcpm.png"

out_dir <- dirname(out_png)
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
}

out_similarity_tsv <- file.path(out_dir, "sample_similarity_matrix.tsv")
out_distance_tsv <- file.path(out_dir, "sample_distance_matrix_1_minus_pearson.tsv")

message("Reading counts: ", counts_path)
counts_df <- read.delim(
  counts_path,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (ncol(counts_df) < 2) {
  stop("Counts file must contain a gene ID column and at least one sample column.")
}

gene_col <- 1
sample_names <- colnames(counts_df)[-gene_col]
count_mat <- as.matrix(counts_df[, -gene_col, drop = FALSE])
storage.mode(count_mat) <- "numeric"

if (anyNA(count_mat)) {
  stop("Count matrix contains NA/non-numeric values after parsing.")
}

# Remove genes with no counts in all samples
keep_nonzero <- rowSums(count_mat) > 0
count_mat <- count_mat[keep_nonzero, , drop = FALSE]

# Optional low-count filter to reduce noise
keep_expr <- rowSums(count_mat >= 10) >= 2
if (sum(keep_expr) >= 100) {
  count_mat <- count_mat[keep_expr, , drop = FALSE]
}

if (nrow(count_mat) < 2) {
  stop("Too few genes remain after filtering to compute sample similarity.")
}

# Library-size normalization -> CPM, then log transform
lib_sizes <- colSums(count_mat)
if (any(lib_sizes == 0)) {
  stop("At least one sample has library size 0 after filtering.")
}

cpm <- t(t(count_mat) / lib_sizes) * 1e6
log_cpm <- log2(cpm + 1)

# Similarity matrix: Pearson correlation between samples
sample_similarity <- cor(log_cpm, method = "pearson", use = "pairwise.complete.obs")
sample_distance <- 1 - sample_similarity

# Metadata annotations (optional but useful)
# User-requested annotation: response
annotation_df <- NULL
if (file.exists(meta_path)) {
  message("Reading metadata: ", meta_path)
  meta <- read.csv(
    meta_path,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  colnames(meta) <- trimws(colnames(meta))

  if (all(c("Run", "response") %in% colnames(meta))) {
    idx <- match(sample_names, meta$Run)
    annotation_df <- data.frame(response = meta$response[idx], stringsAsFactors = FALSE)
    rownames(annotation_df) <- sample_names
    annotation_df$response <- as.factor(annotation_df$response)
  } else {
    message("Metadata missing required columns for response annotation (Run, response).")
  }
}

# Draw heatmap
message("Saving heatmap: ", out_png)
png(out_png, width = 2400, height = 2200, res = 250)

response_side_colors <- NULL
response_level_colors <- NULL
if (!is.null(annotation_df) && "response" %in% colnames(annotation_df)) {
  response_vals <- as.character(annotation_df$response)
  response_levels <- sort(unique(response_vals[!is.na(response_vals)]))
  if (length(response_levels) > 0) {
    palette_cols <- grDevices::hcl.colors(length(response_levels), palette = "Dark 3")
    response_level_colors <- stats::setNames(palette_cols, response_levels)
    response_side_colors <- response_level_colors[response_vals]
    response_side_colors[is.na(response_side_colors)] <- "#BDBDBD"
  }
}

if (requireNamespace("pheatmap", quietly = TRUE)) {
  hm_colors <- colorRampPalette(c("#313695", "#74add1", "#f7f7f7", "#f46d43", "#a50026"))(100)
  pheatmap::pheatmap(
    sample_similarity,
    clustering_distance_rows = as.dist(sample_distance),
    clustering_distance_cols = as.dist(sample_distance),
    clustering_method = "average",
    color = hm_colors,
    breaks = seq(-1, 1, length.out = 101),
    border_color = NA,
    annotation_col = annotation_df,
    annotation_row = annotation_df,
    main = "Sample-to-sample similarity (Pearson r on log2 CPM)",
    fontsize = 10,
    fontsize_row = 9,
    fontsize_col = 9
  )
} else {
  message("Package 'pheatmap' not installed; using base heatmap with response side-color annotation.")
  hm_colors <- colorRampPalette(c("#313695", "#74add1", "#f7f7f7", "#f46d43", "#a50026"))(100)
  hm <- heatmap(
    sample_similarity,
    scale = "none",
    col = hm_colors,
    Rowv = as.dendrogram(hclust(as.dist(sample_distance), method = "average")),
    Colv = as.dendrogram(hclust(as.dist(sample_distance), method = "average")),
    RowSideColors = response_side_colors,
    ColSideColors = response_side_colors,
    margins = c(12, 12),
    main = "Sample-to-sample similarity (Pearson r on log2 CPM)"
  )

  if (!is.null(response_level_colors)) {
    ord <- hm$rowInd
    response_vals_ord <- as.character(annotation_df$response[ord])
    response_levels_ord <- sort(unique(response_vals_ord[!is.na(response_vals_ord)]))
    legend_cols <- response_level_colors[response_levels_ord]
    legend_labels <- response_levels_ord
    if (any(is.na(response_vals_ord))) {
      legend_cols <- c(legend_cols, "#BDBDBD")
      legend_labels <- c(legend_labels, "NA")
    }
    par(xpd = NA)
    legend("topright", inset = c(-0.02, 0), legend = legend_labels, fill = legend_cols,
           title = "response", cex = 0.9, bty = "n")
    par(xpd = FALSE)
  }
}

dev.off()

write.table(sample_similarity, file = out_similarity_tsv, sep = "\t", quote = FALSE, col.names = NA)
write.table(sample_distance, file = out_distance_tsv, sep = "\t", quote = FALSE, col.names = NA)

message("Done.")
message("Similarity matrix: ", out_similarity_tsv)
message("Distance matrix: ", out_distance_tsv)
