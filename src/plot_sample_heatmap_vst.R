#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  if (!requireNamespace("DESeq2", quietly = TRUE)) {
    stop("Package 'DESeq2' is required. Install with: BiocManager::install('DESeq2')")
  }
  if (!requireNamespace("pheatmap", quietly = TRUE)) {
    stop("Package 'pheatmap' is required. Install with: install.packages('pheatmap')")
  }
  if (!requireNamespace("RColorBrewer", quietly = TRUE)) {
    stop("Package 'RColorBrewer' is required. Install with: install.packages('RColorBrewer')")
  }
})

normalize_treatment <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x[x %in% c("ctrl", "control")] <- "control"
  x[x %in% c("antipd1", "anti-pd1", "anti_pd1", "anti pd1")] <- "antiPD1"
  x
}

normalize_response <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x[x %in% c("non-responder", "non_responder", "nonresponder")] <- "non_responder"
  x[x %in% c("responder")] <- "responder"
  x[x %in% c("ctrl", "control")] <- "control"
  x
}

parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)

  defaults <- list(
    counts = "data/stats/star_raw_counts_unstranded.tsv",
    metadata = "data/SraRunTable.csv",
    outdir = "vis/heatmap",
    top_var_genes = 1000,
    blind = "TRUE",
    title = "Sample clustering heatmap",
    width = 9,
    height = 11,
    dpi = 300
  )

  if (length(args) == 0) {
    return(defaults)
  }

  i <- 1
  while (i <= length(args)) {
    key <- args[[i]]
    if (!startsWith(key, "--")) {
      stop(paste0("Unexpected argument: ", key))
    }
    key <- sub("^--", "", key)
    if (!(key %in% names(defaults))) {
      stop(paste0("Unknown argument: --", key))
    }
    if (i == length(args)) {
      stop(paste0("Missing value for --", key))
    }
    defaults[[key]] <- args[[i + 1]]
    i <- i + 2
  }

  defaults$top_var_genes <- as.integer(defaults$top_var_genes)
  defaults$blind <- tolower(as.character(defaults$blind)) %in% c("true", "t", "1", "yes", "y")
  defaults$width <- as.numeric(defaults$width)
  defaults$height <- as.numeric(defaults$height)
  defaults$dpi <- as.integer(defaults$dpi)

  defaults
}

load_counts <- function(path) {
  counts <- read.delim(path, check.names = FALSE)
  if (ncol(counts) < 2) {
    stop("Counts file must have a gene-id column plus sample columns.")
  }

  gene_col <- names(counts)[1]
  rownames(counts) <- counts[[gene_col]]
  counts[[gene_col]] <- NULL

  mat <- as.matrix(counts)
  suppressWarnings(storage.mode(mat) <- "integer")

  if (any(is.na(mat))) {
    stop("Counts matrix contains non-integer or missing values.")
  }
  if (any(mat < 0)) {
    stop("Counts matrix contains negative values.")
  }

  mat
}

load_metadata <- function(path) {
  md <- read.csv(path, check.names = FALSE)
  required <- c("Run", "treatment", "response")
  missing <- setdiff(required, colnames(md))
  if (length(missing) > 0) {
    stop(paste0("Metadata missing required columns: ", paste(missing, collapse = ", ")))
  }

  md <- md[!is.na(md$Run) & trimws(md$Run) != "", required]
  md$Run <- trimws(as.character(md$Run))
  md$treatment <- normalize_treatment(md$treatment)
  md$response <- normalize_response(md$response)

  md <- md[!duplicated(md$Run), ]
  rownames(md) <- md$Run
  md
}

pick_top_variable_genes <- function(vst_mat, n_top) {
  if (n_top <= 0 || n_top >= nrow(vst_mat)) {
    return(vst_mat)
  }

  vars <- apply(vst_mat, 1, var)
  keep <- order(vars, decreasing = TRUE)[seq_len(n_top)]
  vst_mat[keep, , drop = FALSE]
}

main <- function() {
  opt <- parse_args()
  dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

  count_mat <- load_counts(opt$counts)
  md <- load_metadata(opt$metadata)

  shared <- intersect(colnames(count_mat), rownames(md))
  if (length(shared) == 0) {
    stop("No overlapping sample IDs between counts columns and metadata Run.")
  }

  dropped_counts <- setdiff(colnames(count_mat), shared)
  dropped_md <- setdiff(rownames(md), shared)
  if (length(dropped_counts) > 0) {
    message("[warn] Dropping ", length(dropped_counts), " count-only samples")
  }
  if (length(dropped_md) > 0) {
    message("[warn] Dropping ", length(dropped_md), " metadata-only samples")
  }

  count_mat <- count_mat[, shared, drop = FALSE]
  md <- md[shared, , drop = FALSE]

  keep_nonzero <- rowSums(count_mat) > 0
  count_mat <- count_mat[keep_nonzero, , drop = FALSE]
  message("[info] Kept ", nrow(count_mat), " genes after removing all-zero rows.")

  if (nrow(count_mat) < 2) {
    stop("Too few genes remain after filtering to build a heatmap.")
  }

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = count_mat,
    colData = md,
    design = ~ treatment
  )

  vsd <- DESeq2::vst(dds, blind = opt$blind)
  vst_mat <- SummarizedExperiment::assay(vsd)

  heat_mat <- pick_top_variable_genes(vst_mat, opt$top_var_genes)
  message("[info] Using ", nrow(heat_mat), " genes for heatmap.")

  ann <- md[, c("treatment", "response"), drop = FALSE]
  ann$treatment <- factor(ann$treatment)
  ann$response <- factor(ann$response)

  treatment_levels <- levels(ann$treatment)
  response_levels <- levels(ann$response)

  treatment_palette <- setNames(
    RColorBrewer::brewer.pal(max(3, min(8, length(treatment_levels))), "Set1")[seq_along(treatment_levels)],
    treatment_levels
  )
  response_palette <- setNames(
    RColorBrewer::brewer.pal(max(3, min(8, length(response_levels))), "Set2")[seq_along(response_levels)],
    response_levels
  )

  if ("control" %in% names(response_palette)) response_palette[["control"]] <- "#00BFC4"
  if ("responder" %in% names(response_palette)) response_palette[["responder"]] <- "#7CAE00"
  if ("non_responder" %in% names(response_palette)) response_palette[["non_responder"]] <- "#F8766D"

  ann_colors <- list(
    treatment = treatment_palette,
    response = response_palette
  )

  heat_mat_scaled <- t(scale(t(heat_mat)))
  heat_mat_scaled[is.na(heat_mat_scaled)] <- 0

  out_png <- file.path(opt$outdir, "sample_heatmap.png")
  out_pdf <- file.path(opt$outdir, "sample_heatmap.pdf")
  out_tsv <- file.path(opt$outdir, "sample_heatmap_matrix.tsv")

  pheatmap::pheatmap(
    mat = heat_mat_scaled,
    annotation_col = ann,
    annotation_colors = ann_colors,
    show_rownames = FALSE,
    show_colnames = TRUE,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    clustering_distance_cols = "euclidean",
    clustering_distance_rows = "euclidean",
    clustering_method = "complete",
    fontsize_col = 9,
    border_color = NA,
    main = opt$title,
    filename = out_pdf,
    width = opt$width,
    height = opt$height
  )

  grDevices::png(out_png, width = opt$width, height = opt$height, units = "in", res = opt$dpi)
  pheatmap::pheatmap(
    mat = heat_mat_scaled,
    annotation_col = ann,
    annotation_colors = ann_colors,
    show_rownames = FALSE,
    show_colnames = TRUE,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    clustering_distance_cols = "euclidean",
    clustering_distance_rows = "euclidean",
    clustering_method = "complete",
    fontsize_col = 9,
    border_color = NA,
    main = opt$title
  )
  grDevices::dev.off()

  write.table(heat_mat_scaled, file = out_tsv, sep = "\t", quote = FALSE, col.names = NA)

  message("[ok] Wrote: ", out_png)
  message("[ok] Wrote: ", out_pdf)
  message("[ok] Wrote: ", out_tsv)
}

main()
