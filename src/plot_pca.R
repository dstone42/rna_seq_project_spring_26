#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  if (!requireNamespace("DESeq2", quietly = TRUE)) {
    stop("Package 'DESeq2' is required. Install with: BiocManager::install('DESeq2')")
  }
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required. Install with: install.packages('ggplot2')")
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

TREATMENT_COLORS <- c(
  antiPD1 = "#F8766D",
  control = "#00BFC4"
)

RESPONSE_COLORS <- c(
  control = "#00BFC4",
  non_responder = "#F8766D",
  responder = "#F8766D"
)

RESPONSE_SHAPES <- c(
  control = 16,
  non_responder = 17,
  responder = 15
)

parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)

  defaults <- list(
    counts = "data/stats/star_raw_counts_unstranded.tsv",
    metadata = "data/SraRunTable.csv",
    outdir = "vis/pca",
    min_count = 10,
    min_samples = 3,
    intgroup = "treatment,response",
    title = "RNA-seq PCA",
    width = 7,
    height = 5,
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
    value <- args[[i + 1]]
    defaults[[key]] <- value
    i <- i + 2
  }

  defaults$min_count <- as.integer(defaults$min_count)
  defaults$min_samples <- as.integer(defaults$min_samples)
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

build_pca_plot <- function(pca_data, percent_var, title, color_var, shape_var, color_values, shape_values) {
  color_levels <- names(color_values)
  shape_levels <- names(shape_values)

  pca_data[[color_var]] <- factor(as.character(pca_data[[color_var]]), levels = color_levels)
  pca_data[[shape_var]] <- factor(as.character(pca_data[[shape_var]]), levels = shape_levels)

  color_breaks <- color_levels[color_levels %in% as.character(stats::na.omit(pca_data[[color_var]]))]
  shape_breaks <- shape_levels[shape_levels %in% as.character(stats::na.omit(pca_data[[shape_var]]))]

  x_range <- range(pca_data$PC1, na.rm = TRUE)
  y_range <- range(pca_data$PC2, na.rm = TRUE)
  x_span <- max(diff(x_range), 1)
  y_span <- max(diff(y_range), 1)

  x_label_nudge <- 0.02 * x_span
  x_limits <- c(x_range[1] - 0.05 * x_span, x_range[2] + 0.15 * x_span)
  y_limits <- c(y_range[1] - 0.08 * y_span, y_range[2] + 0.08 * y_span)

  ggplot2::ggplot(
    pca_data,
    ggplot2::aes(
      x = PC1,
      y = PC2,
      color = .data[[color_var]],
      shape = .data[[shape_var]]
    )
  ) +
    ggplot2::geom_point(size = 3, alpha = 0.9) +
    ggplot2::geom_text(
      ggplot2::aes(label = name),
      nudge_x = x_label_nudge,
      hjust = 0,
      vjust = 0.3,
      size = 3,
      check_overlap = TRUE
    ) +
    ggplot2::labs(
      title = title,
      x = paste0("PC1: ", percent_var[1], "% variance"),
      y = paste0("PC2: ", percent_var[2], "% variance"),
      color = color_var,
      shape = shape_var
    ) +
    ggplot2::scale_color_manual(values = color_values, breaks = color_breaks, drop = FALSE) +
    ggplot2::scale_shape_manual(values = shape_values, breaks = shape_breaks, drop = FALSE) +
    ggplot2::coord_cartesian(xlim = x_limits, ylim = y_limits, clip = "off") +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      plot.margin = ggplot2::margin(5.5, 30, 5.5, 5.5)
    )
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

  keep <- rowSums(count_mat >= opt$min_count) >= opt$min_samples
  count_mat <- count_mat[keep, , drop = FALSE]
  message("[info] Kept ", nrow(count_mat), " genes after filtering.")

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = count_mat,
    colData = md,
    design = ~ treatment
  )

  vsd <- DESeq2::vst(dds, blind = TRUE)

  intgroup <- trimws(unlist(strsplit(opt$intgroup, ",")))
  intgroup <- intgroup[intgroup != ""]
  intgroup <- intgroup[intgroup %in% colnames(md)]
  if (length(intgroup) == 0) {
    intgroup <- "treatment"
  }

  pca_data <- DESeq2::plotPCA(vsd, intgroup = intgroup, returnData = TRUE)
  percent_var <- round(100 * attr(pca_data, "percentVar"))

  p <- build_pca_plot(
    pca_data = pca_data,
    percent_var = percent_var,
    title = opt$title,
    color_var = "treatment",
    shape_var = "response",
    color_values = TREATMENT_COLORS,
    shape_values = RESPONSE_SHAPES
  )

  out_png <- file.path(opt$outdir, "pca.png")
  out_pdf <- file.path(opt$outdir, "pca.pdf")
  out_tsv <- file.path(opt$outdir, "pca_coordinates.tsv")

  ggplot2::ggsave(out_png, plot = p, width = opt$width, height = opt$height, dpi = opt$dpi)
  ggplot2::ggsave(out_pdf, plot = p, width = opt$width, height = opt$height)
  write.table(pca_data, file = out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)

  message("[ok] Wrote: ", out_png)
  message("[ok] Wrote: ", out_pdf)
  message("[ok] Wrote: ", out_tsv)

  # PCA of treated samples only (responder vs non_responder), excluding controls
  keep_rr <- md$treatment == "antiPD1" & md$response %in% c("responder", "non_responder")
  md_rr <- md[keep_rr, , drop = FALSE]

  if (nrow(md_rr) < 4 || length(unique(md_rr$response)) < 2) {
    message("[warn] Not enough treated responder/non_responder samples for subset PCA; skipping.")
  } else {
    count_rr <- count_mat[, rownames(md_rr), drop = FALSE]
    keep_rr_genes <- rowSums(count_rr >= opt$min_count) >= opt$min_samples
    count_rr <- count_rr[keep_rr_genes, , drop = FALSE]

    if (nrow(count_rr) == 0) {
      message("[warn] No genes passed filtering for responder/non_responder subset PCA; skipping.")
    } else {
      dds_rr <- DESeq2::DESeqDataSetFromMatrix(
        countData = count_rr,
        colData = md_rr,
        design = ~ response
      )

      vsd_rr <- DESeq2::vst(dds_rr, blind = TRUE)
      pca_rr <- DESeq2::plotPCA(vsd_rr, intgroup = c("response"), returnData = TRUE)
      percent_var_rr <- round(100 * attr(pca_rr, "percentVar"))

      p_rr <- build_pca_plot(
        pca_data = pca_rr,
        percent_var = percent_var_rr,
        title = "RNA-seq PCA: antiPD1 responder vs non_responder",
        color_var = "response",
        shape_var = "response",
        color_values = RESPONSE_COLORS,
        shape_values = RESPONSE_SHAPES
      )

      out_png_rr <- file.path(opt$outdir, "pca_responder_vs_non_responder.png")
      out_pdf_rr <- file.path(opt$outdir, "pca_responder_vs_non_responder.pdf")
      out_tsv_rr <- file.path(opt$outdir, "pca_coordinates_responder_vs_non_responder.tsv")

      ggplot2::ggsave(out_png_rr, plot = p_rr, width = opt$width, height = opt$height, dpi = opt$dpi)
      ggplot2::ggsave(out_pdf_rr, plot = p_rr, width = opt$width, height = opt$height)
      write.table(pca_rr, file = out_tsv_rr, sep = "\t", quote = FALSE, row.names = FALSE)

      message("[ok] Wrote: ", out_png_rr)
      message("[ok] Wrote: ", out_pdf_rr)
      message("[ok] Wrote: ", out_tsv_rr)
    }
  }
}

main()
