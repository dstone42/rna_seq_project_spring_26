# conda create -n kc_py_r ipykernel rpy2 pandas numpy matplotlib seaborn
# install R packages like this:
# conda install r::r-ggplot2
# conda install bioconda::bioconductor-deseq2 bioconda::bioconductor-enhancedvolcano

# current working directory
getwd()
setwd('/scratch/general/nfs1/u1025397/school/spring_26/rna-seq/project/')

feature_counts_file <- 'data/stats/star_raw_counts_unstranded.tsv'
if (!file.exists(feature_counts_file)) {
  stop(sprintf("Feature counts file not found: %s", feature_counts_file))
}

plot_dir <- 'vis/deseq'
if (!dir.exists(plot_dir)) {
  dir.create(plot_dir, recursive = TRUE)
}

library(DESeq2)
library(ggplot2)
library(pheatmap)
library(EnhancedVolcano)
library(AnnotationDbi)
library(org.Mm.eg.db)

count_from_subread=read.table(feature_counts_file, header=TRUE, row.names=1)
head(count_from_subread)

colnames(count_from_subread)

sra <- read.csv('data/SraRunTable.csv', check.names=FALSE, stringsAsFactors=FALSE)
counts <- count_from_subread
sampleNames <- colnames(counts)

condition_col <- 'response'

meta <- sra[, c('Run', condition_col)]
colnames(meta) <- c('sample', 'condition')
meta$condition <- trimws(meta$condition)
meta$condition[meta$condition == 'ctrl'] <- 'control'
meta$condition[meta$condition == 'antiPD1'] <- 'treated'

meta <- meta[match(sampleNames, meta$sample), , drop=FALSE]
if (any(is.na(meta$sample))) {
  stop('Some count matrix samples were not found in SraRunTable.csv Run column')
}

sampleConditions <- factor(meta$condition)
colData <- data.frame(row.names=sampleNames, condition=sampleConditions)
colData

dds = DESeqDataSetFromMatrix(countData=counts,colData=colData,design=~1)
dds = DESeq(dds, fitType='mean')

sizeFactors(dds) # one size factor per sample - greater than one means that sample has more reads than the average, less than one means it has fewer reads than the average

colSums(counts(dds))

norm_counts <- counts(dds, normalized=TRUE)
colSums(norm_counts)

dds <- estimateDispersions(dds)
png(file.path(plot_dir, 'dispersion_plot.png'), width = 1800, height = 1400, res = 200)
plotDispEsts(dds)   # dispersion plot
dev.off()

rld = rlog(dds, blind=TRUE, fitType='mean')
head(assay(rld))

gg = plotPCA(rld, intgroup=c('condition'))
ggsave(filename = file.path(plot_dir, 'pca_plot.png'), plot = gg, width = 8, height = 6, dpi = 300)

png(file.path(plot_dir, 'rld_boxplot.png'), width = 2200, height = 1400, res = 200)
op <- par(no.readonly = TRUE)
par(mar = c(6, 5, 4, 2) + 0.1)
boxplot(as.data.frame(assay(rld)), las = 2, cex.axis = 0.8, main = "RLD counts distribution")
par(op)
dev.off()

dds = DESeqDataSetFromMatrix(countData=counts,colData=colData,design=~condition)
dds <- DESeq(dds)
# results for a contrast:
res <- results(dds, contrast=c("condition", "responder","non-responder"))
# view summary
summary(res)
# count of significant genes at adj p < 0.05
sum(res$padj < 0.05, na.rm=TRUE)

# Output results to CSV
res_df <- as.data.frame(res)
res_df$ensembl_id <- rownames(res_df)
res_df$ensembl_id_clean <- sub("\\..*$", "", res_df$ensembl_id)  # drop version suffix, e.g. ENSG... .12

gene_symbols <- mapIds(
  org.Mm.eg.db,                          # change to org.Mm.eg.db for mouse
  keys = res_df$ensembl_id_clean,
  keytype = "ENSEMBL",
  column = "SYMBOL",
  multiVals = "first"
)

res_df$gene_symbol <- unname(gene_symbols[res_df$ensembl_id_clean])
res_df$gene_label <- ifelse(
  is.na(res_df$gene_symbol) | res_df$gene_symbol == "",
  res_df$ensembl_id,
  res_df$gene_symbol
)

res_df <- res_df[, c("ensembl_id", "gene_symbol", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
write.csv(res_df, file = file.path('data/stats/deseq2/', 'deseq_results.csv'), row.names = FALSE)

sampleDists <- dist(t(assay(rld)))
sampleDistMatrix <- as.matrix(sampleDists)
rownames(sampleDistMatrix) <- colnames(rld)
colnames(sampleDistMatrix) <- colnames(rld)

sample_annotation <- data.frame(condition = colData[colnames(rld), "condition", drop = TRUE])
rownames(sample_annotation) <- colnames(rld)
sample_annotation$condition <- factor(sample_annotation$condition, levels = c("control", "responder", "non-responder"))

annotation_colors <- list(
  condition = c(
    "control" = "#e41a1c",
    "responder" = "#377eb8",
    "non-responder" = "#4daf4a"
  )
)

png(file.path(plot_dir, 'sample_distance_heatmap.png'), width = 1800, height = 1600, res = 200)
pheatmap(
  sampleDistMatrix,
  clustering_distance_rows = sampleDists,
  clustering_distance_cols = sampleDists,
  annotation_row = sample_annotation,
  annotation_col = sample_annotation,
  annotation_colors = annotation_colors
)
dev.off()

png(file.path(plot_dir, 'enhanced_volcano.png'), width = 2200, height = 1800, res = 220)
EnhancedVolcano(res,
                lab = ifelse(is.na(res_df$gene_symbol) | res_df$gene_symbol == "", rownames(res), res_df$gene_symbol),
                x = 'log2FoldChange',
                y = 'padj',
                pCutoff = 0.05,
                FCcutoff = 1.0,
                title = 'Volcano: Responder vs Non-responder',
                subtitle = "DESeq2 + apeglm")
dev.off()
