# GSE53697 | Alzheimer's disease bulk RNA-seq reanalysis
# Filter, normalize and assess sample-level quality.
# Run in order via scripts/run_analysis.R from the project root.

library(edgeR)
library(pheatmap)

# Model the disease contrast while accounting for the recorded sequencing batch.
design <- model.matrix(
  ~ batch + condition,
  data = sample_annotation
)

stopifnot(qr(design)$rank == ncol(design),
          identical(rownames(design), colnames(raw_matrix)))
dge <- DGEList(
  counts = raw_matrix,
  samples = sample_annotation,
  group = sample_annotation$condition
)
library_sizes <- dge$samples$lib.size
# Save library size plot

png(
  filename = "figures/01_library_sizes.png",
  width = 2400,
  height = 1800,
  res = 300
)

barplot(
  library_sizes / 1e6,
  names.arg = sample_annotation$sample_id,
  col = ifelse(
    sample_annotation$condition == "Control",
    "steelblue",
    "tomato"
  ),
  las = 2,
  ylim = c(0, 45),
  cex.names = 0.8,
  ylab = "Library size (millions)",
  main = "RNA-seq library sizes"
)

legend(
  "topright",
  legend = c("Control", "AD"),
  fill = c("steelblue", "tomato"),
  bty = "n"
)

dev.off()
# Identify sufficiently expressed genes

keep <- filterByExpr(
  dge,
  design = design,
  min.count = 10,
  min.total.count = 15
)

table(keep)

# Retain sufficiently expressed genes

dge_filtered <- dge[
  keep,
  ,
  keep.lib.sizes = FALSE
]
library_comparison <- data.frame(
  sample_id = sample_annotation$sample_id,
  before_filtering = dge$samples$lib.size,
  after_filtering = dge_filtered$samples$lib.size
)

library_comparison$percent_removed <- (
  1 - library_comparison$after_filtering /
    library_comparison$before_filtering
) * 100
stopifnot(
  nrow(dge_filtered$counts) == sum(keep),
  identical(
    colnames(dge_filtered$counts),
    rownames(design)
  )
)
message("Genes retained: ", sum(keep), " / ", length(keep))
print(library_comparison)

# TMM scales effective library sizes; it does not alter the count matrix.
dge_norm <- calcNormFactors(
  dge_filtered,
  method = "TMM"
)
stopifnot(identical(dge_filtered$counts, dge_norm$counts))
normalisation_summary <- data.frame(
  sample_id = sample_annotation$sample_id,
  condition = sample_annotation$condition,
  library_size = dge_norm$samples$lib.size,
  TMM_factor = dge_norm$samples$norm.factors
)
normalisation_summary$effective_library_size <-
  normalisation_summary$library_size *
  normalisation_summary$TMM_factor
# Save TMM normalisation summary

write.csv(
  normalisation_summary,
  file = "results/01_TMM_normalisation_summary.csv",
  row.names = FALSE
)
# Calculate TMM-normalised log2 CPM

log_cpm <- cpm(
  dge_norm,
  log = TRUE,
  prior.count = 2
)
stopifnot(all(is.finite(log_cpm)))

# Leading log-fold-change distances using the top 500 genes per comparison.
png(
  filename = "figures/02_MDS_condition.png",
  width = 2400,
  height = 1800,
  res = 300
)

plotMDS(
  dge_norm,
  top = 500,
  labels = sample_annotation$sample_id,
  col = ifelse(
    sample_annotation$condition == "Control",
    "steelblue",
    "tomato"
  ),
  cex = 0.8,
  main = "MDS plot by disease condition"
)

legend(
  "bottomleft",
  legend = c("Control", "AD"),
  col = c("steelblue", "tomato"),
  pch = 16,
  bty = "n"
)

dev.off()

png(
  filename = "figures/03_MDS_batch.png",
  width = 2400,
  height = 1800,
  res = 300
)

plotMDS(
  dge_norm,
  top = 500,
  labels = sample_annotation$sample_id,
  col = ifelse(
    sample_annotation$batch == "1",
    "darkgreen",
    "purple"
  ),
  cex = 0.8,
  main = "MDS plot by sequencing batch"
)

legend(
  "bottomleft",
  legend = c("Batch 1", "Batch 2"),
  col = c("darkgreen", "purple"),
  pch = 16,
  bty = "n"
)

dev.off()
# PCA of sample-by-gene, centered log2 CPM without scaling each gene.
pca_input <- t(log_cpm)
pca_result <- prcomp(
  pca_input,
  center = TRUE,
  scale. = FALSE
)
pca_variance <- pca_result$sdev^2

pca_variance_percent <- (
  pca_variance / sum(pca_variance)
) * 100
png(
  filename = "figures/04_PCA_condition.png",
  width = 2400,
  height = 1800,
  res = 300
)

plot(
  pca_result$x[, 1],
  pca_result$x[, 2],
  col = ifelse(
    sample_annotation$condition == "Control",
    "steelblue",
    "tomato"
  ),
  pch = 16,
  ylim = range(pca_result$x[, 2]) + c(-10, 15),
  xlab = paste0(
    "PC1 (", round(pca_variance_percent[1], 2), "%)"
  ),
  ylab = paste0(
    "PC2 (", round(pca_variance_percent[2], 2), "%)"
  ),
  main = "PCA of AD and control samples"
)

text(
  pca_result$x[, 1],
  pca_result$x[, 2],
  labels = sample_annotation$sample_id,
  pos = 3,
  cex = 0.7
)

legend(
  "topright",
  legend = c("Control", "AD"),
  col = c("steelblue", "tomato"),
  pch = 16,
  bty = "n"
)

dev.off()
message("PC1/PC2 variance (%): ", paste(round(pca_variance_percent[1:2], 2), collapse = ", "))

# Pearson correlations computed across filtered genes for every sample pair.
sample_correlation <- cor(
  log_cpm,
  method = "pearson"
)
pairwise_correlations <- sample_correlation[
  upper.tri(sample_correlation)
]
correlation_no_diagonal <- sample_correlation

diag(correlation_no_diagonal) <- NA

mean_sample_correlation <- rowMeans(
  correlation_no_diagonal,
  na.rm = TRUE
)
print(summary(pairwise_correlations))
print(sort(mean_sample_correlation))
heatmap_annotation <- sample_annotation[
  , c("condition", "batch")
]
correlation_distance <- as.dist(
  1 - sample_correlation
)
pheatmap(
  sample_correlation,
  annotation_col = heatmap_annotation,
  annotation_row = heatmap_annotation,
  main = "Sample correlation heatmap",
  clustering_distance_rows = correlation_distance,
  clustering_distance_cols = correlation_distance,
  clustering_method = "complete",
  filename = "figures/05_sample_correlation_heatmap.png",
  width = 10,
  height = 8
)

file.exists("figures/05_sample_correlation_heatmap.png")
write.csv(
  sample_correlation,
  file = "results/02_sample_correlation_matrix.csv",
  row.names = TRUE
)
