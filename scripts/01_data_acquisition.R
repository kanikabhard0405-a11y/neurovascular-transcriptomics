# GSE53697 | Alzheimer's disease bulk RNA-seq reanalysis
# Obtain GEO metadata and supplementary counts; verify sample identity.
# Run in order via scripts/run_analysis.R from the project root.

library(GEOquery)

# The GEO series matrix supplies metadata, not the gene expression counts.
dir.create("data", showWarnings = FALSE)

gse <- getGEO(
  "GSE53697",
  GSEMatrix = TRUE,
  destdir = "data"
)
stopifnot(length(gse) == 1L)
eset <- gse[[1]]
metadata <- Biobase::pData(eset)

# Download the public supplementary count file only if not cached.
count_file <- "data/GSE53697_RNAseq_AD.txt.gz"
if (!file.exists(count_file)) {
  getGEOSuppFiles(
    "GSE53697",
    makeDirectory = FALSE,
    baseDir = "data",
    fetch_files = TRUE
  )
}
stopifnot(file.exists(count_file))

# Read gene identifiers, symbols, raw-column values and RPKM values; use raw
# columns for modelling, not RPKM. Some supplied raw values are fractional.
# Retain these values as reported rather than rounding or guessing their origin.
rna_data <- read.delim(
  "data/GSE53697_RNAseq_AD.txt.gz",
  header = TRUE,
  sep = "\t",
  check.names = FALSE
)
raw_columns <- grep(
  "_raw$",
  colnames(rna_data),
  value = TRUE
)
raw_matrix <- as.matrix(
  rna_data[, raw_columns]
)

rownames(raw_matrix) <- rna_data$GeneID
stopifnot(
  is.numeric(raw_matrix),
  all(is.finite(raw_matrix)),
  all(raw_matrix >= 0),
  !anyNA(rownames(raw_matrix)),
  !anyDuplicated(rownames(raw_matrix)),
  ncol(raw_matrix) == 17L
)
message("Raw matrix: ", nrow(raw_matrix), " genes x ", ncol(raw_matrix), " samples")
message("Fractional values (%): ",
        round(100 * mean(abs(raw_matrix - round(raw_matrix)) > 1e-8), 2))

# Match the supplementary column names to the GEO sample titles.
sample_info <- metadata[, c(
  "title",
  "geo_accession",
  "disease status:ch1",
  "tissue subtype:ch1",
  "tissue:ch1"
)]
matrix_sample_ids <- sub("_raw$", "", colnames(raw_matrix))
metadata_sample_ids <- sub("RNAseq_Ctrl_", "C", sample_info$title)

metadata_sample_ids <- sub("RNAseq_AD_", "A", metadata_sample_ids)
sample_annotation <- data.frame(
  sample_id = metadata_sample_ids,
  geo_accession = sample_info$geo_accession,
  condition = sample_info[["disease status:ch1"]],
  brain_region = sample_info[["tissue subtype:ch1"]]
)

sample_annotation$condition <- factor(
  sample_info[["disease status:ch1"]],
  levels = c("control", "advanced Alzheimer's Disease"),
  labels = c("Control", "AD")
)
# Sequencing batch information from Supplementary file 1A

batch_lookup <- c(
  C1 = 1, C2 = 1, C3 = 1, C4 = 1, C5 = 1,
  C6 = 2, C7 = 2, C8 = 2,
  A9 = 1, A10 = 1, A11 = 1, A12 = 1,
  A13 = 1, A14 = 1,
  A15 = 2, A16 = 2, A17 = 2
)
sample_annotation$batch <- factor(
  batch_lookup[sample_annotation$sample_id],
  levels = c(1, 2)
)
stopifnot(
  identical(matrix_sample_ids, sample_annotation$sample_id),
  !anyNA(sample_annotation),
  sum(sample_annotation$condition == "Control") == 8,
  sum(sample_annotation$condition == "AD") == 9
)
rownames(sample_annotation) <- sample_annotation$sample_id
colnames(raw_matrix) <- matrix_sample_ids
stopifnot(identical(colnames(raw_matrix), rownames(sample_annotation)))
print(table(sample_annotation$condition, sample_annotation$batch))
