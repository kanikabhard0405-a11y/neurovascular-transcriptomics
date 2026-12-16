# GSE53697 | Alzheimer's disease bulk RNA-seq reanalysis
# Assess robustness to an exploratory expression-inferred sex profile.
# Run in order via scripts/run_analysis.R from the project root.

# Y-linked marker expression and XIST prompted this exploratory model.
# These are expression profiles, NOT verified participant sex labels.
sex_marker_genes <- c(
  "USP9Y",
  "DDX3Y",
  "JARID1D",
  "UTY",
  "TTTY15",
  "NLGN4Y",
  "PCDH11Y",
  "XIST"
)

sex_marker_ids <- rna_data$GeneID[
  match(sex_marker_genes, rna_data$GeneSymbol)
]
stopifnot(!anyNA(sex_marker_ids),
          all(as.character(sex_marker_ids) %in% rownames(log_cpm)))
sex_marker_expression <- log_cpm[
  as.character(sex_marker_ids),
  ,
  drop = FALSE
]

rownames(sex_marker_expression) <- sex_marker_genes
# Save sex-associated marker expression heatmap

pheatmap(
  sex_marker_expression,
  annotation_col = heatmap_annotation,
  scale = "row",
  cluster_rows = FALSE,
  cluster_cols = TRUE,
  main = "Sex-associated marker expression",
  filename = "figures/08_sex_marker_heatmap.png",
  width = 12,
  height = 8
)
# The four sample IDs below were identified by inspecting the marker heatmap
# during the original analysis. This is a post hoc sensitivity check only.
high_y_samples <- c("C2", "C5", "C8", "A10")

stopifnot(
  all(high_y_samples %in% sample_annotation$sample_id)
)

sensitivity_annotation <- sample_annotation

sensitivity_annotation$sex_profile <- factor(
  ifelse(
    sensitivity_annotation$sample_id %in% high_y_samples,
    "HighY",
    "LowY"
  ),
  levels = c("LowY", "HighY")
)

# Inspect group distribution
table(
  sensitivity_annotation$condition,
  sensitivity_annotation$sex_profile
)

table(
  sensitivity_annotation$batch,
  sensitivity_annotation$sex_profile
)

# Construct sensitivity design
design_sensitivity <- model.matrix(
  ~ batch + sex_profile + condition,
  data = sensitivity_annotation
)

print(design_sensitivity)

# Validate design
stopifnot(
  qr(design_sensitivity)$rank ==
    ncol(design_sensitivity),

  identical(
    rownames(design_sensitivity),
    colnames(dge_norm$counts)
  )
)

# Save sample annotations
write.csv(
  sensitivity_annotation,
  "results/08_sample_annotation.csv",
  row.names = FALSE
)

# Estimate dispersion using sensitivity design
dge_disp_sensitivity <- estimateDisp(
  dge_norm,
  design = design_sensitivity,
  robust = TRUE
)

# Fit quasi-likelihood GLM
fit_sensitivity <- glmQLFit(
  dge_disp_sensitivity,
  design = design_sensitivity,
  robust = TRUE
)
# Test AD versus Control
qlf_sensitivity <- glmQLFTest(
  fit_sensitivity,
  coef = "conditionAD"
)

# Extract results
de_sensitivity <- topTags(
  qlf_sensitivity,
  n = Inf,
  adjust.method = "BH",
  sort.by = "PValue"
)$table

# Add gene identifiers
de_sensitivity$GeneID <- rownames(de_sensitivity)

de_sensitivity$GeneSymbol <- rna_data$GeneSymbol[
  match(de_sensitivity$GeneID, rna_data$GeneID)
]

# Reorder columns
de_sensitivity <- de_sensitivity[, c(
  "GeneID",
  "GeneSymbol",
  "logFC",
  "logCPM",
  "F",
  "PValue",
  "FDR"
)]

# Validate results
stopifnot(
  !any(fit_sensitivity$failed),
  !anyNA(de_sensitivity$PValue),
  !anyNA(de_sensitivity$FDR),
  nrow(de_sensitivity) == nrow(de_results)
)

# Save results
write.csv(
  de_sensitivity,
  "results/09_DE_sensitivity.csv",
  row.names = FALSE
)
# Comparison of primary and sensitivity models

model_comparison <- data.frame(
  Model = c(
    "Batch-adjusted",
    "Batch-and-sex-profile-adjusted"
  ),

  Genes_tested = c(
    nrow(de_results),
    nrow(de_sensitivity)
  ),

  Nominal_p_below_0.05 = c(
    sum(de_results$PValue < 0.05),
    sum(de_sensitivity$PValue < 0.05)
  ),

  FDR_below_0.05 = c(
    sum(de_results$FDR < 0.05),
    sum(de_sensitivity$FDR < 0.05)
  ),

  FDR_below_0.10 = c(
    sum(de_results$FDR < 0.10),
    sum(de_sensitivity$FDR < 0.10)
  ),

  Minimum_PValue = c(
    min(de_results$PValue),
    min(de_sensitivity$PValue)
  ),

  Minimum_FDR = c(
    min(de_results$FDR),
    min(de_sensitivity$FDR)
  )
)

print(model_comparison)

write.csv(
  model_comparison,
  "results/10_model_comparison.csv",
  row.names = FALSE
)

# Match genes across the two models
matched_index <- match(
  de_results$GeneID,
  de_sensitivity$GeneID
)

stopifnot(!anyNA(matched_index))

gene_comparison <- data.frame(
  GeneID = de_results$GeneID,
  GeneSymbol = de_results$GeneSymbol,
  logFC_primary = de_results$logFC,
  logFC_sensitivity =
    de_sensitivity$logFC[matched_index],
  PValue_primary = de_results$PValue,
  PValue_sensitivity =
    de_sensitivity$PValue[matched_index],
  FDR_primary = de_results$FDR,
  FDR_sensitivity =
    de_sensitivity$FDR[matched_index]
)

gene_comparison$logFC_difference <-
  gene_comparison$logFC_sensitivity -
  gene_comparison$logFC_primary
# Compare neurovascular candidates
candidate_genes <- c(
  "LPAR4", "AQP1", "S100A12",
  "OLR1", "NPR3", "MMP9"
)
write.csv(
  gene_comparison,
  "results/11_gene_level_model_comparison.csv",
  row.names = FALSE
)
