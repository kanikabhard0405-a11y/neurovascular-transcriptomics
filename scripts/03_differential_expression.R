# GSE53697 | Alzheimer's disease bulk RNA-seq reanalysis
# Fit the batch-adjusted edgeR quasi-likelihood model.
# Run in order via scripts/run_analysis.R from the project root.

# Estimate NB dispersion, then fit a robust quasi-likelihood GLM.
# Control is the reference condition, so positive logFC means higher in AD.
dge_disp <- estimateDisp(
  dge_norm,
  design = design,
  robust = TRUE
)
gene_dispersion <- data.frame(
  GeneID = rownames(dge_disp$counts),
  Average_logCPM = dge_disp$AveLogCPM,
  Dispersion = dge_disp$tagwise.dispersion,
  BCV = sqrt(dge_disp$tagwise.dispersion)
)
gene_dispersion_sorted <- gene_dispersion[
  order(gene_dispersion$Dispersion,
        decreasing = TRUE),
]
png(
  filename = "figures/06_BCV_plot.png",
  width = 2400,
  height = 1800,
  res = 300
)

plotBCV(
  dge_disp,
  main = "Biological coefficient of variation"
)

dev.off()
gene_dispersion_sorted$GeneSymbol <-
  rna_data$GeneSymbol[
    match(
      gene_dispersion_sorted$GeneID,
      rna_data$GeneID
    )
  ]
#Save dispersion table
write.csv(
  gene_dispersion_sorted,
  file = "results/03_gene_dispersion.csv",
  row.names = FALSE
)
# Fit the quasi-likelihood generalised linear model

fit <- glmQLFit(
  dge_disp,
  design = design,
  robust = TRUE
)
stopifnot(!any(fit$failed))
# Extract gene-specific QL dispersion estimates

ql_dispersion <- data.frame(
  GeneID = rownames(fit$coefficients),
  Average_logCPM = fit$AveLogCPM,
  Prior_QL = fit$s2.prior,
  Posterior_QL = fit$s2.post,
  Prior_df = fit$df.prior
)

ql_dispersion$GeneSymbol <- rna_data$GeneSymbol[
  match(ql_dispersion$GeneID, rna_data$GeneID)
]

ql_dispersion_sorted <- ql_dispersion[
  order(
    ql_dispersion$Posterior_QL,
    decreasing = TRUE
  ),
]
write.csv(
  ql_dispersion_sorted,
  file = "results/04_QL_dispersion.csv",
  row.names = FALSE
)
# Save the quasi-likelihood dispersion plot

png(
  filename = "figures/07_QL_dispersion.png",
  width = 2400,
  height = 1800,
  res = 300
)

plotQLDisp(fit)

dev.off()
# Differential expression analysis: AD versus Control

# Perform quasi-likelihood F-test
qlf <- glmQLFTest(
  fit,
  coef = "conditionAD"
)

# Extract all results with BH multiple testing correction
de_results <- topTags(
  qlf,
  n = Inf,
  adjust.method = "BH",
  sort.by = "PValue"
)$table

# Add gene identifiers
de_results$GeneID <- rownames(de_results)

de_results$GeneSymbol <- rna_data$GeneSymbol[
  match(de_results$GeneID, rna_data$GeneID)
]

# Reorder columns
de_results <- de_results[, c(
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
  nrow(de_results) == nrow(dge_norm$counts),
  !anyNA(de_results$PValue),
  !anyNA(de_results$FDR),
  all(is.finite(de_results$logFC))
)

# Save complete differential expression results
write.csv(
  de_results,
  file = "results/05_DE_primary.csv",
  row.names = FALSE
)
# Differential expression summary

de_summary <- data.frame(
  Total_genes_tested = nrow(de_results),

  Nominal_p_below_0.05 =
    sum(de_results$PValue < 0.05),

  FDR_below_0.05 =
    sum(de_results$FDR < 0.05),

  FDR_below_0.10 =
    sum(de_results$FDR < 0.10),

  Upregulated_FDR_0.05 =
    sum(de_results$FDR < 0.05 &
          de_results$logFC > 0),

  Downregulated_FDR_0.05 =
    sum(de_results$FDR < 0.05 &
          de_results$logFC < 0),

  FDR_0.05_and_abs_logFC_1 =
    sum(de_results$FDR < 0.05 &
          abs(de_results$logFC) >= 1)
)

print(de_summary)

# Save summary
write.csv(
  de_summary,
  file = "results/06_DE_summary.csv",
  row.names = FALSE
)

# Extract significant genes
significant_genes <- subset(
  de_results,
  FDR < 0.05
)

write.csv(
  significant_genes,
  file = "results/07_significant_genes.csv",
  row.names = FALSE
)
