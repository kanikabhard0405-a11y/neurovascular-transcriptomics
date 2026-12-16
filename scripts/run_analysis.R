# Run from the repository root: Rscript --vanilla scripts/run_analysis.R
# Output files under figures/ and results/ are regenerated when this runs.
options(stringsAsFactors = FALSE, timeout = max(600, getOption("timeout")))

stage_files <- file.path("scripts", c(
  "01_data_acquisition.R",
  "02_preprocessing_QC.R",
  "03_differential_expression.R",
  "04_sensitivity_analysis.R",
  "05_DE_visualisation.R",
  "06_pathway_enrichment.R",
  "07_neurovascular_analysis.R",
  "08_CAMERA_analysis.R"
))
if (!all(file.exists(stage_files))) {
  stop("Run this command from the project root (the folder containing scripts/).")
}

required_packages <- c(
  "GEOquery", "Biobase", "edgeR", "limma", "statmod", "pheatmap",
  "ggplot2", "stringr", "clusterProfiler", "org.Hs.eg.db",
  "AnnotationDbi", "fgsea"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install missing packages before running: ",
       paste(missing_packages, collapse = ", "))
}

# Parse all stages before downloading data or regenerating any outputs.
invisible(lapply(stage_files, parse, keep.source = FALSE))
for (folder in c("data", "figures", "results", "docs")) {
  dir.create(folder, showWarnings = FALSE)
}

# Use a single fresh R session for the ordered stages. Intermediate objects are
# shared between scripts; no pre-existing .RData workspace is needed.
for (stage in stage_files) {
  message("\n=== Running ", basename(stage), " ===")
  source(stage, local = TRUE)
}

writeLines(capture.output(sessionInfo()), "docs/session_info.txt")
write.csv(
  data.frame(
    Package = c("R", required_packages),
    Version = c(as.character(getRversion()),
                vapply(required_packages,
                       function(p) as.character(utils::packageVersion(p)),
                       character(1)))
  ),
  "docs/software_versions.csv", row.names = FALSE
)

# Check the expected output names and non-empty files rather than relying only
# on directory counts. The original result CSV for significant genes may have
# only a header (zero discoveries); that is a valid result.
expected_outputs <- c(
  "figures/01_library_sizes.png",
  "figures/02_MDS_condition.png",
  "figures/03_MDS_batch.png",
  "figures/04_PCA_condition.png",
  "figures/05_sample_correlation_heatmap.png",
  "figures/06_BCV_plot.png",
  "figures/07_QL_dispersion.png",
  "figures/08_sex_marker_heatmap.png",
  "figures/09_pvalue_distribution.png",
  "figures/10_volcano_primary.png",
  "figures/11_volcano_sensitivity.png",
  "figures/12_MA_primary.png",
  "figures/13_model_agreement.png",
  "figures/14_candidate_comparison.png",
  "figures/15_GSEA_primary.png",
  "figures/16_GSEA_sensitivity.png",
  "figures/17_GSEA_model_agreement.png",
  "figures/18_neurovascular_pathway_comparison.png",
  "results/01_TMM_normalisation_summary.csv",
  "results/02_sample_correlation_matrix.csv",
  "results/03_gene_dispersion.csv",
  "results/04_QL_dispersion.csv",
  "results/05_DE_primary.csv",
  "results/06_DE_summary.csv",
  "results/07_significant_genes.csv",
  "results/08_sample_annotation.csv",
  "results/09_DE_sensitivity.csv",
  "results/10_model_comparison.csv",
  "results/11_gene_level_model_comparison.csv",
  "results/12_candidate_comparison.csv",
  "results/13_annotation_coverage.csv",
  "results/14_GSEA_GO_BP_primary.csv",
  "results/15_GSEA_GO_BP_sensitivity.csv",
  "results/16_GSEA_summary.csv",
  "results/17_GSEA_model_comparison.csv",
  "results/18_consistent_pathways.csv",
  "results/19_neurovascular_screening_rules.csv",
  "results/20_neurovascular_pathways.csv",
  "results/21_neurovascular_summary.csv",
  "results/22_neurovascular_enriched_pathways.csv",
  "results/23_CAMERA_primary.csv",
  "results/24_CAMERA_sensitivity.csv",
  "results/25_CAMERA_summary.csv",
  "results/26_CAMERA_model_comparison.csv",
  "results/27_neurovascular_method_comparison.csv"
)
if (any(!file.exists(expected_outputs)) ||
    any(is.na(file.info(expected_outputs)$size)) ||
    any(file.info(expected_outputs)$size == 0L)) {
  stop("One or more expected outputs are missing or empty.")
}

message("\n=== Analysis completed: 18 figures and 27 result tables ===")
print(model_comparison, row.names = FALSE)
print(gsea_summary, row.names = FALSE)
print(camera_summary, row.names = FALSE)
message("Consistent GSEA terms: ", nrow(consistent_pathways))
message("Screened neurovascular terms consistently enriched: ",
        length(unique(neurovascular_pathways$ID[
          which(neurovascular_pathways$Consistent_enrichment)
        ])))
message("Review results against docs/expected_results.md; package versions can affect estimates.")
