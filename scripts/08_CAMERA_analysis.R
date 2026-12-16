# GSE53697 | Alzheimer's disease bulk RNA-seq reanalysis
# Cross-check gene-set enrichment with correlation-aware CAMERA.
# Run in order via scripts/run_analysis.R from the project root.

# Test GO terms using the same cohort and designs. CAMERA is a complementary
# competitive gene-set test, not an independent replication.
go_gene_sets <- gsea_primary@geneSets
# Retain GO terms evaluated by GSEA
tested_go_ids <- intersect(
  gsea_primary_results$ID,
  names(go_gene_sets)
)

go_gene_sets <- go_gene_sets[tested_go_ids]

# Convert Entrez IDs to expression matrix row indices
camera_index <- limma::ids2indices(
  go_gene_sets,
  identifiers = rownames(dge_norm$counts),
  remove.empty = TRUE
)

# Apply the same gene-set size restrictions
camera_index <- camera_index[
  lengths(camera_index) >= 10 &
    lengths(camera_index) <= 500
]
stopifnot(
  length(camera_index) > 0
)

# CAMERA: Primary model

camera_primary <- limma::camera(
  dge_disp,
  index = camera_index,
  design = design,
  contrast = which(
    colnames(design) == "conditionAD"
  ),
  inter.gene.cor = 0.01,
  sort = TRUE
)

# CAMERA: Sensitivity model

camera_sensitivity <- limma::camera(
  dge_disp_sensitivity,
  index = camera_index,
  design = design_sensitivity,
  contrast = which(
    colnames(design_sensitivity) == "conditionAD"
  ),
  inter.gene.cor = 0.01,
  sort = TRUE
)
# Annotate CAMERA results

annotate_camera <- function(results) {

  results$ID <- rownames(results)

  results$Description <-
    gsea_primary_results$Description[
      match(
        results$ID,
        gsea_primary_results$ID
      )
    ]

  results[, c(
    "ID",
    "Description",
    "NGenes",
    "Direction",
    "PValue",
    "FDR"
  )]
}

camera_primary_results <- annotate_camera(
  camera_primary
)

camera_sensitivity_results <- annotate_camera(
  camera_sensitivity
)

write.csv(
  camera_primary_results,
  "results/23_CAMERA_primary.csv",
  row.names = FALSE
)

write.csv(
  camera_sensitivity_results,
  "results/24_CAMERA_sensitivity.csv",
  row.names = FALSE
)

camera_summary <- data.frame(
  Model = c("Primary", "Sensitivity"),

  Pathways_tested = c(
    nrow(camera_primary_results),
    nrow(camera_sensitivity_results)
  ),

  Nominal_p_below_0.05 = c(
    sum(camera_primary_results$PValue < 0.05),
    sum(camera_sensitivity_results$PValue < 0.05)
  ),

  FDR_below_0.05 = c(
    sum(camera_primary_results$FDR < 0.05),
    sum(camera_sensitivity_results$FDR < 0.05)
  ),

  FDR_below_0.10 = c(
    sum(camera_primary_results$FDR < 0.10),
    sum(camera_sensitivity_results$FDR < 0.10)
  )
)

print(camera_summary)

write.csv(
  camera_summary,
  "results/25_CAMERA_summary.csv",
  row.names = FALSE
)

# Compare GSEA and CAMERA pathway results

camera_comparison <- merge(
  camera_primary_results,
  camera_sensitivity_results[, c(
    "ID", "Direction", "PValue", "FDR"
  )],
  by = "ID",
  suffixes = c("_primary", "_sensitivity")
)

camera_comparison <- camera_comparison[
  order(camera_comparison$FDR_primary),
]

write.csv(
  camera_comparison,
  "results/26_CAMERA_model_comparison.csv",
  row.names = FALSE
)

nv_unique <- nv_significant[
  !duplicated(nv_significant$ID),
]

nv_method_comparison <- merge(
  nv_unique[, c(
    "ID",
    "Description",
    "NES_primary",
    "NES_sensitivity",
    "p.adjust_primary",
    "p.adjust_sensitivity"
  )],

  camera_comparison[, c(
    "ID",
    "Direction_primary",
    "Direction_sensitivity",
    "FDR_primary",
    "FDR_sensitivity"
  )],

  by = "ID",
  all.x = TRUE
)

names(nv_method_comparison)[
  names(nv_method_comparison) ==
    "FDR_primary"
] <- "CAMERA_FDR_primary"

names(nv_method_comparison)[
  names(nv_method_comparison) ==
    "FDR_sensitivity"
] <- "CAMERA_FDR_sensitivity"

print(nv_method_comparison)

write.csv(
  nv_method_comparison,
  "results/27_neurovascular_method_comparison.csv",
  row.names = FALSE
)
# Neurovascular pathway comparison figure
# Handle a possible empty screen on future annotation/package versions.
if (nrow(nv_unique) == 0L) {
  nv_plot <- ggplot() +
    annotate("text", x = 0, y = 0, label = "No screened term passed FDR < 0.05") +
    theme_void()
  ggsave("figures/18_neurovascular_pathway_comparison.png",
         plot = nv_plot, width = 11, height = 6, dpi = 300)
} else {
  nv_plot_data <- rbind(

    data.frame(
      Description = nv_unique$Description,
      NES = nv_unique$NES_primary,
      FDR = nv_unique$p.adjust_primary,
      Model = "Primary"
    ),

    data.frame(
      Description = nv_unique$Description,
      NES = nv_unique$NES_sensitivity,
      FDR = nv_unique$p.adjust_sensitivity,
      Model = "Sensitivity"
    )
  )

  nv_plot_data$Significance <- ifelse(
    nv_plot_data$FDR < 0.05,
    "FDR < 0.05",
    "Not significant"
  )

  nv_plot_data$Term <- stringr::str_wrap(
    nv_plot_data$Description,
    width = 38
  )

  nv_plot <- ggplot(
    nv_plot_data,
    aes(
      x = NES,
      y = reorder(Term, NES),
      colour = Model,
      shape = Significance
    )
  ) +

    geom_point(
      size = 4.5,
      position = position_dodge(width = 0.5)
    ) +

    geom_vline(
      xintercept = 0,
      linetype = "dashed"
    ) +

    scale_colour_manual(
      values = c(
        "Primary" = "steelblue",
        "Sensitivity" = "darkgreen"
      )
    ) +

    scale_shape_manual(
      values = c(
        "FDR < 0.05" = 16,
        "Not significant" = 1
      )
    ) +

    labs(
      title = "Neurovascular-associated pathway enrichment",
      subtitle = "Comparison of primary and sensitivity models",
      x = "Normalised enrichment score",
      y = NULL,
      colour = "Model",
      shape = "Significance",
      caption = paste(
        "Exploratory GO keyword screen.",
        paste(sum(nv_unique$Consistent_enrichment, na.rm = TRUE),
              "selected terms consistently enriched across models.")
      )
    ) +

    theme_bw(base_size = 13) +

    theme(
      legend.position = "bottom",
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold")
    )

  ggsave(
    "figures/18_neurovascular_pathway_comparison.png",
    plot = nv_plot,
    width = 11,
    height = 6,
    dpi = 300
  )
}
