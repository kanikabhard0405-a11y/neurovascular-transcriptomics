# GSE53697 | Alzheimer's disease bulk RNA-seq reanalysis
# Rank genes and compare GO Biological Process GSEA across both models.
# Run in order via scripts/run_analysis.R from the project root.

library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(ggplot2)
# Prepare ranked gene lists for GSEA

make_ranked_list <- function(results) {

  ranking <- sign(results$logFC) *
    sqrt(results$F)

  names(ranking) <- as.character(
    results$GeneID
  )

  ranking <- ranking[
    is.finite(ranking)
  ]

  stopifnot(
    !anyDuplicated(names(ranking))
  )

  sort(ranking, decreasing = TRUE)
}

ranked_primary <- make_ranked_list(
  de_results
)

ranked_sensitivity <- make_ranked_list(
  de_sensitivity
)
# Check Entrez Gene ID annotation coverage
available_entrez_ids <- AnnotationDbi::keys(
  org.Hs.eg.db,
  keytype = "ENTREZID"
)

annotation_coverage <- data.frame(
  Total_genes = length(ranked_primary),

  Annotated_genes = sum(
    names(ranked_primary) %in%
      available_entrez_ids
  ),

  Unannotated_genes = sum(
    !names(ranked_primary) %in%
      available_entrez_ids
  )
)

annotation_coverage$Percent_annotated <-
  100 * annotation_coverage$Annotated_genes /
  annotation_coverage$Total_genes

print(annotation_coverage)

write.csv(
  annotation_coverage,
  "results/13_annotation_coverage.csv",
  row.names = FALSE
)
# GSEA: Gene Ontology Biological Process
# Primary model

set.seed(123)

gsea_primary <- gseGO(
  geneList = ranked_primary,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  eps = 0,
  verbose = FALSE,
  by = "fgsea"
)

gsea_primary_results <- as.data.frame(
  gsea_primary
)
write.csv(
  gsea_primary_results,
  "results/14_GSEA_GO_BP_primary.csv",
  row.names = FALSE
)

# GSEA: Gene Ontology Biological Process
# Sensitivity model

set.seed(123)

gsea_sensitivity <- gseGO(
  geneList = ranked_sensitivity,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  eps = 0,
  verbose = FALSE,
  by = "fgsea"
)

gsea_sensitivity_results <- as.data.frame(
  gsea_sensitivity
)

write.csv(
  gsea_sensitivity_results,
  "results/15_GSEA_GO_BP_sensitivity.csv",
  row.names = FALSE
)
gsea_summary <- data.frame(

  Model = c("Primary", "Sensitivity"),

  Pathways_tested = c(
    nrow(gsea_primary_results),
    nrow(gsea_sensitivity_results)
  ),

  Nominal_p_below_0.05 = c(
    sum(gsea_primary_results$pvalue < 0.05,
        na.rm = TRUE),
    sum(gsea_sensitivity_results$pvalue < 0.05,
        na.rm = TRUE)
  ),

  FDR_below_0.05 = c(
    sum(gsea_primary_results$p.adjust < 0.05,
        na.rm = TRUE),
    sum(gsea_sensitivity_results$p.adjust < 0.05,
        na.rm = TRUE)
  ),

  FDR_below_0.10 = c(
    sum(gsea_primary_results$p.adjust < 0.10,
        na.rm = TRUE),
    sum(gsea_sensitivity_results$p.adjust < 0.10,
        na.rm = TRUE)
  )
)

print(gsea_summary)

write.csv(
  gsea_summary,
  "results/16_GSEA_summary.csv",
  row.names = FALSE
)
# Compare pathway enrichment across statistical models

gsea_comparison <- merge(
  gsea_primary_results[, c(
    "ID", "Description", "setSize",
    "NES", "pvalue", "p.adjust"
  )],

  gsea_sensitivity_results[, c(
    "ID", "NES", "pvalue", "p.adjust"
  )],

  by = "ID",
  suffixes = c("_primary", "_sensitivity")
)

gsea_comparison$Same_direction <-
  sign(gsea_comparison$NES_primary) ==
  sign(gsea_comparison$NES_sensitivity)

gsea_comparison$Significant_both <-
  gsea_comparison$p.adjust_primary < 0.05 &
  gsea_comparison$p.adjust_sensitivity < 0.05

gsea_comparison$Consistent_enrichment <-
  gsea_comparison$Same_direction &
  gsea_comparison$Significant_both

gsea_comparison$NES_difference <-
  gsea_comparison$NES_sensitivity -
  gsea_comparison$NES_primary

gsea_comparison <- gsea_comparison[
  order(gsea_comparison$p.adjust_primary),
]

write.csv(
  gsea_comparison,
  "results/17_GSEA_model_comparison.csv",
  row.names = FALSE
)
consistent_pathways <- subset(
  gsea_comparison,
  Consistent_enrichment
)

write.csv(
  consistent_pathways,
  "results/18_consistent_pathways.csv",
  row.names = FALSE
)
message("NES correlation: ",
        round(cor(gsea_comparison$NES_primary, gsea_comparison$NES_sensitivity,
                  use = "complete.obs"), 3))
message("Consistently enriched terms: ", nrow(consistent_pathways))
# Visualise top enriched GO pathways

make_gsea_plot <- function(results, plot_title) {

  significant <- subset(
    results,
    p.adjust < 0.05
  )

  positive <- head(
    significant[
      order(significant$p.adjust),
    ][
      significant[
        order(significant$p.adjust),
      ]$NES > 0,
    ],
    10
  )

  negative <- head(
    significant[
      order(significant$p.adjust),
    ][
      significant[
        order(significant$p.adjust),
      ]$NES < 0,
    ],
    10
  )

  plot_data <- rbind(positive, negative)

  plot_data$Term <- stringr::str_wrap(
    plot_data$Description,
    width = 45
  )

  plot_data$Term <- reorder(
    plot_data$Term,
    plot_data$NES
  )

  ggplot(
    plot_data,
    aes(
      x = NES,
      y = Term,
      size = setSize,
      colour = -log10(p.adjust)
    )
  ) +

    geom_point(alpha = 0.9) +

    geom_vline(
      xintercept = 0,
      linetype = "dashed"
    ) +

    scale_colour_gradient(
      low = "steelblue",
      high = "firebrick"
    ) +

    labs(
      title = plot_title,
      subtitle = "Top enriched GO Biological Process terms",
      x = "Normalised enrichment score",
      y = NULL,
      size = "Gene-set size",
      colour = "-log10 FDR",
      caption = "Up to 10 terms per direction at FDR < 0.05."
    ) +

    theme_bw(base_size = 12) +

    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold")
    )
}

gsea_plot_primary <- make_gsea_plot(
  gsea_primary_results,
  "Pathway enrichment: Primary model"
)

gsea_plot_sensitivity <- make_gsea_plot(
  gsea_sensitivity_results,
  "Pathway enrichment: Sensitivity model"
)

ggsave(
  "figures/15_GSEA_primary.png",
  plot = gsea_plot_primary,
  width = 12,
  height = 9,
  dpi = 300
)

ggsave(
  "figures/16_GSEA_sensitivity.png",
  plot = gsea_plot_sensitivity,
  width = 12,
  height = 9,
  dpi = 300
)
# GSEA model agreement

gsea_plot_data <- gsea_comparison
gsea_plot_data$Category <- ifelse(
  gsea_comparison$Consistent_enrichment,
  "Consistently enriched",
  "Other pathways"
)

gsea_agreement_plot <- ggplot(
  gsea_plot_data,
  aes(
    x = NES_primary,
    y = NES_sensitivity,
    colour = Category
  )
) +

  geom_point(alpha = 0.5, size = 1.5) +

  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed"
  ) +

  geom_hline(
    yintercept = 0,
    colour = "grey60"
  ) +

  geom_vline(
    xintercept = 0,
    colour = "grey60"
  ) +

  scale_colour_manual(
    values = c(
      "Other pathways" = "grey70",
      "Consistently enriched" = "steelblue"
    )
  ) +

  coord_equal() +

  labs(
    title = "Pathway enrichment agreement",
    subtitle = paste(
      nrow(consistent_pathways),
      "pathways enriched consistently across models"
    ),
    x = "Primary model NES",
    y = "Sensitivity model NES",
    colour = NULL
  ) +

  theme_bw(base_size = 13) +

  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

ggsave(
  "figures/17_GSEA_model_agreement.png",
  plot = gsea_agreement_plot,
  width = 9,
  height = 8,
  dpi = 300
)
