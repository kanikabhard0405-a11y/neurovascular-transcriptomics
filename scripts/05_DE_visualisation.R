# GSE53697 | Alzheimer's disease bulk RNA-seq reanalysis
# Generate gene-level plots and exploratory candidate comparison.
# Run in order via scripts/run_analysis.R from the project root.

library(ggplot2)

# Nominal p-value distributions: red lines mark the uniform-null expectation.
png(
  "figures/09_pvalue_distribution.png",
  width = 3000,
  height = 1500,
  res = 300
)

par(mfrow = c(1, 2))

hist(
  de_results$PValue,
  breaks = seq(0, 1, by = 0.05),
  col = "steelblue",
  border = "white",
  main = "Primary model",
  xlab = "P-value"
)

abline(
  h = nrow(de_results) / 20,
  col = "red",
  lty = 2,
  lwd = 2
)

hist(
  de_sensitivity$PValue,
  breaks = seq(0, 1, by = 0.05),
  col = "darkseagreen",
  border = "white",
  main = "Sensitivity model",
  xlab = "P-value"
)

abline(
  h = nrow(de_sensitivity) / 20,
  col = "red",
  lty = 2,
  lwd = 2
)

dev.off()
make_volcano <- function(results, plot_title) {

  plot_data <- results

  plot_data$neg_log10_p <- -log10(
    pmax(plot_data$PValue, .Machine$double.xmin)
  )

  plot_data$Category <- ifelse(
    plot_data$FDR < 0.05,
    "FDR < 0.05",
    ifelse(
      plot_data$PValue < 0.05,
      "Nominal p < 0.05",
      "Other genes"
    )
  )

  plot_data$Category <- factor(
    plot_data$Category,
    levels = c(
      "Other genes",
      "Nominal p < 0.05",
      "FDR < 0.05"
    )
  )

  ggplot(
    plot_data,
    aes(
      x = logFC,
      y = neg_log10_p,
      colour = Category
    )
  ) +
    geom_point(alpha = 0.55, size = 1.2) +

    geom_hline(
      yintercept = -log10(0.05),
      linetype = "dashed",
      colour = "grey40"
    ) +

    geom_vline(
      xintercept = 0,
      linetype = "dotted"
    ) +

    scale_colour_manual(
      values = c(
        "Other genes" = "grey75",
        "Nominal p < 0.05" = "steelblue",
        "FDR < 0.05" = "firebrick"
      ),
      drop = FALSE
    ) +

    labs(
      title = plot_title,
      subtitle = paste(
        sum(plot_data$FDR < 0.05),
        "genes at FDR < 0.05"
      ),
      x = "log2 fold change (AD vs Control)",
      y = "-log10 nominal p-value",
      colour = NULL,
      caption = paste(
        "Dashed line: nominal p = 0.05.",
        "Nominal associations are exploratory."
      )
    ) +

    theme_bw(base_size = 13) +

    theme(
      legend.position = "bottom",
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold")
    )
}

volcano_primary <- make_volcano(
  de_results,
  "AD versus Control: Primary model"
)

volcano_sensitivity <- make_volcano(
  de_sensitivity,
  "AD versus Control: Sensitivity model"
)

ggsave(
  "figures/10_volcano_primary.png",
  plot = volcano_primary,
  width = 9,
  height = 7,
  dpi = 300
)

ggsave(
  "figures/11_volcano_sensitivity.png",
  plot = volcano_sensitivity,
  width = 9,
  height = 7,
  dpi = 300
)
# MA plot: Primary model

ma_plot <- ggplot(
  de_results,
  aes(x = logCPM, y = logFC)
) +

  geom_point(
    colour = "grey60",
    alpha = 0.4,
    size = 1
  ) +

  geom_point(
    data = subset(de_results, PValue < 0.05),
    colour = "steelblue",
    alpha = 0.8,
    size = 1.5
  ) +

  geom_point(
    data = subset(de_results, FDR < 0.05),
    colour = "firebrick",
    size = 2
  ) +

  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +

  labs(
    title = "MA plot: AD versus Control",
    subtitle = "Batch-adjusted differential expression",
    x = "Average log2 CPM",
    y = "log2 fold change",
    caption = paste(
      "Blue: nominal p < 0.05.",
      paste(sum(de_results$FDR < 0.05), "genes pass FDR < 0.05.")
    )
  ) +

  theme_bw(base_size = 13) +

  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

ggsave(
  "figures/12_MA_primary.png",
  plot = ma_plot,
  width = 9,
  height = 7,
  dpi = 300
)
# Fold-change agreement between models

pearson_r <- cor(
  gene_comparison$logFC_primary,
  gene_comparison$logFC_sensitivity
)

spearman_r <- cor(
  gene_comparison$logFC_primary,
  gene_comparison$logFC_sensitivity,
  method = "spearman"
)

agreement_plot <- ggplot(
  gene_comparison,
  aes(
    x = logFC_primary,
    y = logFC_sensitivity
  )
) +

  geom_point(
    colour = "steelblue",
    alpha = 0.25,
    size = 1
  ) +

  geom_abline(
    intercept = 0,
    slope = 1,
    colour = "firebrick",
    linetype = "dashed",
    linewidth = 0.8
  ) +

  geom_hline(
    yintercept = 0,
    colour = "grey60",
    linetype = "dotted"
  ) +

  geom_vline(
    xintercept = 0,
    colour = "grey60",
    linetype = "dotted"
  ) +

  coord_equal() +

  labs(
    title = "Agreement between differential expression models",
    subtitle = paste0(
      "Pearson r = ", round(pearson_r, 3),
      " | Spearman rho = ", round(spearman_r, 3)
    ),
    x = "Primary model log2 fold change",
    y = "Sensitivity model log2 fold change",
    caption = "Dashed red line represents perfect agreement."
  ) +

  theme_bw(base_size = 13) +

  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

ggsave(
  "figures/13_model_agreement.png",
  plot = agreement_plot,
  width = 9,
  height = 8,
  dpi = 300
)
# Exploratory neurovascular candidate comparison

candidate_comparison <- subset(
  gene_comparison,
  GeneSymbol %in% candidate_genes
)

candidate_long <- rbind(
  data.frame(
    GeneSymbol = candidate_comparison$GeneSymbol,
    logFC = candidate_comparison$logFC_primary,
    Model = "Primary"
  ),
  data.frame(
    GeneSymbol = candidate_comparison$GeneSymbol,
    logFC = candidate_comparison$logFC_sensitivity,
    Model = "Sensitivity"
  )
)

candidate_plot <- ggplot(
  candidate_long,
  aes(
    x = reorder(GeneSymbol, logFC),
    y = logFC,
    fill = Model
  )
) +

  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +

  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +

  coord_flip() +

  scale_fill_manual(
    values = c(
      "Primary" = "steelblue",
      "Sensitivity" = "darkseagreen3"
    )
  ) +

  labs(
    title = "Exploratory neurovascular-associated candidates",
    subtitle = "Comparison across statistical models",
    x = NULL,
    y = "log2 fold change (AD vs Control)",
    caption = paste(
      "Candidates selected post hoc.",
      paste(sum(candidate_comparison$FDR_primary < 0.05 |
              candidate_comparison$FDR_sensitivity < 0.05),
            "pass FDR < 0.05 in at least one model.")
    )
  ) +

  theme_bw(base_size = 13) +

  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold")
  )

ggsave(
  "figures/14_candidate_comparison.png",
  plot = candidate_plot,
  width = 9,
  height = 6,
  dpi = 300
)
write.csv(
  candidate_comparison,
  "results/12_candidate_comparison.csv",
  row.names = FALSE
)
