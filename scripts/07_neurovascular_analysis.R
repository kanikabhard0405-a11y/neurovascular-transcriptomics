# GSE53697 | Alzheimer's disease bulk RNA-seq reanalysis
# Screen GO descriptions for neurovascular-related biological processes.
# Run in order via scripts/run_analysis.R from the project root.

# Exploratory text matching: terms may match multiple categories; general
# cell-junction and inflammatory terms are not specific to the brain vasculature.
# Neurovascular-associated GO pathway screening

neurovascular_patterns <- c(

  BBB = paste(
    "blood.brain barrier",
    "tight junction",
    "cell junction",
    "adherens junction",
    "barrier establishment",
    sep = "|"
  ),

  Endothelial = paste(
    "endothelial",
    "endothelium",
    "pericyte",
    sep = "|"
  ),

  Vascular = paste(
    "angiogenesis",
    "vasculature",
    "vascular",
    "blood vessel",
    "vasculogenesis",
    "capillary",
    sep = "|"
  ),

  ECM = paste(
    "extracellular matrix",
    "basement membrane",
    "collagen",
    sep = "|"
  ),

  Inflammation = paste(
    "inflammat",
    "microglia",
    "cytokine",
    "leukocyte migration",
    sep = "|"
  ),

  Hypoxia_oxidative_stress = paste(
    "hypoxia",
    "oxygen level",
    "oxidative stress",
    "reactive oxygen species",
    sep = "|"
  ),

  Transport_permeability = paste(
    "permeability",
    "transendothelial",
    "transcytosis",
    "water transport",
    sep = "|"
  )
)

# Record the screening rules
write.csv(
  data.frame(
    Category = names(neurovascular_patterns),
    Pattern = unname(neurovascular_patterns)
  ),
  "results/19_neurovascular_screening_rules.csv",
  row.names = FALSE
)

# Identify matching pathways
category_matches <- lapply(
  names(neurovascular_patterns),

  function(category) {

    matched <- grepl(
      neurovascular_patterns[[category]],
      gsea_comparison$Description,
      ignore.case = TRUE
    )

    output <- gsea_comparison[
      matched,
      ,
      drop = FALSE
    ]

    output$Category <- rep(
      category,
      nrow(output)
    )

    output
  }
)

neurovascular_pathways <- do.call(
  rbind,
  category_matches
)

neurovascular_pathways <- neurovascular_pathways[
  order(neurovascular_pathways$p.adjust_primary),
]

write.csv(
  neurovascular_pathways,
  "results/20_neurovascular_pathways.csv",
  row.names = FALSE
)

# Inspect category coverage
table(neurovascular_pathways$Category)

# Number of unique pathways
length(unique(neurovascular_pathways$ID))
# Neurovascular pathway enrichment summary

nv_summary <- do.call(
  rbind,

  lapply(
    unique(neurovascular_pathways$Category),

    function(category) {

      x <- subset(
        neurovascular_pathways,
        Category == category
      )

      data.frame(
        Category = category,

        Pathways = nrow(x),

        Significant_primary = sum(
          x$p.adjust_primary < 0.05,
          na.rm = TRUE
        ),

        Significant_sensitivity = sum(
          x$p.adjust_sensitivity < 0.05,
          na.rm = TRUE
        ),

        Consistent_enrichment = sum(
          x$Consistent_enrichment,
          na.rm = TRUE
        )
      )
    }
  )
)

print(nv_summary)

write.csv(
  nv_summary,
  "results/21_neurovascular_summary.csv",
  row.names = FALSE
)

nv_significant <- subset(
  neurovascular_pathways,
  p.adjust_primary < 0.05 |
    p.adjust_sensitivity < 0.05
)

nv_significant <- nv_significant[
  order(
    pmin(
      nv_significant$p.adjust_primary,
      nv_significant$p.adjust_sensitivity
    )
  ),
]

write.csv(
  nv_significant,
  "results/22_neurovascular_enriched_pathways.csv",
  row.names = FALSE
)
