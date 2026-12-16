# Neurovascular transcriptomics in Alzheimer's disease

An exploratory bulk RNA-seq reanalysis of human dorsolateral prefrontal cortex (GSE53697), investigating whether Alzheimer’s disease (AD) is associated with transcriptomic changes in neurovascular-related biological processes and how sensitive these associations are to model specification.

## Research question

Do AD-associated gene expression and pathway-level signals support a neurovascular hypothesis in this small post-mortem cohort? I used a batch-adjusted model and an exploratory sensitivity model incorporating expression-inferred sex-associated profiles, then compared two complementary gene-set approaches.

## Dataset

- [NCBI GEO: GSE53697](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53697)
- 17 human dorsolateral prefrontal cortex samples (8 controls, 9 advanced AD).
- 19,185 gene identifiers in the original supplied expression table; 16,116 retained after filtering.
- Input: authors' supplementary gene-level values labelled `_raw` (including fractional values), not the RPKM columns or FASTQ reads.
- Source study: Scheckel et al. (2016), *eLife*, [doi:10.7554/eLife.10421](https://doi.org/10.7554/eLife.10421). Sequencing batches were transcribed from Supplementary file 1A.

## Analysis workflow

| Stage | Method |
|---|---|
| 1. Data acquisition | GEOquery, supplementary table import, metadata and sample matching |
| 2. Preprocessing and QC | edgeR filtering, TMM normalization, MDS, PCA, Pearson correlation and hierarchical clustering |
| 3. Primary DE | Negative-binomial quasi-likelihood GLM, `~ batch + condition` |
| 4. Sensitivity | Expression-inferred sex-associated profiles, `~ batch + sex_profile + condition` |
| 5. Visualization | P-value distributions, volcano/MA plots, effect-size agreement, post hoc candidate comparison |
| 6. Pathway analysis | Signed quasi-likelihood statistic; GO Biological Process GSEA with BH correction |
| 7. Neurovascular screening | Transparent keyword-based screening of GO term descriptions |
| 8. Complementary test | CAMERA competitive gene-set testing with an assumed inter-gene correlation of 0.01 |

## Results from the original analysis

| Result | Primary | Sensitivity |
|---|---:|---:|
| Genes tested | 16,116 | 16,116 |
| Genes at nominal p < 0.05 | 308 | 221 |
| Genes at FDR < 0.05 | 0 | 0 |
| GO BP terms tested with GSEA | 5,920 | 5,920 |
| GSEA terms at FDR < 0.05 | 96 | 132 |
| CAMERA terms at FDR < 0.05 | 26 | 27 |

- PC1 and PC2 explained 36.24% and 19.93% of expression variance, respectively. Samples with unusual profiles were retained rather than removed without independent evidence.
- Gene-level log2 fold changes agreed across models (Pearson r = 0.885). No individual gene survived BH correction in either model.
- Forty-four GO BP terms met FDR < 0.05 in both GSEA models with the same enrichment direction. Synaptic signaling, lipid metabolism, metal-ion response and immune processes were among prominent themes, with model-dependent results.
- Four neurovascular-screened terms reached FDR < 0.05 in at least one GSEA model; none did so in both, and none of these four passed CAMERA FDR < 0.05. Cell junction maintenance showed negative enrichment in both models but was not significant in the sensitivity GSEA or either CAMERA test.

**Interpretation:** The dataset supports exploratory pathway-level hypotheses but does not provide robust evidence of neurovascular-specific dysregulation. Null or model-dependent results are reported rather than promoted as discoveries.

### Selected visualizations

Sample structure (PCA):

![PCA of AD and control samples](figures/04_PCA_condition.png)

Gene-level differences across models:

![Fold change agreement between models](figures/13_model_agreement.png)

Neurovascular pathway sensitivity:

![Exploratory GO pathway comparison](figures/18_neurovascular_pathway_comparison.png)

## Reproducing the analysis

Run from the project root with R (original analysis: R 4.5.1, edgeR 4.8.2, clusterProfiler 4.18.4, org.Hs.eg.db 3.22.0). Install dependencies appropriate to your R/Bioconductor release:

```r
install.packages(c("BiocManager", "ggplot2", "pheatmap", "stringr", "statmod"))
BiocManager::install(c(
  "GEOquery", "Biobase", "edgeR", "limma", "clusterProfiler",
  "org.Hs.eg.db", "AnnotationDbi", "fgsea"
))
```

From a terminal:

```sh
Rscript --vanilla scripts/run_analysis.R
```

The driver downloads public data from GEO if needed, sources the analysis scripts in order, writes 18 figures and 27 CSV result tables, and records session information. This is a single-session pipeline; the numbered scripts share intermediate objects. Raw downloaded files are excluded from Git. Results may vary with package versions, GO annotation and stochastic GSEA estimation.

See [methods and limitations](docs/methods.md) for detailed analytical decisions and [expected results](docs/expected_results.md) for baseline checks against the original interactive analysis.

## Limitations and next steps

This is a secondary, exploratory analysis of a small cross-sectional bulk-tissue dataset. The supplied fractional count-like values, missing verified sample-level sex and clinical covariates, and potentially differing cell-type proportions constrain interpretation. The expression-derived profile is not a verified biological-sex covariate and could absorb disease-related biology. The neurovascular screen is not endothelial-cell specific. GO terms overlap and GSEA/CAMERA use the same samples, so agreement is not independent replication. Validation in a larger independent cohort, with verified covariates and cell-type-resolved data, would be important.

## Data and methods attribution

The underlying data belong to the original study authors and are accessible through GEO. This repository is an educational secondary analysis, not a reproduction of the original study or a peer-reviewed claim. Credit is due to the GEO dataset authors and the open-source Bioconductor and R package developers.
