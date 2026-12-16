# Original analysis baseline

These values are transcribed from the original R console output, not obtained by running the reorganized scripts. Check a fresh run before publishing. Small differences may arise because of library versions and GO databases; investigate unexpected changes and retain the original analysis.

| Check | Expected original value |
|---|---:|
| Raw matrix | 19,185 × 17 |
| Controls / AD | 8 / 9 |
| Fractional count-like values | 46,308 (14.19859%) |
| Filtered genes | 16,116 |
| Median pairwise Pearson correlation | 0.9720 |
| PC1 / PC2 variance | 36.24% / 19.93% |
| Primary / sensitivity nominal p < 0.05 genes | 308 / 221 |
| Primary / sensitivity FDR < 0.05 genes | 0 / 0 |
| Primary / sensitivity minimum FDR | 0.9995914 / 0.9999297 |
| Gene logFC Pearson / Spearman agreement | 0.8846591 / 0.8823306 |
| Recognized Entrez IDs | 16,032 / 16,116 |
| Primary / sensitivity GSEA terms tested | 5,920 / 5,920 |
| Primary / sensitivity GSEA FDR < 0.05 | 96 / 132 |
| GSEA terms consistently enriched | 44 |
| GSEA NES Pearson agreement | 0.7517881 |
| Primary / sensitivity CAMERA FDR < 0.05 | 26 / 27 |
| Screened neurovascular GO terms significant in either GSEA model | 4 |
| Screened terms consistently significant in both GSEA models | 0 |
| Of the four screened terms passing either GSEA model, terms passing CAMERA | 0 |

## Neurovascular examples

| GO description | Primary NES | Sensitivity NES | Primary GSEA FDR | Sensitivity GSEA FDR | Primary CAMERA FDR | Sensitivity CAMERA FDR |
|---|---:|---:|---:|---:|---:|---:|
| Cell junction maintenance | -2.035 | -1.731 | 0.00561 | 0.06717 | 0.50933 | 0.44664 |
| Positive regulation of cytokine production | -1.239 | -1.434 | 0.37263 | 0.02460 | 0.98644 | 0.99927 |
| Collagen fibril organization | -1.772 | -0.909 | 0.04443 | 0.92497 | 0.82994 | 0.99979 |
| Positive regulation of cell junction assembly | -1.448 | -1.678 | 0.21033 | 0.04517 | 0.71464 | 0.43273 |

Expected result files and figures: 27 CSV files and 18 PNG files, plus software environment details under docs/.

Known original package versions: R 4.5.1, edgeR 4.8.2, clusterProfiler 4.18.4, org.Hs.eg.db 3.22.0. Use the original session info to establish the rest of the dependency versions. Do not describe a fresh rerun as successful until it completes and the output is checked.
