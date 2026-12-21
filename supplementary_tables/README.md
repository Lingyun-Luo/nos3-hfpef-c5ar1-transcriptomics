# Supplementary Data Tables S4–S10

Processed transcriptomic result tables for:

**Monocyte/macrophage C5a–C5aR1 signaling promotes cardiomyocyte senescence in experimental HFpEF via cGAS–STING activation**
Manuscript AD-2026-0940 (Aging and Disease)

These seven tables contain the complete, unedited analysis output underlying Figures 1R, 1S, 2G, 3A and Supplementary Figures 2A and 2B. They are provided as individual UTF-8 CSV files so that every value can be filtered, sorted and re-analysed; the same content is also supplied as a single multi-sheet workbook (`Supplementary_Data_Tables_S4-S10_all_sheets.xlsx`) in the Zenodo data record (DOI 10.5281/zenodo.25471377).

| File | Content | Used for | Rows (incl. header) |
|---|---|---|---|
| `S4_Figure1R_bulk_RNAseq_DESeq2_full_results.csv` | Complete DESeq2 output, in-house bulk cardiac RNA-seq, Nos3-KO+HFD vs control (3 vs 3) | Figure 1R, input for 1S | 23,302 |
| `S5_Figure1S_KEGG_enrichment.csv` | KEGG enrichment of exploratory candidate DEGs (nominal P < 0.05, \|log2FC\| ≥ 0.585) | Figure 1S | 62 |
| `S6_SupplementaryFigure2A_GSE305470_12weeks_limma.csv` | limma output, public 12-week HFD+L-NAME vs chow dataset (GEO GSE305470) | Supplementary Figure 2A | 862 |
| `S7_SupplementaryFigure2A_GSE284354_15weeks_DESeq2.csv` | DESeq2 output, public 15-week HFD+L-NAME vs chow dataset (GEO GSE284354) | Supplementary Figure 2A | 52,391 |
| `S8_SupplementaryFigure2B_Hallmark_GSEA_NES.csv` | Mouse Hallmark GSEA: NES, BH-FDR, significance and concordance per pathway at 12 and 15 weeks | Supplementary Figure 2B | 51 |
| `S9_Figure2G_Venn_gene_lists.csv` | The three gene lists behind the Venn diagram: complement/coagulation cascade genes, bulk cardiac exploratory candidate DEGs, CCR2+ monocyte DEGs | Figure 2G | 1,091 |
| `S10_Figure3A_GO_GSEA_CCR2_C5aR1.csv` | GO biological-process GSEA for the CCR2+C5aR1+ mono/mac subset (ID, Description, setSize, enrichmentScore, NES, pvalue, p.adjust, qvalue, rank, leading_edge, core_enrichment) | Figure 3A | 256 (255 gene sets) |

## Column conventions

* **Bulk in-house RNA-seq (S4).** `baseMean` = mean of normalised counts across the six libraries; `CON_mean_normCount` and `HFpEF_mean_normCount` = group means of normalised counts; `log2FoldChange`, `lfcSE`, `stat`, `pvalue` and `padj` are DESeq2 (Wald test) statistics; `padj` is Benjamini–Hochberg adjusted. `pvalue` is the **nominal, uncorrected** value and was used **only** to select exploratory candidate genes (together with \|log2FC\| ≥ 0.585); statistically significant differential expression is defined by `padj` < 0.05. `padj = NA` marks genes removed by independent filtering (low counts) — these are not testable, which is standard DESeq2 behaviour.
* **Public datasets (S6, S7).** `P.Value`/`pvalue` are nominal; `adj.P.Val`/`padj` are BH-adjusted within the respective dataset.
* **GSEA tables (S8, S10).** `NES` = normalised enrichment score; `pvalue`, `p.adjust` and `qvalue` are as output by clusterProfiler/fgsea; `core_enrichment` (S10) lists the leading-edge genes as Entrez IDs.
* **Gene identifiers** are Ensembl mouse gene IDs (GRCm38 / Ensembl 92 annotation); `gene_name`/`SYMBOL` are the corresponding symbols (`--` where no symbol was assigned).

## Related records

* Raw sequencing reads: GSA **CRA054727** (bulk RNA-seq) and **CRA054639** (single-cell RNA-seq), National Genomics Data Center — https://ngdc.cncb.ac.cn/gsa/browse/CRA054727 and https://ngdc.cncb.ac.cn/gsa/browse/CRA054639
* Processed gene-count matrices, sample-level metadata and the multi-sheet workbook: Zenodo data record v2.0 (DOI 10.5281/zenodo.25471377; https://doi.org/10.5281/zenodo.25471377)
* Analysis code and README: GitHub (https://github.com/Lingyun-Luo/nos3-hfpef-c5ar1-transcriptomics) and Zenodo (DOI 10.5281/zenodo.25471724; https://doi.org/10.5281/zenodo.25471724)

## Licence

CC BY 4.0. Please cite the manuscript and this dataset DOI when reusing these tables.
