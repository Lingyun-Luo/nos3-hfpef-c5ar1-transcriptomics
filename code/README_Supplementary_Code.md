# Supplementary Code - README

**Manuscript:** "Monocyte/macrophage C5a-C5aR1 signaling promotes cardiomyocyte
senescence in experimental HFpEF via cGAS-STING activation" (AD-2026-0940)

This folder contains one self-contained R script and this README:

| File | Description |
|---|---|
| `Supplementary_Code.R` | Single R script with all analysis code, organised into Sections 0-5 |
| `README_Supplementary_Code.md` | Required inputs, software/package versions, configuration and run order |

The script is plain ASCII with CRLF line endings. All analysis code is unchanged from the
submitted version; Chinese-language comments and output labels were translated into English.

**All file paths are configurable** through environment variables (or by editing
SECTION 0 of the script); the machine-specific absolute paths used during the
original analysis (`D:/veryimportant/...`, `E:/single-cell-analysis/...`) and the local
`setwd()` calls pointing to them have been removed. Run the script from this
folder.

## 1. Sections and run order

| Section | Analysis | Main output |
|---|---|---|
| 0 | Shared configuration: all paths from environment variables | Input/output directory definitions |
| 1 | In-house bulk RNA-seq (DESeq2, 3 vs 3) | Volcano plot (Figure 1R), KEGG bubble plot (Figure 1S) |
| 2 | In-house cardiac CD45+ scRNA-seq (QC, Harmony, annotation, GSEA, module scores) | UMAP/subsets/pie charts (Figure 2B-F), GO GSEA (Figure 3A-C) |
| 3 | Public GSE295382: monocyte/macrophage subset visualisation | Violin, UMAP, box and dot plots (Supplementary Figure 3A-C) |
| 4 | Public GSE305470 / GSE284354 bulk reanalysis | Volcano plots, Hallmark GSEA, NES heatmap, dumbbell plot (Supplementary Figure 2A-C) |
| 5 | Public GSE295382: clustering, marker genes, immune composition | Marker gene table and pie charts (Supplementary Figure 3A-C) |

Run `Rscript Supplementary_Code.R` from this folder, or open the script in
RStudio and run only the section(s) of interest. Sections 1-5 were originally separate standalone scripts and are independent of
each other; running the entire file top-to-bottom is not required (some sections
reuse object names and change the working directory). Section 0 is sourced automatically by running the
whole file; when running a single section, run Section 0 first.

Example (Linux/macOS):

```bash
export NOS3_DATA_ROOT=/path/to/data
export NOS3_OUT_ROOT=/path/to/results
Rscript Supplementary_Code.txt
```

Windows (PowerShell): set the same variables with
`$env:NOS3_DATA_ROOT = "C:/path/to/data"` and `$env:NOS3_OUT_ROOT = "..."`
(absolute paths with forward slashes are recommended), then run
`Rscript Supplementary_Code.txt`.

## 2. Configuration (environment variables)

Set these before running, or place them in an `.Renviron` file in this folder,
or edit the defaults in SECTION 0. Defaults are relative to the working directory.

| Variable | Purpose | Default |
|---|---|---|
| `NOS3_DATA_ROOT` | Root folder for all input data | `./data` |
| `NOS3_OUT_ROOT` | Root folder for all results | `./results` |
| `NOS3_BULK_DIR` | In-house bulk RNA-seq analysis folder | `<DATA_ROOT>/bulk_RNAseq/DEG_6samples_HFpEF_vs_CON` |
| `NOS3_GENE_COUNT_FILE` | Gene-level raw count matrix (CSV) | `<parent of BULK_DIR>/gene_count.csv` |
| `NOS3_GENE_ANN_FILE` | Gene annotation table (tab-delimited) | `<grandparent of BULK_DIR>/total_gene_information.xls` |
| `NOS3_INHOUSE_SC_DIR` | In-house scRNA-seq folder (three 10X matrix folders + annotated `.rds`) | `<DATA_ROOT>/inhouse_scRNAseq` |
| `NOS3_GSE295382_DIR` | GSE295382 raw matrices and annotated objects | `<DATA_ROOT>/GSE295382_RAW` |
| `NOS3_GSE305470_FILE` | 12-week limma DEG results (xlsx) | `<DATA_ROOT>/GSE305470_HFD+L-NAME_12weeks/DEG_all_results.xlsx` |
| `NOS3_GSE284354_FILE` | 15-week DESeq2 DEG results (xlsx) | `<DATA_ROOT>/GSE284354_HFD+L-NAME_15weeks/GSE284354_Data_Set_S2_HFD+L-NAME_vs_Chow_Control_DEGenes.xlsx` |
| `NOS3_GMT_FILE` | Mouse Hallmark gene sets (GMT) | `<DATA_ROOT>/mh.all.v2026.1.Mm.entrez.gmt` |

## 3. Required inputs

* **Section 1:** `gene_count.csv` (raw counts, 6 samples: NOS3_C1/C2/C4,
  NOS3_HF1/HF3/HF4) and `total_gene_information.xls` (gene ID to symbol).
* **Section 2:** three 10X matrix folders (the `folder_name` values in the
  script), `sc_immune_annotated_new.rds`, and
  `sc_immune_annotated_control_model_bigclass.rds`.
* **Section 3:** `sc_integrated_annotated.rds` (annotated GSE295382 Seurat object).
* **Section 4:** the two public DEG `.xlsx` files (GSE305470, GSE284354) and
  `mh.all.v2026.1.Mm.entrez.gmt` (MSigDB mouse Hallmark collection).
* **Section 5:** `sc_integrated_annotated.rds`, GSE295382 raw matrix files
  (`*_matrix.mtx.gz`, `*_barcodes.tsv.gz`, `*_features.tsv.gz`), and the
  `sc_integrated_clustered_res0.4.rds` / `immune_markers_new.rds` objects
  produced during the run.

Raw sequencing data generated in this study are publicly available from the
Genome Sequence Archive under accessions CRA054727 (bulk RNA-seq,
https://ngdc.cncb.ac.cn/gsa/browse/CRA054727) and CRA054639 (single-cell RNA-seq,
https://ngdc.cncb.ac.cn/gsa/browse/CRA054639). Public datasets: GEO GSE305470,
GSE284354 and GSE295382. The processed result tables (Supplementary Data Tables S4-S10) are provided as CSV
files in `../supplementary_tables/` and archived on Zenodo (DOI 10.5281/zenodo.25236596,
all versions). Processed gene-count matrices and sample metadata are archived under the same DOI;
their layout is described in `../metadata/README_sample_metadata.md`.

## 4. Software and package versions

| Software / package | Version | Source / note |
|---|---|---|
| R | 4.5.3 | All sections |
| Seurat | 5.1.0 | scRNA-seq analysis (documented in Methods) |
| Harmony | 1.0.1 | batch correction (documented in Methods) |
| ggplot2 | 3.5.1 | visualisation (documented in Methods) |
| dplyr | 1.1.4 | data handling (documented in Methods) |
| DESeq2 | Wald test; BH-adjusted P values | bulk differential expression |
| limma | empirical Bayes moderated t | 12-week public dataset / CCR2+ subset |
| clusterProfiler | KEGG, GO gseGO, Hallmark GSEA | pathway enrichment |
| org.Mm.eg.db | mouse gene annotation | Entrez ID conversion |
| openxlsx / readxl | xlsx export / import | Sections 1 and 4 |
| stringr, ggrepel, tidyr, patchwork, cowplot, RColorBrewer, scales, ggpubr | current CRAN release compatible with R 4.5.3 | supporting packages |
| CeleScope | 1.9.0 (Singleron) | upstream scRNA-seq primary processing |
| Cutadapt | 1.17 | upstream read trimming |
| STAR | 2.6.1a | upstream read mapping (GRCm38 / Ensembl 92) |
| featureCounts | 2.0.1 | upstream UMI/gene counting |
| fastp, HISAT2 | HISAT2 v2.1.0 | upstream bulk RNA-seq QC/alignment |
| HTSeq, StringTie | current release | gene-level counts / FPKM |
| GraphPad Prism | 11.0 | non-transcriptomic statistical tests (not used here) |

For packages without a pinned version above, install the current Bioconductor /
CRAN release compatible with R 4.5.3 and record `sessionInfo()` alongside the
output for exact reproducibility.

## 5. Statistical thresholds (consistent with the revised manuscript)

* Genes selected with **nominal (uncorrected) P < 0.05** together with
  `|log2FC| >= 0.585` (or `> 0.585` for the public datasets) are **exploratory
  candidate DEGs** used for volcano plots and candidate-gene screening.
* **Statistically significant differential expression** is attributed only to
  genes passing the multiple-testing threshold of **BH-adjusted P < 0.05
  (FDR < 0.05)**; both nominal and adjusted P values are retained in the
  supplementary data tables.
* **Pathway enrichment uses a separate adjusted threshold**: BH-adjusted
  P < 0.05 for KEGG enrichment and BH-adjusted FDR < 0.05 for GSEA (Hallmark /
  GO), as specified in the Methods.
