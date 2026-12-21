# Transcriptomic analysis code: C5a–C5aR1 signaling, cardiomyocyte senescence and HFpEF

This repository contains the analysis code, sample metadata and processed result tables for:

> **Monocyte/macrophage C5a–C5aR1 signaling promotes cardiomyocyte senescence in experimental HFpEF via cGAS–STING activation**
> Lingyun Luo, Lingyun Wang, Tianshu Yang, Yuyue Zuo, Yueqi Zhang, Mengwen Wang, Huiyu Du, Chen Zhang, Dongjian Han, Honghui Wang, Thati Madhusudhan, Hesong Zeng, Lei Dai, Hongjie Wang.
> *Aging and Disease* (manuscript AD-2026-0940)

## Repository contents

| Path | Content |
|---|---|
| `code/Supplementary_Code.R` | Single self-contained R script, Sections 0–5 (all transcriptomic analyses) |
| `code/README_Supplementary_Code.md` | Required inputs, software/package versions, configuration, run order |
| `metadata/sample_metadata_bulk_RNAseq.csv` | 6 bulk RNA-seq libraries (3 control, 3 HFpEF): names, groups, genotype/diet, GSA IDs, read counts |
| `metadata/sample_metadata_scRNAseq.csv` | 3 single-cell libraries: names, groups, pooling, cell numbers, GSA IDs |
| `metadata/README_sample_metadata.md` | Naming crosswalk and definitions |
| `supplementary_tables/S4`–`S10` | Processed result tables underlying Figures 1R, 1S, 2G, 3A and Supplementary Figures 2A, 2B |

## What the code does

| Section | Analysis | Output |
|---|---|---|
| 0 | Configuration: all paths from environment variables | Input/output directories |
| 1 | In-house bulk RNA-seq (Nos3-KO+HFD vs control, 3 vs 3): DESeq2, KEGG enrichment | Figure 1R, 1S (Tables S4, S5) |
| 2 | In-house cardiac CD45+ scRNA-seq: QC, Harmony integration, annotation, immune-subset analysis, limma DEG, GO GSEA, module scores | Figure 2B–F, Figure 3A–C (Table S10) |
| 3 | Public GSE295382: monocyte/macrophage subset visualisation | Supplementary Figure 3A–C |
| 4 | Public GSE305470 / GSE284354: bulk reanalysis and Hallmark GSEA | Supplementary Figure 2A, 2B (Tables S6–S8) |
| 5 | Public GSE295382: clustering, marker genes, immune composition | Supplementary Figure 3A–C |

Genes with nominal P < 0.05 and |log2FC| ≥ 0.585 are **exploratory candidate DEGs** used only for
candidate-gene screening and visualisation; statistically significant differential expression is
attributed only to genes with Benjamini–Hochberg adjusted P < 0.05. Both values are reported.

## Data availability

| Data | Where |
|---|---|
| Raw sequencing reads (bulk RNA-seq) | GSA **CRA054727** / BioProject PRJCA080571 — https://ngdc.cncb.ac.cn/gsa/browse/CRA054727 |
| Raw sequencing reads (single-cell RNA-seq) | GSA **CRA054639** / BioProject PRJCA080533 — https://ngdc.cncb.ac.cn/gsa/browse/CRA054639 |
| Processed count matrices, sample metadata and result tables (S4–S10) | Zenodo, DOI **10.5281/zenodo.25236596** (all versions) — https://doi.org/10.5281/zenodo.25236596 |
| Analysis code (this repository) | GitHub: https://github.com/Lingyun-Luo/nos3-hfpef-c5ar1-transcriptomics ; archived at Zenodo, DOI **10.5281/zenodo.25236776** (all versions) |
| Public validation datasets | GEO GSE295382, GSE305470, GSE284354 |

## Running the code

Requirements: R 4.5.3 with Seurat 5.1.0, Harmony 1.0.1, DESeq2, limma, clusterProfiler,
org.Mm.eg.db, ggplot2, dplyr, patchwork, cowplot, openxlsx, readxl (see
`code/README_Supplementary_Code.md` for the full list).

All paths are read from environment variables; no absolute paths are hard-coded.

```bash
export NOS3_DATA_ROOT=/path/to/data     # inputs, layout below
export NOS3_OUT_ROOT=/path/to/results   # outputs (created automatically)
Rscript code/Supplementary_Code.R
```

Expected input layout under `NOS3_DATA_ROOT`:

```
bulk_RNAseq/
  gene_count.csv                    # from Zenodo: bulk_RNAseq_gene_count_6samples.csv
  DEG_6samples_HFpEF_vs_CON/        # output folder of Section 1
total_gene_information.xls          # from Zenodo: bulk_RNAseq_gene_annotation.tsv
inhouse_scRNAseq/
  L_con_EmptyDrops_CR_360836_matrix/{matrix.mtx.gz,features.tsv.gz,barcodes.tsv.gz}
  L_zaomo1_EmptyDrops_CR_360826_matrix/...
  L_zaomo2_EmptyDrops_CR_360473_matrix/...
GSE295382_RAW/                      # GEO GSE295382 raw matrices and annotated objects
GSE305470_HFD+L-NAME_12weeks/DEG_all_results.xlsx
GSE284354_HFD+L-NAME_15weeks/GSE284354_Data_Set_S2_HFD+L-NAME_vs_Chow_Control_DEGenes.xlsx
mh.all.v2026.1.Mm.entrez.gmt        # MSigDB mouse Hallmark gene sets
```

The three single-cell matrix folders are obtained by extracting the three
`scRNAseq_counts_*_10X_matrix.tar.gz` archives from the Zenodo record (stored there as
`.part01`, `.part02`, ... slices; concatenate the parts of an archive with `cat` before
`tar -xzf`, as described in the record README).
Sections 1–5 are independent; run only the section(s) you need (run Section 0 first when
running a single section). Section 2 Part 0 rebuilds the Seurat objects from the three
matrices; the later parts of Section 2 load the annotated objects
(`sc_immune_annotated_new.rds`, `sc_immune_annotated_control_model_bigclass.rds`), which can be
renamed from the `*_rebuild.rds` files written by Part 0.

## Licence

Code: MIT (see `LICENSE`). Data tables and metadata: CC BY 4.0.
