# Sample metadata (in-house bulk RNA-seq and single-cell RNA-seq)

These two tables identify every sequencing library generated in this study, its group,
and where its files can be found. They accompany the count matrices deposited on
Zenodo and the raw reads deposited in the Genome Sequence Archive (GSA).

## Files

| File | Rows | Content |
|---|---|---|
| `sample_metadata_bulk_RNAseq.csv` | 8 | Bulk cardiac RNA-seq libraries (4 control, 4 HFpEF) |
| `sample_metadata_scRNAseq.csv` | 3 | Single-cell RNA-seq libraries of cardiac CD45+ immune cells (1 control, 2 HFpEF) |

## 1. Bulk RNA-seq — `sample_metadata_bulk_RNAseq.csv`

Accession: GSA **CRA054727** (BioProject **PRJCA080571**, https://ngdc.cncb.ac.cn/gsa/browse/CRA054727).

Each library appears under three names, depending on the file in which it is encountered:

| Count matrix column (`gene_count.csv`) | FASTQ prefix (raw reads) | GSA BioSample name |
|---|---|---|
| `NOS3_C1` | `con1_R1.fq.gz` / `con1_R2.fq.gz` | `L_con1` |
| `NOS3_C2` | `con2` | `L_con2` |
| `NOS3_C3` | `con3` | `L_con3` |
| `NOS3_C4` | `con4` | `L_con4` |
| `NOS3_HF1` | `HF1` | `L_zaomo1` |
| `NOS3_HF2` | `HF2` | `L_zaomo2` |
| `NOS3_HF3` | `HF3` | `L_zaomo3` |
| `NOS3_HF4` | `HF4` | `L_zaomo4` |

The correspondence `fastq_prefix -> BioSample name -> count-matrix column` was verified
from the sequencing statistics: for each of the eight libraries the total number of
2 x 150 bp reads reported in the delivery QC table equals twice the number of read pairs
counted in the corresponding FASTQ pair (all eight matched exactly).

**Groups.** `group` = `Control` (C57BL/6N wild-type, normal diet, 7 weeks) or `HFpEF`
(Nos3-KO, high-fat diet D12492, 60% kcal from fat, 7 weeks). All animals were male and
8 weeks old at the start of the diet. Tissue: left ventricular heart tissue.

**Analysis subset.** Differential expression (Figure 1R, 1S; Supplementary Data Tables
S4, S5) used six of the eight libraries, three per group: `NOS3_C1`, `NOS3_C2`,
`NOS3_C4` versus `NOS3_HF1`, `NOS3_HF3`, `NOS3_HF4`
(`used_in_3v3_DEG_analysis = yes`). `NOS3_C3` and `NOS3_HF2`
(`used_in_3v3_DEG_analysis = no`) were sequenced in the same batch and are released
with the record but were not included in the 3-versus-3 comparison. All eight libraries
contribute to the count matrix.

**Count matrix.** `bulk_RNAseq_gene_count_8samples.csv`: raw gene-level read counts,
57,222 genes (rows, `gene_id` = Ensembl mouse gene ID, GRCm38) x 8 samples (columns).
Gene symbols can be added from `bulk_RNAseq_gene_annotation.tsv`.

## 2. Single-cell RNA-seq — `sample_metadata_scRNAseq.csv`

Accession: GSA **CRA054639** (BioProject **PRJCA080533**, https://ngdc.cncb.ac.cn/gsa/browse/CRA054639).

Three libraries of MACS-enriched cardiac CD45+ cells from the same HFpEF model
(Nos3-KO + HFD, 7 weeks) and controls were generated:

| Library | 10X/Matrix folder | Matrix archive (Zenodo) | Group |
|---|---|---|---|
| `L_con` | `L_con_EmptyDrops_CR_360836_matrix` | `scRNAseq_counts/L_con_10X_matrix.tar.gz` | Control |
| `L_zaomo1` | `L_zaomo1_EmptyDrops_CR_360826_matrix` | `scRNAseq_counts/L_zaomo1_10X_matrix.tar.gz` | HFpEF |
| `L_zaomo2` | `L_zaomo2_EmptyDrops_CR_360473_matrix` | `scRNAseq_counts/L_zaomo2_10X_matrix.tar.gz` | HFpEF |

**Sampling design.** CD45+ cells from three control hearts were pooled into one
sequencing library (`L_con`). CD45+ cells from three HFpEF hearts were used to generate
two sequencing libraries (`L_zaomo1`, `L_zaomo2`). Because of this pooling, the
cell-level single-cell comparisons are descriptive (no animal-level replication).

**Cell numbers (per library):**

| Library | Barcodes in count matrix | Cells after QC* | Cells in final annotated immune object** |
|---|---|---|---|
| `L_con` | 13,479 | 12,475 | 8,576 |
| `L_zaomo1` | 14,109 | 12,541 | 7,445 |
| `L_zaomo2` | 13,105 | 11,792 | 7,131 |
| Total | 40,693 | 36,808 | 23,152 |

\* QC as in Methods: 200 < nFeature < 6,000, nCount > 500, mitochondrial reads < 20%
(three libraries: 36,808 cells; the manuscript quotes 36,805 cells for the same step).
\** Cells retained in the annotated cardiac immune-cell object (`sc_immune_annotated_new.rds`,
restricted to the three libraries above) from which Figures 2B-F and 3A-C were produced.
The CCR2+C5aR1+ mono/mac subset analysed in Figure 3 contains 1,159 control and 2,216
HFpEF cells.

**Matrix format.** Each archive contains one library in 10X format:
`matrix.mtx.gz` (genes x cells, integer UMI counts), `features.tsv.gz`
(Ensembl ID, gene symbol, type) and `barcodes.tsv.gz`. Genes: 33,989 features
(GRCm38, Ensembl 92 annotation, as output by CeleScope v1.9.0). Files are the
`EmptyDrops_CR` filtered matrices.

**Group definitions.** `Control` = C57BL/6N wild-type, normal diet, 7 weeks.
`HFpEF` = Nos3-KO, high-fat diet D12492 (60% kcal from fat), 7 weeks.

## 3. Data availability

* Raw reads: GSA CRA054727 (bulk) and CRA054639 (scRNA-seq).
* Processed count matrices, sample metadata and result tables: Zenodo, DOI 10.5281/zenodo.25236597.
* Analysis code: GitHub (https://github.com/Lingyun-Luo/nos3-hfpef-c5ar1-transcriptomics) and Zenodo, DOI 10.5281/zenodo.25236777.
