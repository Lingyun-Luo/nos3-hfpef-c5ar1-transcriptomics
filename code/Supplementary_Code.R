# ---------------------------------------------------------------
# NOTE: This file is plain ASCII (7-bit), CRLF line endings, no BOM,
#       for compatibility with journal submission systems. All R code
#       is unchanged; Chinese comments/labels were translated to English.
# ---------------------------------------------------------------
# =============================================================================
# Supplementary Code - Supplementary_Code.txt
# Supplied as plain-text .txt because the submission system does not accept .R/.md uploads;
# rename to .R to run locally (the contents are unchanged).
# Manuscript: "Monocyte/macrophage C5a-C5aR1 signaling promotes cardiomyocyte
#             senescence in experimental HFpEF via cGAS-STING activation"
#             (Aging and Disease, AD-2026-0940.R4)
#
# Single self-contained R script containing all transcriptomic analysis code.
# All input/output paths are configurable through environment variables (or by
# editing SECTION 0); NO machine-specific absolute paths are used.
#
# SECTION 0 defines all paths. SECTIONS 1-5 are the five analyses and were
# originally standalone scripts; they are independent of one another. Run only
# the section(s) of interest (e.g. select the lines in RStudio and run), or run
# the whole file with:  Rscript Supplementary_Code.txt
# See README_Supplementary_Code.txt for inputs, versions and run order.
# =============================================================================

# -----------------------------------------------------------------------------
# SECTION 0 - Shared configuration (environment-variable driven paths)
# -----------------------------------------------------------------------------

cfg <- function(name, default) {
  v <- Sys.getenv(name, unset = "")
  if (is.na(v) || !nzchar(v)) default else v
}

DATA_ROOT <- cfg("NOS3_DATA_ROOT", file.path(getwd(), "data"))
OUT_ROOT  <- cfg("NOS3_OUT_ROOT",  file.path(getwd(), "results"))

# ---- In-house bulk RNA-seq (Script 01) -------------------------------------
BULK_DIR        <- cfg("NOS3_BULK_DIR", file.path(DATA_ROOT, "bulk_RNAseq",
                                                  "DEG_6samples_HFpEF_vs_CON"))
GENE_COUNT_FILE <- cfg("NOS3_GENE_COUNT_FILE",
                       file.path(dirname(BULK_DIR), "gene_count.csv"))
GENE_ANN_FILE   <- cfg("NOS3_GENE_ANN_FILE",
                       file.path(dirname(dirname(BULK_DIR)), "total_gene_information.xls"))

# ---- In-house cardiac scRNA-seq (Script 02) --------------------------------
INHOUSE_SC_DIR  <- cfg("NOS3_INHOUSE_SC_DIR",
                       file.path(DATA_ROOT, "inhouse_scRNAseq"))

# ---- Public datasets (Scripts 03-05) ---------------------------------------
GSE295382_DIR  <- cfg("NOS3_GSE295382_DIR", file.path(DATA_ROOT, "GSE295382_RAW"))
GSE305470_FILE <- cfg("NOS3_GSE305470_FILE",
                      file.path(DATA_ROOT, "GSE305470_HFD+L-NAME_12weeks",
                                "DEG_all_results.xlsx"))
GSE284354_FILE <- cfg("NOS3_GSE284354_FILE",
                      file.path(DATA_ROOT, "GSE284354_HFD+L-NAME_15weeks",
                                "GSE284354_Data_Set_S2_HFD+L-NAME_vs_Chow_Control_DEGenes.xlsx"))
GMT_FILE       <- cfg("NOS3_GMT_FILE",
                      file.path(DATA_ROOT, "mh.all.v2026.1.Mm.entrez.gmt"))

# ---- Output directories ----------------------------------------------------
OUT_BULK      <- file.path(OUT_ROOT, "01_bulk_RNAseq")
OUT_SC        <- file.path(OUT_ROOT, "02_inhouse_scRNAseq")
OUT_PUBLIC    <- file.path(OUT_ROOT, "04_public_bulk")
OUT_GSE295382 <- file.path(OUT_ROOT, "05_public_scRNAseq")
FIG_PUBLIC_SC <- file.path(OUT_GSE295382, "figures")

for (d in c(OUT_ROOT, OUT_BULK, OUT_SC, OUT_PUBLIC, OUT_GSE295382, FIG_PUBLIC_SC)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# -----------------------------------------------------------------------------
# SECTION 1 - In-house bulk RNA-seq (3 vs 3): DESeq2 differential expression, volcano plot and KEGG enrichment (Figure 1R, S).
# -----------------------------------------------------------------------------

# In-house bulk RNA-seq
# -*- coding: utf-8 -*-
# =============================================================================
# Complete R code for 3v3 (6-sample) transcriptome analysis
#     DESeq2 differential expression + volcano plot / clusterProfiler KEGG enrichment + bubble plot
## ---------------------------------------------------------------- 0. Configuration ----
BASE    <- BULK_DIR                  # configurable: NOS3_BULK_DIR
EXPR    <- dirname(BASE)                      # 5-geneExpression/
REPORT  <- dirname(EXPR)                      # report/

F_COUNT <- GENE_COUNT_FILE           # configurable: NOS3_GENE_COUNT_FILE
F_ANN   <- GENE_ANN_FILE             # configurable: NOS3_GENE_ANN_FILE

OUT     <- OUT_BULK                  # configurable: NOS3_OUT_ROOT
TMP     <- file.path(OUT, "_intermediate")
dir.create(TMP, recursive = TRUE, showWarnings = FALSE)

F_ALL_CSV <- file.path(TMP, "DEG_all_genes.csv")
F_DEG_CSV <- file.path(TMP, "DEG_pvalue05_LFC0585.csv")
F_KEGG_CSV<- file.path(TMP, "KEGG_all_pathways.csv")

SAMPLES <- c("NOS3_C1", "NOS3_C2", "NOS3_C4",
             "NOS3_HF1", "NOS3_HF3", "NOS3_HF4")
CON <- SAMPLES[1:3]
HF  <- SAMPLES[4:6]

ALPHA <- 0.05
LFC1  <- 1.0          # 2-fold; primary threshold for the STEP 1 result table
LFC15 <- 0.585        # 1.5-fold; uniform threshold used in STEPs 2/3/4
MIN_ROWSUM <- 10

PATHWAYS <- c("mmu04610", "mmu04060", "mmu04062", "mmu04620", "mmu04621",
              "mmu04668", "mmu04623", "mmu04931", "mmu04066", "mmu04068")

COL_UP   <- "#F09878"
COL_DN   <- "#48B8D0"
COL_NS   <- "#BDBDBD"
COL_GRID <- "#E5E5E5"

RUN_STEP1 <- TRUE     # Set to FALSE if DESeq2 is not installed (see Section 5 in the file header)

check_pkgs <- function(pkgs) {
  miss <- pkgs[!vapply(pkgs, function(p) requireNamespace(p, quietly = TRUE), logical(1))]
  if (length(miss)) {
    stop("Missing R packages: ", paste(miss, collapse = ", "),
         "\nBioconductor : BiocManager::install(c('DESeq2','clusterProfiler','org.Mm.eg.db'))",
         "\nCRAN         : install.packages(c('ggplot2','openxlsx','stringr'))",
         call. = FALSE)
  }
}

## ------------------------------------------------- STEP 1  DESeq2 differential expression ----
step1_deg <- function() {
  cat("[1/4] DESeq2 differential expression analysis (3v3)...\n")
  check_pkgs("DESeq2")
  suppressPackageStartupMessages(library(DESeq2))

  cnt <- read.csv(F_COUNT, row.names = 1, check.names = FALSE)
  stopifnot(all(SAMPLES %in% names(cnt)))
  cnt <- cnt[, SAMPLES, drop = FALSE]
  cnt <- cnt[rowSums(cnt, na.rm = TRUE) >= MIN_ROWSUM, , drop = FALSE]
  cnt <- as.matrix(cnt)
  storage.mode(cnt) <- "integer"

  coldata <- data.frame(
    condition = factor(rep(c("CON", "HFpEF"), each = 3),
                       levels = c("CON", "HFpEF")),
    row.names = SAMPLES)
  dds <- DESeqDataSetFromMatrix(countData = cnt, colData = coldata,
                                design = ~ condition)
  dds <- DESeq(dds)
  res <- results(dds, contrast = c("condition", "HFpEF", "CON"), alpha = ALPHA)
  nc  <- counts(dds, normalized = TRUE)

  d <- data.frame(
    gene_id             = rownames(res),
    baseMean            = res$baseMean,
    CON_mean_normCount  = rowMeans(nc[, CON, drop = FALSE]),
    HFpEF_mean_normCount= rowMeans(nc[, HF,  drop = FALSE]),
    log2FoldChange      = res$log2FoldChange,
    lfcSE               = res$lfcSE,
    stat                = res$stat,
    pvalue              = res$pvalue,
    padj                = res$padj,
    stringsAsFactors    = FALSE)

  # Add gene_name annotation (first row per gene_id)
  ann <- read.delim(F_ANN, sep = "\t", check.names = FALSE,
                    stringsAsFactors = FALSE, quote = "", comment.char = "",
                    fileEncoding = "UTF-8")
  ann <- ann[!duplicated(ann$gene_id), , drop = FALSE]
  d$gene_name <- ann$gene_name[match(d$gene_id, ann$gene_id)]
  d$gene_name[is.na(d$gene_name)] <- "--"

  # Primary threshold for the result table: padj < 0.05 and |log2FC| >= 1 (NA-safe)
  d$regulated <- "NS"
  ok <- !is.na(d$padj) & !is.na(d$log2FoldChange)
  d$regulated[ok & d$padj < ALPHA & d$log2FoldChange >= LFC1]  <- "Up"
  d$regulated[ok & d$padj < ALPHA & d$log2FoldChange <= -LFC1] <- "Down"

  write.csv(d, F_ALL_CSV, row.names = FALSE, na = "", fileEncoding = "UTF-8")

  info <- data.frame(
    Item = c("Group", "Sample", "Direction", "Method", "Primary threshold", "Description"),
    Value = c("HFpEF vs CON (3v3)",
             paste0("CON: ", paste(CON, collapse = ", "),
                    " | HFpEF: ", paste(HF, collapse = ", "),
                    " | exclude NOS3_C3, NOS3_HF2"),
             "log2FC = log2(HFpEF / CON)",
             "DESeq2 negative binomial GLM + Wald test; median-of-ratios normalization, Cook's filtering, independent filtering + BH",
             "padj < 0.05 and |log2FC| >= 1",
             "Genes with NA pvalue/padj are excluded from significance calling; STEPs 2/4 use the uncorrected pvalue criterion"),
    stringsAsFactors = FALSE)
  names(info) <- c("Item", "Description")

  openxlsx::write.xlsx(
    list("00_README" = info,
         "01_All_Genes" = d,
         "02_DEGs_2fold" = d[d$regulated %in% c("Up", "Down"), , drop = FALSE]),
    file = file.path(OUT, "DEG_6samples_HFpEF_vs_CON.xlsx"), overwrite = TRUE)

  cat("       ", nrow(d), " genes; padj < 0.05 =", sum(ok & d$padj < ALPHA),
      "; |LFC| >= 1 =", sum(d$regulated != "NS"), "\n")
  invisible(d)
}

## --------------------------------------------- STEP 2  Filter by nominal p value ----
step2_filter <- function() {
  cat("[2/4] Filtering by pvalue <= 0.05 & |log2FC| >= 0.585 ...\n")
  d <- read.csv(F_ALL_CSV, check.names = FALSE, stringsAsFactors = FALSE)

  keep <- !is.na(d$pvalue) & !is.na(d$log2FoldChange) &
          d$pvalue <= 0.05 & abs(d$log2FoldChange) >= LFC15
  s <- d[keep, , drop = FALSE]
  s$regulated <- ifelse(s$log2FoldChange > 0, "Up", "Down")
  s <- s[order(s$pvalue), , drop = FALSE]

  cols <- c("gene_id", "gene_name", "baseMean",
            "CON_mean_normCount", "HFpEF_mean_normCount",
            "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "regulated")
  s <- s[, cols, drop = FALSE]
  write.csv(s, F_DEG_CSV, row.names = FALSE, na = "", fileEncoding = "UTF-8")

  info <- data.frame(
    Item = c("Filter threshold", "Direction", "Result", "Note"),
    Value = c("Uncorrected pvalue (Wald test) <= 0.05 and |log2FoldChange| >= 0.585",
             "log2FC = log2(HFpEF / CON); positive = up-regulated",
             sprintf("%d DEGs (Up %d / Down %d)",
                     nrow(s), sum(s$regulated == "Up"), sum(s$regulated == "Down")),
             "The uncorrected p-value criterion is permissive and suitable as enrichment input; significance claims in the text should still use padj < 0.05"),
    stringsAsFactors = FALSE)
  names(info) <- c("Item", "Description")
  openxlsx::write.xlsx(
    list("00_README" = info, "01_DEG_pvalue05_LFC0585" = s),
    file = file.path(OUT, "DEG_pvalue05_LFC0585.xlsx"), overwrite = TRUE)

  cat("       ", nrow(s), " DEGs (Up", sum(s$regulated == "Up"),
      "/ Down", sum(s$regulated == "Down"), ")\n")
  invisible(s)
}

## ------------------------------------------- STEP 3  clusterProfiler KEGG ----
step3_kegg <- function() {
  cat("[3/4] KEGG enrichment (clusterProfiler::enrichKEGG)...\n")
  check_pkgs(c("clusterProfiler", "org.Mm.eg.db", "openxlsx"))
  suppressPackageStartupMessages({
    library(clusterProfiler)
    library(org.Mm.eg.db)
  })

  deg <- read.csv(F_DEG_CSV, check.names = FALSE, stringsAsFactors = FALSE)

  # Single enrichment run: SYMBOL -> ENTREZID -> enrichKEGG, formatted to unified output columns
  run_enrich <- function(symbols, label) {
    symbols <- unique(as.character(symbols))
    symbols <- symbols[!is.na(symbols) & symbols != "" & symbols != "--"]
    if (length(symbols) < 10) {
      warning(label, ": too few mappable genes, skipping")
      return(NULL)
    }
    m <- suppressMessages(suppressWarnings(
      bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID",
           OrgDb = org.Mm.eg.db)))
    ent <- unique(m$ENTREZID)
    if (length(ent) < 10) {
      warning(label, ": too few Entrez IDs mapped, skipping")
      return(NULL)
    }
    ek <- tryCatch(
      enrichKEGG(gene = ent, organism = "mmu", keyType = "kegg",
                 pvalueCutoff = 1, qvalueCutoff = 1,
                 minGSSize = 1, maxGSSize = Inf),
      error = function(e) {
        warning(label, ": enrichKEGG failed -> ", conditionMessage(e))
        return(NULL)
      })
    if (is.null(ek)) return(NULL)
    df <- as.data.frame(ek)
    if (nrow(df) == 0) return(NULL)

    if (!"category" %in% names(df))    df$category    <- NA_character_
    if (!"subcategory" %in% names(df)) df$subcategory <- NA_character_
    if (!"qvalue" %in% names(df))      df$qvalue      <- df$p.adjust

    x <- df$Count
    N <- as.numeric(sub(".*/", "", df$GeneRatio))   # Total number of input genes annotated to KEGG
    K <- as.numeric(sub("/.*", "", df$BgRatio))     # Number of genes in this pathway
    M <- as.numeric(sub(".*/", "", df$BgRatio))     # Total number of background genes
    expected <- N * K / M
    var <- N * (K / M) * (1 - K / M) * (M - N) / (M - 1)
    df$RichFactor     <- x / K
    df$FoldEnrichment <- (x / N) / (K / M)
    df$zScore         <- (x - expected) / sqrt(ifelse(var > 0, var, NA_real_))

    # Map geneID (Entrez, "/" separated) back to gene_symbol
    e2s <- setNames(m$SYMBOL, m$ENTREZID)
    e2s <- e2s[!duplicated(names(e2s))]
    df$gene_symbol <- vapply(strsplit(as.character(df$geneID), "/"),
                             function(v) paste(na.omit(unname(e2s[v])), collapse = "/"),
                             character(1))

    cols <- c("category", "subcategory", "ID", "Description",
              "GeneRatio", "BgRatio", "RichFactor", "FoldEnrichment", "zScore",
              "pvalue", "p.adjust", "qvalue", "Count", "geneID", "gene_symbol")
    df <- df[, cols, drop = FALSE]
    df <- df[order(df$pvalue), , drop = FALSE]
    cat("       [", label, "] input Entrez N =", length(ent),
        " tested pathways =", nrow(df), " padj < 0.05 =", sum(df$p.adjust < 0.05), "\n", sep = "")
    df
  }

  e3 <- run_enrich(deg$gene_name, "all DEG")
  if (is.null(e3)) stop("No result from primary enrichment; check network / org.Mm.eg.db / gene-name column")
  write.csv(e3, F_KEGG_CSV, row.names = FALSE, na = "", fileEncoding = "UTF-8")

  sig <- e3[!is.na(e3$p.adjust) & e3$p.adjust < 0.05, , drop = FALSE]
  up  <- run_enrich(deg$gene_name[deg$regulated == "Up"],   "Up")
  dn  <- run_enrich(deg$gene_name[deg$regulated == "Down"], "Down")

  sheets <- list()
  info3 <- data.frame(
    Item = c("Method", "Gene sets", "Background", "Test", "Correction", "Notes"),
    Value = c("clusterProfiler::enrichKEGG (organism='mmu')",
              "SYMBOL -> ENTREZID (org.Mm.eg.db::bitr)",
              "All KEGG pathway genes for this species (universe = NULL, default)",
              "One-sided hypergeometric test",
              "BH (p.adjust); qvalue is the Storey estimate from clusterProfiler",
              "RichFactor = hits / pathway size; FoldEnrichment = (hits / input) / (pathway / background); STEP 3 requires internet access"),
    stringsAsFactors = FALSE)
  names(info3) <- c("Item", "Description")
  sheets[["00_README"]]        <- info3
  sheets[["01_KEGG_All_Pathways"]] <- e3
  sheets[["02_Significant_Pathways"]]     <- sig
  if (!is.null(up)) sheets[["03_Up_Enrichment"]] <- up
  if (!is.null(dn)) sheets[["04_Down_Enrichment"]] <- dn

  openxlsx::write.xlsx(sheets,
    file = file.path(OUT, "KEGG_enrichment_pvalue05_LFC0585.xlsx"), overwrite = TRUE)
  invisible(e3)
}

## --------------------------------- STEP 4  Volcano / bubble plots / 10-pathway table ----
step4_plots <- function() {
  cat("[4/4] Plots (volcano + KEGG bubble) and top-10 pathway table ...\n")
  check_pkgs(c("ggplot2", "openxlsx", "stringr"))
  suppressPackageStartupMessages(library(ggplot2))

  d <- read.csv(F_ALL_CSV, check.names = FALSE, stringsAsFactors = FALSE)
  e <- read.csv(F_KEGG_CSV, check.names = FALSE, stringsAsFactors = FALSE)

  ## ---- 4.1 Volcano plot (nominal pvalue threshold) ----
  n_na <- sum(is.na(d$pvalue))
  v <- d[!is.na(d$pvalue) & !is.na(d$log2FoldChange), , drop = FALSE]
  v$y <- -log10(pmax(v$pvalue, 1e-300))
  v$grp <- "Unsignificant"
  v$grp[v$pvalue < ALPHA & v$log2FoldChange >=  LFC15] <- "up"
  v$grp[v$pvalue < ALPHA & v$log2FoldChange <= -LFC15] <- "down"
  v$grp <- factor(v$grp, levels = c("down", "Unsignificant", "up"))
  v <- v[order(v$grp), , drop = FALSE]       # Plot significant points on top

  n_clip <- sum(v$log2FoldChange < -7.2 | v$log2FoldChange > 11.6)
  cap <- sprintf("x-axis window clipped (%d genes outside); pvalue-NA genes excluded (%d)",
                 n_clip, n_na)

  pv <- ggplot(v, aes(x = log2FoldChange, y = y, color = grp, alpha = grp)) +
    geom_point(size = 1.5) +
    scale_color_manual(values = c(down = COL_DN, Unsignificant = COL_NS, up = COL_UP),
                       limits = c("down", "Unsignificant", "up"), name = NULL) +
    scale_alpha_manual(values = c(down = 0.9, Unsignificant = 0.85, up = 0.9),
                       guide = "none") +
    geom_hline(yintercept = -log10(ALPHA), linetype = "dashed",
               linewidth = 0.5, color = "black") +
    geom_vline(xintercept = c(-LFC15, LFC15), linetype = "dashed",
               linewidth = 0.5, color = "black") +
    coord_cartesian(xlim = c(-7.2, 11.6), ylim = c(-0.5, 38)) +
    scale_x_continuous(breaks = seq(-5, 10, 5)) +
    scale_y_continuous(breaks = seq(0, 30, 10)) +
    labs(x = "log2 Fold Change", y = "-Log10(pvalue)", caption = cap) +
    theme_bw() +
    theme(
      panel.grid      = element_line(color = COL_GRID, linewidth = 0.4),
      panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.5),
      text            = element_text(family = "Arial", size = 11, color = "0.15"),
      axis.title      = element_text(size = 13),
      legend.position = "right",
      legend.background = element_blank(),
      legend.key      = element_blank(),
      plot.caption    = element_text(size = 7, color = "grey40", hjust = 0.5))

  ggsave(filename = file.path(OUT, "volcano_plot_3v3.pdf"), plot = pv,
         width = 7.8, height = 5.5, device = "pdf", bg = "white")
  ggsave(filename = file.path(OUT, "volcano_plot_3v3.png"), plot = pv,
         width = 7.8, height = 5.5, dpi = 200, bg = "white")
  cat("       Volcano: ", nrow(v), " points; up", sum(v$grp == "up"),
      "/ down", sum(v$grp == "down"), "/ NS", sum(v$grp == "Unsignificant"),
      "; clipped", n_clip, " points\n")

  ## ---- 4.2 KEGG bubble plot (10 pathways) ----
  s <- e[e$ID %in% PATHWAYS, , drop = FALSE]
  if (nrow(s) != length(PATHWAYS))
    warning("Found only ", nrow(s), "/", length(PATHWAYS), " target pathways")
  s <- s[order(s$p.adjust), , drop = FALSE]
  s$neglog <- -log10(s$p.adjust)

  desc <- gsub("-", "\u2013", s$Description, fixed = TRUE)
  lab  <- stringr::str_wrap(desc, width = 35)
  s$label <- factor(lab, levels = rev(lab))     # Most significant pathway at the top
  pmin <- min(s$p.adjust, na.rm = TRUE)
  cap2 <- sprintf("Total pathways tested: %d\nMost significant P = %.1e", nrow(s), pmin)

  pb <- ggplot(s, aes(x = RichFactor, y = label)) +
    geom_point(aes(size = Count, fill = neglog), shape = 21,
               color = "#3A3A3A", stroke = 0.3) +
    scale_fill_gradientn(colors = c("#00F800", "#F8F800", "#F80000"),
                         limits = c(0, 15), breaks = c(5, 10, 15),
                         name = "-log10(P.adjust)") +
    scale_size_area(max_size = 16, name = "Count") +
    scale_x_continuous(breaks = seq(0.1, 0.3, 0.1)) +
    coord_cartesian(xlim = c(0.088, 0.345)) +
    labs(x = "Rich Factor", y = NULL,
         title = "KEGG Pathway Enrichment", caption = cap2) +
    theme_bw() +
    theme(
      panel.grid      = element_line(color = COL_GRID, linewidth = 0.4),
      panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.5),
      text            = element_text(family = "Arial", size = 11, color = "0.15"),
      axis.title.x    = element_text(size = 13, face = "bold"),
      axis.text.y     = element_text(size = 11),
      plot.title      = element_text(size = 16, face = "bold", hjust = 0.5),
      legend.position = "right",
      legend.background = element_blank(),
      plot.caption    = element_text(size = 8, color = "grey30", hjust = 0))

  ggsave(filename = file.path(OUT, "kegg_bubble_plot_3v3.pdf"), plot = pb,
         width = 10, height = 8, device = "pdf", bg = "white")
  ggsave(filename = file.path(OUT, "kegg_bubble_plot_3v3.png"), plot = pb,
         width = 10, height = 8, dpi = 200, bg = "white")

  ## ---- 4.3 10-pathway table (14 columns) ----
  cols14 <- c("category", "subcategory", "ID", "Description",
              "GeneRatio", "BgRatio", "RichFactor", "FoldEnrichment", "zScore",
              "pvalue", "p.adjust", "qvalue", "geneID", "Count")
  out <- s[order(s$p.adjust), cols14, drop = FALSE]
  openxlsx::write.xlsx(out,
    file = file.path(OUT, "KEGG_10pathways_3v3.xlsx"), overwrite = TRUE)
  cat("       Bubble plot / top-10 pathway table: ", nrow(s), " pathways; Top1 =",
      s$ID[1], "\n")
}

## ------------------------------------------------------------------ main ----
main <- function() {
  if (RUN_STEP1) step1_deg()
  step2_filter()
  step3_kegg()
  step4_plots()
  cat("\nDone. All outputs in: ", OUT, "\n", sep = "")
}

if (sys.nframe() == 0) main()      # Run directly with Rscript; skip auto-execution when sourced

# -----------------------------------------------------------------------------
# SECTION 2 - In-house cardiac CD45+ scRNA-seq: QC, Harmony integration, annotation, immune-subset analysis and GSEA/module scores (Figure 2B-F, Figure 3A-C).
# -----------------------------------------------------------------------------

# In-house single-cell data analysis
# ==============================================================================
# In-house cardiac scRNA-seq (CD45+ immune cells) analysis -- corresponds to Figure 2 (B-F) and Figure 3 (A-C)
# ==============================================================================


suppressMessages({
  library(Seurat); library(harmony); library(dplyr); library(tidyr)
  library(ggplot2); library(patchwork); library(cowplot)
  library(clusterProfiler); library(org.Mm.eg.db); library(limma)
})
set.seed(123)
# Non-ASCII paths may break setwd() under a C locale; use absolute paths via file.path(wd, ...) throughout
wd <- INHOUSE_SC_DIR                # configurable: NOS3_INHOUSE_SC_DIR
fig_out <- OUT_SC                    # configurable: NOS3_OUT_ROOT
if (!dir.exists(fig_out)) dir.create(fig_out, recursive = TRUE)

# ==============================================================================
# PART 0  Upstream workflow: 10X -> QC -> Harmony integration -> clustering -> cell-type annotation
# ==============================================================================

## ---- 0.1 Sample information and reading (10X matrix folders) ----
sample_info <- data.frame(
  folder_name = c("L_con_EmptyDrops_CR_360836_matrix",
                  "L_zaomo1_EmptyDrops_CR_360826_matrix",
                  "L_zaomo2_EmptyDrops_CR_360473_matrix"),
  sample_name = c("con", "zaomo1", "zaomo2"),
  stringsAsFactors = FALSE
)

sc_list <- lapply(seq_len(nrow(sample_info)), function(i) {
  obj <- CreateSeuratObject(
    counts    = Read10X(data.dir = file.path(wd, sample_info$folder_name[i])),
    project   = "nos3_sc",
    min.cells = 3, min.features = 200,
    meta.data = data.frame(
      orig.ident = sample_info$sample_name[i],
      group = dplyr::case_when(
        sample_info$sample_name[i] == "con"                 ~ "control",
        grepl("zaomo", sample_info$sample_name[i])          ~ "model"
      ))
  )
  obj$percent.mt   <- PercentageFeatureSet(obj, pattern = "^mt-")
  obj$percent.ribo <- PercentageFeatureSet(obj, pattern = "^RP[SL]")
  obj
})
names(sc_list) <- sample_info$sample_name

## ---- 0.2 QC filtering ----
sc_filtered <- lapply(sc_list, function(obj) {
  subset(obj, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 &
           nCount_RNA > 500 & percent.mt < 20)
})

## ---- 0.3 Merge + normalization + Harmony batch correction + dimensionality reduction and clustering ----
sc_merged <- merge(sc_filtered[[1]], y = sc_filtered[-1],
                   add.cell.ids = names(sc_filtered))
sc_merged <- NormalizeData(sc_merged) %>%
  FindVariableFeatures(nfeatures = 2000) %>%
  ScaleData() %>%
  RunPCA(npcs = 50)
sc_integrated <- RunHarmony(sc_merged, group.by.vars = "orig.ident",
                            dims.use = 1:30, verbose = FALSE)
use_dims <- 1:20
sc_integrated <- RunUMAP(sc_integrated, dims = use_dims,
                         reduction = "harmony", verbose = FALSE) %>%
  FindNeighbors(dims = use_dims, reduction = "harmony", verbose = FALSE) %>%
  FindClusters(resolution = c(0.4, 0.6, 0.8, 1.0), verbose = FALSE)
saveRDS(sc_integrated, "sc_integrated_final_rebuild.rds")

## ---- 0.4 Recover sample and group from cell-name prefixes (added by add.cell.ids during merge) ----
cell_names    <- colnames(sc_integrated)
sample_prefix <- sapply(strsplit(cell_names, "_"), `[`, 1)
sc_integrated$sample_id <- sample_prefix
sc_integrated$group <- dplyr::case_when(
  sample_prefix == "con"                        ~ "control",
  sample_prefix %in% c("zaomo1", "zaomo2")      ~ "model",
  TRUE                                          ~ NA_character_
)
sc_integrated$group <- factor(sc_integrated$group,
                              levels = c("control", "model"))

## ---- 0.5 Cluster -> cell-type annotation (40 clusters, based on canonical markers) ----
cluster_to_celltype <- c(
  "0"  = "Endothelial cells",   "4"  = "Endothelial cells",
  "5"  = "Endothelial cells",   "22" = "Endothelial cells",
  "28" = "Endothelial cells",
  "3"  = "Ccr2+ monocytes",     "7"  = "Ccr2+ monocytes",
  "31" = "Ccr2+ monocytes",     "10" = "Ccr2+ monocytes",
  "23" = "Ccr2+ monocytes",
  "1"  = "C5ar1+ Trem2+ monocytes", "34" = "C5ar1+ Trem2+ monocytes",
  "38" = "M2 macrophages",      "2"  = "M2 macrophages",
  "13" = "T cells",             "21" = "T cells",  "20" = "T cells",
  "6"  = "Neutrophils",         "18" = "Neutrophils", "36" = "Neutrophils",
  "8"  = "Fibroblasts",         "15" = "Fibroblasts",
  "9"  = "Proliferating immune cells", "32" = "Proliferating immune cells",
  "33" = "Proliferating immune cells",
  "11" = "Platelets",
  "12" = "B cells", "14" = "B cells", "16" = "B cells",
  "26" = "B cells", "35" = "B cells",
  "17" = "Smooth muscle cells", "19" = "Smooth muscle cells",
  "37" = "Smooth muscle cells",
  "24" = "Neural/glial cells",  "25" = "NK cells",
  "27" = "Mast cells",          "39" = "Erythrocytes",
  "29" = "Cardiomyocytes",      "30" = "Dendritic cells"
)
sc_integrated$celltype <- unname(cluster_to_celltype[as.character(sc_integrated$seurat_clusters)])
sc_integrated$celltype[is.na(sc_integrated$celltype)] <- "Unknown"
sc_integrated$celltype <- factor(sc_integrated$celltype)
saveRDS(sc_integrated, "sc_integrated_annotated_rebuild.rds")

## ---- 0.6 Re-cluster immune-cell subset -> sc_immune_annotated_new.rds ----
non_immune <- c("Endothelial cells", "Fibroblasts", "Smooth muscle cells",
                "Cardiomyocytes", "Neural/glial cells", "Erythrocytes", "Platelets")
immune_celltypes <- setdiff(levels(sc_integrated$celltype), non_immune)
sc_immune <- subset(sc_integrated, subset = celltype %in% immune_celltypes)

DefaultAssay(sc_immune) <- "RNA"
sc_immune <- NormalizeData(sc_immune) %>%
  FindVariableFeatures(nfeatures = 2000) %>%
  ScaleData() %>%
  RunPCA(npcs = 50)
sc_immune <- RunHarmony(sc_immune, group.by.vars = "sample_id",
                        dims.use = 1:30, verbose = FALSE)
sc_immune <- RunUMAP(sc_immune, dims = use_dims, reduction = "harmony", verbose = FALSE) %>%
  FindNeighbors(dims = use_dims, reduction = "harmony", verbose = FALSE) %>%
  FindClusters(resolution = 0.5, verbose = FALSE)

# Subset splitting and renaming (yielding the final 11 immune-cell subtypes):
#   T cells split into CD4+ / CD8+ T cells based on Cd4 / Cd8a expression;
#   C5ar1+ Trem2+ monocytes renamed uniformly as Trem2+ monocytes
# Note: convert to character first to avoid NAs when assigning new levels to a factor
sc_immune$celltype <- as.character(sc_immune$celltype)
g48 <- intersect(c("Cd4", "Cd8a"), rownames(sc_immune))
e48 <- as.data.frame(t(as.matrix(
  GetAssayData(sc_immune, assay = "RNA", layer = "data")[g48, , drop = FALSE])))
cd4 <- if ("Cd4"  %in% colnames(e48)) e48$Cd4  else rep(0, nrow(e48))
cd8 <- if ("Cd8a" %in% colnames(e48)) e48$Cd8a else rep(0, nrow(e48))
t_idx <- which(sc_immune$celltype == "T cells")
sc_immune$celltype[t_idx[cd4[t_idx] >= cd8[t_idx]]] <- "CD4+ T cells"
sc_immune$celltype[t_idx[cd4[t_idx] <  cd8[t_idx]]] <- "CD8+ T cells"
sc_immune$celltype[sc_immune$celltype == "C5ar1+ Trem2+ monocytes"] <- "Trem2+ monocytes"
sc_immune$celltype <- factor(sc_immune$celltype)
saveRDS(sc_immune, "sc_immune_annotated_new_rebuild.rds")   # 36,805 cells / 11 subtypes

## ---- 0.7 Immune-cell bigclass object (three libraries, control + model; 8 major classes; source for Figure 2 B/C/D/F) ----
sc_cm <- subset(sc_immune, subset = group %in% c("control", "model"))
sc_cm$original_cluster <- sc_cm$seurat_clusters      # Keep the original 40-cluster IDs for traceability
# Merge three monocyte/macrophage clusters into Monocyte/Macrophage; merge CD4+/CD8+ into T cells
map_big <- c("Ccr2+ monocytes"    = "Monocyte/Macrophage",
             "Trem2+ monocytes"   = "Monocyte/Macrophage",
             "M2 macrophages"     = "Monocyte/Macrophage",
             "CD4+ T cells"       = "T cells",
             "CD8+ T cells"       = "T cells")
old_ct <- as.character(sc_cm$celltype)
sc_cm$celltype <- ifelse(old_ct %in% names(map_big), unname(map_big[old_ct]), old_ct)
sc_cm$celltype <- factor(sc_cm$celltype)
# Re-run dimensionality reduction and clustering (clearer structure within immune cells)
DefaultAssay(sc_cm) <- "RNA"
sc_cm <- NormalizeData(sc_cm) %>%
  FindVariableFeatures(nfeatures = 2000) %>%
  ScaleData() %>%
  RunPCA(npcs = 50)
sc_cm <- RunHarmony(sc_cm, group.by.vars = "sample_id", dims.use = 1:30, verbose = FALSE)
sc_cm <- RunUMAP(sc_cm, dims = use_dims, reduction = "harmony", verbose = FALSE) %>%
  FindNeighbors(dims = use_dims, reduction = "harmony", verbose = FALSE) %>%
  FindClusters(resolution = 0.5, verbose = FALSE)
saveRDS(sc_cm, "sc_immune_annotated_control_model_bigclass_rebuild.rds")   # 36,805 cells / 8 major classes

# ==============================================================================
# PART 1  Figure 2 (B-F)
# ==============================================================================
sc_immune <- readRDS(file.path(wd, "sc_immune_annotated_new.rds"))
big       <- readRDS(file.path(wd, "sc_immune_annotated_control_model_bigclass.rds"))
Idents(big) <- "celltype"

# ---- Color palette (matching the final figures) ----
lv8 <- c("B cells", "Dendritic cells", "Mast cells", "Monocyte/Macrophage",
         "Neutrophils", "NK cells", "Proliferating immune cells", "T cells")
pal8 <- c("B cells" = "#78c0b4", "Dendritic cells" = "#f0e4a8",
          "Mast cells" = "#cc6018", "Monocyte/Macrophage" = "#3c9054",
          "Neutrophils" = "#e5a55e", "NK cells" = "#d8a8c0",
          "Proliferating immune cells" = "#e49030", "T cells" = "#004884")
lv11 <- c("CCR2+ mono/mac", "TREM2+ macrophages", "M2 macrophages",
          "B cells", "CD4+ T cells", "CD8+ T cells", "Dendritic cells",
          "Mast cells", "Neutrophils", "NK cells", "Proliferating immune cells")
pal11 <- c("CCR2+ mono/mac" = "#3c9054", "TREM2+ macrophages" = "#9cc084",
           "M2 macrophages" = "#901818", "B cells" = "#78c0b4",
           "CD4+ T cells" = "#789ccc", "CD8+ T cells" = "#004884",
           "Dendritic cells" = "#f0e4a8", "Mast cells" = "#cc6018",
           "Neutrophils" = "#e5a55e", "NK cells" = "#d8a8c0",
           "Proliferating immune cells" = "#e49030")

## ---- Fig 2B  Global immune-cell UMAP (8 major classes) ----
p2B <- DimPlot(big, reduction = "umap", group.by = "celltype", cols = pal8,
               label = TRUE, label.size = 4.5, repel = TRUE, pt.size = 0.1) +
  ggtitle("") +
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5))
ggsave(file.path(fig_out, "total_umap_immune_new.pdf"), p2B, width = 9, height = 7)

## ---- Fig 2C  Bar plot of immune-cell composition (8 major classes, all cells pooled) ----
# Note: in the original figure the Monocyte/Macrophage axis label is red italic (typesetting emphasis, applied in Illustrator)
df2C <- big@meta.data %>%
  count(celltype) %>%
  mutate(pct = n / sum(n) * 100,
         celltype = factor(celltype, levels = lv8))
p2C <- ggplot(df2C, aes(x = celltype, y = pct, fill = celltype)) +
  geom_col(width = 0.72, color = "black", linewidth = 0.4) +
  scale_fill_manual(values = pal8) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = "Percentage (%)") +
  theme_classic(base_size = 14) +
  theme(axis.text.x  = element_text(angle = 45, hjust = 1, face = "bold.italic", size = 13),
        legend.position = "none")
ggsave(file.path(fig_out, "immune_proportion_barplot.pdf"), p2C, width = 8, height = 5)

## ---- Fig 2D  Monocyte/macrophage UMAP (11 subtypes; three mono/mac subsets highlighted and renamed) ----
# Cells in bigclass correspond one-to-one to the new object; inherit the 11-class annotation and rename:
idx11        <- match(colnames(big), colnames(sc_immune))
ct11         <- as.character(sc_immune$celltype)[idx11]
ct11[ct11 == "Ccr2+ monocytes"]    <- "CCR2+ mono/mac"
ct11[ct11 == "Trem2+ monocytes"]   <- "TREM2+ macrophages"
big$celltype11 <- factor(ct11, levels = lv11)
# Note: in the original figure the legend text for the three mono/mac subsets is red (typesetting emphasis, applied in Illustrator)
p2D <- DimPlot(big, reduction = "umap", group.by = "celltype11", cols = pal11,
               label = TRUE, label.size = 4, repel = TRUE, pt.size = 0.1) +
  ggtitle("") +
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5))
ggsave(file.path(fig_out, "split_umap_immune_new.pdf"), p2D, width = 9, height = 7)

## ---- Fig 2E  Top-marker bubble plot (11 subtypes, top 4 positive markers each) ----
# Uses sc_immune_annotated_new.rds (all 36,805 cells); display name: Trem2+ monocytes -> Trem2+ macrophages
sc_e <- sc_immune
sc_e$celltype_e <- ifelse(sc_immune$celltype == "Trem2+ monocytes",
                          "Trem2+ macrophages", as.character(sc_immune$celltype))
sc_e$celltype_e <- factor(sc_e$celltype_e,
                          levels = c("B cells", "Ccr2+ monocytes", "CD4+ T cells",
                                     "CD8+ T cells", "Dendritic cells", "M2 macrophages",
                                     "Mast cells", "Neutrophils", "NK cells",
                                     "Proliferating immune cells", "Trem2+ macrophages"))
Idents(sc_e) <- "celltype_e"
all_markers <- FindAllMarkers(sc_e, only.pos = TRUE, min.pct = 0.25,
                              logfc.threshold = 0.25, test.use = "wilcox", verbose = FALSE)
top_markers <- all_markers %>%
  group_by(cluster) %>% top_n(n = 4, wt = avg_log2FC) %>% ungroup()
marker_genes <- unique(top_markers$gene)
p2E <- DotPlot(sc_e, features = marker_genes, group.by = "celltype_e") +
  RotatedAxis() +
  ggtitle("Top marker genes in immune cell types") +
  theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
ggsave(file.path(fig_out, "marker_bubble_immune_custom.pdf"), p2E, width = 16, height = 6)

## ---- Fig 2F  Pie charts of the three mono/mac subsets (control vs HFpEF, within-group proportions) ----
mono_mac3 <- c("Ccr2+ monocytes", "Trem2+ monocytes", "M2 macrophages")
sub3 <- droplevels(subset(sc_immune, subset = celltype %in% mono_mac3 &
                            group %in% c("control", "model")))
sub3$cls <- factor(ifelse(sub3$celltype == "Ccr2+ monocytes", "CCR2+ mono/mac",
                          ifelse(sub3$celltype == "Trem2+ monocytes",
                                 "TREM2+ macrophages", "M2 macrophages")),
                   levels = c("CCR2+ mono/mac", "TREM2+ macrophages", "M2 macrophages"))
pal_f3 <- c("CCR2+ mono/mac" = "#3c9054", "TREM2+ macrophages" = "#9cc084",
            "M2 macrophages" = "#901818")
pct_df <- sub3@meta.data %>%
  count(group, cls) %>%
  group_by(group) %>%
  mutate(pct = n / sum(n) * 100)
pie_panel <- function(df, title) {
  ggplot(df, aes(x = "", y = pct, fill = cls)) +
    geom_col(width = 1, color = "white", linewidth = 0.8) +
    coord_polar("y", start = 0) +
    scale_fill_manual(values = pal_f3) +
    ggtitle(title) +
    theme_void()
}
p2F <- plot_grid(pie_panel(filter(pct_df, group == "control"), "Control"),
                 pie_panel(filter(pct_df, group == "model"),   "HFpEF"),
                 ncol = 2)
ggsave(file.path(fig_out, "group_pie_immune_adjacent.pdf"), p2F, width = 9, height = 5)
# Within-group proportions shown in the pie charts (legend values):
print(round(prop.table(table(sub3$cls, sub3$group), margin = 2) * 100, 1))
# -> Control: CCR2+ 25.7% / TREM2+ 37.9% / M2 36.4%
# -> HFpEF  : CCR2+ 48.6% / TREM2+ 25.9% / M2 25.5%

# ==============================================================================
# PART 2  Figure 3 (A-C): C5ar1+ Ccr2+ double-positive monocytes (CCR2+ C5aR1+ mono/mac)
# ==============================================================================
# C5ar1+ cells within Ccr2+ monocytes form the double-positive subset (control 1,159 / model 2,216);
# the Figure 3 banner "CCR2+ C5aR1+ mono/mac Gene Enrichment Analysis" refers to this subset.

mono <- subset(sc_immune, subset = celltype == "Ccr2+ monocytes" &
                 group %in% c("control", "model"))
mono$group <- factor(mono$group, levels = c("control", "model"))
mono <- JoinLayers(mono)
DefaultAssay(mono) <- "RNA"

c5 <- GetAssayData(mono, assay = "RNA", layer = "data")["C5ar1", ]
dp <- mono[, c5 > 0]                     # C5ar1+ Ccr2+ double-positive cells
dp$group <- droplevels(dp$group)
cat("double-positive cells:", ncol(dp),
    " control:", sum(dp$group == "control"),
    " model:",  sum(dp$group == "model"), "\n")

## ---- Fig 3A  Differential genes + GO GSEA + TOP10 NES bar plot ----
expr   <- GetAssayData(dp, assay = "RNA", layer = "data")
design <- model.matrix(~ dp$group)
fit    <- eBayes(lmFit(as.matrix(expr), design))
tt     <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
tt$gene <- rownames(tt)
write.csv(tt, file.path(fig_out, "DEG_C5ar1Ccr2_model_vs_control_limma.csv"),
          row.names = FALSE)

# geneList: sorted by log2FC (positive end = upregulated in HFpEF); keep the top 2500 by |logFC|
tt2 <- head(tt[order(-abs(tt$logFC)), ], 2500)
gl_sym <- sort(setNames(tt2$logFC, tt2$gene), decreasing = TRUE)
eg <- bitr(names(gl_sym), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)
gl <- sort(setNames(as.numeric(gl_sym[eg$SYMBOL]), as.character(eg$ENTREZID)),
           decreasing = TRUE)

gse <- gseGO(geneList = gl, OrgDb = org.Mm.eg.db, keyType = "ENTREZID",
             ont = "BP", minGSSize = 15, maxGSSize = 500,
             pAdjustMethod = "BH", pvalueCutoff = 1, eps = 0, verbose = FALSE)
res <- as.data.frame(gse)
res <- res[order(-res$NES), ]
write.csv(res, file.path(fig_out, "GSEA_C5ar1Ccr2_model_vs_control_gseGO.csv"),
          row.names = FALSE)

top10 <- head(res[res$p.adjust < 0.05, ], 10)
if (nrow(top10) < 10) top10 <- head(res, 10)
top10$Description <- factor(top10$Description, levels = rev(top10$Description))
FAM <- "Times New Roman"
p3A <- ggplot(top10, aes(x = NES, y = Description)) +
  geom_col(fill = "#5B9BD5", width = 0.82) +
  geom_text(aes(x = 0, label = Description), hjust = 0, nudge_x = 0.04,
            color = "white", size = 2.65, family = FAM) +
  scale_x_continuous(expand = c(0, 0),
                     breaks = seq(0, ceiling(max(top10$NES)), 1)) +
  coord_cartesian(xlim = c(0, max(top10$NES) * 1.06)) +
  labs(title = "TOP10 NES of GO analysis from GSEA",
       x = "Normalized Enrichment Score (NES)", y = NULL) +
  theme_classic(base_size = 12, base_family = FAM) +
  theme(plot.title  = element_text(hjust = 0.5, size = 12),
        axis.title.x = element_text(size = 10.5),
        axis.text.x  = element_text(size = 9.5),
        axis.line  = element_line(linewidth = 0.5),
        axis.ticks = element_line(linewidth = 0.5),
        axis.ticks.y = element_blank(),
        axis.text.y  = element_blank(),
        panel.grid = element_blank())
# Figure size: x-axis compressed to 0.7x of the initial draft (4.8 -> 3.36 in)
ggsave(file.path(fig_out, "Fig3A_GSEA_top10_NES_C5ar1Ccr2_DP.pdf"),
       p3A, width = 3.36, height = 4.0, device = cairo_pdf)

## ---- Fig 3B  cytoplasmic pattern recognition receptor signaling pathway ----
sel_b <- "cytoplasmic pattern recognition receptor signaling pathway"
i_b   <- which(res$Description == sel_b)[1]
nes_b <- res$NES[i_b]; padj_b <- res$p.adjust[i_b]
pathway_genes <- unlist(gse@geneSets[res$ID[i_b]])
stats    <- gl
hits_idx <- which(names(stats) %in% pathway_genes)
w  <- abs(stats)
NR <- sum(w[hits_idx])
run <- cumsum(ifelse(seq_along(stats) %in% hits_idx,
                     w / NR, -1 / (length(stats) - length(hits_idx))))
ES_b  <- max(run)
peak  <- which.max(run)
N     <- length(stats)

df_es     <- data.frame(x = seq_along(stats), y = run)
df_hits   <- data.frame(x = hits_idx)
df_metric <- data.frame(x = seq_along(stats), m = as.numeric(stats))
band <- data.frame(k = seq_len(200))
band$xmin <- 1 + (band$k - 1) * (N - 1) / 200
band$xmax <- 1 + band$k * (N - 1) / 200
band$col  <- colorRampPalette(c("#FDF2B8", "#FFD34E"))(200)

p1 <- ggplot(df_es, aes(x, y)) +
  geom_line(color = "#E7262A", linewidth = 0.7) +
  geom_vline(xintercept = peak, linetype = "dashed", color = "grey55", linewidth = 0.5) +
  annotate("text", x = N * 0.74, y = ES_b * 0.95, hjust = 0, size = 3.4, family = FAM,
           label = sprintf("NES=%.3f\nES=%.3f\nFDR=%s",
                           nes_b, ES_b, format(padj_b, digits = 2))) +
  scale_y_continuous(limits = c(-0.02, ES_b * 1.12), expand = c(0, 0)) +
  scale_x_continuous(limits = c(0, N), expand = c(0, 0)) +
  labs(y = "Enrichment Score", title = sel_b) +
  theme_classic(base_size = 12, base_family = FAM) +
  theme(plot.title = element_text(hjust = 0.5, size = 14),
        axis.title.y = element_text(size = 13),
        axis.text.y  = element_text(size = 11),
        axis.text.x  = element_blank(), axis.ticks.x = element_blank(),
        axis.title.x = element_blank(),
        axis.line = element_line(linewidth = 0.5),
        panel.grid = element_blank())

p2 <- ggplot() +
  geom_tile(data = df_hits, aes(x = x, y = 0.5), width = 6, height = 1,
            fill = "black", color = NA) +
  geom_rect(data = band, aes(xmin = xmin, xmax = xmax, ymin = -1.1, ymax = -0.1, fill = col),
            inherit.aes = FALSE, color = NA) +
  scale_fill_identity() +
  annotate("text", x = N * 0.28, y = -0.6, label = "HFpEF",   color = "#a50f15",
           size = 3.6, family = FAM) +
  annotate("text", x = N * 0.87, y = -0.6, label = "Control", color = "#2171b5",
           size = 3.6, family = FAM) +
  scale_x_continuous(limits = c(0, N), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-1.2, 1.2), expand = c(0, 0)) +
  theme_void() +
  theme(plot.background   = element_rect(fill = "white", color = NA),
        panel.background  = element_rect(fill = "white", color = NA))

p3 <- ggplot(df_metric, aes(x, m)) +
  geom_area(fill = "grey80", color = "grey55", linewidth = 0.3) +
  scale_y_continuous(limits = c(-5.2, 5.2), expand = c(0, 0),
                     breaks = c(-5, -2.5, 0, 2.5, 5)) +
  scale_x_continuous(limits = c(0, N), expand = c(0, 0)) +
  labs(y = "Ranked List\nMetric", x = "Rank in Ordered Dataset") +
  theme_classic(base_size = 12, base_family = FAM) +
  theme(axis.title.y = element_text(size = 12),
        axis.text.y  = element_text(size = 11),
        axis.text.x  = element_text(size = 11),
        axis.title.x = element_text(size = 12),
        axis.line  = element_line(linewidth = 0.5),
        panel.grid = element_blank())

p3B <- plot_grid(p1, p2, p3, ncol = 1, align = "v", axis = "lr",
                 rel_heights = c(1.35, 0.22, 0.85))
ggsave(file.path(fig_out, "Fig3B_cytoplasmic_PRR_GSEA_C5ar1Ccr2_DP.pdf"),
       p3B, width = 6.4, height = 4.3, device = cairo_pdf)

## ---- Fig 3C  cGAS-STING pathway score box plot (double-positive subset) ----
cgas_sting_genes <- c("Cgas", "Sting1", "Irf3", "Tbk1", "Nfkb1",
                      "Il6", "Cxcl10", "Ccl5", "Ifnb1", "Isg15")
genes_present <- intersect(cgas_sting_genes, rownames(dp))
dp <- AddModuleScore(dp, features = list(genes_present), ctrl = 100, name = "cGAS_STING")
score_col <- grep("cGAS_STING", colnames(dp@meta.data), value = TRUE)[1]
dp@meta.data$cGAS_STING_score <- dp@meta.data[[score_col]]

dp$grp_lab <- factor(dp$group, levels = c("control", "model"),
                     labels = c("Control", "HFpEF"))
grp_cols <- c("Control" = "#89b4e2", "HFpEF" = "#a50f15")
p3C <- ggplot(dp@meta.data,
              aes(x = grp_lab, y = cGAS_STING_score, fill = grp_lab, color = grp_lab)) +
  geom_boxplot(width = 0.62, linewidth = 0.85, outlier.shape = NA, alpha = 0.85) +
  geom_jitter(width = 0.20, size = 1.05, alpha = 0.5, shape = 16) +
  scale_fill_manual(values = grp_cols) +
  scale_color_manual(values = grp_cols) +
  labs(title = "cGAS\u2013STING Pathway", x = NULL, y = "Score") +
  scale_y_continuous(limits = c(-0.55, NA), expand = c(0, 0)) +
  theme_classic(base_size = 13, base_family = FAM) +
  theme(plot.title  = element_text(hjust = 0.5, size = 16),
        axis.title.y = element_text(size = 15),
        axis.text.y  = element_text(size = 13),
        axis.text.x  = element_text(size = 14, color = c("#2171b5", "#a50f15")),
        axis.line  = element_line(linewidth = 0.6),
        axis.ticks = element_line(linewidth = 0.6),
        panel.grid = element_blank(),
        legend.position = "none")
pw <- wilcox.test(cGAS_STING_score ~ group, data = dp@meta.data)$p.value
cat("Fig3C wilcox p =", format(pw, digits = 3, scientific = TRUE), "\n")
# Figure size: main panel enlarged 1.5x relative to the axes (4.5x4.2 -> 6.75x6.3 in; font size unchanged)
ggsave(file.path(fig_out, "Fig3C_cGAS_STING_score_C5ar1Ccr2_DP.pdf"),
       p3C, width = 6.75, height = 6.3, device = cairo_pdf)

cat("\nIn-house single-cell analysis (Figure 2 B-F, Figure 3 A-C) complete.\n")

# -----------------------------------------------------------------------------
# SECTION 3 - Public GSE295382 scRNA-seq: monocyte/macrophage subset visualisation and cGAS-STING module scores (Supplementary Figure 3A-C).
# -----------------------------------------------------------------------------

# =============================================================================
# Set the working directory
# =============================================================================
setwd(GSE295382_DIR)                 # configurable: NOS3_GSE295382_DIR

# Load required packages
library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(RColorBrewer)
library(scales)
library(ggpubr)

# =============================================================================
# 1. Read the annotated Seurat object
# =============================================================================
sc_integrated <- readRDS("sc_integrated_annotated.rds")
sc_integrated$group <- factor(sc_integrated$group, levels = c("control", "HFpEF"))

# =============================================================================
# 2. Extract the three monocyte/macrophage subsets and merge them into one major class
# =============================================================================
mono_macro_types <- c(
  "CCR2+ Ly6C+ classical monocytes",
  "M2-like macrophages",
  "Non-classical monocytes/macrophages"
)

sc_mono <- subset(
  sc_integrated,
  subset = celltype %in% mono_macro_types & group %in% c("control", "HFpEF")
)
sc_mono$group <- droplevels(sc_mono$group)

# [Key] Merge the three cell populations into one major class
sc_mono$celltype_merged <- "Monocytes/Macrophages"
sc_mono$celltype_merged <- factor(sc_mono$celltype_merged, levels = "Monocytes/Macrophages")

cat("Number of merged monocytes/macrophages: ", ncol(sc_mono), "\n")
print(table(sc_mono$celltype_merged, sc_mono$group))

# =============================================================================
# 3. Violin plots of four genes (merged as one class, faceted by gene)
# =============================================================================
genes <- c("C5ar1", "C4b", "Itgax", "Plaur")
missing_genes <- genes[!genes %in% rownames(sc_mono)]
if (length(missing_genes) > 0) stop("The following genes were not found: ", paste(missing_genes, collapse = ", "))

# Extract the expression matrix and reshape to long format
expr_matrix <- LayerData(sc_mono, assay = "RNA", layer = "data")[genes, , drop = FALSE]
expr_df <- as.data.frame(t(expr_matrix))
expr_df$group <- sc_mono$group

long_df <- expr_df %>%
  pivot_longer(cols = all_of(genes), names_to = "gene", values_to = "expression")

# Compute per-gene p values and y-axis positions
p_values <- long_df %>%
  group_by(gene) %>%
  summarise(
    p_val = tryCatch(wilcox.test(expression ~ group)$p.value, error = function(e) NA),
    y_pos = max(expression) * 1.15,
    .groups = "drop"
  ) %>%
  mutate(p_label = ifelse(is.na(p_val), "NA",
                          paste0("p = ", format(p_val, scientific = TRUE, digits = 3))))

# Draw violin plots (one panel per gene, group comparison)
p_violin <- ggplot(long_df, aes(x = group, y = expression, fill = group)) +
  geom_violin(alpha = 0.6, trim = FALSE, position = position_dodge(0.9)) +
  geom_boxplot(width = 0.15, outlier.shape = NA, coef = 0,
               position = position_dodge(0.9)) +
  geom_jitter(position = position_dodge(0.9), size = 0.3, alpha = 0.25) +
  scale_fill_manual(values = c("control" = "#1992d2", "HFpEF" = "#a50f15")) +
  facet_wrap(~ gene, scales = "free_y", ncol = 4) +
  labs(title = "Gene expression in Monocytes/Macrophages",
       x = "", y = "Log-normalized expression") +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
    axis.text.y = element_text(size = 10),
    strip.text = element_text(size = 12, face = "bold.italic"),
    legend.position = "bottom"
  ) +
  geom_text(
    data = p_values,
    aes(x = 1.5, y = y_pos, label = p_label),
    inherit.aes = FALSE, size = 4, color = "black", vjust = 0
  )

if (!dir.exists(FIG_PUBLIC_SC)) dir.create(FIG_PUBLIC_SC, recursive = TRUE)
ggsave(file.path(FIG_PUBLIC_SC, "mono_merged_violin_4genes.pdf"), p_violin, width = 12, height = 5, dpi = 300)
ggsave(file.path(FIG_PUBLIC_SC, "mono_merged_violin_4genes.png"), p_violin, width = 12, height = 5, dpi = 300)
print(p_violin)

# =============================================================================
# 4. cGAS-STING pathway score
# =============================================================================
cgas_sting_genes <- c("Cgas", "Sting1", "Irf3", "Tbk1", "Nfkb1",
                      "Il6", "Cxcl10", "Ccl5", "Ifnb1", "Isg15")
genes_present <- intersect(cgas_sting_genes, rownames(sc_mono))
cat("Pathway genes available: ", paste(genes_present, collapse = ", "), "\n")

sc_mono <- AddModuleScore(sc_mono, features = list(genes_present),
                          ctrl = 100, name = "cGAS_STING")
score_col <- grep("cGAS_STING", colnames(sc_mono@meta.data), value = TRUE)[1]
colnames(sc_mono@meta.data)[colnames(sc_mono@meta.data) == score_col] <- "cGAS_STING_score"

# =============================================================================
# 5. cGAS-STING score UMAP
# =============================================================================
feature_palette <- colorRampPalette(c("#440154", "#31688e", "#35b779", "#fde725"))(100)
score_min <- quantile(sc_mono$cGAS_STING_score, 0.02, na.rm = TRUE)
score_max <- quantile(sc_mono$cGAS_STING_score, 0.98, na.rm = TRUE)

# Score UMAP
p_score_umap <- FeaturePlot(
  sc_mono, features = "cGAS_STING_score", reduction = "umap",
  pt.size = 0.5, cols = feature_palette,
  min.cutoff = score_min, max.cutoff = score_max
) +
  ggtitle("cGAS-STING Pathway Score in Monocytes/Macrophages") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 13, face = "bold"),
        panel.grid = element_blank())

# Grouped UMAP (faceted by control / HFpEF)
p_group_umap <- DimPlot(
  sc_mono, reduction = "umap", group.by = "group",
  split.by = "group", ncol = 2, pt.size = 0.4
) +
  scale_color_manual(values = c("control" = "#1992d2", "HFpEF" = "#a50f15")) +
  ggtitle("UMAP split by group") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 13, face = "bold"),
        panel.grid = element_blank())

p_umap_combined <- p_group_umap | p_score_umap
ggsave(file.path(FIG_PUBLIC_SC, "mono_merged_cgas_sting_umap.pdf"), p_umap_combined, width = 14, height = 6, dpi = 300)
ggsave(file.path(FIG_PUBLIC_SC, "mono_merged_cgas_sting_umap.png"), p_umap_combined, width = 14, height = 6, dpi = 300)
print(p_umap_combined)

# =============================================================================
# 6. cGAS-STING score box plot (control vs HFpEF)
# =============================================================================
plot_data_box <- sc_mono@meta.data %>%
  select(group, cGAS_STING_score) %>%
  filter(!is.na(group))

group_colors <- c("control" = "#89b4e2", "HFpEF" = "#a50f15")

# Compute p values
p_val_score <- tryCatch(
  wilcox.test(cGAS_STING_score ~ group, data = plot_data_box)$p.value,
  error = function(e) NA
)
y_max <- max(plot_data_box$cGAS_STING_score, na.rm = TRUE)
p_label_score <- ifelse(is.na(p_val_score), "NA",
                        paste0("p = ", format(p_val_score, scientific = TRUE, digits = 3)))

p_boxplot <- ggplot(plot_data_box, aes(x = group, y = cGAS_STING_score, fill = group, color = group)) +
  geom_boxplot(width = 0.6, linewidth = 1.2, outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.2, size = 0.8, alpha = 0.5) +
  scale_fill_manual(values = group_colors) +
  scale_color_manual(values = group_colors) +
  labs(x = "", y = "cGAS-STING Pathway Score",
       title = "cGAS-STING Pathway Score in Monocytes/Macrophages") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.title.y = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 12),
    axis.text.x = element_text(size = 14, face = "bold"),
    panel.grid = element_blank(),
    legend.position = "none"
  ) +
  annotate("text", x = 1.5, y = y_max + 0.15,
           label = p_label_score, size = 5, fontface = "bold", hjust = 0.5) +
  annotate("segment", x = 1, xend = 2,
           y = y_max + 0.1, yend = y_max + 0.1, linewidth = 1.2)

ggsave(file.path(FIG_PUBLIC_SC, "mono_merged_cgas_sting_boxplot.pdf"), p_boxplot, width = 6, height = 6, dpi = 300)
ggsave(file.path(FIG_PUBLIC_SC, "mono_merged_cgas_sting_boxplot.png"), p_boxplot, width = 6, height = 6, dpi = 300)
print(p_boxplot)

# =============================================================================
# 7. Dot plot of cGAS-STING-related genes (group comparison)
# =============================================================================
Idents(sc_mono) <- "group"
dot_color_palette <- colorRampPalette(c("#f0f0f0", "#de2d26"))(100)

p_dotplot <- DotPlot(sc_mono, features = genes_present, group.by = "group") +
  scale_color_gradientn(colors = dot_color_palette, name = "Average Expression") +
  RotatedAxis() +
  ggtitle("cGAS-STING related genes in Monocytes/Macrophages") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 13, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 11)
  )

ggsave(file.path(FIG_PUBLIC_SC, "mono_merged_dotplot_cgas_sting_genes.pdf"), p_dotplot, width = 10, height = 5, dpi = 300)
ggsave(file.path(FIG_PUBLIC_SC, "mono_merged_dotplot_cgas_sting_genes.png"), p_dotplot, width = 10, height = 5, dpi = 300)
print(p_dotplot)

# =============================================================================
# 8. Save the merged subset object
# =============================================================================
saveRDS(sc_mono, "sc_mono_merged_cgas_sting_scored.rds")
cat("All figures saved to the figures folder; object saved as sc_mono_merged_cgas_sting_scored.rds\n")

# -----------------------------------------------------------------------------
# SECTION 4 - Public GSE305470 (12 weeks) and GSE284354 (15 weeks): volcano plots, Hallmark GSEA, NES heatmap and dumbbell plot (Supplementary Figure 2A-C).
# -----------------------------------------------------------------------------

# =====================================================================
# Multi-time-point transcriptome analysis of the HFpEF mouse model
# Data: 12w (GSE305470, limma) / 15w (GSE284354, DESeq2)
# Contents: DEG curation -> volcano plot -> Hallmark GSEA -> merged classification -> heatmap -> dumbbell plot
# =====================================================================

# ---------------------------------------------------------------------
# 0. Required packages
# ---------------------------------------------------------------------
library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(clusterProfiler)
library(org.Mm.eg.db)
library(patchwork)

# Global parameters
fc_cut   <- 0.585    # log2(1.5)
p_cut    <- 0.05
gmt_file <- GMT_FILE                 # configurable: NOS3_GMT_FILE
col_up   <- "#F39B7F"; col_down <- "#4DBBD5"; col_ns <- "#BFBFBF"

# Output directory (optional, adjust as needed)
out_dir <- OUT_PUBLIC               # configurable: NOS3_OUT_ROOT
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
setwd(out_dir)


# =====================================================================
# 1. Curate differential-expression results
# =====================================================================

# ---------- 12w (limma) ----------
deg12 <- read_excel(GSE305470_FILE) %>%
  filter(!is.na(SYMBOL), SYMBOL != "") %>%
  dplyr::select(SYMBOL, logFC, t, P.Value, adj.P.Val) %>%
  mutate(status = case_when(
    logFC >  fc_cut & P.Value < p_cut ~ "Up",
    logFC < -fc_cut & P.Value < p_cut ~ "Down",
    TRUE ~ "NS"))

# ---------- 15w (DESeq2) ----------
deg15 <- read_excel(GSE284354_FILE) %>%
  filter(!is.na(Symbol), Symbol != "") %>%
  dplyr::select(Symbol, log2FoldChange, stat, pvalue, padj, EntrezID) %>%
  mutate(status = case_when(
    log2FoldChange >  fc_cut & pvalue < p_cut ~ "Up",
    log2FoldChange < -fc_cut & pvalue < p_cut ~ "Down",
    TRUE ~ "NS"))

cat("[12w] DEG counts:\n"); print(table(deg12$status))
cat("[15w] DEG counts:\n"); print(table(deg15$status))


# =====================================================================
# 2. Volcano plots
# =====================================================================
plot_volcano <- function(df, x_col, y_col, label_col, title) {
  df <- df %>%
    mutate(negLogP = -log10(.data[[y_col]]),
           status  = factor(status, levels = c("Up", "Down", "NS")))
  lab <- bind_rows(
    df %>% filter(status == "Up")   %>% arrange(desc(negLogP)) %>% slice_head(n = 10),
    df %>% filter(status == "Down") %>% arrange(desc(negLogP)) %>% slice_head(n = 10))
  ggplot(df, aes(.data[[x_col]], negLogP)) +
    geom_point(aes(color = status), size = 1.2, alpha = 0.75) +
    geom_vline(xintercept = c(-fc_cut, fc_cut), linetype = "dashed", color = "grey50") +
    geom_hline(yintercept = -log10(p_cut),      linetype = "dashed", color = "grey50") +
    scale_color_manual(values = c(Up = col_up, Down = col_down, NS = col_ns)) +
    geom_text_repel(data = lab, aes(label = .data[[label_col]], color = status),
                    size = 3, max.overlaps = 30, show.legend = FALSE) +
    labs(x = expression(Log[2]~FC), y = expression(-Log[10]~(P)),
         title = title,
         subtitle = "Threshold: |log2FC| > 0.585 & P < 0.05",
         color = NULL) +
    theme_bw(base_size = 12) +
    theme(panel.grid.minor = element_blank())
}

p12 <- plot_volcano(deg12, "logFC",          "P.Value", "SYMBOL",
                    "12 weeks (HFD+L-NAME vs Control)")
p15 <- plot_volcano(deg15, "log2FoldChange", "pvalue",  "Symbol",
                    "15 weeks (HFD+L-NAME vs Control)")

ggsave("Volcano_12w.pdf", p12, width = 7, height = 5.5)
ggsave("Volcano_15w.pdf", p15, width = 7, height = 5.5)


# =====================================================================
# 3. Hallmark GSEA (run separately for each time point)
# =====================================================================
run_hallmark_gsea <- function(deg, symbol_col, stat_col, entrez_col = NULL,
                              gmt_file = "mh.all.v2026.1.Mm.entrez.gmt") {
  # 1) SYMBOL -> ENTREZID (use existing IDs where available, fill in the rest)
  if (is.null(entrez_col)) {
    map_df <- bitr(deg[[symbol_col]], "SYMBOL", "ENTREZID", org.Mm.eg.db)
    deg <- merge(deg, map_df, by.x = symbol_col, by.y = "SYMBOL")
    deg$EntrezID <- deg$ENTREZID
  } else {
    deg$EntrezID <- as.character(deg[[entrez_col]])
    deg$EntrezID[deg$EntrezID == ""] <- NA
    need <- deg %>% filter(is.na(EntrezID))
    if (nrow(need) > 0) {
      map_df <- bitr(unique(need[[symbol_col]]), "SYMBOL", "ENTREZID", org.Mm.eg.db)
      need <- merge(need, map_df, by.x = symbol_col, by.y = "SYMBOL")
      need$EntrezID <- need$ENTREZID; need$ENTREZID <- NULL
      deg <- bind_rows(deg %>% filter(!is.na(EntrezID)), need)
    }
  }
  deg <- deg %>% filter(!is.na(EntrezID))

  # 2) Deduplicate by |stat|
  deg <- deg %>%
    mutate(abs_stat = abs(.data[[stat_col]])) %>%
    arrange(EntrezID, desc(abs_stat)) %>%
    distinct(EntrezID, .keep_all = TRUE)

  # 3) Ranked vector
  geneList <- deg[[stat_col]]
  names(geneList) <- deg$EntrezID
  geneList <- sort(geneList, decreasing = TRUE)
  geneList <- geneList[geneList != 0]

  # 4) GSEA
  t2g <- read.gmt(gmt_file)
  set.seed(123)
  res <- GSEA(geneList, TERM2GENE = t2g,
              minGSSize = 10, maxGSSize = 500,
              pvalueCutoff = 1, pAdjustMethod = "BH", verbose = FALSE)
  list(result = as.data.frame(res), geneList = geneList, deg = deg)
}

gsea12 <- run_hallmark_gsea(deg12, "SYMBOL", "t")
gsea15 <- run_hallmark_gsea(deg15, "Symbol", "stat", entrez_col = "EntrezID")

write.csv(gsea12$result, "GSE305470_Hallmark_GSEA_all.csv", row.names = FALSE)
write.csv(gsea15$result, "GSE284354_Hallmark_GSEA_all.csv", row.names = FALSE)


# =====================================================================
# 4. Merge the two time points and classify
# =====================================================================
read_gsea <- function(path, tp) {
  read.csv(path) %>% dplyr::select(ID, setSize, NES, pvalue, p.adjust) %>%
    mutate(Timepoint = tp)
}

gsea_long <- bind_rows(
  read_gsea("GSE305470_Hallmark_GSEA_all.csv", "12w"),
  read_gsea("GSE284354_Hallmark_GSEA_all.csv", "15w"))

nes_wide <- gsea_long %>% dplyr::select(ID, Timepoint, NES) %>%
  pivot_wider(names_from = Timepoint, values_from = NES, names_prefix = "NES_")
fdr_wide <- gsea_long %>% dplyr::select(ID, Timepoint, p.adjust) %>%
  pivot_wider(names_from = Timepoint, values_from = p.adjust, names_prefix = "FDR_")

merged <- full_join(nes_wide, fdr_wide, by = "ID") %>%
  mutate(
    sig_12w        = !is.na(FDR_12w) & FDR_12w < 0.05,
    sig_15w        = !is.na(FDR_15w) & FDR_15w < 0.05,
    n_sig          = sig_12w + sig_15w,
    same_direction = sign(NES_12w) == sign(NES_15w),
    abs_12w        = abs(NES_12w),
    abs_15w        = abs(NES_15w),
    persistent       = same_direction & sig_12w & sig_15w,
    enhancing        = same_direction & abs_15w > abs_12w & n_sig >= 1,
    attenuating      = same_direction & abs_15w < abs_12w & n_sig >= 1,
    late_only        = !sig_12w &  sig_15w,
    early_then_loss  =  sig_12w & !sig_15w,
    direction_switch = !same_direction,
    category = case_when(
      direction_switch ~ "Direction_switch",
      persistent       ~ "Persistent_sig",
      late_only        ~ "Late_only",
      early_then_loss  ~ "Early_then_loss",
      enhancing        ~ "Enhancing",
      attenuating      ~ "Attenuating",
      n_sig == 0       ~ "NS_all",
      TRUE             ~ "Partial")) %>%
  arrange(category, desc(abs_15w))

write.csv(merged, "Hallmark_GSEA_12w_vs_15w_merged.csv", row.names = FALSE)
cat("\nCategory summary:\n"); print(table(merged$category))


# =====================================================================
# 5. Hallmark NES heatmap (rotated: pathways in columns, polished names)
# =====================================================================
pretty_path <- function(x) {
  x <- gsub("^HALLMARK_", "", x); x <- gsub("_", " ", x); x <- tolower(x)
  x <- paste0(toupper(substring(x, 1, 1)), substring(x, 2))
  x <- gsub("\\btnfa\\b", "TNFa", x); x <- gsub("\\bnfkb\\b", "NFkB", x)
  x <- gsub("\\bil6\\b", "IL6", x);   x <- gsub("\\bstat3\\b", "STAT3", x)
  x <- gsub("\\bp53\\b", "p53", x);   x <- gsub("\\bemt\\b", "EMT", x)
  x <- gsub("\\bdna\\b", "DNA", x);   x <- gsub("\\bros\\b", "ROS", x)
  x <- gsub("\\buv\\b", "UV", x);     x <- gsub("\\bmyc\\b", "MYC", x)
  x <- gsub("\\bmTORC1\\b", "mTORC1", x)
  x
}

merged$Label <- pretty_path(merged$ID)
merged <- merged %>% arrange(category, NES_15w)
merged$Label <- factor(merged$Label, levels = unique(merged$Label))

# Long-format table
nes_long <- merged %>%
  dplyr::select(Label, NES_12w, NES_15w) %>%
  pivot_longer(c(NES_12w, NES_15w), names_to = "Timepoint", values_to = "NES") %>%
  mutate(Timepoint = factor(gsub("NES_", "", Timepoint), levels = c("12w", "15w")))

sig_long <- merged %>%
  dplyr::select(Label, sig_12w, sig_15w) %>%
  pivot_longer(c(sig_12w, sig_15w), names_to = "Timepoint", values_to = "sig") %>%
  mutate(Timepoint = factor(gsub("sig_", "", Timepoint), levels = c("12w", "15w")))

plot_df <- left_join(nes_long, sig_long, by = c("Label", "Timepoint"))

# Category colors
cat_colors <- c(
  "Persistent_sig" = "#E41A1C", "Enhancing" = "#FF7F00",
  "Attenuating" = "#4DAF4A", "Late_only" = "#984EA3",
  "Early_then_loss" = "#377EB8", "Direction_switch" = "#A65628",
  "NS_all" = "#BDBDBD", "Partial" = "#7F7F7F")
cat_colors <- cat_colors[names(cat_colors) %in% unique(merged$category)]

# Heatmap body
p_heat <- ggplot(plot_df, aes(Label, Timepoint, fill = NES)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = ifelse(sig, "*", "")), size = 5, vjust = 0.75) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, name = "NES",
                       limits = c(-3, 3), oob = scales::squish) +
  labs(x = NULL, y = NULL, subtitle = "* FDR < 0.05") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 8),
        axis.text.y = element_text(size = 11),
        panel.grid = element_blank())

# Category annotation strip
p_cat <- ggplot(merged, aes(Label, 1, fill = category)) +
  geom_tile() +
  scale_fill_manual(values = cat_colors, name = "Category") +
  theme_void()

# Assemble and export
p_comb <- p_cat / p_heat + plot_layout(heights = c(0.22, 4))
ggsave("Hallmark_NES_heatmap_12w_vs_15w_rotated.pdf", p_comb,
       width = 14, height = 5.5)
ggsave("Hallmark_NES_heatmap_12w_vs_15w_rotated.png", p_comb,
       width = 14, height = 5.5, dpi = 300)


# =====================================================================
# 6. Dumbbell plot (inflammation/complement + senescence/stress, same-direction only)
# =====================================================================
focus_keys <- c("INFLAMMATORY", "TNFA", "IL6", "INTERFERON", "COMPLEMENT",
                "CELLULAR_SENESCENCE", "P53", "APOPTOSIS", "HYPOXIA")

assign_group <- function(id) {
  case_when(
    grepl("INFLAMMATORY|TNFA|IL6|INTERFERON|COMPLEMENT", id) ~ "Inflammation / Complement",
    grepl("SENESCENCE|P53|APOPTOSIS|HYPOXIA",              id) ~ "Senescence / Stress",
    TRUE ~ "Other")
}

focus_df <- merged %>%
  filter(grepl(paste(focus_keys, collapse = "|"), ID, ignore.case = TRUE),
         same_direction == TRUE) %>%
  mutate(Label         = pretty_path(ID),
         Group         = assign_group(ID),
         is_complement = grepl("COMPLEMENT", ID)) %>%
  arrange(Group, desc(is_complement), NES_15w) %>%
  mutate(Group = factor(Group, levels = c("Inflammation / Complement",
                                          "Senescence / Stress")),
         Label = factor(Label, levels = unique(Label)))

cat("\nFocus pathways:\n")
print(focus_df[, c("ID", "Group", "NES_12w", "NES_15w",
                   "sig_12w", "sig_15w", "category")])

p_db <- ggplot(focus_df) +
  geom_segment(aes(x = NES_12w, xend = NES_15w, y = Label, yend = Label),
               color = "grey60", linewidth = 0.8,
               arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  geom_point(aes(NES_12w, Label, color = "12w"), size = 3.8) +
  geom_point(aes(NES_15w, Label, color = "15w"), size = 3.8) +
  geom_text(aes(NES_12w, Label, label = ifelse(sig_12w, "*", "")),
            vjust = -1.3, size = 5, color = "#1F78B4") +
  geom_text(aes(NES_15w, Label, label = ifelse(sig_15w, "*", "")),
            vjust = -1.3, size = 5, color = "#E31A1C") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  facet_grid(Group ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_color_manual(name = "Timepoint",
                     values = c("12w" = "#1F78B4", "15w" = "#E31A1C")) +
  labs(x = "NES", y = NULL,
       title = "Focus Hallmark pathways: 12w -> 15w",
       subtitle = "* FDR < 0.05  |  arrow: 12w -> 15w  |  only same-direction pathways") +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor   = element_blank(),
        panel.grid.major.y = element_blank(),
        axis.text.y        = element_text(size = 10),
        strip.text.y.left  = element_text(angle = 0, size = 10, face = "bold"),
        strip.background   = element_rect(fill = "grey95", color = NA),
        strip.placement    = "outside",
        legend.position    = "bottom")

ggsave("Hallmark_focus_dumbbell.pdf", p_db, width = 8, height = 6)
ggsave("Hallmark_focus_dumbbell.png", p_db, width = 8, height = 6, dpi = 300)

# =====================================================================
# Done
# =====================================================================
cat("\n===== All analyses complete =====\n")
cat("Output directory: ", out_dir, "\n")
cat("Files generated:\n",
    " - Volcano_12w.pdf / Volcano_15w.pdf\n",
    " - GSE305470_Hallmark_GSEA_all.csv\n",
    " - GSE284354_Hallmark_GSEA_all.csv\n",
    " - Hallmark_GSEA_12w_vs_15w_merged.csv\n",
    " - Hallmark_NES_heatmap_12w_vs_15w_rotated.pdf / .png\n",
    " - Hallmark_focus_dumbbell.pdf / .png\n")

# -----------------------------------------------------------------------------
# SECTION 5 - Public GSE295382 scRNA-seq: clustering, marker genes and immune-composition pie charts (Supplementary Figure 3A-C).
# -----------------------------------------------------------------------------

# Public-database single-cell analysis
# =======================================================
# 1. Load packages and set the working directory
# =======================================================
library(Seurat)
library(dplyr)
library(patchwork)
library(ggplot2)
library(harmony)

# Paths are configured in SECTION 0 (no hard-coded local paths)
setwd(GSE295382_DIR)                 # configurable: NOS3_GSE295382_DIR

# =======================================================
# 2. Define sample information (samples 964/965/966 excluded as requested)
# =======================================================
sample_info <- data.frame(
  sample_name = c("con1", "con2", "HFpEF1", "HFpEF2", "HFpEF3"),
  prefix = c("GSM8946967_190", "GSM8946968_192", 
             "GSM8946961_179", "GSM8946962_181", "GSM8946963_182"),
  group = c("control", "control", "HFpEF", "HFpEF", "HFpEF"),
  stringsAsFactors = FALSE
)

# =======================================================
# 3. Loop over samples and create Seurat objects
# =======================================================
sc_list <- list()

for (i in 1:nrow(sample_info)) {
  prefix <- sample_info$prefix[i]
  sample_name <- sample_info$sample_name[i]
  
  cat("Reading sample: ", sample_name, " (", prefix, ")\n", sep = "")
  
  # Files with a GSM prefix cannot be read by Read10X directly; use ReadMtx
  count_matrix <- ReadMtx(
    mtx = paste0(prefix, "_matrix.mtx.gz"),
    cells = paste0(prefix, "_barcodes.tsv.gz"),
    features = paste0(prefix, "_features.tsv.gz"),
    feature.column = 2 # Column 2 usually contains gene symbols
  )
  
  # Create the Seurat object
  sc_obj <- CreateSeuratObject(
    counts = count_matrix,
    project = "HfpEF_sc",
    min.cells = 3,
    min.features = 200,
    meta.data = data.frame(
      orig.ident = sample_name,
      group = sample_info$group[i]
    )
  )
  
  sc_list[[sample_name]] <- sc_obj
  cat("Sample loaded: ", sample_name, ", cells: ", ncol(sc_obj), "\n\n")
}

# =======================================================
# 4. Quality control (QC)
# =======================================================
# NOTE: Use ^mt- for mouse and ^MT- for human
for (i in 1:length(sc_list)) {
  sc_list[[i]][["percent.mt"]] <- PercentageFeatureSet(sc_list[[i]], pattern = "^mt-")
  sc_list[[i]][["percent.ribo"]] <- PercentageFeatureSet(sc_list[[i]], pattern = "^RP[SL]")
}

# QC violin plots (optional; skip to inspect results directly)
qc_plot_list <- lapply(names(sc_list), function(sample) {
  VlnPlot(sc_list[[sample]], 
          features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo"),
          ncol = 4, pt.size = 0.1) + ggtitle(sample) + NoLegend()
})
wrap_plots(qc_plot_list, ncol = 1)

# Filter out low-quality cells
sc_filtered_list <- lapply(sc_list, function(obj) {
  subset(obj, 
         subset = nFeature_RNA > 200 & nFeature_RNA < 6000 &
           nCount_RNA > 500 & percent.mt < 20)
})

# Check cell counts before and after filtering
for (sample in names(sc_filtered_list)) {
  cat(sample, " before filtering: ", ncol(sc_list[[sample]]), " cells, after filtering: ", 
      ncol(sc_filtered_list[[sample]]), " cells\n")
}

# =======================================================
# 5. Merge samples and Harmony batch correction (Seurat v5 fixed version)
# =======================================================
# Merge all samples
sc_merged <- merge(sc_filtered_list[[1]], y = sc_filtered_list[-1], 
                   add.cell.ids = names(sc_filtered_list))

# [Key fix 1] Seurat v5 requires joining layers
sc_merged <- JoinLayers(sc_merged)

# [Key fix 2] Restore the orig.ident column explicitly (merge can drop it)
if (length(unique(sc_merged$orig.ident)) < 2) {
  sc_merged$orig.ident <- sub("_.*", "", colnames(sc_merged))
  sc_merged$orig.ident <- factor(sc_merged$orig.ident, 
                                 levels = c("con1", "con2", "HFpEF1", "HFpEF2", "HFpEF3"))
}
print(table(sc_merged$orig.ident))

# Normalization, variable features, PCA
sc_merged <- NormalizeData(sc_merged) %>%
  FindVariableFeatures(nfeatures = 2000) %>%
  ScaleData() %>%
  RunPCA(npcs = 50)

# Run Harmony batch correction
sc_integrated <- RunHarmony(sc_merged, 
                            group.by.vars = "orig.ident", 
                            dims.use = 1:30, verbose = TRUE)

# =======================================================
# 6. Non-linear dimensionality reduction and clustering (resolution fixed at 0.4)
# =======================================================
# Set the number of dimensions (based on the elbow plot, typically 15-30)
use_dims <- 1:20 

# UMAP and tSNE based on the Harmony reduction
sc_integrated <- RunUMAP(sc_integrated, dims = use_dims, reduction = "harmony", verbose = FALSE)
sc_integrated <- RunTSNE(sc_integrated, dims = use_dims, reduction = "harmony", verbose = FALSE)

# Build the nearest-neighbor graph
sc_integrated <- FindNeighbors(sc_integrated, dims = use_dims, verbose = FALSE)

# Clustering (resolution fixed at 0.4)
sc_integrated <- FindClusters(sc_integrated, resolution = 0.4, verbose = FALSE)

# Inspect clustering results
head(Idents(sc_integrated))
table(Idents(sc_integrated))

# =======================================================
# 7. Visualization and saving
# =======================================================
# Check that the group column exists; rebuild it from orig.ident if lost
if (!"group" %in% colnames(sc_integrated@meta.data)) {
  sc_integrated$group <- ifelse(grepl("con", sc_integrated$orig.ident), 
                                "control", "HFpEF")
  sc_integrated$group <- factor(sc_integrated$group, levels = c("control", "HFpEF"))
}

# 1. Color by cluster
p1 <- DimPlot(sc_integrated, reduction = "umap", label = TRUE, pt.size = 0.2) + 
  ggtitle("UMAP cell clustering (Res = 0.4)")

# 2. Color by sample to inspect batch correction
p2 <- DimPlot(sc_integrated, reduction = "umap", group.by = "orig.ident", pt.size = 0.2) + 
  ggtitle("UMAP sample distribution")

# 3. Color by group (control / HFpEF)
p3 <- DimPlot(sc_integrated, reduction = "umap", group.by = "group", pt.size = 0.2) + 
  ggtitle("UMAP group distribution")

# Assemble the composite figure
p1 | p2 | p3

# Save the final object
saveRDS(sc_integrated, file = "sc_integrated_clustered_res0.4.rds")
cat("Analysis complete; data saved as sc_integrated_clustered_res0.4.rds\n")
# =======================================================
# Export the top 100 marker genes per cluster
# =======================================================
library(Seurat)
library(dplyr)

# 1. Read the saved clustering result
# Working directory is configured in SECTION 0
setwd(GSE295382_DIR)                 # configurable: NOS3_GSE295382_DIR
sc_integrated <- readRDS("sc_integrated_clustered_res0.4.rds")

# 2. Confirm the active cluster identity (resolution 0.4)
# In Seurat v5, resolution 0.4 results are usually stored in the RNA_snn_res.0.4 column
Idents(sc_integrated) <- "RNA_snn_res.0.4"
cat("Number of clusters: ", length(levels(Idents(sc_integrated))), "\n")
print(table(Idents(sc_integrated)))

# 3. Find marker genes for all clusters
cat("Finding marker genes; this may take a few minutes, please wait...\n")
# only.pos = TRUE: keep only genes upregulated in the corresponding cluster (positive markers)
# min.pct = 0.25: gene must be detected in at least 25% of cells
# logfc.threshold = 0.25: log2 fold-change threshold
all_markers <- FindAllMarkers(
  sc_integrated,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

# If this raises a layer-related error, run the line below first, then re-run FindAllMarkers:
# sc_integrated <- JoinLayers(sc_integrated)

# 4. Extract the top 100 genes per cluster
# Sorted by avg_log2FC in descending order; keep the top 100
top100_markers <- all_markers %>%
  group_by(cluster) %>%
  slice_max(n = 100, order_by = avg_log2FC)

# 5. Export as a CSV file
write.csv(top100_markers, file = file.path(OUT_GSE295382, "top100_markers_per_cluster.csv"), row.names = FALSE)

cat("Top-100 marker genes per cluster exported to: ", file.path(OUT_GSE295382, "top100_markers_per_cluster.csv"), "\n")

# =======================================================
# 6. (Optional) Save each cluster as a separate table
# =======================================================
# To write one Excel/CSV file per cluster, run the following code:
# dir.create("marker_genes", showWarnings = FALSE) # create an output folder
# for (cl in unique(top100_markers$cluster)) {
#   cluster_data <- top100_markers %>% filter(cluster == cl)
#   write.csv(cluster_data, 
#             file = paste0("marker_genes/cluster_", cl, "_top100_markers.csv"), 
#             row.names = FALSE)
# }
# cat("Per-cluster tables saved in the marker_genes folder\n")
# =======================================================
# 1. Load packages and read data
# =======================================================
library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

setwd(GSE295382_DIR)                 # configurable: NOS3_GSE295382_DIR
sc_integrated <- readRDS("sc_integrated_annotated.rds")

# Ensure the group column exists with correct levels
if (!"group" %in% colnames(sc_integrated@meta.data)) {
  sc_integrated$group <- ifelse(grepl("con", sc_integrated$orig.ident), "control", "HFpEF")
  sc_integrated$group <- factor(sc_integrated$group, levels = c("control", "HFpEF"))
}
table(sc_integrated$group)

# Set the cell-type order
celltype_order <- c(
  "B cells", "M2-like macrophages", "CD8+ T cells",
  "Non-classical monocytes/macrophages", "NK cells",
  "CD4+ T cells", "CCR2+ Ly6C+ classical monocytes",
  "DC cells", "Neutrophils", "Proliferating immune cells", "Mast cells"
)
sc_integrated$celltype <- factor(sc_integrated$celltype, levels = celltype_order)

# =======================================================
# 2. Custom color palette
# =======================================================
celltype_colors <- c(
  "B cells"                            = "#8dd3c7",
  "M2-like macrophages"                = "#a50f15",
  "CD8+ T cells"                       = "#08519c",
  "Non-classical monocytes/macrophages"= "#addd8e",
  "NK cells"                           = "#f1b6da",
  "CD4+ T cells"                       = "#89b4e2",
  "CCR2+ Ly6C+ classical monocytes"    = "#41ab5d",
  "DC cells"                           = "#fef6b3",
  "Neutrophils"                        = "#fdd49e",
  "Proliferating immune cells"         = "#fe9929",
  "Mast cells"                         = "#f16913"
)

# =======================================================
# 3. Compute cell proportions for the two groups and build legend data
# =======================================================
# Percentage of each celltype within each group
df <- sc_integrated@meta.data %>%
  group_by(group, celltype) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(group) %>%
  mutate(percentage = count / sum(count) * 100) %>%
  ungroup()

# Convert to wide format for computing changes
df_wide <- df %>% select(-count) %>% spread(key = group, value = percentage)
df_wide[is.na(df_wide)] <- 0
df_wide$Change <- df_wide$HFpEF - df_wide$control

# Build legend labels (percentages to two decimals)
df_wide$Label <- sprintf("%s (%.2f%% -> %.2f%%)", df_wide$celltype, df_wide$control, df_wide$HFpEF)

# Sort by magnitude of change
inc_df <- df_wide %>% filter(Change > 0) %>% arrange(desc(Change))
dec_df <- df_wide %>% filter(Change < 0) %>% arrange(Change) # Largest decreases first

# Assign y coordinates to legend entries (bottom to top)
inc_df$y <- nrow(inc_df):1
dec_df$y <- nrow(dec_df):1

# Merge legend data
legend_data <- bind_rows(
  inc_df %>% mutate(Group = "Increased in HFpEF"),
  dec_df %>% mutate(Group = "Decreased in HFpEF")
)
legend_data$Group <- factor(legend_data$Group, levels = c("Increased in HFpEF", "Decreased in HFpEF"))

# =======================================================
# 4. Pie charts (Control and HFpEF)
# =======================================================
p_ctrl <- df %>% filter(group == "control") %>%
  ggplot(aes(x = "", y = percentage, fill = celltype)) +
  geom_bar(stat = "identity", width = 1, color = "white", linewidth = 0.5) +
  coord_polar("y", start = 0) +
  scale_fill_manual(values = celltype_colors) +
  labs(title = "Control") +
  theme_void() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"), legend.position = "none")

p_hfpef <- df %>% filter(group == "HFpEF") %>%
  ggplot(aes(x = "", y = percentage, fill = celltype)) +
  geom_bar(stat = "identity", width = 1, color = "white", linewidth = 0.5) +
  coord_polar("y", start = 0) +
  scale_fill_manual(values = celltype_colors) +
  labs(title = "HFpEF") +
  theme_void() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"), legend.position = "none")

# =======================================================
# 5. Draw the custom legend
# =======================================================
p_legend <- ggplot(legend_data, aes(x = 1, y = y)) +
  geom_tile(aes(fill = celltype), width = 0.3, height = 0.7) +
  geom_text(aes(x = 1.4, label = Label), hjust = 0, size = 3.5) +
  scale_fill_manual(values = celltype_colors) +
  facet_grid(Group ~ ., scales = "free_y", space = "free_y") +
  xlim(0.5, 6) + # Leave space for long labels
  theme_void() +
  theme(
    legend.position = "none",
    strip.text.y = element_text(angle = 0, hjust = 0, size = 12, face = "bold", margin = margin(b = 5)),
    strip.background = element_blank()
  )

# =======================================================
# 6. Assemble the figure (left: Control above HFpEF; right: legend)
# =======================================================
final_pie_plot <- (p_ctrl / p_hfpef) | p_legend
final_pie_plot <- final_pie_plot + plot_layout(widths = c(1, 1.3))

# View in RStudio
print(final_pie_plot)

# =======================================================
# 7. Bubble plot (recompute marker genes)
# =======================================================
Idents(sc_integrated) <- "celltype"
if (file.exists("immune_markers_new.rds")) {
  all_markers <- readRDS("immune_markers_new.rds")
  cat("Existing marker file loaded.\n")
} else {
  cat("Computing marker genes, please wait...\n")
  all_markers <- FindAllMarkers(sc_integrated, only.pos = TRUE,
                                min.pct = 0.25, logfc.threshold = 0.25,
                                test.use = "wilcox", verbose = TRUE)
  saveRDS(all_markers, "immune_markers_new.rds")
}

top_markers <- all_markers %>%
  group_by(cluster) %>%
  slice_max(n = 3, order_by = avg_log2FC) %>%
  ungroup()
marker_genes <- unique(top_markers$gene)

p_bubble <- DotPlot(sc_integrated, features = marker_genes, group.by = "celltype") +
  RotatedAxis() +
  scale_color_gradientn(colours = colorRampPalette(c("#f0f0f0", "#de2d26"))(100),
                        name = "Average expression") +
  ggtitle("Top marker genes in each cell type") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10)
  )

print(p_bubble)

# =======================================================
# 8. Save figures
# =======================================================
if (!dir.exists(FIG_PUBLIC_SC)) dir.create(FIG_PUBLIC_SC, recursive = TRUE)
ggsave(file.path(FIG_PUBLIC_SC, "pie_by_group_custom_legend.pdf"), final_pie_plot, width = 12, height = 7, dpi = 300)
ggsave(file.path(FIG_PUBLIC_SC, "pie_by_group_custom_legend.png"), final_pie_plot, width = 12, height = 7, dpi = 300)
ggsave(file.path(FIG_PUBLIC_SC, "marker_bubble.pdf"), p_bubble, width = 14, height = 8, dpi = 300)
ggsave(file.path(FIG_PUBLIC_SC, "marker_bubble.png"), p_bubble, width = 14, height = 8, dpi = 300)

cat("All figures saved to the figures folder.\n")

