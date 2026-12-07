# =============================================================================
# Shared vs cell-type-specific LPS response: microglia vs astrocytes
#   Part 1. Gene-level Venn diagrams of significant DEGs (DESeq2)
#   Part 2. GO Biological Process over-representation on each Venn region
# MICB 405 Group 10 (Srinivasan et al. 2016, mouse, FACS-sorted glia)
#
# Input : Microglia_DESeq2_results.csv and Astrocytes_DESeq2_results.csv
#         written by Final_DESeq2_Microglia_Astrocytes.R
#         (results(..., lfcThreshold = 1, altHypothesis = "greaterAbs");
#          microglia run with the weak responder SRR2938964 excluded)
# Output: Venn_GO_rerun/ next to the input files
#   Venn
#   - Venn_up_down_microglia_vs_astrocytes.pdf/.png  (Up and Down Venns side by side)
#   - Venn_4way_up_down.pdf/.png                     (all four gene sets together)
#   - Venn_region_genes.csv    (every significant gene, its region, log2FC and padj)
#   - Venn_summary_counts.csv  (number of genes per region)
#   GO on Venn regions
#   - GO_regions_up_BP.csv / GO_regions_down_BP.csv          (enriched terms per region)
#   - GO_regions_up_BP_dotplot.pdf/.png, GO_regions_down_BP_dotplot.pdf/.png
#   - GO_regions_summary.csv   (genes tested and terms found per region)
#
# A gene counts as significant ONLY if adjusted p < 0.05 AND |log2FC| >= 1.
# Upregulated = log2FC >= 1, downregulated = log2FC <= -1 (LPS vs saline).
# Genes are matched between cell types by unversioned Ensembl ID (gene_id),
# so genes that share a symbol are not merged by mistake.
#
# How to run (either works):
#   setwd("~/Desktop/MICB_406_Deseq_rerun"); source("Venn_GO_microglia_astrocytes.R")
#   or open the script in RStudio and click "Source".
# =============================================================================

# ---- 0. Packages ------------------------------------------------------------
# One-time install (uncomment if needed):
# install.packages(c("ggvenn", "patchwork", "dplyr", "readr", "ggplot2"))
# if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("clusterProfiler", "org.Mm.eg.db", "enrichplot"))

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(ggvenn)
  library(patchwork)
})

# ---- 1. Settings — edit these -----------------------------------------------
PADJ_CUT <- 0.05   # adjusted p-value cutoff for DEGs
LFC_CUT  <- 1      # |log2FC| cutoff for DEGs

# TRUE  = compare only genes that passed DESeq2 filtering in BOTH cell types
#         (a gene can only be "shared" if it was testable in both; matches the
#          18,659-gene comparison in the report).
# FALSE = use every significant gene from each cell type.
TESTED_IN_BOTH_ONLY <- TRUE

RUN_GO        <- TRUE   # Part 2 on/off
GO_MIN_GENES  <- 10     # skip a region with fewer genes than this
GO_SHOW_TERMS <- 8      # terms per region in the dot plots
LABEL_WRAP    <- 45     # wrap GO term names at ~45 characters

CELL_COLOURS <- c(Microglia = "#E69F00", Astrocytes = "#009E73")

# ---- Locate the input files --------------------------------------------------
# Looks in: the working directory, a MICB_406_Deseq_rerun folder inside it,
# and the folder this script is in (when run with source() or Rscript).
script_dir <- function() {
  from_source <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)),
                          error = function(e) NA_character_)
  if (!is.na(from_source)) return(from_source)
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(arg) == 1) return(dirname(normalizePath(sub("^--file=", "", arg))))
  NA_character_
}
candidates <- unique(na.omit(c(
  getwd(),
  file.path(getwd(), "MICB_406_Deseq_rerun"),
  script_dir()
)))
has_inputs <- vapply(candidates, function(d) {
  file.exists(file.path(d, "Microglia_DESeq2_results.csv")) &&
    file.exists(file.path(d, "Astrocytes_DESeq2_results.csv"))
}, logical(1))
if (!any(has_inputs)) {
  stop("Could not find Microglia_DESeq2_results.csv and Astrocytes_DESeq2_results.csv.\n",
       "Looked in:\n  ", paste(candidates, collapse = "\n  "), "\n",
       "Fix: setwd() into the folder that holds both files, then source this script.")
}
PROJECT_DIR     <- normalizePath(candidates[has_inputs][1])
MICROGLIA_FILE  <- file.path(PROJECT_DIR, "Microglia_DESeq2_results.csv")
ASTROCYTES_FILE <- file.path(PROJECT_DIR, "Astrocytes_DESeq2_results.csv")
OUT_DIR         <- file.path(PROJECT_DIR, "Venn_GO_rerun")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
message("Using input files in: ", PROJECT_DIR)

# =============================================================================
# PART 1. Gene-level Venn diagrams
# =============================================================================

# ---- 2. Load DESeq2 results -------------------------------------------------
read_deseq <- function(path) {
  res <- read_csv(path, show_col_types = FALSE)
  needed <- c("gene", "log2FoldChange", "padj")
  missing <- setdiff(needed, names(res))
  if (length(missing) > 0) {
    stop("Missing column(s) in ", basename(path), ": ", paste(missing, collapse = ", "))
  }
  if (!"gene_id" %in% names(res)) res$gene_id <- res$gene
  if (!"gene_name" %in% names(res)) res$gene_name <- res$gene_id
  res %>%
    mutate(gene_id = sub("\\.\\d+$", "", gene_id),   # strip Ensembl version
           gene_name = if_else(is.na(gene_name) | gene_name == "", gene_id, gene_name)) %>%
    distinct(gene_id, .keep_all = TRUE)
}

mg <- read_deseq(MICROGLIA_FILE)
ast <- read_deseq(ASTROCYTES_FILE)

if (TESTED_IN_BOTH_ONLY) {
  common_ids <- intersect(mg$gene_id, ast$gene_id)
  mg <- mg %>% filter(gene_id %in% common_ids)
  ast <- ast %>% filter(gene_id %in% common_ids)
  message("Genes tested in both cell types: ", length(common_ids))
}

# ---- 3. Significant up- and downregulated genes -----------------------------
sig_genes <- function(res, direction) {
  sig <- res %>%
    filter(!is.na(padj), !is.na(log2FoldChange),
           padj < PADJ_CUT, abs(log2FoldChange) >= LFC_CUT)
  if (direction == "up") {
    sig %>% filter(log2FoldChange >=  LFC_CUT) %>% pull(gene_id)
  } else {
    sig %>% filter(log2FoldChange <= -LFC_CUT) %>% pull(gene_id)
  }
}

sets <- list(
  `Microglia up`    = sig_genes(mg, "up"),
  `Astrocytes up`   = sig_genes(ast, "up"),
  `Microglia down`  = sig_genes(mg, "down"),
  `Astrocytes down` = sig_genes(ast, "down")
)

message(sprintf(
  "Significant (padj < %.2f, |log2FC| >= %g): microglia %d up / %d down; astrocytes %d up / %d down",
  PADJ_CUT, LFC_CUT,
  length(sets$`Microglia up`), length(sets$`Microglia down`),
  length(sets$`Astrocytes up`), length(sets$`Astrocytes down`)
))

# Genes that change in opposite directions in the two cell types
opposite <- union(intersect(sets$`Microglia up`, sets$`Astrocytes down`),
                  intersect(sets$`Microglia down`, sets$`Astrocytes up`))
message("Genes changing in opposite directions: ", length(opposite))

# ---- 4. Two-set Venns: Up and Down -----------------------------------------
venn_2 <- function(a, b, title) {
  ggvenn(
    setNames(list(a, b), c("Microglia", "Astrocytes")),
    fill_color      = unname(CELL_COLOURS),
    fill_alpha      = 0.45,
    stroke_size     = 0.6,
    set_name_size   = 5,
    text_size       = 5,
    show_percentage = FALSE
  ) +
    ggtitle(title) +
    theme(plot.title = element_text(face = "bold", size = 14, hjust = 0.5))
}

p_up <- venn_2(sets$`Microglia up`, sets$`Astrocytes up`,
               sprintf("Upregulated in LPS\n(padj < %.2f, log2FC >= %g)", PADJ_CUT, LFC_CUT))
p_down <- venn_2(sets$`Microglia down`, sets$`Astrocytes down`,
                 sprintf("Downregulated in LPS\n(padj < %.2f, log2FC <= -%g)", PADJ_CUT, LFC_CUT))

p_pair <- (p_up | p_down) +
  plot_annotation(tag_levels = "A",
                  caption = paste0(
                    if (TESTED_IN_BOTH_ONLY) "Genes tested in both cell types only. " else "",
                    length(opposite), " genes changed in opposite directions ",
                    "and appear in a cell-type-only region of both diagrams."
                  )) &
  theme(plot.tag = element_text(face = "bold", size = 18),
        plot.caption = element_text(hjust = 0.5))

ggsave(file.path(OUT_DIR, "Venn_up_down_microglia_vs_astrocytes.pdf"), p_pair,
       width = 11, height = 5.5)
ggsave(file.path(OUT_DIR, "Venn_up_down_microglia_vs_astrocytes.png"), p_pair,
       width = 11, height = 5.5, dpi = 300, bg = "white")

# ---- 5. Four-set Venn (all directions together) ------------------------------
p_4 <- ggvenn(
  sets,
  fill_color      = c("#E69F00", "#009E73", "#F5C77E", "#7FCFB9"),
  fill_alpha      = 0.45,
  stroke_size     = 0.5,
  set_name_size   = 4.5,
  text_size       = 4,
  show_percentage = FALSE
) +
  ggtitle("LPS-responsive genes in microglia and astrocytes") +
  theme(plot.title = element_text(face = "bold", size = 14, hjust = 0.5))

ggsave(file.path(OUT_DIR, "Venn_4way_up_down.pdf"), p_4, width = 8, height = 7)
ggsave(file.path(OUT_DIR, "Venn_4way_up_down.png"), p_4, width = 8, height = 7,
       dpi = 300, bg = "white")

# ---- 6. Gene lists for each region ------------------------------------------
REGION_ORDER <- c("Up in both", "Up in microglia only", "Up in astrocytes only",
                  "Down in both", "Down in microglia only", "Down in astrocytes only",
                  "Opposite directions")

all_sig <- unique(unlist(sets))

symbols <- bind_rows(mg %>% select(gene_id, gene_name),
                     ast %>% select(gene_id, gene_name)) %>%
  distinct(gene_id, .keep_all = TRUE)

direction_of <- function(id, up, down) {
  case_when(id %in% up ~ "up", id %in% down ~ "down", TRUE ~ "not significant")
}

region_tbl <- tibble(gene_id = all_sig) %>%
  left_join(symbols, by = "gene_id") %>%
  mutate(
    microglia  = direction_of(gene_id, sets$`Microglia up`,  sets$`Microglia down`),
    astrocytes = direction_of(gene_id, sets$`Astrocytes up`, sets$`Astrocytes down`),
    region = case_when(
      microglia == "up"   & astrocytes == "up"   ~ "Up in both",
      microglia == "down" & astrocytes == "down" ~ "Down in both",
      microglia != "not significant" & astrocytes != "not significant" ~ "Opposite directions",
      microglia == "up"   ~ "Up in microglia only",
      microglia == "down" ~ "Down in microglia only",
      astrocytes == "up"  ~ "Up in astrocytes only",
      astrocytes == "down" ~ "Down in astrocytes only"
    )
  ) %>%
  left_join(mg %>% select(gene_id, microglia_log2FC = log2FoldChange, microglia_padj = padj),
            by = "gene_id") %>%
  left_join(ast %>% select(gene_id, astrocytes_log2FC = log2FoldChange, astrocytes_padj = padj),
            by = "gene_id") %>%
  arrange(match(region, REGION_ORDER), gene_name)

write_csv(region_tbl, file.path(OUT_DIR, "Venn_region_genes.csv"))

summary_tbl <- region_tbl %>%
  count(region, name = "n_genes") %>%
  arrange(match(region, REGION_ORDER))
write_csv(summary_tbl, file.path(OUT_DIR, "Venn_summary_counts.csv"))
print(summary_tbl)

# Correlation of fold changes for genes significant in both cell types
shared <- region_tbl %>% filter(microglia != "not significant", astrocytes != "not significant")
if (nrow(shared) > 2) {
  message(sprintf("Genes significant in both: %d; Pearson r of log2FC = %.2f",
                  nrow(shared), cor(shared$microglia_log2FC, shared$astrocytes_log2FC)))
}

# =============================================================================
# PART 2. GO Biological Process over-representation on each Venn region
# =============================================================================
# Each region's genes are tested against the same background: every gene with
# a DESeq2 adjusted p-value in BOTH cell types (the genes that could have landed
# in any region). Settings match Microglia_GO_rerun_path_updated.R: BH-adjusted
# p < 0.05, q < 0.2, gene sets of 10-500 genes, redundant terms collapsed at
# semantic similarity > 0.7. The 'Opposite directions' region is too small to
# test reliably and is listed in the CSV only.

if (RUN_GO) {
  suppressPackageStartupMessages({
    library(clusterProfiler)
    library(org.Mm.eg.db)
    library(enrichplot)
  })

  universe <- intersect(mg$gene_id[!is.na(mg$padj)], ast$gene_id[!is.na(ast$padj)])
  message("GO background (genes with padj in both cell types): ", length(universe))

  region_genes <- split(region_tbl$gene_id, region_tbl$region)
  region_genes <- lapply(region_genes, intersect, universe)

  go_summary <- tibble(region = REGION_ORDER[REGION_ORDER != "Opposite directions"]) %>%
    mutate(genes_in_region  = vapply(region, function(r) sum(region_tbl$region == r), integer(1)),
           genes_tested     = vapply(region, function(r) if (is.null(region_genes[[r]])) 0L else length(region_genes[[r]]), integer(1)))

  run_region_go <- function(regions, label) {
    clusters <- region_genes[intersect(regions, names(region_genes))]
    clusters <- clusters[lengths(clusters) >= GO_MIN_GENES]
    if (length(clusters) == 0) {
      message("GO ", label, ": no region has >= ", GO_MIN_GENES, " genes; skipped")
      return(NULL)
    }
    message("GO ", label, ": ",
            paste(sprintf("%s (%d genes)", names(clusters), lengths(clusters)), collapse = "; "))

    ck <- tryCatch(
      compareCluster(geneClusters  = clusters,
                     fun           = "enrichGO",
                     universe      = universe,
                     OrgDb         = org.Mm.eg.db,
                     keyType       = "ENSEMBL",
                     ont           = "BP",
                     pAdjustMethod = "BH",
                     pvalueCutoff  = 0.05,
                     qvalueCutoff  = 0.2,
                     minGSSize     = 10,
                     maxGSSize     = 500,
                     readable      = TRUE),
      error = function(e) { message("  compareCluster: ", conditionMessage(e)); NULL }
    )
    if (is.null(ck) || nrow(as.data.frame(ck)) == 0) {
      message("  no significant GO terms for ", label)
      return(NULL)
    }
    # Namespaced because igraph (and others) also export simplify().
    ck <- clusterProfiler::simplify(ck, cutoff = 0.7, by = "p.adjust", select_fun = min)

    write_csv(as.data.frame(ck), file.path(OUT_DIR, sprintf("GO_regions_%s_BP.csv", label)))

    n_shown <- length(unique(as.data.frame(ck) %>%
                               group_by(Cluster) %>%
                               slice_min(p.adjust, n = GO_SHOW_TERMS, with_ties = FALSE) %>%
                               pull(Description)))
    p <- dotplot(ck, showCategory = GO_SHOW_TERMS, label_format = LABEL_WRAP) +
      theme(axis.text.y = element_text(size = 9, lineheight = 0.85),
            axis.text.x = element_text(size = 9)) +
      ggtitle(sprintf("GO BP enrichment by Venn region: %s in LPS",
                      ifelse(label == "up", "upregulated", "downregulated")))
    h <- max(4, 0.3 * n_shown + 2.5)
    ggsave(file.path(OUT_DIR, sprintf("GO_regions_%s_BP_dotplot.pdf", label)), p,
           width = 9, height = h, limitsize = FALSE)
    ggsave(file.path(OUT_DIR, sprintf("GO_regions_%s_BP_dotplot.png", label)), p,
           width = 9, height = h, dpi = 300, bg = "white", limitsize = FALSE)
    ck
  }

  go_up   <- run_region_go(c("Up in both", "Up in microglia only", "Up in astrocytes only"), "up")
  go_down <- run_region_go(c("Down in both", "Down in microglia only", "Down in astrocytes only"), "down")

  term_counts <- bind_rows(
    if (!is.null(go_up))   as.data.frame(go_up),
    if (!is.null(go_down)) as.data.frame(go_down)
  )
  term_counts <- if (nrow(term_counts) > 0) {
    term_counts %>% count(region = as.character(Cluster), name = "GO_terms")
  } else {
    tibble(region = character(0), GO_terms = integer(0))
  }

  go_summary <- go_summary %>%
    left_join(term_counts, by = "region") %>%
    mutate(GO_terms = coalesce(GO_terms, 0L),
           note = if_else(genes_tested < GO_MIN_GENES,
                          paste0("skipped: fewer than ", GO_MIN_GENES, " genes"), ""))
  write_csv(go_summary, file.path(OUT_DIR, "GO_regions_summary.csv"))
  print(go_summary)
}

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
message("Done. Results in: ", OUT_DIR)
