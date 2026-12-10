#!/usr/bin/env Rscript
# Functional enrichment of the post- vs pre-chemotherapy results.
#   1. Over-representation (GO Biological Process) for up- and down-regulated genes
#   2. GSEA on MSigDB Hallmark gene sets, ranked by the DESeq2 Wald statistic
#
# Usage (from the repository root, after 02_deseq2.R):  Rscript scripts/03_enrichment.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(clusterProfiler)
  library(enrichplot)
  library(org.Hs.eg.db)
  library(msigdbr)
})

padj_cut <- 0.05
lfc_cut <- 1
out_dir <- "results/enrichment"
fig_dir <- "results/figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

de <- read_csv("results/deseq2/DE_post_vs_pre.csv", show_col_types = FALSE) %>%
  filter(!is.na(entrez), !is.na(padj)) %>%
  mutate(entrez = as.character(entrez)) %>%
  distinct(entrez, .keep_all = TRUE)

universe <- de$entrez
up <- de %>% filter(padj < padj_cut, log2FC_shrunk > lfc_cut) %>% pull(entrez)
down <- de %>% filter(padj < padj_cut, log2FC_shrunk < -lfc_cut) %>% pull(entrez)
message("Up: ", length(up), " genes, down: ", length(down), " genes")

# ---- 1. GO Biological Process over-representation ---------------------------
run_go <- function(genes, label) {
  if (length(genes) < 10) {
    message("Fewer than 10 genes for '", label, "', skipping GO.")
    return(invisible(NULL))
  }
  ego <- enrichGO(genes, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP",
                  universe = universe, pAdjustMethod = "BH", qvalueCutoff = 0.05,
                  readable = TRUE)
  write_csv(as_tibble(ego@result), file.path(out_dir, paste0("GO_BP_", label, ".csv")))
  if (nrow(as.data.frame(ego)) > 0) {
    p <- dotplot(ego, showCategory = 15) + ggtitle(paste("GO BP:", label, "after chemotherapy"))
    ggsave(file.path(fig_dir, paste0("go_bp_", label, ".png")), p, width = 8, height = 7, dpi = 300)
  }
}
run_go(up, "up")
run_go(down, "down")

# ---- 2. GSEA on Hallmark gene sets ------------------------------------------
hallmark <- tryCatch(
  msigdbr(species = "Homo sapiens", collection = "H"),   # msigdbr >= 10
  error = function(e) msigdbr(species = "Homo sapiens", category = "H")
) %>%
  transmute(term = gs_name, gene = as.character(ncbi_gene))

ranks <- de %>% filter(!is.na(stat)) %>% arrange(desc(stat))
gene_list <- setNames(ranks$stat, ranks$entrez)

gsea <- GSEA(gene_list, TERM2GENE = hallmark, pvalueCutoff = 0.05, seed = TRUE)
write_csv(as_tibble(gsea@result), file.path(out_dir, "GSEA_hallmark.csv"))

if (nrow(as.data.frame(gsea)) > 0) {
  p <- dotplot(gsea, showCategory = 20, split = ".sign") +
    facet_grid(. ~ .sign) +
    ggtitle("Hallmark GSEA: after vs before chemotherapy")
  ggsave(file.path(fig_dir, "gsea_hallmark.png"), p, width = 11, height = 7, dpi = 300)
}

message("Done. Tables in ", out_dir, ", figures in ", fig_dir)
