#!/usr/bin/env Rscript
# Paired differential expression: after vs before neoadjuvant chemotherapy.
#
# Design: ~ patient + condition
#   Each of the 7 patients has one sample before and one after chemotherapy.
#   Including `patient` removes between-patient differences, so the
#   condition effect is estimated within each pair.
#
# Usage (from the repository root):
#   Rscript scripts/02_deseq2.R ncbi            # counts from scripts/01_get_ncbi_counts.R
#   Rscript scripts/02_deseq2.R featurecounts   # counts from the Snakemake pipeline

suppressPackageStartupMessages({
  library(DESeq2)
  library(tidyverse)
  library(pheatmap)
  library(ggrepel)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(limma)
})

args <- commandArgs(trailingOnly = TRUE)
source_type <- if (length(args) > 0) args[1] else "ncbi"
padj_cut <- 0.05
lfc_cut <- 1

out_dir <- "results/deseq2"
fig_dir <- "results/figures"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 1. Read sample sheet and counts --------------------------------------
samples <- read_tsv("config/samples.tsv", show_col_types = FALSE) %>%
  mutate(
    patient = factor(patient),
    condition = factor(condition, levels = c("pre", "post"))
  ) %>%
  column_to_rownames("sample")

if (source_type == "ncbi") {
  counts <- read_tsv("data/counts/ncbi_counts.tsv",
                     col_types = cols(gene_id = col_character(), .default = col_double())) %>%
    column_to_rownames("gene_id")
  id_type <- "ENTREZID"
} else if (source_type == "featurecounts") {
  fc <- read_tsv("results/counts/featureCounts.txt", comment = "#", show_col_types = FALSE)
  counts <- fc %>%
    select(-Chr, -Start, -End, -Strand, -Length) %>%
    mutate(Geneid = sub("\\..*$", "", Geneid)) %>%   # drop Ensembl version suffix
    distinct(Geneid, .keep_all = TRUE) %>%
    column_to_rownames("Geneid")
  colnames(counts) <- sub("\\.sorted\\.bam$", "", basename(colnames(counts)))
  id_type <- "ENSEMBL"
} else {
  stop("Unknown count source: ", source_type, " (use 'ncbi' or 'featurecounts')")
}

# Keep only complete pairs: drop samples missing from the count table and any
# patient left with a single sample (it adds nothing to a paired comparison).
samples <- samples[rownames(samples) %in% colnames(counts), , drop = FALSE]
complete <- names(which(table(samples$patient) == 2))
dropped <- rownames(samples)[!samples$patient %in% complete]
if (length(dropped) > 0) message("Dropped (no complete pair): ", paste(dropped, collapse = ", "))
samples <- droplevels(samples[samples$patient %in% complete, , drop = FALSE])
message("Analysing ", nlevels(samples$patient), " patient pairs (", nrow(samples), " samples)")

counts <- round(as.matrix(counts[, rownames(samples)]))
mode(counts) <- "integer"
min_group <- min(table(samples$condition))

# ---- 2. DESeq2 ---------------------------------------------------------------
dds <- DESeqDataSetFromMatrix(counts, colData = samples, design = ~ patient + condition)

# Keep genes with at least 10 reads in at least as many samples as the smaller group
keep <- rowSums(counts(dds) >= 10) >= min_group
dds <- dds[keep, ]
message("Genes tested after filtering: ", nrow(dds))

dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "post", "pre"), alpha = padj_cut)
res_shrunk <- lfcShrink(dds, coef = "condition_post_vs_pre", type = "apeglm")

# ---- 3. Annotate and save ---------------------------------------------------
ids <- rownames(res)
symbol <- mapIds(org.Hs.eg.db, keys = ids, keytype = id_type, column = "SYMBOL", multiVals = "first")
entrez <- if (id_type == "ENTREZID") ids else
  mapIds(org.Hs.eg.db, keys = ids, keytype = id_type, column = "ENTREZID", multiVals = "first")

de <- tibble(
  gene_id = ids,
  symbol = unname(symbol),
  entrez = unname(entrez),
  baseMean = res$baseMean,
  log2FC = res$log2FoldChange,
  log2FC_shrunk = res_shrunk$log2FoldChange,
  stat = res$stat,
  pvalue = res$pvalue,
  padj = res$padj
) %>%
  arrange(padj)

write_csv(de, file.path(out_dir, "DE_post_vs_pre.csv"))

sig <- de %>% filter(!is.na(padj), padj < padj_cut, abs(log2FC_shrunk) > lfc_cut)
summary_lines <- c(
  paste("Count source:", source_type),
  paste("Genes tested:", nrow(de)),
  paste0("Significant (padj < ", padj_cut, ", |shrunken log2FC| > ", lfc_cut, "): ", nrow(sig)),
  paste("  Up after chemotherapy:", sum(sig$log2FC_shrunk > 0)),
  paste("  Down after chemotherapy:", sum(sig$log2FC_shrunk < 0))
)
writeLines(summary_lines, file.path(out_dir, "summary.txt"))
writeLines(summary_lines)

vsd <- vst(dds, blind = FALSE)
write_csv(
  as_tibble(assay(vsd), rownames = "gene_id"),
  file.path(out_dir, "vst_counts.csv")
)
saveRDS(dds, file.path(out_dir, "dds.rds"))

# ---- 4. Figures -------------------------------------------------------------
theme_set(theme_bw(base_size = 12))
cond_cols <- c(pre = "#3B7EA1", post = "#C4452F")

# PCA on VST counts: before and after removing the patient effect
pca_plot <- function(mat, title, file) {
  pc <- prcomp(t(mat[order(apply(mat, 1, var), decreasing = TRUE)[1:500], ]))
  var_exp <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  df <- as_tibble(pc$x[, 1:2], rownames = "sample") %>%
    left_join(rownames_to_column(as.data.frame(samples), "sample"), by = "sample")
  p <- ggplot(df, aes(PC1, PC2, colour = condition)) +
    geom_line(aes(group = patient), colour = "grey70") +
    geom_point(size = 3) +
    geom_text_repel(aes(label = patient), size = 3.5, show.legend = FALSE) +
    scale_colour_manual(values = cond_cols) +
    labs(title = title, x = paste0("PC1 (", var_exp[1], "%)"), y = paste0("PC2 (", var_exp[2], "%)"))
  ggsave(file, p, width = 6, height = 5, dpi = 300)
}
pca_plot(assay(vsd), "PCA of VST counts (top 500 variable genes)", file.path(fig_dir, "pca.png"))
mat_nopatient <- removeBatchEffect(assay(vsd), batch = samples$patient,
                                   design = model.matrix(~ condition, samples))
pca_plot(mat_nopatient, "PCA after removing patient effect", file.path(fig_dir, "pca_patient_removed.png"))

# Volcano plot
vol <- de %>%
  filter(!is.na(padj)) %>%
  mutate(group = case_when(
    padj < padj_cut & log2FC_shrunk > lfc_cut ~ "Up after chemo",
    padj < padj_cut & log2FC_shrunk < -lfc_cut ~ "Down after chemo",
    TRUE ~ "Not significant"
  ))
top_labels <- vol %>% filter(group != "Not significant", !is.na(symbol)) %>% slice_min(padj, n = 15)
p_vol <- ggplot(vol, aes(log2FC_shrunk, -log10(padj), colour = group)) +
  geom_point(size = 1, alpha = 0.6) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", colour = "grey50") +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dashed", colour = "grey50") +
  geom_text_repel(data = top_labels, aes(label = symbol), size = 3, colour = "black", max.overlaps = 20) +
  scale_colour_manual(values = c("Up after chemo" = "#C4452F", "Down after chemo" = "#3B7EA1",
                                 "Not significant" = "grey75")) +
  labs(title = "After vs before chemotherapy (paired)", x = "Shrunken log2 fold change",
       y = "-log10 adjusted p-value", colour = NULL)
ggsave(file.path(fig_dir, "volcano.png"), p_vol, width = 7, height = 6, dpi = 300)

# Heatmap of the top 50 genes (z-scores of patient-corrected VST counts)
top50 <- de %>% filter(!is.na(padj)) %>% slice_min(padj, n = 50)
hm <- mat_nopatient[top50$gene_id, ]
rownames(hm) <- coalesce(top50$symbol, top50$gene_id)
ann <- as.data.frame(samples[, c("condition", "patient")])
png(file.path(fig_dir, "heatmap_top50.png"), width = 7, height = 10, units = "in", res = 300)
pheatmap(t(scale(t(hm))), annotation_col = ann, show_colnames = TRUE,
         annotation_colors = list(condition = cond_cols),
         main = "Top 50 genes, z-scored (patient effect removed)", fontsize_row = 7)
dev.off()

# MA plot
png(file.path(fig_dir, "ma_plot.png"), width = 6, height = 5, units = "in", res = 300)
plotMA(res_shrunk, ylim = c(-5, 5), main = "MA plot (apeglm-shrunken)")
dev.off()

message("Done. Results in ", out_dir, ", figures in ", fig_dir)
