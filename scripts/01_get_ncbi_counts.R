#!/usr/bin/env Rscript
# Download NCBI-generated raw gene counts for GSE241908 (GRCh38.p13, Entrez gene IDs).
#
# This lets you run the differential expression analysis on a laptop
# without downloading the ~35 GB of raw reads. The Snakemake pipeline
# produces an equivalent table (results/counts/featureCounts.txt) from FASTQ.
#
# Usage (from the repository root):  Rscript scripts/01_get_ncbi_counts.R

suppressPackageStartupMessages(library(readr))

url <- paste0(
  "https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts",
  "&acc=GSE241908&format=file&file=GSE241908_raw_counts_GRCh38.p13_NCBI.tsv.gz"
)
dir.create("data/counts", recursive = TRUE, showWarnings = FALSE)
gz <- "data/counts/GSE241908_raw_counts_GRCh38.p13_NCBI.tsv.gz"

if (!file.exists(gz)) {
  message("Downloading NCBI counts ...")
  download.file(url, gz, mode = "wb")
}

counts <- read_tsv(gz, col_types = cols(GeneID = col_character(), .default = col_double()))
samples <- read_tsv("config/samples.tsv", show_col_types = FALSE)

# Columns are GEO sample IDs (GSM...); rename them to readable sample names.
# NCBI's processed table does not include every sample (GSM7745495, patient 6
# after chemotherapy, is absent), so keep only the samples that are present.
missing <- setdiff(samples$geo, colnames(counts))
if (length(missing) > 0) {
  warning("Not in NCBI count table, skipped: ",
          paste(samples$sample[samples$geo %in% missing], collapse = ", "))
  samples <- samples[!samples$geo %in% missing, ]
}

counts <- counts[, c("GeneID", samples$geo)]
colnames(counts) <- c("gene_id", samples$sample)

write_tsv(counts, "data/counts/ncbi_counts.tsv")
message("Wrote data/counts/ncbi_counts.tsv: ", nrow(counts), " genes x ", ncol(counts) - 1, " samples")
