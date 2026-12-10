# How does chemotherapy change the ovarian cancer transcriptome?

A reproducible, paired bulk RNA-Seq analysis of ovarian cancer cells collected **before and after neoadjuvant platinum-based chemotherapy** from the same 7 patients.

> Based on my B.Tech Biotechnology capstone at the Cancer Institute (WIA), Chennai (2025), originally run in Galaxy. This repository re-implements the analysis as scripted, version-controlled code: a Snakemake pipeline from raw reads to counts, then paired DESeq2 and enrichment analysis in R.

## Data

| | |
|---|---|
| BioProject | [PRJNA1010738](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1010738) |
| GEO | [GSE241908](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE241908) |
| Samples | 14: 7 patients × (before, after) chemotherapy |
| Material | Primary cultures of high-grade serous ovarian cancer cells from ascites |
| Sequencing | Illumina HiSeq 2500, paired-end, ~35 GB of reads in total |
| Original study | Shender VO *et al.* (2024) *Nat Commun* 15:5237, [PMID 38898005](https://pubmed.ncbi.nlm.nih.gov/38898005/) |

The sample sheet with SRA run IDs, GEO IDs and pairing is in [`config/samples.tsv`](config/samples.tsv).

## Methods

```
SRA reads ─► FastQC ─► Trimmomatic ─► FastQC ─► HISAT2 (GRCh38) ─► SAMtools ─► featureCounts
                                                                                    │
                       MultiQC report ◄── all QC and alignment logs                 ▼
                                                    DESeq2: ~ patient + condition (paired)
                                                                                    │
                                                  GO over-representation + Hallmark GSEA
```

- **Paired design.** `~ patient + condition` compares each patient's post-chemotherapy sample with their own pre-chemotherapy sample, which removes the large differences between individuals.
- **Filtering.** Genes with at least 10 reads in at least 7 samples are kept.
- **Effect sizes.** Log2 fold changes are shrunk with `apeglm`. Significance is padj < 0.05 and |log2FC| > 1.
- **Enrichment.** GO Biological Process over-representation (clusterProfiler), with all tested genes as background. GSEA on MSigDB Hallmark sets, ranked by the DESeq2 Wald statistic.

## Results

*Analysis in progress.* Figures (PCA, volcano plot, heatmap, enrichment) and key findings will be added here.

## How to run

### Option A: quick start on a laptop (from NCBI counts)

```bash
conda env create -f envs/analysis.yml
conda activate ovca-rnaseq-analysis
Rscript scripts/01_get_ncbi_counts.R     # downloads gene counts (~1 MB)
Rscript scripts/02_deseq2.R ncbi         # differential expression + figures
Rscript scripts/03_enrichment.R          # GO and Hallmark enrichment
```

### Option B: full pipeline from raw reads (HPC cluster recommended)

```bash
conda env create -f envs/pipeline.yml
conda activate ovca-rnaseq-pipeline

# Reference files (Ensembl GRCh38; chromosome names match the prebuilt index)
mkdir -p reference resources
wget -P reference https://genome-idx.s3.amazonaws.com/hisat/grch38_genome.tar.gz
tar -xzf reference/grch38_genome.tar.gz -C reference
wget -O - https://ftp.ensembl.org/pub/release-110/gtf/homo_sapiens/Homo_sapiens.GRCh38.110.gtf.gz \
  | gunzip > reference/Homo_sapiens.GRCh38.110.gtf
cp "$CONDA_PREFIX/share/trimmomatic/adapters/TruSeq3-PE-2.fa" resources/

snakemake -n                 # dry run: check the jobs
snakemake --cores 8          # run
Rscript scripts/02_deseq2.R featurecounts
```

Adjust paths, threads and library strandedness in [`config/config.yaml`](config/config.yaml).

## Repository layout

```
config/      sample sheet and pipeline settings
workflow/    Snakefile (reads → counts)
envs/        conda environments
scripts/     R scripts: counts download, DESeq2, enrichment
results/     figures, DE tables and summaries (large files are git-ignored)
```

## Author

**Jagalaxmy Moorthy** · MSc Bioinformatics, Saarland University · [GitHub](https://github.com/jagalaxmy-moorthy)
