# How does chemotherapy change the ovarian cancer transcriptome?

A reproducible, paired bulk RNA-Seq analysis of ovarian cancer cells collected **before and after neoadjuvant platinum-based chemotherapy** from the same 7 patients.

> I first worked with this dataset in my B.Tech Biotechnology capstone at the Cancer Institute (WIA), Chennai (2025), using Galaxy. This repository is a fresh, independent re-analysis written in 2026 as scripted, version-controlled code: a Snakemake pipeline from raw reads to counts, then paired DESeq2 and enrichment analysis in R. It uses only public data, and the results below come from this code, not from the original thesis.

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

*Current results use NCBI's processed counts for 6 complete patient pairs (Option A). Results from the full pipeline will be added.*

**Key findings**

- **The response to chemotherapy differs a lot between patients.** Two patients (P3, P5) shift strongly along PC1, which explains 55% of the variance; the others change much less. P3 later relapsed.
- **40 genes change significantly** after chemotherapy (padj < 0.05, |log2FC| > 1): 28 up, 12 down, out of 17,064 genes tested.
- **Up after chemotherapy:** metallothioneins (*MT2A*, *MT1L*, *MT1X*), which can bind platinum drugs; the cystine transporter *SLC7A11*; the chemokines *CXCL1/2/3*; and *PLAU*, *TGFB2* and *HMGA2*.
- **Pathways (Hallmark GSEA):** the strongest enrichment after chemotherapy is in cell-cycle and proliferation programs (E2F targets, G2M checkpoint, MYC targets), followed by TNF-α/NF-κB signalling, mTORC1 and **DNA repair**. This agrees with the original study, which reported higher DNA repair and cell-cycle activity in surviving cells.

| PCA: each line joins one patient's samples | Volcano plot |
|---|---|
| ![PCA](results/figures/pca.png) | ![Volcano](results/figures/volcano.png) |

![Hallmark GSEA](results/figures/gsea_hallmark.png)

More figures (heatmap, MA plot, GO enrichment) are in [`results/figures`](results/figures). The full gene table is in [`results/deseq2/DE_post_vs_pre.csv`](results/deseq2/DE_post_vs_pre.csv).

**Comparison with my 2025 thesis.** My B.Tech analysis combined this dataset with PRJNA1010737 (cancer cells incubated with ascitic fluid from before and after chemotherapy). It used a stricter cut-off (|log2FC| > 2) and Enrichr. It highlighted extracellular-matrix remodelling and EMT genes (*COL11A1*, *POSTN*, *THBS2*, *VCAN*, *FAP*) as up after chemotherapy. This re-analysis of PRJNA1010738 alone, with a paired design and GSEA, instead finds the strongest signal in cell-cycle and DNA-repair programs. The differences in datasets, design and thresholds probably explain much of the gap. Adding PRJNA1010737 to this pipeline is a planned next step.

**Limitations.** Six pairs is a small sample and the response is heterogeneous. The cells are primary cultures, not tumour tissue. The changes are associations: they suggest, but do not show, mechanisms of resistance. GO over-representation rests on only 2–3 genes per term and is reported in the tables but not interpreted.

## How to run

### Option A: quick start on a laptop (from NCBI counts)

NCBI's processed count table leaves out one sample (GSM7745495, patient 6 after chemotherapy), so this route analyses the **6 complete pairs**. Option B processes all 7 pairs from the raw reads.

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
