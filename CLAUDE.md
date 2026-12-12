# CLAUDE.md: Project rules for Claude Code

## Project
Single-cell CRISPR knockout (Perturb-seq) analysis of THP-1 ECCITE-seq data
(Papalexi et al. 2021, SeuratData "thp1.eccite"). Goal: QC, clustering,
Mixscape knockdown confirmation, pseudobulk DESeq2, and pathway enrichment.

## Environment (do not change without asking)
- R 4.4.2, Seurat 5.4.0 (pinned on purpose; do NOT upgrade to Seurat 6)
- Bioconductor 3.20: DESeq2, clusterProfiler, fgsea, msigdbr, org.Hs.eg.db
- Must run on a laptop: avoid steps that need more than ~8 GB RAM
- Never run update.packages() or accept package upgrade prompts

## Data facts (verified from my run)
- 18,649 genes x 20,729 cells; 2,386 non-targeting (NT) controls
- Key metadata: gene (target), guide_ID, NT, crispr (NT/Perturbed),
  replicate (rep1/rep2/rep3), percent.mito, Phase
- DE targets: IFNGR1, JAK2, STAT1 vs NT
- Exclude low-count targets (SPI1, MYC) from DE

## Code structure
- Numbered scripts in R/: 00_install.R, 01_load_data.R, 02_qc.R, 03_cluster.R,
  04_mixscape.R, 05_deseq2.R, 06_pathways.R
- run_all.R runs 01-06 in order (each in a clean environment), then the tests
- Each script reads its input from data/ and writes outputs to data/ or results/
- Use here::here() for all paths; never use setwd() or absolute paths
- set.seed(42) before any random step (PCA, UMAP, clustering, Mixscape)
- Comment each section in plain language (I am new to single-cell analysis)

## Statistics
- Differential expression: pseudobulk (sum raw counts per target x replicate),
  DESeq2 with design ~ replicate + condition
- Never run DESeq2 on individual cells
- Multiple testing: Benjamini-Hochberg; significance = padj < 0.05
- Pathways: GO (clusterProfiler) and MSigDB Hallmark (fgsea), BH FDR < 0.05

## Outputs
- Figures: results/figures/ as PNG (300 dpi) with descriptive names
- Tables: results/tables/ as CSV
- Save sessionInfo() to results/sessionInfo.txt at the end of the pipeline
- data/ and *.rds are gitignored; never commit data files

## Testing (required)
- testthat tests in tests/testthat/; run with testthat::test_dir("tests/testthat")
- Required checks: targets are knocked down vs NT; padj values in [0, 1];
  expected output files exist; no NA gene names in DE results
- Every new script needs at least one test before committing
- Current suite: 67 tests across test-02-qc.R ... test-06-pathways.R; all must pass
- Biology checks encode verified findings: JAK2/STAT1 mRNA down in KO; IFNGR1
  validated by PD-L1 protein loss (its mRNA is not reduced); Hallmark IFN-gamma
  response NES < 0 at FDR < 0.05 in every KO

## Honesty rules
- Never invent or estimate results. Every number in README.md or anywhere
  else must come from an actual run and be traceable to a file in results/
- If a step fails, report the error; do not work around it silently

