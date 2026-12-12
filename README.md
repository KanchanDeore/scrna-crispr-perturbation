<h1 align="center">Which CRISPR knockouts actually worked?</h1>
<h3 align="center">Single-cell CRISPR perturbation analysis of the IFN-γ → JAK/STAT → PD-L1 pathway</h3>

<p align="center">
  <img src="https://img.shields.io/badge/R-4.4.2-276DC3?logo=r&logoColor=white" alt="R 4.4.2">
  <img src="https://img.shields.io/badge/Seurat-5.4.0-6A5ACD" alt="Seurat 5.4.0">
  <img src="https://img.shields.io/badge/Bioconductor-3.20-1A81C2" alt="Bioconductor 3.20">
  <img src="https://img.shields.io/badge/DESeq2-pseudobulk-orange" alt="DESeq2 pseudobulk">
  <img src="https://img.shields.io/badge/tests-67%20passing-brightgreen" alt="67 tests passing">
</p>

<p align="center">
  <b>20,721 cells</b> · <b>25 CRISPR targets</b> · <b>RNA + surface protein</b> · <b>6-step tested R pipeline</b>
</p>

---

## TL;DR

> - **Most guide-carrying cells showed no knockout effect.** Mixscape classified only **5,105 of 18,335** targeted cells (28%) as true knockouts; the rest looked like controls (escaped editing, or no detectable effect).
> - **Knockdown confirmed two ways.** JAK2 and STAT1 mRNA fell **about 85%**. IFNGR1 mRNA did **not** change, yet its KO cells lost IFN-γ-induced **PD-L1 protein** (p ≈ 10⁻³⁰³), so the receptor is functionally gone.
> - **One shared signature.** Pseudobulk DESeq2 found **1,892–2,055 DE genes per knockout**. In all three, the #1 suppressed pathway is the **Hallmark interferon-γ response** (NES −2.8 to −3.0, FDR ≤ 3 × 10⁻⁴³).

---

## 1 · The goal

THP-1 monocytes were stimulated with IFN-γ, the signal that tells immune cells to switch on
antiviral and antigen-presentation programs and to raise the immune checkpoint **PD-L1**.
Before that, each cell received one CRISPR guide against one of 25 genes, many of them in
the IFN-γ pathway (Papalexi et al., *Nature Genetics* 2021).

**My goal:** determine which knockouts truly happened, confirm them, and measure what
losing **IFNGR1** (the receptor), **JAK2** (the kinase), or **STAT1** (the transcription
factor) does to the cell.

```mermaid
flowchart LR
    G["IFN-γ"] --> R["IFNGR1<br/>receptor"] --> J["JAK2<br/>kinase"] --> S["STAT1<br/>transcription factor"] --> T["Target genes<br/>PD-L1, GBP1, CXCL10,<br/>HLA class II"]
    style R fill:#fde2e2,stroke:#c0392b
    style J fill:#fde2e2,stroke:#c0392b
    style S fill:#fde2e2,stroke:#c0392b
```
<p align="center"><sub>Red = genes knocked out and analyzed in depth here.</sub></p>

---

## 2 · The problem: four traps in single-cell CRISPR data

| Trap | Why it matters | How I handled it |
|---|---|---|
| **Cells cluster by batch, not biology** | Replicate and cell cycle can drown out the knockout signal | Quantified the confounding, then used matched-control perturbation signatures |
| **Guides don't always edit** | A cell can carry a guide and still be unperturbed ("escaped") | Mixscape separates true KO from non-perturbed (NP) cells |
| **A knockout doesn't always lower mRNA** | A frameshift can leave the transcript intact | Validated knockdown with **protein** (PD-L1) as well as mRNA |
| **Cells are not independent replicates** | Testing 20,000 cells as replicates inflates p-values | **Pseudobulk**: sum counts per replicate, then DESeq2 |

---

## 3 · The approach

```mermaid
flowchart LR
    A["Load<br/>20,729 cells<br/>RNA + protein + guides"] --> B["QC<br/>20,721 cells"]
    B --> C["Cluster + UMAP<br/>8 clusters"]
    C --> D["Mixscape<br/>5,105 true KOs"]
    D --> E["Pseudobulk DESeq2<br/>3 KO vs 3 NT per target"]
    E --> F["GSEA + GO<br/>BH FDR < 0.05"]
    style D fill:#e8f4fd,stroke:#2980b9
    style E fill:#e8f4fd,stroke:#2980b9
```

| # | Script | What it does | Why |
|---|---|---|---|
| 1 | `01_load_data.R` | Load ECCITE-seq (RNA, ADT, HTO, GDO), convert to Seurat v5 | One object, four measurements per cell |
| 2 | `02_qc.R` | QC metrics, hashtag/guide singlet checks, filtering | Remove damaged cells and doublets |
| 3 | `03_cluster.R` | Normalize, 2,000 variable genes, 40 PCs, clustering, UMAP | Ask: does the data separate by knockout? |
| 4 | `04_mixscape.R` | Perturbation signatures, KO/NP classification, mRNA + protein knockdown checks | Keep only cells that were truly perturbed |
| 5 | `05_deseq2.R` | Pseudobulk counts per target × replicate; DESeq2 `~ replicate + condition` | Statistically sound differential expression |
| 6 | `06_pathways.R` | fgsea on MSigDB Hallmark; clusterProfiler GO BP | Turn gene lists into biology |

---

## 4 · Results

### Finding 1: the data was clean, so QC was about verifying, not rescuing

The published object was already filtered (minimum 1,039 genes per cell, maximum 9.99%
mitochondrial reads). Hashtags assigned every cell to one sample (0 doublets or negatives), and
all 20,729 cells carried exactly one guide. I removed 8 cells with 0% mitochondrial reads (a technical artifact),
leaving **20,721 cells**, median 3,293 genes and 11,818 UMIs per cell.

### Finding 2: standard clustering mostly finds batch and cell cycle

<img src="results/figures/umap_confounders.png" width="100%">

| What drives the cluster | Clusters | Evidence |
|---|---|---|
| Replicate (batch) | 0, 1, 4 | cluster 1 is 89% rep1 (expected ~45%) |
| Cell cycle | 5, 6 | 84% G2M; 96% S phase |
| **CRISPR knockout** | **3 only** | **93% IFN-γ pathway KOs** |

**Only 1 of 8 clusters reflects the perturbation.** That's why a dedicated method is needed.

### Finding 3: Mixscape finds the real knockouts

Each cell is compared with its 20 most similar **non-targeting control** cells from the
same replicate, which cancels batch and cell-cycle effects. Cells whose remaining signal
looks like controls are labeled *escaped* (NP).

<p align="center">
  <img src="results/figures/mixscape_ko_fraction.png" width="48%">
  <img src="results/figures/prtb_umap_mixscape.png" width="48%">
</p>

**5,105 KO cells** across **11 of 25 targets**: JAK2 78.2%, STAT1 75.4%, IFNGR1 72.6% of targeted cells.

### Finding 4: knockdown confirmed at the RNA *and* protein level

<img src="results/figures/knockdown_violins.png" width="100%">

| Target | KO cells | Target mRNA (KO vs NT) | PD-L1 protein (NT → KO) |
|---|---|---|---|
| JAK2 | 801 | **−84.9%** · p = 7.8 × 10⁻²²⁸ | 1.21 → 0.78 · p = 5.6 × 10⁻²⁷⁷ |
| STAT1 | 334 | **−85.1%** · p = 2.0 × 10⁻¹⁸⁵ | 1.21 → 0.81 · p = 1.1 × 10⁻¹²³ |
| IFNGR1 | 971 | −0.3% · p = 0.37 (n.s.) | 1.21 → **0.80** · p = 4.5 × 10⁻³⁰³ |

> **The IFNGR1 twist.** The mRNA is still there, but the receptor doesn't work: PD-L1 can't be
> induced. That fits a frameshift edit that escapes nonsense-mediated decay. Rather than
> assume every knockout lowers mRNA, the test suite checks **mRNA** for JAK2/STAT1 and
> **protein function** for all three.

<details>
<summary><b>See PD-L1 protein across all targets</b></summary>
<br>
<img src="results/figures/pdl1_protein_by_target.png" width="60%">
</details>

### Finding 5: about 2,000 genes change when the pathway is cut

Pseudobulk = 3 KO samples + 3 NT samples per target, analyzed like bulk RNA-seq.

<img src="results/figures/deseq2_volcano.png" width="100%">

| Target | Genes tested | DE genes (padj < 0.05) | Up / Down | Target gene itself |
|---|---|---|---|---|
| IFNGR1 | 12,618 | **1,892** | 605 / 1,287 | log2FC −0.04 (n.s.) |
| JAK2 | 12,539 | **2,055** | 713 / 1,342 | log2FC −3.38 · padj 6 × 10⁻⁹⁴ |
| STAT1 | 12,427 | **1,979** | 744 / 1,235 | log2FC −4.51 · padj 7 × 10⁻¹⁵¹ |

The top losers are classic IFN-γ targets: *GBP1, IRF1, WARS, CXCL10, TAP1, CD74* and
HLA class II genes. *CXCL10* falls **6.4 log2 units** (about 84-fold) in STAT1 KO cells.

<details>
<summary><b>Quality check: pseudobulk sample PCA and MA plots</b></summary>
<br>
<img src="results/figures/deseq2_sample_pca.png" width="100%">
PC1 (82–89% of variance) separates KO from NT; PC2 separates replicates, which is why
<code>replicate</code> is in the DESeq2 design.
<br><br>
<img src="results/figures/deseq2_MA.png" width="100%">
</details>

### Finding 6: the interferon-γ program shuts down, and proliferation turns on

<p align="center">
  <img src="results/figures/hallmark_gsea_dotplot.png" width="55%">
</p>

| Target | Hallmark sets (FDR < 0.05) | IFN-γ response NES | FDR |
|---|---|---|---|
| IFNGR1 | 22 | −2.77 | 8.9 × 10⁻⁴⁵ |
| JAK2 | 24 | −2.78 | 3.0 × 10⁻⁴³ |
| STAT1 | 23 | **−3.00** | 4.9 × 10⁻⁴⁹ |

- **Down:** IFN-γ and IFN-α response, complement, allograft rejection, TNF-α/NF-κB, IL-6/JAK/STAT3.
  GO: *adaptive immune response*, *response to virus*, *antigen processing and presentation*.
- **Up:** E2F and MYC targets in all three knockouts (E2F NES +3.06 in STAT1 KO); G2M checkpoint in JAK2 and STAT1.
  GO: *DNA replication* is the top up-regulated term in JAK2 and STAT1 KO.
  IFN-γ normally slows the cell cycle, so removing the brake releases proliferation.

<details>
<summary><b>GO Biological Process: top terms for down-regulated genes</b></summary>
<br>
<img src="results/figures/go_bp_down_dotplot.png" width="100%">
</details>

---

## 5 · What this means

1. **Three different knockouts, one outcome.** Cutting the pathway at the receptor, the kinase,
   or the transcription factor collapses the same IFN-γ program, strong evidence that the
   effects are on-target.
2. **STAT1 has the strongest effect** on every measure, which fits its role as the factor that
   directly switches on these genes.
3. **Don't trust a single readout.** IFNGR1 would look like a failed knockout on mRNA alone;
   protein data shows it worked.

---

## 6 · Engineering: built to be trusted

| Practice | Implementation |
|---|---|
| **Automated tests** | 67 `testthat` checks: QC thresholds, knockdown by mRNA and protein, 3 KO + 3 NT pseudobulk design, valid padj, no missing gene names, IFN-γ suppression in every KO |
| **Reproducibility** | `set.seed(42)` everywhere; Mixscape gave identical counts on rerun; `results/sessionInfo.txt`; one-command `run_all.R` |
| **Traceable numbers** | Every result reported here comes from a CSV in `results/tables/`, audited with Claude Code against the README (script parameters such as 40 PCs are set in the scripts) |
| **AI-assisted, human-verified** | Developed with AI assistance (Claude). `CLAUDE.md` sets the rules the assistant must follow: statistical design, FDR cutoff, required tests, and no result unless it comes from an actual run. I reviewed, ran, and tested all code. |

---

## 7 · Run it yourself

Requires R ≥ 4.4 and about 8 GB of RAM.

```bash
git clone https://github.com/KanchanDeore/scrna-crispr-perturbation.git
cd scrna-crispr-perturbation
```
```r
source("R/00_install.R")   # once, about 15 min
source("run_all.R")        # full pipeline + 67 tests, about 10-15 min
```
The dataset downloads automatically through SeuratData.

<details>
<summary><b>Repository structure</b></summary>

```
R/                 00_install.R, 01_load_data.R ... 06_pathways.R
tests/testthat/    one test file per analysis step (67 tests)
results/figures/   all plots (PNG, 300 dpi)
results/tables/    every number reported here (CSV)
results/sessionInfo.txt
run_all.R          full pipeline + tests in one command
CLAUDE.md          project rules for AI-assisted development
data/              created locally; gitignored (large .rds files)
```
</details>

---

## 8 · Limitations and next steps

- The published object was pre-filtered. Hashtags remove between-sample doublets, not doublets from the same sample.
- 14 of 25 targets showed no detectable Mixscape knockouts, possibly weak transcriptional effects rather than failed editing.
- Pseudobulk DE uses 3 replicates per group and covers 3 of the 11 detectable targets.
- **Next:** extend DE to all 11 detectable targets, compare KO signatures to each other, and use the protein data
  to separate transcriptional from post-transcriptional regulators of PD-L1 (e.g., CMTM6, CUL3).

---

**Data:** Papalexi E, Mimitou EP, Butler AW, et al. Characterizing the molecular regulation of
inhibitory immune checkpoints with multimodal single-cell screens. *Nature Genetics* 53, 322–331 (2021).
https://doi.org/10.1038/s41588-021-00778-2

<p align="center"><sub>Built by <a href="https://github.com/KanchanDeore">Kanchan Deore</a> · MS Bioinformatics, Northeastern University</sub></p>
