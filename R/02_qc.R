# 02_qc.R: Step 2a. Inspect quality-control metrics before filtering
library(Seurat)
library(ggplot2)
library(patchwork)
library(here)

eccite <- readRDS(here("data", "eccite_raw.rds"))

# --- Mitochondrial %: recompute and compare with the stored column ---
n_mt <- sum(grepl("^MT-", rownames(eccite)))
cat("Mitochondrial genes found:", n_mt, "\n")
eccite[["percent.mt"]] <- PercentageFeatureSet(eccite, pattern = "^MT-", assay = "RNA")
cat("Difference vs stored percent.mito:\n")
print(summary(eccite$percent.mt - eccite$percent.mito))

# --- Distribution of each metric (percentiles) ---
qc <- eccite[[]][, c("nFeature_RNA", "nCount_RNA", "percent.mt")]
print(round(sapply(qc, quantile,
                   probs = c(0, 0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99, 1)), 1))

# --- QC plots, split by replicate ---
p_vln <- VlnPlot(eccite, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                 group.by = "replicate", pt.size = 0, ncol = 3)
p_sc1 <- FeatureScatter(eccite, "nCount_RNA", "nFeature_RNA",
                        group.by = "replicate", raster = TRUE)
p_sc2 <- FeatureScatter(eccite, "nCount_RNA", "percent.mt",
                        group.by = "replicate", raster = TRUE)

ggsave(here("results", "figures", "qc_violin_before.png"),  p_vln,
       width = 12, height = 4, dpi = 300)
ggsave(here("results", "figures", "qc_scatter_before.png"), p_sc1 + p_sc2,
       width = 12, height = 5, dpi = 300)

print(p_vln)

# ===================== Step 2b: Filter cells =====================
# The published object was already filtered by the authors
# (>= ~1,000 genes per cell, <= 10% mito), demultiplexed with hashtags,
# and restricted to cells carrying exactly one guide. Here we confirm
# those limits and remove cells with 0% mito reads (every intact cell
# expresses mitochondrial genes, so 0% indicates a technical artifact).

min_genes <- 1000
max_mt    <- 10

n_before <- ncol(eccite)
stopifnot(all(eccite$guide_ID.global == "Singlet"))   # one guide per cell

keep <- eccite$nFeature_RNA >= min_genes &
  eccite$percent.mt   >  0 &
  eccite$percent.mt   <= max_mt
eccite_qc <- subset(eccite, cells = colnames(eccite)[keep])
n_after <- ncol(eccite_qc)

# Summary table: these are the numbers that go in the README
qc_summary <- data.frame(
  cells_before      = n_before,
  cells_after       = n_after,
  cells_removed     = n_before - n_after,
  removed_zero_mito = sum(eccite$percent.mt == 0),
  min_genes         = min_genes,
  max_percent_mt    = max_mt,
  median_genes      = median(eccite_qc$nFeature_RNA),
  median_umis       = median(eccite_qc$nCount_RNA),
  # Evidence the published object was already filtered / demultiplexed
  raw_min_genes            = min(eccite$nFeature_RNA),
  raw_max_percent_mt       = round(max(eccite$percent.mt), 2),
  n_hto_doublet_or_negative = sum(grepl("Doublet|Negative", eccite$MULTI_classification.global)),
  n_cells_one_guide        = sum(eccite$guide_ID.global == "Singlet")
)
print(qc_summary)
write.csv(qc_summary, here("results", "tables", "qc_summary.csv"), row.names = FALSE)

# Cells per DE target per replicate after QC
print(table(eccite_qc$gene, eccite_qc$replicate)[c("NT", "IFNGR1", "JAK2", "STAT1"), ])

# After-QC violin plot
p_after <- VlnPlot(eccite_qc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                   group.by = "replicate", pt.size = 0, ncol = 3)
ggsave(here("results", "figures", "qc_violin_after.png"), p_after,
       width = 12, height = 4, dpi = 300)

saveRDS(eccite_qc, here("data", "eccite_qc.rds"))
rm(eccite); invisible(gc())   # free memory: keep only the filtered object
