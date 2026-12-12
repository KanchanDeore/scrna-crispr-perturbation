# 04_mixscape.R: identify truly perturbed (KO) vs escaped (NP) cells and
# confirm knockdown of IFNGR1, JAK2, STAT1
library(Seurat)
library(ggplot2)
library(patchwork)
library(here)
set.seed(42)

eccite <- readRDS(here("data", "eccite_clustered.rds"))
DefaultAssay(eccite) <- "RNA"

# --- 1. Perturbation signature: each cell minus its 20 nearest NT neighbors ---
#     (neighbors found within the same replicate, removing batch/cell-cycle effects)
eccite <- CalcPerturbSig(eccite, assay = "RNA", slot = "data",
                         gd.class = "gene", nt.cell.class = "NT",
                         reduction = "pca", ndims = 40, num.neighbors = 20,
                         split.by = "replicate", new.assay.name = "PRTB")

# --- 2. PCA + UMAP on the perturbation signatures ---
DefaultAssay(eccite) <- "PRTB"
VariableFeatures(eccite) <- VariableFeatures(eccite[["RNA"]])
eccite <- ScaleData(eccite, do.scale = FALSE, do.center = TRUE)
eccite <- RunPCA(eccite, reduction.key = "prtbpca_", reduction.name = "prtbpca",
                 verbose = FALSE)
eccite <- RunUMAP(eccite, dims = 1:40, reduction = "prtbpca",
                  reduction.key = "prtbumap_", reduction.name = "prtbumap",
                  seed.use = 42)

# --- 3. Mixscape: classify each targeted cell as KO or NP ---
eccite <- RunMixscape(eccite, assay = "PRTB", slot = "scale.data",
                      labels = "gene", nt.class.name = "NT",
                      min.de.genes = 5, iter.num = 10, de.assay = "RNA",
                      verbose = FALSE, prtb.type = "KO")
print(table(eccite$mixscape_class.global))

# --- 4. KO fraction per target ---
tab <- table(eccite$gene, eccite$mixscape_class.global)
ko_frac <- data.frame(target = rownames(tab),
                      KO = tab[, "KO"], NP = tab[, "NP"], row.names = NULL)
ko_frac <- subset(ko_frac, target != "NT")
ko_frac$pct_KO <- round(100 * ko_frac$KO / (ko_frac$KO + ko_frac$NP), 1)
ko_frac <- ko_frac[order(-ko_frac$pct_KO), ]
print(ko_frac)
write.csv(ko_frac, here("results", "tables", "mixscape_ko_fraction.csv"), row.names = FALSE)

p_frac <- ggplot(ko_frac, aes(x = reorder(target, pct_KO), y = pct_KO)) +
  geom_col(fill = "firebrick") + coord_flip() +
  labs(x = NULL, y = "% of targeted cells classified KO",
       title = "Mixscape: perturbation efficiency by target") +
  theme_classic()
ggsave(here("results", "figures", "mixscape_ko_fraction.png"), p_frac,
       width = 6, height = 6, dpi = 300)

# --- 5. Knockdown check: target mRNA in KO vs NP vs NT ---
targets <- c("IFNGR1", "JAK2", "STAT1")
expr <- LayerData(eccite, assay = "RNA", layer = "data")
nt_cells <- colnames(eccite)[eccite$mixscape_class == "NT"]

kd <- do.call(rbind, lapply(targets, function(g) {
  ko_cells <- colnames(eccite)[eccite$mixscape_class == paste(g, "KO")]
  np_cells <- colnames(eccite)[eccite$mixscape_class == paste(g, "NP")]
  x_nt <- expr[g, nt_cells]; x_ko <- expr[g, ko_cells]; x_np <- expr[g, np_cells]
  data.frame(
    target = g, n_NT = length(nt_cells), n_KO = length(ko_cells), n_NP = length(np_cells),
    mean_NT = mean(x_nt), mean_KO = if (length(x_ko)) mean(x_ko) else NA,
    mean_NP = if (length(x_np)) mean(x_np) else NA,
    pct_expressing_NT = round(100 * mean(x_nt > 0), 1),
    pct_expressing_KO = if (length(x_ko)) round(100 * mean(x_ko > 0), 1) else NA,
    wilcox_p_KO_vs_NT = if (length(x_ko) > 1) wilcox.test(x_ko, x_nt)$p.value else NA
  )
}))
kd$pct_reduction_mean <- round(100 * (1 - kd$mean_KO / kd$mean_NT), 1)
print(kd)
write.csv(kd, here("results", "tables", "knockdown_check.csv"), row.names = FALSE)

kd_plots <- lapply(targets, function(g) {
  cls <- c("NT", paste(g, "NP"), paste(g, "KO"))
  cells <- colnames(eccite)[eccite$mixscape_class %in% cls]
  df <- data.frame(expr = expr[g, cells],
                   class = factor(eccite$mixscape_class[match(cells, colnames(eccite))],
                                  levels = cls))
  ggplot(df, aes(class, expr, fill = class)) +
    geom_violin(scale = "width") +
    geom_boxplot(width = 0.1, outlier.shape = NA, fill = "white") +
    labs(title = paste(g, "mRNA"), x = NULL, y = "log-normalized expression") +
    theme_classic() + theme(legend.position = "none")
})
ggsave(here("results", "figures", "knockdown_violins.png"), wrap_plots(kd_plots, ncol = 3),
       width = 12, height = 4, dpi = 300)

# --- 6. PD-L1 surface protein (ADT) by target, KO cells vs NT ---
eccite <- NormalizeData(eccite, assay = "ADT", normalization.method = "CLR", margin = 2)
cat("ADT features:", rownames(eccite[["ADT"]]), "\n")
adt <- LayerData(eccite, assay = "ADT", layer = "data")
keep <- eccite$mixscape_class.global %in% c("KO", "NT")
df_pd <- data.frame(PDL1 = adt["PDL1", keep], target = eccite$gene[keep])
p_pd <- ggplot(df_pd, aes(x = reorder(target, PDL1, median), y = PDL1)) +
  geom_boxplot(outlier.shape = NA, fill = "steelblue") + coord_flip() +
  labs(x = NULL, y = "PD-L1 protein (CLR)", title = "PD-L1 in Mixscape KO cells vs NT") +
  theme_classic()
ggsave(here("results", "figures", "pdl1_protein_by_target.png"), p_pd,
       width = 6, height = 7, dpi = 300)

# --- 7. UMAP on perturbation signatures ---
p_prtb <- DimPlot(eccite, reduction = "prtbumap", group.by = "mixscape_class.global",
                  cols = c(KO = "firebrick", NP = "grey70", NT = "black"), raster = TRUE) +
  ggtitle("Perturbation-signature UMAP")
ggsave(here("results", "figures", "prtb_umap_mixscape.png"), p_prtb,
       width = 7, height = 6, dpi = 300)

# --- 8. Functional check: PD-L1 protein in KO vs NT for each DE target ---
# CRISPR KO does not always reduce mRNA (it depends on nonsense-mediated decay),
# so we also test a downstream readout: IFN-gamma-induced PD-L1 surface protein.
pdl1_tab <- do.call(rbind, lapply(targets, function(g) {
  ko_cells <- colnames(eccite)[eccite$mixscape_class == paste(g, "KO")]
  data.frame(target = g,
             mean_PDL1_NT = mean(adt["PDL1", nt_cells]),
             mean_PDL1_KO = mean(adt["PDL1", ko_cells]),
             wilcox_p_PDL1_KO_vs_NT = wilcox.test(adt["PDL1", ko_cells],
                                                  adt["PDL1", nt_cells])$p.value)
}))
print(pdl1_tab)
write.csv(pdl1_tab, here("results", "tables", "pdl1_check.csv"), row.names = FALSE)

# --- Save cell labels for Step 5 (small; the full object is very large) ---
meta <- eccite[[]][, c("gene", "replicate", "mixscape_class",
                       "mixscape_class.global", "mixscape_class_p_ko")]
saveRDS(meta, here("data", "mixscape_meta.rds"))
print(p_frac)