# 03_cluster.R: normalize, variable genes, PCA, clustering, UMAP
# Question: do cells cluster by CRISPR target, or by technical/biological
# confounders (replicate, cell cycle)?
library(Seurat)
library(ggplot2)
library(patchwork)
library(here)
set.seed(42)

eccite <- readRDS(here("data", "eccite_qc.rds"))

# --- 1-3. Normalize, find variable genes, scale ---
eccite <- NormalizeData(eccite, assay = "RNA")           # log(counts/total * 1e4 + 1)
eccite <- FindVariableFeatures(eccite, selection.method = "vst", nfeatures = 2000)
eccite <- ScaleData(eccite)                              # scales the 2,000 variable genes

# --- 4. PCA ---
eccite <- RunPCA(eccite, npcs = 40, verbose = FALSE)
p_elbow <- ElbowPlot(eccite, ndims = 40)
ggsave(here("results", "figures", "pca_elbow.png"), p_elbow, width = 6, height = 4, dpi = 300)

# --- 5. Cluster and UMAP (same 40 PCs as the Mixscape vignette) ---
eccite <- FindNeighbors(eccite, dims = 1:40)
eccite <- FindClusters(eccite, resolution = 0.5, random.seed = 42)
eccite <- RunUMAP(eccite, dims = 1:40, seed.use = 42)
cat("Number of clusters:", length(levels(eccite$seurat_clusters)), "\n")

# Label cells by target group for plotting
ifng_pathway <- c("IFNGR1", "IFNGR2", "JAK2", "STAT1")
eccite$target_group <- ifelse(eccite$gene == "NT", "NT control",
                              ifelse(eccite$gene %in% ifng_pathway, "IFNG pathway KO", "Other KO"))

# --- UMAPs colored four ways ---
p1 <- DimPlot(eccite, group.by = "seurat_clusters", label = TRUE, raster = TRUE) + NoLegend() +
  ggtitle("Clusters")
p2 <- DimPlot(eccite, group.by = "replicate", raster = TRUE) + ggtitle("Replicate")
p3 <- DimPlot(eccite, group.by = "Phase", raster = TRUE) + ggtitle("Cell-cycle phase")
p4 <- DimPlot(eccite, group.by = "target_group", raster = TRUE,
              cols = c("IFNG pathway KO" = "red", "NT control" = "black", "Other KO" = "grey80")) +
  ggtitle("CRISPR target group")
p_umap <- (p1 | p2) / (p3 | p4)
ggsave(here("results", "figures", "umap_confounders.png"), p_umap,
       width = 12, height = 10, dpi = 300)

# --- Quantify what drives each cluster ---
rep_by_cluster   <- round(prop.table(table(eccite$seurat_clusters, eccite$replicate), 1), 2)
phase_by_cluster <- round(prop.table(table(eccite$seurat_clusters, eccite$Phase), 1), 2)
group_by_cluster <- round(prop.table(table(eccite$seurat_clusters, eccite$target_group), 1), 2)
cat("\nFraction of each cluster from each replicate:\n");   print(rep_by_cluster)
cat("\nFraction of each cluster in each cell-cycle phase:\n"); print(phase_by_cluster)
cat("\nFraction of each cluster by target group:\n");       print(group_by_cluster)

write.csv(as.data.frame.matrix(rep_by_cluster),
          here("results", "tables", "cluster_by_replicate.csv"))
write.csv(as.data.frame.matrix(group_by_cluster),
          here("results", "tables", "cluster_by_target_group.csv"))
write.csv(as.data.frame.matrix(phase_by_cluster),
          here("results", "tables", "cluster_by_phase.csv"))

# Overall replicate proportions (baseline for judging replicate-driven clusters)
rep_overall <- prop.table(table(eccite$replicate))
write.csv(data.frame(replicate = names(rep_overall),
                     n_cells   = as.integer(table(eccite$replicate)),
                     fraction  = round(as.numeric(rep_overall), 3)),
          here("results", "tables", "replicate_overall.csv"), row.names = FALSE)

saveRDS(eccite, here("data", "eccite_clustered.rds"))
print(p_umap)
