# 05_deseq2.R: pseudobulk differential expression (Mixscape KO vs NT)
# For each target, sum raw counts of KO cells and NT cells per replicate,
# then run DESeq2 with design ~ replicate + condition.
library(Seurat)
library(Matrix)
library(DESeq2)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(here)
set.seed(42)

targets <- c("IFNGR1", "JAK2", "STAT1")

# --- Load raw counts and Mixscape labels ---
obj    <- readRDS(here("data", "eccite_qc.rds"))
counts <- LayerData(obj, assay = "RNA", layer = "counts")
rm(obj); invisible(gc())
meta <- readRDS(here("data", "mixscape_meta.rds"))
meta <- meta[colnames(counts), ]
stopifnot(identical(rownames(meta), colnames(counts)))

# --- Helper: sum counts of cells within each group (genes x groups) ---
pseudobulk <- function(cells, groups) {
  g  <- factor(groups)
  mm <- sparse.model.matrix(~ 0 + g)
  colnames(mm) <- levels(g)
  pb <- as.matrix(counts[, cells, drop = FALSE] %*% mm)
  storage.mode(pb) <- "integer"
  pb
}

# --- Run DESeq2 for one target ---
run_de <- function(target) {
  cells <- rownames(meta)[meta$mixscape_class %in% c("NT", paste(target, "KO"))]
  cond  <- ifelse(meta[cells, "mixscape_class"] == "NT", "NT", "KO")
  grp   <- paste(cond, meta[cells, "replicate"], sep = "_")
  pb    <- pseudobulk(cells, grp)

  coldata <- data.frame(row.names = colnames(pb),
                        condition = factor(sub("_.*", "", colnames(pb)), levels = c("NT", "KO")),
                        replicate = factor(sub(".*_", "", colnames(pb))))
  cells_per_sample <- table(grp)

  # Keep genes with >= 10 counts in at least 3 of the 6 pseudobulk samples
  keep <- rowSums(pb >= 10) >= 3
  dds  <- DESeqDataSetFromMatrix(pb[keep, ], coldata, design = ~ replicate + condition)
  dds  <- DESeq(dds, quiet = TRUE)
  res  <- results(dds, contrast = c("condition", "KO", "NT"), alpha = 0.05)

  df <- data.frame(gene = rownames(res), as.data.frame(res), row.names = NULL)
  df <- df[order(df$padj, na.last = TRUE), ]
  write.csv(df, here("results", "tables", paste0("deseq2_", target, "_KO_vs_NT.csv")),
            row.names = FALSE)

  # Sample-level PCA (QC: samples should separate by condition)
  vsd   <- if (nrow(dds) >= 1000) vst(dds, blind = TRUE) else varianceStabilizingTransformation(dds)
  p_pca <- plotPCA(vsd, intgroup = c("condition", "replicate")) + ggtitle(target) + theme_classic()
  pca_var <- round(100 * attr(plotPCA(vsd, intgroup = c("condition", "replicate"),
                                      returnData = TRUE), "percentVar"), 1)

  sig <- !is.na(df$padj) & df$padj < 0.05
  tg  <- df[df$gene == target, ]
  summary_row <- data.frame(
    target = target,
    n_samples = ncol(pb),
    n_KO_cells = sum(cond == "KO"), n_NT_cells = sum(cond == "NT"),
    min_cells_per_sample = min(cells_per_sample),
    genes_tested = nrow(df),
    n_sig_padj05 = sum(sig),
    n_up = sum(sig & df$log2FoldChange > 0),
    n_down = sum(sig & df$log2FoldChange < 0),
    n_sig_absLFC1 = sum(sig & abs(df$log2FoldChange) > 1),
    target_log2FC = if (nrow(tg)) tg$log2FoldChange else NA,
    target_padj   = if (nrow(tg)) tg$padj else NA,
    pca_PC1_pct_var = pca_var[1],
    pca_PC2_pct_var = pca_var[2]
  )
  list(res = res, df = df, summary = summary_row, pca = p_pca)
}

de <- lapply(targets, run_de)
names(de) <- targets

de_summary <- do.call(rbind, lapply(de, `[[`, "summary"))
rownames(de_summary) <- NULL
print(de_summary)
write.csv(de_summary, here("results", "tables", "deseq2_summary.csv"), row.names = FALSE)

for (t in targets) {
  cat("\nTop 10 genes,", t, "KO vs NT:\n")
  print(head(de[[t]]$df[, c("gene", "baseMean", "log2FoldChange", "padj")], 10))
}

# --- Volcano plots ---
volcano <- function(df, target) {
  df <- df[!is.na(df$pvalue), ]
  df$sig <- !is.na(df$padj) & df$padj < 0.05
  top <- head(df[df$sig, ], 10)
  ggplot(df, aes(log2FoldChange, -log10(pvalue), color = sig)) +
    geom_point(size = 0.6, alpha = 0.6) +
    scale_color_manual(values = c(`FALSE` = "grey70", `TRUE` = "firebrick")) +
    geom_text_repel(data = top, aes(label = gene), size = 3, color = "black",
                    max.overlaps = 20) +
    labs(title = paste(target, "KO vs NT (pseudobulk DESeq2)"),
         x = "log2 fold change", y = "-log10 p-value") +
    theme_classic() + theme(legend.position = "none")
}
p_volc <- wrap_plots(lapply(targets, function(t) volcano(de[[t]]$df, t)), ncol = 3)
ggsave(here("results", "figures", "deseq2_volcano.png"), p_volc,
       width = 15, height = 5, dpi = 300)

# --- MA plots ---
png(here("results", "figures", "deseq2_MA.png"), width = 15, height = 5, units = "in", res = 300)
par(mfrow = c(1, 3))
for (t in targets) plotMA(de[[t]]$res, ylim = c(-5, 5), main = paste(t, "KO vs NT"))
dev.off()

# --- Pseudobulk sample PCA ---
ggsave(here("results", "figures", "deseq2_sample_pca.png"),
       wrap_plots(lapply(de, `[[`, "pca"), ncol = 3), width = 15, height = 4.5, dpi = 300)

# --- Save results for Step 6 (pathway analysis) ---
saveRDS(lapply(de, `[[`, "df"), here("data", "deseq2_results.rds"))
print(p_volc)
