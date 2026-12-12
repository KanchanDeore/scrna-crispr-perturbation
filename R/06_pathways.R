# 06_pathways.R: pathway enrichment of the pseudobulk DESeq2 results
#  (a) MSigDB Hallmark gene sets with fgsea (GSEA on all tested genes, ranked by
#      the DESeq2 Wald statistic)
#  (b) GO Biological Process over-representation (clusterProfiler) for the
#      strongly up- and down-regulated genes (padj < 0.05 and |log2FC| > 1)
# Multiple testing: Benjamini-Hochberg, significance at FDR < 0.05.
library(fgsea)
library(msigdbr)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(patchwork)
library(here)

targets <- names(readRDS(here("data", "deseq2_results.rds")))
de      <- readRDS(here("data", "deseq2_results.rds"))

# --- Hallmark gene sets (downloaded by msigdbr on first use) ---
hallmark_df <- msigdbr(species = "Homo sapiens", collection = "H")
hallmark    <- split(hallmark_df$gene_symbol, hallmark_df$gs_name)
cat("Hallmark gene sets loaded:", length(hallmark), "\n")

# --- (a) fgsea for each target ---
run_fgsea <- function(t) {
  df    <- de[[t]]
  df    <- df[!is.na(df$stat), ]
  ranks <- sort(setNames(df$stat, df$gene), decreasing = TRUE)
  set.seed(42)
  res <- fgsea(pathways = hallmark, stats = ranks, minSize = 15, maxSize = 500)
  res <- as.data.frame(res[order(res$padj), ])
  res$leadingEdge <- vapply(res$leadingEdge, paste, character(1), collapse = ";")
  write.csv(res, here("results", "tables", paste0("fgsea_hallmark_", t, ".csv")),
            row.names = FALSE)
  res
}
fg <- lapply(targets, run_fgsea); names(fg) <- targets

for (t in targets) {
  cat("\nTop Hallmark pathways,", t, "KO vs NT:\n")
  print(head(fg[[t]][, c("pathway", "NES", "padj", "size")], 8))
}

# Hallmark dot plot: pathways significant (FDR < 0.05) in at least one target
hm_all <- do.call(rbind, lapply(targets, function(t)
  data.frame(target = t, fg[[t]][, c("pathway", "NES", "padj")])))
sig_pw  <- unique(hm_all$pathway[hm_all$padj < 0.05])
plot_df <- subset(hm_all, pathway %in% sig_pw)
plot_df$pathway <- sub("HALLMARK_", "", plot_df$pathway)
plot_df$sig     <- ifelse(plot_df$padj < 0.05, "FDR < 0.05", "n.s.")
p_hm <- ggplot(plot_df, aes(x = target, y = reorder(pathway, NES),
                            size = -log10(padj), color = NES, shape = sig)) +
  geom_point() +
  scale_color_gradient2(low = "blue", mid = "grey90", high = "red", midpoint = 0) +
  scale_shape_manual(values = c("FDR < 0.05" = 16, "n.s." = 1)) +
  labs(x = NULL, y = NULL, title = "MSigDB Hallmark GSEA (KO vs NT)",
       size = "-log10 FDR", shape = NULL) +
  theme_bw()
ggsave(here("results", "figures", "hallmark_gsea_dotplot.png"), p_hm,
       width = 7, height = max(4, 0.3 * length(sig_pw) + 2), dpi = 300)

# --- (b) GO Biological Process over-representation ---
run_go <- function(t, direction) {
  df  <- de[[t]]
  sig <- !is.na(df$padj) & df$padj < 0.05 & abs(df$log2FoldChange) > 1
  genes <- if (direction == "down") df$gene[sig & df$log2FoldChange < 0]
           else                     df$gene[sig & df$log2FoldChange > 0]
  ego <- enrichGO(gene = genes, universe = df$gene, OrgDb = org.Hs.eg.db,
                  keyType = "SYMBOL", ont = "BP", pAdjustMethod = "BH",
                  pvalueCutoff = 0.05, qvalueCutoff = 0.2)
  out <- if (is.null(ego)) data.frame() else as.data.frame(ego)
  write.csv(out, here("results", "tables", paste0("go_bp_", direction, "_", t, ".csv")),
            row.names = FALSE)
  list(ego = ego, table = out, n_genes = length(genes))
}
go_down <- lapply(targets, run_go, direction = "down"); names(go_down) <- targets
go_up   <- lapply(targets, run_go, direction = "up");   names(go_up)   <- targets

for (t in targets) {
  cat("\nTop GO BP terms for genes DOWN in", t, "KO:\n")
  tb <- go_down[[t]]$table
  if (nrow(tb)) print(head(tb[, c("Description", "Count", "p.adjust")], 8)) else cat("none\n")
}

go_plots <- lapply(targets, function(t) {
  ego <- go_down[[t]]$ego
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0) return(ggplot() + ggtitle(paste(t, ": no terms")))
  dotplot(ego, showCategory = 10) + ggtitle(paste("GO BP: down in", t, "KO"))
})
ggsave(here("results", "figures", "go_bp_down_dotplot.png"), wrap_plots(go_plots, ncol = 3),
       width = 21, height = 7, dpi = 300)

# --- Summary table (numbers for the README) ---
get_pw <- function(t, pw, col) {
  r <- fg[[t]][fg[[t]]$pathway == pw, col]
  if (length(r)) r else NA
}
top_term <- function(tb) if (nrow(tb)) tb$Description[1] else NA
pathway_summary <- do.call(rbind, lapply(targets, function(t) data.frame(
  target            = t,
  n_hallmark_fdr05  = sum(fg[[t]]$padj < 0.05, na.rm = TRUE),
  ifng_response_NES = get_pw(t, "HALLMARK_INTERFERON_GAMMA_RESPONSE", "NES"),
  ifng_response_FDR = get_pw(t, "HALLMARK_INTERFERON_GAMMA_RESPONSE", "padj"),
  ifna_response_NES = get_pw(t, "HALLMARK_INTERFERON_ALPHA_RESPONSE", "NES"),
  ifna_response_FDR = get_pw(t, "HALLMARK_INTERFERON_ALPHA_RESPONSE", "padj"),
  n_genes_down_for_go = go_down[[t]]$n_genes,
  n_go_down_fdr05   = nrow(go_down[[t]]$table),
  top_go_down       = top_term(go_down[[t]]$table),
  n_genes_up_for_go = go_up[[t]]$n_genes,
  n_go_up_fdr05     = nrow(go_up[[t]]$table),
  top_go_up         = top_term(go_up[[t]]$table)
)))
print(pathway_summary)
write.csv(pathway_summary, here("results", "tables", "pathway_summary.csv"), row.names = FALSE)

# --- Reproducibility record for the whole pipeline ---
writeLines(capture.output(sessionInfo()), here("results", "sessionInfo.txt"))
print(p_hm)
