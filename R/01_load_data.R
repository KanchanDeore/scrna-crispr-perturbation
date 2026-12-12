# 01_load_data.R: download the THP-1 ECCITE-seq dataset and inspect its structure
library(Seurat)
library(SeuratData)
library(here)

options(timeout = 600)              # allow up to 10 min for the download
InstallData("thp1.eccite")          # one-time download (~few hundred MB)
eccite <- LoadData(ds = "thp1.eccite")

# Dataset was saved with older Seurat; convert assays to v5 format
for (a in c("RNA", "ADT", "HTO", "GDO")) {
  eccite[[a]] <- as(eccite[[a]], Class = "Assay5")
}

print(eccite)                       # cells x features, assays
print(colnames(eccite[[]]))         # metadata column names
print(head(eccite[[]], 3))

md <- colnames(eccite[[]])
if ("gene" %in% md)      print(table(eccite$gene))
if ("crispr" %in% md)    print(table(eccite$crispr))
if ("replicate" %in% md) print(table(eccite$replicate))
if (all(c("gene", "replicate") %in% md)) {
  print(table(eccite$gene, eccite$replicate)[
    intersect(c("NT", "IFNGR1", "JAK2", "STAT1"), unique(eccite$gene)), ])
}

saveRDS(eccite, here("data", "eccite_raw.rds"))