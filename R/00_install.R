# 00_install.R: install every package this project needs (run once)
# Tested with R 4.4.2 on macOS (Apple silicon), Seurat 5.4.0, Bioconductor 3.20.
# When R asks:
#   "install from sources the packages which need compilation?" -> answer no
#   "Update all/some/none?"                                   -> answer n (none)

cran_pkgs <- c("Seurat", "remotes", "BiocManager", "mixtools",
               "ggplot2", "patchwork", "dplyr", "tidyr", "reshape2",
               "testthat", "here", "ggrepel",
               # Seurat dependencies that were not pulled in automatically
               "ROCR", "fitdistrplus", "miniUI", "reticulate", "spatstat.explore")
install.packages(setdiff(cran_pkgs, rownames(installed.packages())))

# SeuratData (dataset loader) is on GitHub; never upgrade other packages here
remotes::install_github("satijalab/seurat-data", upgrade = "never")

BiocManager::install(c("DESeq2", "clusterProfiler", "org.Hs.eg.db",
                       "fgsea", "msigdbr", "enrichplot", "glmGamPoi"),
                     update = FALSE, ask = FALSE)

# --- Check ---
pkgs <- c("Seurat", "SeuratData", "mixtools", "DESeq2", "clusterProfiler",
          "org.Hs.eg.db", "fgsea", "msigdbr", "enrichplot", "testthat", "here")
ok <- sapply(pkgs, requireNamespace, quietly = TRUE)
print(ok)
if (!all(ok)) stop("Missing packages: ", paste(names(ok)[!ok], collapse = ", "))
if (packageVersion("Seurat") >= "6.0.0")
  warning("This pipeline was written for Seurat 5.x; Seurat 6 may change Mixscape behaviour.")
message("All packages installed. Seurat version: ", packageVersion("Seurat"))
