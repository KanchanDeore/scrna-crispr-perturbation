library(testthat)
library(Seurat)
library(here)

cl_rds <- here("data", "eccite_clustered.rds")

test_that("clustering outputs exist", {
  expect_true(file.exists(here("results", "figures", "umap_confounders.png")))
  expect_true(file.exists(here("results", "figures", "pca_elbow.png")))
  expect_true(file.exists(here("results", "tables", "cluster_by_replicate.csv")))
})

test_that("clustered object is complete", {
  skip_if_not(file.exists(cl_rds), "Run R/03_cluster.R first")
  obj <- readRDS(cl_rds)
  qc  <- read.csv(here("results", "tables", "qc_summary.csv"))
  expect_equal(ncol(obj), qc$cells_after)                 # no cells lost
  expect_true(all(c("pca", "umap") %in% Reductions(obj)))
  expect_equal(length(VariableFeatures(obj)), 2000)
  expect_gt(length(unique(obj$seurat_clusters)), 1)
})