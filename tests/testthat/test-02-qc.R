library(testthat)
library(Seurat)
library(here)

qc_rds <- here("data", "eccite_qc.rds")
qc_csv <- here("results", "tables", "qc_summary.csv")

test_that("QC output files exist", {
  expect_true(file.exists(qc_csv))
  expect_true(file.exists(here("results", "figures", "qc_violin_before.png")))
  expect_true(file.exists(here("results", "figures", "qc_violin_after.png")))
})

test_that("filtered cells meet the QC thresholds", {
  skip_if_not(file.exists(qc_rds), "Run R/02_qc.R first")
  obj <- readRDS(qc_rds)
  md  <- obj[[]]
  expect_true(all(md$nFeature_RNA >= 1000))
  expect_true(all(md$percent.mt > 0 & md$percent.mt <= 10))
  expect_true(all(md$guide_ID.global == "Singlet"))
  expect_equal(ncol(obj), read.csv(qc_csv)$cells_after)   # summary matches object
})
