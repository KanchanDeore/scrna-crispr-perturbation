library(testthat)
library(here)

targets <- c("IFNGR1", "JAK2", "STAT1")
sum_csv <- here("results", "tables", "deseq2_summary.csv")

test_that("DESeq2 outputs exist", {
  expect_true(file.exists(sum_csv))
  for (t in targets) {
    expect_true(file.exists(here("results", "tables", paste0("deseq2_", t, "_KO_vs_NT.csv"))))
  }
  expect_true(file.exists(here("results", "figures", "deseq2_volcano.png")))
  expect_true(file.exists(here("results", "figures", "deseq2_MA.png")))
})

test_that("pseudobulk design is 3 KO + 3 NT replicates per target", {
  s <- read.csv(sum_csv)
  expect_setequal(s$target, targets)
  expect_true(all(s$n_samples == 6))
  expect_true(all(s$min_cells_per_sample > 0))
})

test_that("DE results are well-formed", {
  for (t in targets) {
    df <- read.csv(here("results", "tables", paste0("deseq2_", t, "_KO_vs_NT.csv")))
    expect_false(any(is.na(df$gene)))
    expect_false(any(duplicated(df$gene)))
    p <- df$padj[!is.na(df$padj)]
    expect_true(all(p >= 0 & p <= 1))
  }
})

test_that("JAK2 and STAT1 are themselves down in their own KO", {
  s <- read.csv(sum_csv)
  expect_true(all(s$target_log2FC[s$target %in% c("JAK2", "STAT1")] < 0))
})

