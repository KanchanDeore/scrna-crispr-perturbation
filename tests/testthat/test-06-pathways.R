library(testthat)
library(here)

targets <- c("IFNGR1", "JAK2", "STAT1")
sum_csv <- here("results", "tables", "pathway_summary.csv")

test_that("pathway outputs exist", {
  expect_true(file.exists(sum_csv))
  expect_true(file.exists(here("results", "figures", "hallmark_gsea_dotplot.png")))
  expect_true(file.exists(here("results", "figures", "go_bp_down_dotplot.png")))
  expect_true(file.exists(here("results", "sessionInfo.txt")))
  for (t in targets) {
    expect_true(file.exists(here("results", "tables", paste0("fgsea_hallmark_", t, ".csv"))))
    expect_true(file.exists(here("results", "tables", paste0("go_bp_down_", t, ".csv"))))
  }
})

test_that("enrichment FDR values are valid probabilities", {
  for (t in targets) {
    fg <- read.csv(here("results", "tables", paste0("fgsea_hallmark_", t, ".csv")))
    p  <- fg$padj[!is.na(fg$padj)]
    expect_true(all(p >= 0 & p <= 1))
    go <- read.csv(here("results", "tables", paste0("go_bp_down_", t, ".csv")))
    if (nrow(go)) expect_true(all(go$p.adjust >= 0 & go$p.adjust <= 1))
  }
})

test_that("IFN-gamma response is suppressed in every IFN-gamma pathway KO", {
  # Biological hypothesis: losing IFNGR1, JAK2 or STAT1 should lower the
  # Hallmark interferon-gamma response (negative NES) at FDR < 0.05
  s <- read.csv(sum_csv)
  expect_setequal(s$target, targets)
  expect_true(all(s$ifng_response_NES < 0))
  expect_true(all(s$ifng_response_FDR < 0.05))
})
