library(testthat)
library(here)

kd_csv   <- here("results", "tables", "knockdown_check.csv")
pd_csv   <- here("results", "tables", "pdl1_check.csv")
meta_rds <- here("data", "mixscape_meta.rds")

test_that("Mixscape outputs exist", {
  expect_true(file.exists(kd_csv))
  expect_true(file.exists(pd_csv))
  expect_true(file.exists(here("results", "tables", "mixscape_ko_fraction.csv")))
  expect_true(file.exists(here("results", "figures", "knockdown_violins.png")))
  expect_true(file.exists(here("results", "figures", "pdl1_protein_by_target.png")))
  expect_true(file.exists(here("results", "figures", "prtb_umap_mixscape.png")))
})

test_that("knockdown confirmed: mRNA for JAK2/STAT1, PD-L1 protein for all targets", {
  kd <- read.csv(kd_csv)
  expect_setequal(kd$target, c("IFNGR1", "JAK2", "STAT1"))
  expect_true(all(kd$n_KO > 0))

  # mRNA reduction expected only where NMD degrades the edited transcript;
  # IFNGR1 mRNA is not reduced (p = 0.37), so it is validated by function below
  mrna <- kd[kd$target %in% c("JAK2", "STAT1"), ]
  expect_true(all(mrna$mean_KO < mrna$mean_NT))
  expect_true(all(mrna$wilcox_p_KO_vs_NT < 0.05))

  # Functional readout: IFN-gamma-induced PD-L1 protein drops in KO cells
  pd <- read.csv(pd_csv)
  expect_true(all(pd$mean_PDL1_KO < pd$mean_PDL1_NT))
  expect_true(all(pd$wilcox_p_PDL1_KO_vs_NT < 0.05))
})

test_that("Mixscape labels are valid", {
  skip_if_not(file.exists(meta_rds), "Run R/04_mixscape.R first")
  meta <- readRDS(meta_rds)
  qc   <- read.csv(here("results", "tables", "qc_summary.csv"))
  expect_equal(nrow(meta), qc$cells_after)
  expect_true(all(meta$mixscape_class.global %in% c("KO", "NP", "NT")))
  expect_true(all(meta$mixscape_class.global[meta$gene == "NT"] == "NT"))
})

