# run_all.R: run the full pipeline (scripts 01-06) and the test suite
# Usage (from the project folder, in R): source("run_all.R")
# Runtime on an M-series MacBook (24 GB RAM): roughly 10-15 minutes.
library(here)

scripts <- c("01_load_data.R", "02_qc.R", "03_cluster.R",
             "04_mixscape.R", "05_deseq2.R", "06_pathways.R")

for (s in scripts) {
  message("\n==================== Running ", s, " ====================")
  t0 <- Sys.time()
  source(here("R", s), local = new.env())   # each script in a clean environment
  message(s, " finished in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
}

message("\n==================== Running tests ====================")
testthat::test_dir(here("tests", "testthat"))
