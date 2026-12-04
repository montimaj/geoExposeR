# One run of the memory benchmark (see README.md in this folder).
#
# Usage, in the directory that holds make_data.R's CSV files:
#   Rscript run.R <library> <ndraws>
# <library> is the R library that holds the geoExposeR version to measure.
# Prints the version, the run time of the analysis in seconds, and the pooled
# estimates and standard errors. Measure the peak memory of the whole R
# process with /usr/bin/time (README.md).

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
.libPaths(c(args[1], .libPaths()))
library(geoExposeR)

t0 <- Sys.time()
res <- suppressWarnings(suppressMessages(perform_sensitivity_analysis(
  ndraws = as.integer(args[2]),
  model_prob_csv = "prob.csv",
  conc_data_csv = "conc.csv",
  birth_data_txt = "health.csv",
  regression_formula = "~ as.factor(ExposureLevel) + x",
  output_dir = tempfile(),
  model_type = "fixed",
  targets = "y",
  id_col = "id",
  record_id_col = "id",
  prob_cols = c("p1", "p2", "p3"),
  pop_well_col = "pop",
  pwell_col = "pwell",
  seed = 1
)))
cat(as.character(packageVersion("geoExposeR")), "ndraws", args[2], "seconds",
    round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "\n")
print(res$y[, 1:3])
