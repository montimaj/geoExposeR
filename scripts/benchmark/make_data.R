# Simulated data for the memory benchmark (see README.md in this folder).
#
# 2,000 exposure units with random probabilities of three exposure categories
# and lognormal concentration parameters, and 200,000 health records (about
# 100 per unit) with a normal outcome y and covariate x. The values are random
# numbers, not a model of any cohort.
#
# Usage: Rscript make_data.R [output directory, default: working directory]
# Writes prob.csv, conc.csv and health.csv.

args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args) > 0) args[1] else "."

set.seed(1)
G <- 2000
n <- 200000
ids <- sprintf("U%04d", seq_len(G))
p <- matrix(runif(3 * G), ncol = 3)
p <- p / rowSums(p)
data.table::fwrite(
  data.frame(id = ids, p1 = p[, 1], p2 = p[, 2], p3 = p[, 3], pop = 1),
  file.path(out, "prob.csv")
)
data.table::fwrite(
  data.frame(id = ids, conc_meanlog = rnorm(G, 1, 1), conc_sdlog = 1, pwell = 50),
  file.path(out, "conc.csv")
)
unit <- sample(ids, n, replace = TRUE)
data.table::fwrite(
  data.frame(id = unit, x = rnorm(n), y = rnorm(n)),
  file.path(out, "health.csv")
)
