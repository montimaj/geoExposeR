# Runs the simulation study of geoExposeR (see README.md in this directory).
#
# Usage, from the repository root, with geoExposeR 1.2.0 installed:
#   Rscript scripts/simulation/run_simulation.R [n_rep] [cores] [studies] [reverse]
# for example
#   Rscript scripts/simulation/run_simulation.R 500 10 main,model,sdlog,spatial
#
# Each scenario's replicates are saved to results/raw/<scenario id>.rds as
# they finish, and a scenario already saved is skipped, so an interrupted run
# can be resumed. summarize_simulation.R computes the performance measures.

args <- commandArgs(trailingOnly = TRUE)
n_rep <- if (length(args) >= 1) as.integer(args[1]) else 500L
cores <- if (length(args) >= 2) as.integer(args[2]) else
  max(1L, parallel::detectCores() - 2L)
studies <- if (length(args) >= 3) strsplit(args[3], ",")[[1]] else
  c("main", "model", "sdlog", "spatial")

here <- "scripts/simulation"
source(file.path(here, "sim_functions.R"))
raw_dir <- file.path(here, "results", "raw")
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

data.table::setDTthreads(1)
# Load the namespaces once, before the worker processes are forked
for (pkg in c("geoExposeR", "lme4", "data.table", "broom.mixed")) {
  loadNamespace(pkg)
}
scenarios <- all_scenarios()
scenarios <- Filter(function(sc) sc$study %in% studies, scenarios)
# A fourth argument "reverse" runs the scenarios last to first, so that a
# second process can work through the list from the other end
if (length(args) >= 4 && args[4] == "reverse") {
  scenarios <- rev(scenarios)
}
message(
  length(scenarios), " scenarios, ", n_rep, " replicates each, on ", cores,
  " cores; geoExposeR ", as.character(utils::packageVersion("geoExposeR"))
)

for (k in seq_along(scenarios)) {
  sc <- scenarios[[k]]
  out_file <- file.path(raw_dir, paste0(sc$id, ".rds"))
  if (file.exists(out_file)) next
  t0 <- Sys.time()
  # Each replicate has its own seed, so results do not depend on the
  # number of cores or the order in which replicates run
  scenario_number <- as.integer(sub(".*_", "", sc$id))
  seeds <- 100000L * scenario_number + seq_len(n_rep)
  reps <- parallel::mclapply(seq_len(n_rep), function(r) {
    data.table::setDTthreads(1)
    tryCatch(
      run_replicate(sc, r, seeds[r]),
      error = function(e) {
        data.frame(rep = r, id = sc$id, fatal = conditionMessage(e))
      }
    )
  }, mc.cores = cores)
  fatal <- vapply(reps, function(x) "fatal" %in% names(x), logical(1))
  if (any(fatal)) {
    warning(sc$id, ": ", sum(fatal), " replicates failed: ",
            reps[[which(fatal)[1]]]$fatal[1])
  }
  res <- do.call(rbind, reps[!fatal])
  saveRDS(list(scenario = sc, results = res, n_failed = sum(fatal),
               seeds = seeds, package_version =
                 as.character(utils::packageVersion("geoExposeR"))),
          out_file)
  message(sprintf(
    "[%d/%d] %s done in %.1f min", k, length(scenarios), sc$id,
    as.numeric(difftime(Sys.time(), t0, units = "mins"))
  ))
}
