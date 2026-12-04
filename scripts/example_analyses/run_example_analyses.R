# Analyses of the worked example of the paper (Section 3): stability of the
# pooled results across seeds and numbers of imputations, a naive
# modal-category analysis, and sensitivity to the lognormal sdlog, to the
# floor of measured concentrations and to the handling of measured zeros.
# See README.md in this directory.
#
# Usage, from the repository root, with geoExposeR 1.2.0 installed:
#   Rscript scripts/example_analyses/run_example_analyses.R [cores]

args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args) >= 1) as.integer(args[1]) else
  max(1L, parallel::detectCores() - 2L)
here <- "scripts/example_analyses"
out_dir <- file.path(here, "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
d <- "examples/input_data"
library(geoExposeR)
data.table::setDTthreads(1)

# The call of Section 3, with the number of imputations, seed and other
# arguments as parameters
run_example <- function(ndraws, seed, conc_data_csv = file.path(d, "conc_dom.csv"),
                        model_prob_csv = file.path(d, "prob_dom.csv"),
                        default_sdlog = 1, min_concentration = 0.1,
                        pwell_col = "Dom_Pop_Percent") {
  out <- tempfile("example_")
  on.exit(unlink(out, recursive = TRUE), add = TRUE)
  msgs <- character(0)
  warns <- character(0)
  res <- withCallingHandlers(
    perform_sensitivity_analysis(
      ndraws = ndraws,
      model_prob_csv = model_prob_csv,
      conc_data_csv = conc_data_csv,
      birth_data_txt = file.path(d, "Demographics_dom.txt"),
      regression_formula = "~ as.factor(ExposureLevel) + (1 | id)",
      model_type = "mixed", model_family = NULL,
      targets = "SBP", output_dir = out,
      id_col = "id", record_id_col = "id",
      prob_cols = c("RFCprobC1", "RFCprobC2", "RFCprobC3"),
      pop_well_col = "pub_water_pop",
      conc_raw_col = "weighted_as20062008",
      pwell_col = pwell_col,
      conc_cutoffs = c(5, 10),
      cat_label = c("<5", "5-10", "10+"),
      drop_cat_label_ref = "<5",
      default_sdlog = default_sdlog,
      min_concentration = min_concentration,
      seed = seed
    )$SBP,
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  # The message of the two-stage rule ends "Run the analysis again with
  # ndraws = N"
  hint <- grep("Run the analysis again with ndraws = ", msgs, value = TRUE)
  res$suggested <- if (length(hint)) {
    as.integer(sub(".*Run the analysis again with ndraws = ([0-9]+).*", "\\1",
                   hint[1]))
  } else {
    NA_integer_
  }
  res$skipped <- any(grepl("were skipped", warns))
  res$ndraws <- ndraws
  res$seed <- seed
  res
}

# --- 1. Stability across seeds and numbers of imputations --------------------
ndraws_grid <- c(3, 5, 10, 20, 50, 100, 200)
seeds <- 1:50
grid <- expand.grid(ndraws = ndraws_grid, seed = seeds)
stab_file <- file.path(out_dir, "stability_raw.csv")
if (file.exists(stab_file)) {
  # Reuse the runs of an earlier session
  stab <- as.data.frame(data.table::fread(stab_file))
} else {
  stab <- parallel::mclapply(seq_len(nrow(grid)), function(i) {
    data.table::setDTthreads(1)
    run_example(grid$ndraws[i], grid$seed[i])
  }, mc.cores = cores)
  stab <- do.call(rbind, stab)
  data.table::fwrite(stab, stab_file)
}

summ <- do.call(rbind, lapply(split(stab, list(stab$ndraws, stab$term)), function(x) {
  # von Hippel (2020): with M imputations, the coefficient of variation of
  # the pooled standard error is about fmi / sqrt(2 (M - 1)). fmi is NA for a
  # term estimable in only one dataset (m = 1), so those runs are left out.
  data.frame(
    term = x$term[1], ndraws = x$ndraws[1], n_seeds = nrow(x),
    mean_q = mean(x$q.mi), sd_q = stats::sd(x$q.mi),
    min_q = min(x$q.mi), max_q = max(x$q.mi),
    mean_se = mean(x$se.mi), sd_se = stats::sd(x$se.mi),
    cv_se_pct = 100 * stats::sd(x$se.mi) / mean(x$se.mi),
    cv_se_rule_pct = 100 * mean(x$fmi / sqrt(2 * (x$m - 1)), na.rm = TRUE),
    mean_fmi = mean(x$fmi, na.rm = TRUE), mean_df = mean(x$df),
    min_p = min(x$p.value), max_p = max(x$p.value),
    share_p05 = mean(x$p.value < 0.05),
    share_skipped = mean(x$skipped), min_m = min(x$m),
    share_suggest = mean(!is.na(x$suggested)),
    median_suggested = stats::median(x$suggested, na.rm = TRUE)
  )
}))
summ <- summ[order(match(summ$term, c("5-10", "10+")), summ$ndraws), ]
data.table::fwrite(summ, file.path(out_dir, "stability_summary.csv"))

# --- 2. The paper's call, with the suggested number of imputations ----------
pilot <- run_example(20, 12345)
final_ndraws <- max(pilot$suggested, 20, na.rm = TRUE)
main <- run_example(final_ndraws, 12345)

# --- 3. Naive analysis: each county's most probable category ----------------
exposure <- suppressMessages(geoExposeR:::load_and_process_exposure_data(
  model_prob_csv = file.path(d, "prob_dom.csv"),
  conc_data_csv = file.path(d, "conc_dom.csv"),
  prob_cols = c("RFCprobC1", "RFCprobC2", "RFCprobC3"),
  pop_well_col = "pub_water_pop",
  conc_mean_col = "conc_meanlog", conc_sd_col = "conc_sdlog",
  conc_raw_col = "weighted_as20062008",
  pwell_col = "Dom_Pop_Percent", id_col = "id", conc_cutoffs = c(5, 10)
))
probs <- exposure$rasterprob_combined
probs <- probs / rowSums(probs)
modal <- max.col(probs, "first")
one_hot <- diag(3)[modal, ]
modal_dir <- tempfile("modal_")
dir.create(modal_dir)
prob_modal <- data.frame(
  id = exposure$datmatx_prob$id, RFCprobC1 = one_hot[, 1],
  RFCprobC2 = one_hot[, 2], RFCprobC3 = one_hot[, 3], pub_water_pop = 1
)
conc_modal <- data.frame(
  id = exposure$datmatx_prob$id, weighted_as20062008 = NA_real_,
  Dom_Pop_Percent = 100
)
data.table::fwrite(prob_modal, file.path(modal_dir, "prob.csv"))
data.table::fwrite(conc_modal, file.path(modal_dir, "conc.csv"))
modal_counts <- table(factor(c("<5", "5-10", "10+")[modal],
                             levels = c("<5", "5-10", "10+")))
# With every county most probably below 5 ug/L, the naive analysis has no
# exposure contrast, and the analysis stops with an error
naive <- tryCatch(
  run_example(
    1, 12345, conc_data_csv = file.path(modal_dir, "conc.csv"),
    model_prob_csv = file.path(modal_dir, "prob.csv")
  ),
  error = function(e) {
    data.frame(
      term = c("5-10", "10+"), q.mi = NA_real_, se.mi = NA_real_,
      statistic = NA_real_, conf.low = NA_real_, conf.high = NA_real_,
      p.value = NA_real_, df = NA_real_, m = 0L, ubar = NA_real_,
      b = NA_real_, riv = NA_real_, fmi = NA_real_, suggested = NA_integer_,
      skipped = NA, ndraws = 1, seed = 12345,
      note = paste("Not estimable:", conditionMessage(e))
    )
  }
)
if (!"note" %in% names(naive)) naive$note <- ""
max_prob <- apply(probs, 1, max)

# --- 4. Sensitivity: sdlog, floor of measured concentrations, zeros ---------
zero_dir <- tempfile("zeros_")
dir.create(zero_dir)
conc <- data.table::fread(file.path(d, "conc_dom.csv"))
n_zero <- sum(conc$weighted_as20062008 == 0, na.rm = TRUE)
conc$weighted_as20062008[conc$weighted_as20062008 %in% 0] <- NA
data.table::fwrite(conc, file.path(zero_dir, "conc.csv"))
sens <- list(
  "Default (sdlog 1, floor 0.1)" = main,
  "default_sdlog = 0.5" = run_example(final_ndraws, 12345, default_sdlog = 0.5),
  "default_sdlog = 1.5" = run_example(final_ndraws, 12345, default_sdlog = 1.5),
  "min_concentration = 0.5" = run_example(final_ndraws, 12345,
                                          min_concentration = 0.5),
  "Zeros treated as missing (1.1.0)" = run_example(
    final_ndraws, 12345, conc_data_csv = file.path(zero_dir, "conc.csv")
  ),
  "Naive modal category" = naive
)
sens <- do.call(rbind, lapply(names(sens), function(n) {
  x <- sens[[n]]
  if (!"note" %in% names(x)) x$note <- ""
  cbind(analysis = n, x)
}))
data.table::fwrite(sens, file.path(out_dir, "comparison.csv"))
saveRDS(list(
  stability = stab, summary = summ, pilot = pilot, main = main,
  final_ndraws = final_ndraws, comparison = sens, modal_counts = modal_counts,
  combined_probs = probs, max_prob = max_prob,
  n_zero = n_zero, package_version =
    as.character(utils::packageVersion("geoExposeR"))
), file.path(out_dir, "example_analyses.rds"))
print(summ[, c("term", "ndraws", "mean_q", "sd_q", "mean_se", "cv_se_pct",
               "cv_se_rule_pct", "mean_fmi", "min_p", "max_p",
               "share_suggest", "median_suggested")], digits = 3)
print(pilot)
cat("final ndraws:", final_ndraws, "\n")
print(sens[, c("analysis", "term", "q.mi", "se.mi", "conf.low", "conf.high",
               "p.value", "df", "m", "fmi")], digits = 3)
print(modal_counts)
print(summary(max_prob))
print(colMeans(probs))
