#' =============================================================================
#' Example: SIMULATED participant-level PM2.5 cohort (lung function)
#' =============================================================================
#'
#' SIMULATED DATA. examples/simulated/pm25_lung/ holds a synthetic cohort of
#' adults aged 40-79 nested in 1,200 synthetic ZCTA-like units. No row
#' describes a real person, place or monitor. Every generating number is
#' calibrated to a public source or is a stated design choice (see
#' examples/simulated/pm25_lung/README.md), and the data have a KNOWN truth:
#' FEV1 % predicted falls, and the odds of current asthma rise, by fixed
#' amounts in the true 9-12 and 12+ ug/m3 categories of the annual PM2.5 mean.
#'
#' The input files have the structure of a participant-level cohort analysis:
#'   - pm25_model_prob.csv (model_prob_csv): one row per participant with the
#'     modeled probabilities p_lt9, p_9to12, p_ge12 of the annual mean, from a
#'     model surface aggregated to the unit (rows repeat within a unit).
#'   - pm25_measured_conc.csv (conc_data_csv): monitor_pm25_ugm3, the annual
#'     mean at the nearest regulatory monitor (NA for about 2 in 3
#'     participants: no monitor within about 25 km), and pct_model_represented,
#'     a SYNTHETIC weight (below).
#'   - pm25_health.txt (birth_data_txt): outcomes FEV1_pctpred, asthma (0/1)
#'     and fev1_severity (3 levels), covariates with missing values, urban
#'     and unit_id.
#' The truth files (pm25_truth.csv, pm25_truth_effects.csv) are never passed
#' to geoExposeR; this script uses them only to score the results.
#'
#' THE WEIGHT IS SYNTHETIC. geoExposeR weights the modeled probabilities by
#' the percentage in pwell_col, which for drinking water is the share of the
#' population on private wells. pct_model_represented stands in for it: the
#' share of the unit's population better represented by the model surface
#' than by the nearest monitor, 100 where there is no monitor, else
#' 20 + 3 x the distance to the monitor in km (23-95). No published quantity
#' corresponds to it; it shows how a non-water exposure can use pwell_col.
#'
#' The cut-offs 9 and 12 ug/m3 are the 2024 and 2012 ANNUAL standards
#' (NAAQS). The 24-hour standard (35 ug/m3) applies to daily means and is not
#' a cut-off for annual means.
#'
#' What the script runs (ndraws = 5, one output folder per call):
#'   A. Package default (primary): everyone; participants without a monitor
#'      keep the modeled probabilities alone. FEV1_pctpred, lmer,
#'      default_sdlog = 0.15, the spread the simulated monitor data imply.
#'   B. Complete case: only the participants with a monitor value (about a
#'      third of the cohort, mostly urban).
#'   C. sdlog sensitivity: A with default_sdlog = 0.5 and 1.0 (the package
#'      default), and B with 1.0.
#'   D. Binary outcome: asthma (0/1) with glmer (binomial).
#'   E. Multi-category outcome: fev1_severity (text, so it becomes a factor)
#'      with the mixed multinomial engine (mclogit::mblogit).
#'   F. Covariate imputation: FEV1_pctpred with impute_vars = bmi, income_cat.
#' It then fits each model once on the TRUE category (the "oracle") and prints
#' the pooled estimates next to the true effects.
#'
#' Run from the package root (about 45 s on a recent laptop; the glmer and
#' mblogit calls take most of it):
#'   Rscript examples/run_simulated_pm25.R
#' Outputs go only to examples/output_simulated_pm25/ (git-ignored).
#' To rebuild the data (byte-identical for the same seed):
#'   Rscript examples/simulated/pm25_lung/generate_pm25.R
#' =============================================================================

script_start <- proc.time()[["elapsed"]]

# ==============================================================================
# Step 1: Load the package and the shared simulation helpers
# ==============================================================================
# Use devtools::load_all() when running from source, or library() if installed
if (file.exists("DESCRIPTION")) {
  devtools::load_all(quiet = TRUE)
} else {
  library(geoExposeR)
}
source(file.path("examples", "simulated", "sim_helpers.R"))

# ==============================================================================
# Step 2: Files, output folder and the analysis settings shared by every call
# ==============================================================================
data_dir <- file.path("examples", "simulated", "pm25_lung")
paths <- c(
  prob = file.path(data_dir, "pm25_model_prob.csv"),
  conc = file.path(data_dir, "pm25_measured_conc.csv"),
  health = file.path(data_dir, "pm25_health.txt"),
  truth = file.path(data_dir, "pm25_truth.csv"),
  effects = file.path(data_dir, "pm25_truth_effects.csv")
)
if (!all(file.exists(paths))) {
  stop("Simulated PM2.5 files not found in ", data_dir, ". Run this script ",
       "from the package root, or rebuild the data with\n  Rscript ",
       "examples/simulated/pm25_lung/generate_pm25.R")
}

# Every output of this script goes under one root. The package requires the
# parent of each output_dir to exist, so create the root first; each call then
# gets its own subfolder, because <target>_pooled_results.csv is overwritten.
output_root <- file.path("examples", "output_simulated_pm25")
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
writeLines(c(
  "# Output of examples/run_simulated_pm25.R",
  "",
  "SIMULATED DATA. Every file in this folder was computed from the synthetic",
  "cohort in examples/simulated/pm25_lung/. Nothing here describes real",
  "people, places or monitors. The folder is git-ignored and is rewritten on",
  "every run."
), file.path(output_root, "README.md"))

ndraws <- 5     # 5 keeps the example fast; for a real analysis, run a pilot
                # (e.g. 20) and rerun with the ndraws its message suggests
seed <- 12345   # the package default
cat_label <- c("<9", "9-12", "12+")   # same length as prob_cols
cutoffs <- c(9, 12)   # ug/m3; the 2024 and 2012 annual NAAQS (not 35)
sdlog_monitor <- 0.15 # the spread the simulated monitor data imply

# Formulas. The exposure enters as as.factor(ExposureLevel); unit_id is the
# random intercept and is only in the health file. urban is the only
# confounder in the simulation (urban units have more PM2.5 and slightly
# lower FEV1), so any formula that includes it estimates the exposure effect
# without bias when the exposure is known.
f_full <- paste(
  "~ as.factor(ExposureLevel) + age + female + as.factor(race) +",
  "as.factor(smoking) + bmi + as.factor(income_cat) + urban + (1 | unit_id)"
)
# glmer and mblogit dominate the run time, so D and E use a smaller set that
# still contains the confounder.
f_small <- paste(
  "~ as.factor(ExposureLevel) + age + female + as.factor(smoking) + urban +",
  "(1 | unit_id)"
)

# Arguments shared by every perform_sensitivity_analysis() call
common <- list(
  ndraws = ndraws,
  model_prob_csv = paths[["prob"]],
  conc_data_csv = paths[["conc"]],
  id_col = "participant_id",              # character IDs: not zero-padded
  record_id_col = "participant_id",
  prob_cols = c("p_lt9", "p_9to12", "p_ge12"),
  pop_well_col = "row_weight",            # required; unused with one row per ID
  conc_raw_col = "monitor_pm25_ugm3",     # NA = no monitor within about 25 km
  pwell_col = "pct_model_represented",    # SYNTHETIC weight on the model
  conc_cutoffs = cutoffs,
  cat_label = cat_label,
  drop_cat_label_ref = "<9",              # one reference label
  model_type = "mixed",
  seed = seed,
  impute_vars = NULL,
  mice_covs = NULL
)

# ==============================================================================
# Step 3: Describe the simulated data
# ==============================================================================
prob <- data.table::fread(paths[["prob"]])
conc <- data.table::fread(paths[["conc"]])
health <- data.table::fread(paths[["health"]])
truth <- data.table::fread(paths[["truth"]])
effects <- as.data.frame(data.table::fread(paths[["effects"]]))
stopifnot(identical(prob$participant_id, conc$participant_id),
          identical(prob$participant_id, truth$participant_id))
health[truth, on = "participant_id", cat_true := i.cat_true]

monitored <- !is.na(conc$monitor_pm25_ugm3)
cc_ids <- conc$participant_id[monitored]
h_monitored <- health$participant_id %in% cc_ids
cs <- summarize_clusters(health$unit_id)

cat("\n=== Simulated PM2.5 cohort ===\n")
cat(sprintf("Participants: %d in %d units (cluster size median %g, 90th",
            nrow(health), cs[["units"]], cs[["median"]]),
    sprintf("percentile %g, max %g; %.0f%% of units have 1 participant)\n",
            cs[["p90"]], cs[["max"]], 100 * cs[["singleton_share"]]))
cat(sprintf("Monitor value present for %.1f%% of participants;",
            100 * mean(monitored)),
    sprintf("urban: %.0f%% of those with a monitor, %.0f%% of those without\n",
            100 * mean(health$urban[h_monitored]),
            100 * mean(health$urban[!h_monitored])))
w <- conc$pct_model_represented
cat(sprintf("pct_model_represented (SYNTHETIC): 100 for all %d participants",
            sum(!monitored)),
    sprintf("without a monitor; %d-%d (mean %.0f) with one\n",
            min(w[monitored]), max(w[monitored]), mean(w[monitored])))
cat("Covariate missingness:",
    sprintf("bmi %.1f%%, income_cat %.1f%%; either %.1f%%\n",
            100 * mean(is.na(health$bmi)), 100 * mean(is.na(health$income_cat)),
            100 * mean(is.na(health$bmi) | is.na(health$income_cat))))

# The combined probabilities the package samples from, computed by the
# package's own loader (exposure_probabilities() in sim_helpers.R).
probs <- function(sdlog) {
  P <- exposure_probabilities(
    paths[["prob"]], paths[["conc"]], id_col = "participant_id",
    prob_cols = common$prob_cols, pop_well_col = "row_weight",
    conc_raw_col = "monitor_pm25_ugm3", pwell_col = "pct_model_represented",
    conc_cutoffs = cutoffs, default_sdlog = sdlog, cat_label = cat_label
  )
  out <- P[truth$participant_id, , drop = FALSE]   # truth-file order
  attr(out, "method") <- attr(P, "method")           # "package" or "replica"
  out
}
P015 <- probs(sdlog_monitor)
P05 <- probs(0.5)
P1 <- probs(1.0)
# Without monitor data everyone would keep the modeled probabilities alone
P_model <- as.matrix(prob[, common$prob_cols, with = FALSE])

# What sdlog does to one monitor value. The package turns a measured annual
# mean c into lognormal(log(c + 0.1), sdlog) probabilities. A monitor reading
# of 8 ug/m3 is almost surely below 9 with sdlog 0.15, but the package
# default sdlog = 1.0 still gives it about a 35% chance of 12+.
monitor_probs <- function(sdlog, reading = 8) {
  cdf <- stats::plnorm(cutoffs, log(reading + 0.1), sdlog)
  stats::setNames(c(cdf[1], diff(cdf), 1 - cdf[2]), cat_label)
}
cat("\nProbabilities geoExposeR gives a monitor reading of 8.0 ug/m3:\n")
print(round(rbind(`sdlog 0.15` = monitor_probs(0.15),
                  `sdlog 0.5` = monitor_probs(0.5),
                  `sdlog 1.0` = monitor_probs(1.0)), 3))

true_share <- function(keep) {
  as.numeric(prop.table(table(factor(truth$cat_true[keep], cat_label))))
}
cat("\nMean combined probability vs true category share:\n")
print(round(rbind(
  `true share, all` = true_share(TRUE),
  `combined P, sdlog 0.15, all` = colMeans(P015),
  `combined P, sdlog 1.0, all` = colMeans(P1),
  `true share, monitored` = true_share(monitored),
  `combined P, sdlog 0.15, monitored` = colMeans(P015[monitored, ]),
  `combined P, sdlog 1.0, monitored` = colMeans(P1[monitored, ])
), 3))

# ATTENUATION. geoExposeR draws each participant's category from P. Given P,
# the draw is independent of the true category, so the drawn indicator for
# category k only partly agrees with the true one. For one indicator in a
# linear model the expected coefficient is lambda_k x (true effect), with
#   lambda_k = Cov(1{true = k}, P_k) / [mean(P_k) (1 - mean(P_k))].
# lambda is 1 when P puts all its mass on the true category, and 0 when P
# carries no information about it. The PM2.5 model here is informative (it
# explains about 83% of the variance of the true unit annual mean), so lambda
# is much larger than for the drinking-water examples, but it is still about
# 0.5 for 12+ and 0.3 for 9-12: the model errs at the unit level, the
# residence differs from its unit, and the 9-12 band is narrow. The monitor
# adds little at the calibrated sdlog, because geoExposeR AVERAGES the model
# and monitor probabilities (with the weight) instead of combining their
# evidence, and here the two sources are about equally accurate. A wide sdlog
# blurs the monitor's information. Rubin's rules widen the intervals for
# exposure uncertainty, but they do not undo this attenuation.
lam <- function(P, keep = rep(TRUE, nrow(P))) {
  attenuation_lambda(P[keep, ], truth$cat_true[keep], cat_label)
}
lambda_tab <- rbind(
  `model alone, all participants` = lam(P_model),
  `sdlog 0.15, all participants` = lam(P015),
  `sdlog 0.15, complete case` = lam(P015, monitored),
  `sdlog 0.5, all participants` = lam(P05),
  `sdlog 1.0, all participants` = lam(P1),
  `sdlog 1.0, complete case` = lam(P1, monitored)
)
cat("\nAttenuation factor lambda by category (probabilities from the",
    attr(P015, "method"), "loader):\n")
print(round(lambda_tab, 3))

# LEAKAGE BETWEEN CATEGORIES. lambda looks at one category at a time. With
# ordered categories and an informative model, a draw that misses the true
# category usually lands in the NEIGHBOURING one, so the coefficient of a
# drawn category also picks up part of its neighbour's effect. M shows this
# (rows: drawn category, columns: true category; reference <9). In a linear
# model without covariates the expected coefficients are M %*% (true
# effects); the diagonal is close to lambda, and the off-diagonal terms are
# the leakage. attenuation_matrix() in sim_helpers.R computes it. Because the
# 12+ effect is twice the 9-12 effect, the 9-12 estimate ends up further from
# 0 than lambda x oracle. The random intercept pulls both back toward 0:
# every participant in a unit shares one probability row, so the differences
# between their draws carry no exposure information. Step 7 uses each
# analysis's own Lambda, which also removes the covariates and applies that
# random-intercept weighting.
leak_matrix <- attenuation_matrix(P015, truth$cat_true, cat_label)
cat("\nLeakage matrix M (sdlog 0.15, all participants, no covariates; rows:",
    "drawn category,\ncolumns: true category):\n")
print(round(leak_matrix, 3))

# ==============================================================================
# Step 4: Complete-case health file
# ==============================================================================
# Complete case = participants with a monitor value. Filter ONLY the health
# file and keep the same exposure files and seed: the package draws every
# participant's categories in probability-file order before merging, so A and
# B share each overlapping participant's draws and differ only in who is
# analysed. (Filtering the exposure files instead would shift the draws.)
health_all_txt <- paths[["health"]]
health_cc_txt <- file.path(output_root, "pm25_health_cc.txt")
health_file_cols <- setdiff(names(health), "cat_true")
data.table::fwrite(health[participant_id %in% cc_ids, ..health_file_cols],
                   health_cc_txt, sep = "\t", na = "NA")
cat(sprintf("\nComplete-case health file: %d of %d participants -> %s\n",
            length(cc_ids), nrow(health), health_cc_txt))

h_all <- as.data.frame(health)
h_cc <- h_all[h_all$participant_id %in% cc_ids, ]

# ==============================================================================
# Step 5: geoExposeR runs
# ==============================================================================
# run_call() (sim_helpers.R) wraps perform_sensitivity_analysis(): it gives
# each call its own output_dir under output_root, times it, keeps any warning,
# and hides the package's progress messages. It muffles and counts only
# mclogit's "Inner iterations did not coverge" warning, which mclogit 0.9.x
# raises on PQL steps even when the fit converges.
call_with <- function(label, ...) {
  run_call(label, utils::modifyList(common, list(...)), output_root)
}
cat("\nRunning geoExposeR (ndraws =", ndraws, ") ...\n")

calls <- list()
# A. Primary, the package default: everyone. Participants without a monitor
#    keep the modeled probabilities alone.
calls$A <- call_with("A_all_participants_sdlog0.15",
                     birth_data_txt = health_all_txt,
                     targets = "FEV1_pctpred", regression_formula = f_full,
                     default_sdlog = sdlog_monitor)
# B. Complete case: only the participants with a monitor value
calls$B <- call_with("B_complete_case_sdlog0.15",
                     birth_data_txt = health_cc_txt,
                     targets = "FEV1_pctpred", regression_formula = f_full,
                     default_sdlog = sdlog_monitor)
# C. sdlog sensitivity: 0.5 and the package default 1.0
calls$C1 <- call_with("C1_all_participants_sdlog0.5",
                      birth_data_txt = health_all_txt,
                      targets = "FEV1_pctpred", regression_formula = f_full,
                      default_sdlog = 0.5)
calls$C2 <- call_with("C2_all_participants_sdlog1",
                      birth_data_txt = health_all_txt,
                      targets = "FEV1_pctpred", regression_formula = f_full,
                      default_sdlog = 1.0)
calls$C3 <- call_with("C3_complete_case_sdlog1",
                      birth_data_txt = health_cc_txt,
                      targets = "FEV1_pctpred", regression_formula = f_full,
                      default_sdlog = 1.0)
# D. Binary outcome (0/1) with glmer
calls$D <- call_with("D_asthma_glmer",
                     birth_data_txt = health_all_txt, targets = "asthma",
                     model_family = "binomial", regression_formula = f_small,
                     default_sdlog = sdlog_monitor)
# E. Multi-category outcome with mclogit::mblogit. fev1_severity is text, so
#    the package makes it a factor with alphabetical levels; the numeric
#    prefixes ("0_normal", "1_mild", "2_moderate_plus") keep 0_normal as the
#    reference.
calls$E <- call_with("E_fev1_severity_mblogit",
                     birth_data_txt = health_all_txt,
                     targets = "fev1_severity", model_family = "multinomial",
                     regression_formula = f_small,
                     default_sdlog = sdlog_monitor)
# F. Covariate imputation with MICE. bmi is numeric and income_cat an integer
#    code. mice_covs includes the outcome and ExposureLevel, as does the
#    default (NULL: the variables of the analysis model). Exposure draw j gets
#    its own covariate imputations (mice seed = seed + j - 1). mice_m = 1: each
#    exposure draw uses one completed dataset.
calls$F <- call_with("F_mice_covariates",
                     birth_data_txt = health_all_txt,
                     targets = "FEV1_pctpred", regression_formula = f_full,
                     default_sdlog = sdlog_monitor,
                     impute_vars = c("bmi", "income_cat"),
                     mice_covs = c("age", "female", "smoking", "FEV1_pctpred",
                                   "ExposureLevel"),
                     mice_m = 1, mice_maxit = 5, mice_method = "pmm")

for (cl in calls) print_call(cl, exponentiate = identical(cl, calls$D))
failed <- vapply(calls, function(cl) !is.null(cl$error), logical(1))
if (any(failed)) {
  stop("geoExposeR call(s) failed: ",
       paste(names(calls)[failed], collapse = ", "))
}

# Rows analysed. B keeps only the monitored third of the cohort; F keeps the
# participants that A drops for a missing covariate.
n_tab <- data.frame(
  call = c("A all participants", "B complete case (monitored)",
           "F all participants + MICE"),
  n_analysed = c(
    n_used(h_all, f_full, "FEV1_pctpred"),
    n_used(h_cc, f_full, "FEV1_pctpred"),
    n_used(h_all[, setdiff(names(h_all), c("bmi", "income_cat"))], f_full,
           "FEV1_pctpred")
  ),
  urban_share = round(c(
    mean(h_all$urban[stats::complete.cases(h_all[c("bmi", "income_cat")])]),
    mean(h_cc$urban[stats::complete.cases(h_cc[c("bmi", "income_cat")])]),
    mean(h_all$urban)
  ), 2)
)
n_tab$share_of_cohort <- round(n_tab$n_analysed / nrow(h_all), 3)
cat("\nParticipants analysed for FEV1_pctpred:\n")
print(n_tab, row.names = FALSE)

# ==============================================================================
# Step 6: Oracle fits on the TRUE category
# ==============================================================================
# The same engine, formula and rows as each call, with the true category in
# place of the imputed exposure: what the analysis would estimate if exposure
# were known exactly.
oracle <- function(data, formula, target, family = NULL) {
  fit_oracle(data, "cat_true", formula, target, cat_label,
             model_family = family)
}
h_all_true <- h_all
h_all_true[c("bmi", "income_cat")] <- truth[
  match(h_all$participant_id, truth$participant_id), .(bmi_true, income_true)
]
t_oracle <- proc.time()[["elapsed"]]
orc <- list(
  FEV1_all = oracle(h_all, f_full, "FEV1_pctpred"),
  FEV1_cc = oracle(h_cc, f_full, "FEV1_pctpred"),
  FEV1_all_complete = oracle(h_all_true, f_full, "FEV1_pctpred"),
  asthma = oracle(h_all, f_small, "asthma", "binomial"),
  fev1_severity = oracle(h_all, f_small, "fev1_severity", "multinomial")
)
t_oracle <- proc.time()[["elapsed"]] - t_oracle

# ==============================================================================
# Step 7: Pooled estimates next to the known truth
# ==============================================================================
# Columns:
#   true        generating effect (FEV1: percentage points; asthma: log odds
#               ratio, conditional on the unit effect and BMI)
#   population  implied effect on the analysed outcome, from a fixed-effects
#               fit to about 500,000 simulated participants; fev1_severity is
#               derived from FEV1, so its log odds ratios exist only as this
#               value
#   oracle      this sample with the exposure known (same engine and rows)
#   lambda      the diagonal of the analysis's Lambda (below): the share of a
#               category's own effect that its drawn indicator keeps
#   Lambda x oracle   the expected pooled estimate, Lambda %*% (the oracle
#               estimates). Lambda is the analysis's leakage matrix
#               (analysis_attenuation() in sim_helpers.R): M from Step 3 for
#               the analysis's rows, with its covariates removed and, for
#               lmer (FEV1), its random intercept, weighted with the oracle's
#               variance components. For the log odds ratios (glmer,
#               mblogit) it applies the linear formula with the covariates
#               only, so there it is only a rough guide.
#   geoExposeR  the pooled estimate and its 95% interval
#   q.mi / oracle     the pooled estimate as a share of the oracle (blank
#               when the oracle's interval includes 0)
# Expect scatter around Lambda x oracle. It scales this sample's oracle, so it
# leaves out the Monte Carlo error of ndraws = 5 and any chance correlation in
# this sample between the probabilities and the outcome residuals; both are
# smaller than the pooled standard error. Over 12 simulated cohorts (seeds
# 1-12, 40 draws) the pooled FEV1 estimates averaged -0.68 (9-12) and -1.51
# (12+) against a mean Lambda x oracle of -0.76 and -1.63, and a mean
# one-category lambda x oracle of -0.39 and -1.42 (see
# examples/simulated/pm25_lung/README.md).
truth_of <- function(outcome) effects[effects$outcome == outcome, ]
res <- function(call, target) call$results[[target]]
lam_main <- lambda_tab["sdlog 0.15, all participants", ]
# Each analysis's Lambda: its probabilities, rows and covariates, and the
# variance components of its oracle fit (lmer only)
Lam <- function(P, data, formula, target, oracle) {
  analysis_attenuation(P, data, "cat_true", formula, target, cat_label,
                       oracle = oracle)
}
y_fev1 <- "FEV1_pctpred"
Lambda <- list(
  A = Lam(P015, h_all, f_full, y_fev1, orc$FEV1_all),
  B = Lam(P015, h_cc, f_full, y_fev1, orc$FEV1_cc),
  C1 = Lam(P05, h_all, f_full, y_fev1, orc$FEV1_all),
  C2 = Lam(P1, h_all, f_full, y_fev1, orc$FEV1_all),
  C3 = Lam(P1, h_cc, f_full, y_fev1, orc$FEV1_cc),
  D = Lam(P015, h_all, f_small, "asthma", orc$asthma),
  E = Lam(P015, h_all, f_small, "fev1_severity", orc$fev1_severity),
  F = Lam(P015, h_all_true, f_full, y_fev1, orc$FEV1_all_complete)
)
cat("\nLeakage matrix Lambda of call A (covariates and random intercept):\n")
print(round(Lambda$A, 3))

primary <- rbind(
  truth_table(res(calls$A, y_fev1), orc$FEV1_all, Lambda$A,
              truth_of(y_fev1), "A", "FEV1 (% predicted)"),
  truth_table(res(calls$D, "asthma"), orc$asthma, Lambda$D,
              truth_of("asthma"), "D", "asthma (log OR)"),
  truth_table(res(calls$E, "fev1_severity"), orc$fev1_severity, Lambda$E,
              truth_of("fev1_severity"), "E", "fev1_severity (log OR)")
)
cat("\n=== Primary analyses: all participants (package default),",
    "default_sdlog = 0.15 ===\n")
print_truth_table(primary)
cat("true = generating effect; population = implied effect on the analysed",
    "outcome;\noracle = exposure known; Lambda x oracle = expected estimate,",
    "with the leakage between categories\n(matrix M, Step 3), the covariates",
    "and (FEV1) the random intercept; for log odds ratios only a\nrough",
    "guide. geoExposeR is expected near Lambda x oracle, give or take its",
    "standard error.\n")

choices <- rbind(
  truth_table(res(calls$A, y_fev1), orc$FEV1_all, Lambda$A,
              truth_of(y_fev1), "A all participants, sdlog 0.15", "FEV1"),
  truth_table(res(calls$B, y_fev1), orc$FEV1_cc, Lambda$B,
              truth_of(y_fev1), "B complete case, sdlog 0.15", "FEV1"),
  truth_table(res(calls$C1, y_fev1), orc$FEV1_all, Lambda$C1,
              truth_of(y_fev1), "C1 all participants, sdlog 0.5", "FEV1"),
  truth_table(res(calls$C2, y_fev1), orc$FEV1_all, Lambda$C2,
              truth_of(y_fev1), "C2 all participants, sdlog 1.0", "FEV1"),
  truth_table(res(calls$C3, y_fev1), orc$FEV1_cc, Lambda$C3,
              truth_of(y_fev1), "C3 complete case, sdlog 1.0", "FEV1"),
  truth_table(res(calls$F, y_fev1), orc$FEV1_all_complete, Lambda$F,
              truth_of(y_fev1), "F all participants + MICE", "FEV1")
)
cat("\n=== How the analysis choices move the estimate (FEV1, percentage",
    "points) ===\n")
print_truth_table(choices)

# Odds ratios for the binary outcome
d <- res(calls$D, "asthma")
cat("\nAsthma odds ratios (geoExposeR, pooled):\n")
print(data.frame(term = d$term, OR = round(exp(d$q.mi), 2),
                 OR.low = round(exp(d$conf.low), 2),
                 OR.high = round(exp(d$conf.high), 2),
                 oracle_OR = round(exp(orc$asthma$estimate), 2),
                 true_OR = round(exp(truth_of("asthma")$generating_effect), 2),
                 population_OR = round(exp(truth_of("asthma")$
                                             population_oracle), 2)),
      row.names = FALSE)

# ==============================================================================
# Step 8: Timing and what to take away
# ==============================================================================
timing <- data.frame(
  call = names(calls),
  output_dir = vapply(calls, function(cl) basename(cl$output_dir), ""),
  seconds = round(vapply(calls, function(cl) cl$elapsed, 0), 1),
  warnings = vapply(calls, function(cl) length(cl$warnings), 0L),
  muffled_mclogit = vapply(calls, function(cl) cl$n_mclogit_warnings, 0L)
)
cat("\nRun times (ndraws =", ndraws, "):\n")
print(timing, row.names = FALSE)
cat(sprintf("Oracle fits: %.1f s (%d muffled mclogit warnings). Whole script:",
            t_oracle, orc$fev1_severity$n_mclogit_warnings[1]),
    sprintf("%.0f s.\n", proc.time()[["elapsed"]] - script_start))

a12 <- res(calls$A, "FEV1_pctpred")
a12 <- a12[as.character(a12$term) == "12+", ]
b12 <- res(calls$B, "FEV1_pctpred")
b12 <- b12[as.character(b12$term) == "12+", ]
oracle12 <- orc$FEV1_all$estimate[orc$FEV1_all$term == "12+"]
leak <- leak_matrix["9-12", "12+"]
width_ratio <- (b12$conf.high - b12$conf.low) / (a12$conf.high - a12$conf.low)
lam12 <- unname(lambda_tab[c("sdlog 0.15, all participants",
                             "sdlog 1.0, all participants",
                             "sdlog 0.15, complete case",
                             "sdlog 1.0, complete case"), "12+"])
cat(sprintf("
What to take away
-----------------
* The oracle recovers the true effects; exposure misclassification
  attenuates the pooled estimates toward 0, to about Lambda x oracle, give
  or take their standard error. lambda for 12+ is %.2f here: the PM2.5 model
  is informative, so the attenuation is milder than in the arsenic example,
  but it does not vanish.
* The 9-12 estimate is not a clean 9-12 contrast: many draws that land in
  9-12 belong to participants who are truly 12+, so it absorbs part of the
  larger 12+ effect (leakage %.2f in M) and sits further from 0 than
  lambda x oracle (lambda %.2f) suggests.
* Rubin's rules add the between-draw variance, so the intervals reflect
  exposure uncertainty. They are centred on the attenuated value: for 12+ the
  pooled FEV1 estimate is %.2f [%.2f, %.2f] against an oracle of %.2f.
* Keep everyone (the package default, A). Only %.0f%% of participants have a
  monitor, mostly urban ones. The complete case (B) analyses %d instead of
  %d participants, so its 12+ interval is %.1f times as wide, and lambda is
  no higher at the calibrated sdlog: the model already carries most of the
  information. This is the opposite of the arsenic example, where most
  participants have a measured value.
* Set default_sdlog to the spread of the monitor data (about 0.15 here).
  The package default of 1.0 gives a monitor reading of 8 ug/m3 a 35%% chance
  of 12+; lambda for 12+ falls from %.2f to %.2f for everyone and from %.2f to
  %.2f in the complete case (C).
* Covariate imputation (F) keeps the participants that A drops for a missing
  covariate; it does not change the exposure attenuation.
* pct_model_represented is a SYNTHETIC weight; with real data, choose and
  justify the weight given to the model where a monitor exists.
* With ndraws = 5 the pooled values are noisy; in practice, run a pilot (e.g.
  ndraws = 20) and rerun with the ndraws that its message suggests.
", lam_main[["12+"]], leak, lam_main[["9-12"]], a12$q.mi, a12$conf.low,
            a12$conf.high, oracle12, 100 * mean(monitored),
            n_tab$n_analysed[2], n_tab$n_analysed[1], width_ratio, lam12[1],
            lam12[2], lam12[3], lam12[4]))
cat("Outputs:", normalizePath(output_root), "\n")
