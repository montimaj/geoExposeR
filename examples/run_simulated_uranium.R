#' =============================================================================
#' Example: SIMULATED participant-level uranium cohort (kidney function)
#' =============================================================================
#'
#' SIMULATED DATA. examples/simulated/uranium_kidney/ holds a synthetic cohort
#' of adults aged 45+ nested in 1,100 synthetic geographic units. No row
#' describes a real person or place. Every generating number is calibrated to
#' a public source or is a stated design choice (see examples/simulated/
#' uranium_kidney/README.md), and the data have a KNOWN truth: eGFR falls by a
#' fixed amount in the true 10-30 and 30+ ug/L uranium categories.
#'
#' The input files have the structure of a participant-level cohort analysis:
#'   - uranium_model_prob.csv (model_prob_csv): one row per participant with
#'     modeled domestic-well probabilities p_lt10, p_10to30, p_ge30.
#'   - uranium_measured_conc.csv (conc_data_csv): the measured public-supply
#'     value pws_uranium_ugL (NA for about 1 in 5 participants, and exactly 0
#'     for about 1 in 4 of the others: every quarterly sample was below the
#'     1 ug/L detection limit) and pct_domestic_well, the area's percentage on
#'     domestic wells.
#'   - uranium_health.txt (birth_data_txt): outcomes eGFR, ckd (0/1) and
#'     gfr_category (3 levels), covariates with missing values, rucc and
#'     unit_id.
#' The truth files (uranium_truth.csv, uranium_truth_effects.csv) are never
#' passed to geoExposeR; this script uses them only to score the results.
#'
#' What the script runs (ndraws = 5, one output folder per call):
#'   A. Complete case (primary): participants with a measured value (a
#'      measured 0 counts), eGFR, lmer, default_sdlog = 0.4, the spread the
#'      simulated quarterly samples imply.
#'   B. Package default for missing measured data: everyone, so participants
#'      without a measured value use the modeled probabilities alone.
#'   C. Measured zeros: as A, but with every measured 0 set to NA, which is
#'      how geoExposeR 1.1.0 treated a 0 (modeled probabilities alone).
#'   D. Binary outcome: ckd (0/1) with glmer (binomial).
#'   E. Multi-category outcome: gfr_category (text, so it becomes a factor)
#'      with the mixed multinomial engine (mclogit::mblogit).
#'   F. Covariate imputation: eGFR with impute_vars = bmi, smoking,
#'      income_cat.
#'   G. sdlog sensitivity: as A with the package default default_sdlog = 1.0.
#' It then fits each model once on the TRUE category (the "oracle"), prints
#' the pooled estimates next to the true effects, and explains the
#' attenuation, including the leakage between the two exposure categories.
#'
#' Run from the package root (about 20 s on a recent laptop; the mblogit call
#' takes about half of it):
#'   Rscript examples/run_simulated_uranium.R
#' Outputs go only to examples/output_simulated_uranium/ (git-ignored).
#' To rebuild the data (byte-identical for the same seed):
#'   Rscript examples/simulated/uranium_kidney/generate_uranium.R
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
data_dir <- file.path("examples", "simulated", "uranium_kidney")
paths <- c(
  prob = file.path(data_dir, "uranium_model_prob.csv"),
  conc = file.path(data_dir, "uranium_measured_conc.csv"),
  health = file.path(data_dir, "uranium_health.txt"),
  truth = file.path(data_dir, "uranium_truth.csv"),
  effects = file.path(data_dir, "uranium_truth_effects.csv")
)
if (!all(file.exists(paths))) {
  stop("Simulated uranium files not found in ", data_dir, ". Run this script ",
       "from the package root, or rebuild the data with\n  Rscript ",
       "examples/simulated/uranium_kidney/generate_uranium.R")
}

# Every output of this script goes under one root. The package requires the
# parent of each output_dir to exist, so create the root first; each call then
# gets its own subfolder, because <target>_pooled_results.csv is overwritten.
output_root <- file.path("examples", "output_simulated_uranium")
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
writeLines(c(
  "# Output of examples/run_simulated_uranium.R",
  "",
  "SIMULATED DATA. Every file in this folder was computed from the synthetic",
  "cohort in examples/simulated/uranium_kidney/. Nothing here describes real",
  "people or places. The folder is git-ignored and is rewritten on every run."
), file.path(output_root, "README.md"))

ndraws <- 5     # 5 keeps the example fast; for a real analysis, run a pilot
                # (e.g. 20) and rerun with the ndraws its message suggests
seed <- 12345   # the package default
cat_label <- c("<10", "10-30", "30+")   # same length as prob_cols
cutoffs <- c(10, 30)                     # ug/L; 30 is the EPA MCL
# The spread of the measured values: a public-supply value here is the mean of
# four quarterly samples, and the simulated data imply a lognormal sdlog of
# about 0.4 around it, against the package default of 1.0 (call G).
sdlog_data <- 0.4

# Formulas. The exposure enters as as.factor(ExposureLevel); unit_id is the
# random intercept and is only in the health file. rural is created by the
# package from rucc (rucc_col = "rucc": rural = rucc > 3). rural is the only
# confounder in the simulation, so any formula that includes it estimates the
# exposure effect without bias when the exposure is known.
f_full <- paste(
  "~ as.factor(ExposureLevel) + age + female + as.factor(race) + diabetes +",
  "hypertension + bmi + as.factor(smoking) + as.factor(income_cat) + rural +",
  "(1 | unit_id)"
)
# glmer and mblogit dominate the run time, so D and E use a smaller set that
# still contains the confounder.
f_small <- paste(
  "~ as.factor(ExposureLevel) + age + female + diabetes + rural +",
  "(1 | unit_id)"
)

# Arguments shared by every perform_sensitivity_analysis() call
common <- list(
  ndraws = ndraws,
  model_prob_csv = paths[["prob"]],
  conc_data_csv = paths[["conc"]],
  id_col = "participant_id",           # character IDs: not zero-padded
  record_id_col = "participant_id",
  prob_cols = c("p_lt10", "p_10to30", "p_ge30"),
  pop_well_col = "row_weight",         # required; unused with one row per ID
  conc_raw_col = "pws_uranium_ugL",    # NA = no measurement, 0 = non-detect
  pwell_col = "pct_domestic_well",     # weight on the modeled probabilities
  conc_cutoffs = cutoffs,
  cat_label = cat_label,
  drop_cat_label_ref = "<10",          # one reference label
  rucc_col = "rucc",
  model_type = "mixed",
  default_sdlog = sdlog_data,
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
health[, rural := rucc > 3]   # what rucc_col creates inside the package
health[truth, on = "participant_id", cat_true := i.cat_true]

measured <- !is.na(conc$pws_uranium_ugL)
zero <- measured & conc$pws_uranium_ugL == 0
cc_ids <- conc$participant_id[measured]
cs <- summarize_clusters(health$unit_id)

cat("\n=== Simulated uranium cohort ===\n")
cat(sprintf("Participants: %d in %d units (cluster size median %g, 90th",
            nrow(health), cs[["units"]], cs[["median"]]),
    sprintf("percentile %g, max %g; %.0f%% of units have 1 participant)\n",
            cs[["p90"]], cs[["max"]], 100 * cs[["singleton_share"]]))
cat(sprintf("Measured value: missing for %d participants (%.1f%%), exactly 0",
            sum(!measured), 100 * mean(!measured)),
    sprintf("for %d (%.1f%% of those measured: all four quarterly samples",
            sum(zero), 100 * mean(conc$pws_uranium_ugL[measured] == 0)),
    sprintf("below 1 ug/L), negative for %d\n",
            sum(conc$pws_uranium_ugL < 0, na.rm = TRUE)))
w <- conc$pct_domestic_well
cat(sprintf("pct_domestic_well: 0 for %.1f%%, 1-99 for %.1f%%, 100 for %.1f%%",
            100 * mean(w == 0), 100 * mean(w > 0 & w < 100),
            100 * mean(w == 100)),
    sprintf("of participants (mean %.1f)\n", mean(w)))
cat("Covariate missingness:",
    sprintf("bmi %.1f%%, smoking %.1f%%, income_cat %.1f%%; any %.1f%%\n",
            100 * mean(is.na(health$bmi)), 100 * mean(is.na(health$smoking)),
            100 * mean(is.na(health$income_cat)),
            100 * mean(!complete.cases(health[, .(bmi, smoking, income_cat)]))))
cat("True category counts, all participants / complete case:\n")
print(rbind(
  all = table(factor(truth$cat_true, cat_label)),
  `complete case` = table(factor(truth$cat_true[measured], cat_label))
))

# The 1.1.0 behaviour for measured zeros, reproduced with a copy of the
# concentration file in which every measured 0 is NA (used by call C).
conc_zeros_na_csv <- file.path(output_root,
                               "uranium_measured_conc_zeros_as_na.csv")
conc_zeros_na <- data.table::copy(conc)
conc_zeros_na[pws_uranium_ugL == 0, pws_uranium_ugL := NA]
data.table::fwrite(conc_zeros_na, conc_zeros_na_csv, na = "NA")

# The combined probabilities the package samples from, computed by the
# package's own loader (exposure_probabilities() in sim_helpers.R).
probs <- function(sdlog, conc_csv = paths[["conc"]]) {
  P <- exposure_probabilities(
    paths[["prob"]], conc_csv, id_col = "participant_id",
    prob_cols = common$prob_cols, pop_well_col = "row_weight",
    conc_raw_col = "pws_uranium_ugL", pwell_col = "pct_domestic_well",
    conc_cutoffs = cutoffs, default_sdlog = sdlog, cat_label = cat_label
  )
  out <- P[truth$participant_id, , drop = FALSE]   # truth-file order
  attr(out, "method") <- attr(P, "method")           # "package" or "replica"
  out
}
P1 <- probs(1.0)
P04 <- probs(sdlog_data)
P04_zna <- probs(sdlog_data, conc_zeros_na_csv)
P1_zna <- probs(1.0, conc_zeros_na_csv)
# With the default sdlog = 1.0, a public system measured at 8 ug/L still gets
# about a 10% chance of 30+, although its true within-system spread is small,
# so the combined probabilities put too much mass on the upper categories. An
# sdlog that matches the measured data (about 0.4 here) is better calibrated.
true_share <- function(keep) {
  as.numeric(prop.table(table(factor(truth$cat_true[keep], cat_label))))
}
cat("\nMean combined probability vs true category share:\n")
print(round(rbind(
  `true share, all` = true_share(TRUE),
  `combined P, sdlog 1.0, all` = colMeans(P1),
  `combined P, sdlog 0.4, all` = colMeans(P04),
  `true share, complete case` = true_share(measured),
  `combined P, sdlog 1.0, complete case` = colMeans(P1[measured, ]),
  `combined P, sdlog 0.4, complete case` = colMeans(P04[measured, ])
), 3))

# MEASURED ZEROS. A measured 0 is a valid value: geoExposeR 1.2.0 converts it
# to meanlog = log(0 + 0.1), so the measured source puts essentially all its
# probability below 10 ug/L, and the participant's probabilities combine the
# modeled and measured sources like anyone else's. geoExposeR 1.1.0 treated a
# 0 as missing, so the participant fell back on the modeled domestic-well
# probabilities alone, as if everyone in the area drank well water.
ex <- which(zero & w >= 30 & w <= 70 & prob$p_ge30 > 0.05)[1]
if (is.na(ex)) ex <- which(zero)[1]
cat(sprintf(paste0("\nMeasured zeros: %d of %d complete-case participants ",
                   "(%.1f%%) have a measured 0.\nWith zeros treated as ",
                   "missing (1.1.0), they move from 'measured' to 'model ",
                   "alone'.\nExample %s (%d%% on domestic wells, measured ",
                   "0 ug/L), sdlog %.1f:\n"),
            sum(zero), sum(measured), 100 * sum(zero) / sum(measured),
            truth$participant_id[ex], w[ex], sdlog_data))
print(round(rbind(
  `modeled (domestic-well) row` = unlist(prob[ex, common$prob_cols,
                                              with = FALSE]),
  `combined, zero kept (1.2.0)` = P04[ex, ],
  `combined, zero as missing (1.1.0)` = P04_zna[ex, ]
), 4))

# ATTENUATION. geoExposeR draws each participant's category from P. Given P,
# the draw is independent of the true category, so the drawn indicator for
# category k only partly agrees with the true one. For one indicator in a
# linear model the expected coefficient is lambda_k x (true effect), with
#   lambda_k = Cov(1{true = k}, P_k) / [mean(P_k) (1 - mean(P_k))].
# lambda is 1 when P puts all its mass on the true category, and 0 when P
# carries no information about it. Here the domestic-well model flags only
# about 4 in 10 of the wells above 30 ug/L, and the weight is an AREA share,
# not each participant's own source, so lambda is small. It is larger with
# the sdlog that matches the measured data (0.4), and smaller when measured
# zeros are discarded (1.1.0): those participants then carry the modeled
# well probabilities although most of them drink public water below 10 ug/L.
# Rubin's rules widen the intervals for exposure uncertainty, but they do not
# undo this attenuation.
lam <- function(P, keep = rep(TRUE, nrow(P))) {
  attenuation_lambda(P[keep, ], truth$cat_true[keep], cat_label)
}
lambda_tab <- rbind(
  `sdlog 1.0, all participants` = lam(P1),
  `sdlog 1.0, complete case` = lam(P1, measured),
  `sdlog 0.4, all participants` = lam(P04),
  `sdlog 0.4, complete case` = lam(P04, measured),
  `sdlog 1.0, complete case, zeros as missing` = lam(P1_zna, measured),
  `sdlog 0.4, complete case, zeros as missing` = lam(P04_zna, measured)
)
cat("\nAttenuation factor lambda by category (probabilities from the",
    attr(P1, "method"), "loader):\n")
print(round(lambda_tab, 3))

# LEAKAGE BETWEEN CATEGORIES. lambda_k treats each category on its own. With
# two non-reference categories, a drawn category also picks up part of the
# OTHER category's effect: participants who are truly 10-30 often have a
# raised P(30+) (domestic-well users in high-uranium units), so the drawn 30+
# indicator is partly a 10-30 indicator. For the non-reference categories,
#   Lambda = [diag(pbar) - pbar pbar']^-1 Cov(P, 1{true category}),
# with pbar the mean of P, gives the expected coefficients of a linear model
# without covariates as Lambda %*% (true effects) (attenuation_matrix() in
# sim_helpers.R). Its diagonal is close to lambda_k, and Lambda["30+",
# "10-30"] is the share of the 10-30 effect that leaks into the 30+
# coefficient. Here that leakage is about 0.2 (and about 0.06 the other way),
# so with effects of the same sign both pooled estimates sit further from 0
# than lambda x oracle, the 30+ one most. Step 7 uses each analysis's own
# Lambda, which also removes the covariates and applies lmer's
# random-intercept weighting.
lam_mat <- function(P, keep = rep(TRUE, nrow(P))) {
  attenuation_matrix(P[keep, ], truth$cat_true[keep], cat_label)
}
Lambda_plain <- list(
  cc04 = lam_mat(P04, measured),
  all04 = lam_mat(P04),
  cc04_zna = lam_mat(P04_zna, measured),
  cc1 = lam_mat(P1, measured)
)
cat("\nLeakage matrix Lambda, complete case, sdlog 0.4, no covariates (rows:",
    "drawn category;\ncolumns: true category):\n")
print(round(Lambda_plain$cc04, 3))

# ==============================================================================
# Step 4: Complete-case health file
# ==============================================================================
# Complete case = participants with a measured value; a measured 0 is a
# measured value. Filter ONLY the health file and keep the same exposure files
# and seed: the package draws every participant's categories in
# probability-file order before merging, so A and B share each overlapping
# participant's draws and differ only in who is analysed. (Filtering the
# exposure files instead would shift the draws.)
health_all_txt <- paths[["health"]]
health_cc_txt <- file.path(output_root, "uranium_health_cc.txt")
health_file_cols <- setdiff(names(health), c("rural", "cat_true"))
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
# A. Primary: complete case, sdlog that matches the measured data
calls$A <- call_with("A_complete_case_sdlog0.4",
                     birth_data_txt = health_cc_txt, targets = "eGFR",
                     regression_formula = f_full)
# B. Package default for missing measured data: participants without a
#    measured value keep the modeled probabilities alone
calls$B <- call_with("B_all_participants_sdlog0.4",
                     birth_data_txt = health_all_txt, targets = "eGFR",
                     regression_formula = f_full)
# C. Measured zeros as missing (the 1.1.0 behaviour): the same participants
#    as A, but those measured at 0 use the modeled probabilities alone
calls$C <- call_with("C_complete_case_zeros_as_missing",
                     birth_data_txt = health_cc_txt, targets = "eGFR",
                     regression_formula = f_full,
                     conc_data_csv = conc_zeros_na_csv)
# D. Binary outcome (0/1) with glmer
calls$D <- call_with("D_ckd_glmer",
                     birth_data_txt = health_cc_txt, targets = "ckd",
                     model_family = "binomial", regression_formula = f_small)
# E. Multi-category outcome with mclogit::mblogit. gfr_category is text, so
#    the package makes it a factor with alphabetical levels; the numeric
#    prefixes ("0_G1", "1_G2", "2_G3plus") keep 0_G1 as the reference.
calls$E <- call_with("E_gfr_category_mblogit",
                     birth_data_txt = health_cc_txt, targets = "gfr_category",
                     model_family = "multinomial",
                     regression_formula = f_small)
# F. Covariate imputation with MICE. The imputed covariates are numeric or
#    integer codes. mice_covs includes the outcome and ExposureLevel, as does
#    the default (NULL: the variables of the analysis model). Exposure draw j
#    gets its own covariate imputations (mice seed = seed + j - 1). mice_m = 1:
#    each exposure draw uses one completed dataset.
calls$F <- call_with("F_mice_covariates",
                     birth_data_txt = health_cc_txt, targets = "eGFR",
                     regression_formula = f_full,
                     impute_vars = c("bmi", "smoking", "income_cat"),
                     mice_covs = c("age", "female", "diabetes", "eGFR",
                                   "ExposureLevel"),
                     mice_m = 1, mice_maxit = 5, mice_method = "pmm")
# G. The package-default sdlog (1.0) for the measured data
calls$G <- call_with("G_complete_case_sdlog1",
                     birth_data_txt = health_cc_txt, targets = "eGFR",
                     regression_formula = f_full, default_sdlog = 1.0)

for (cl in calls) print_call(cl, exponentiate = identical(cl, calls$D))
failed <- vapply(calls, function(cl) !is.null(cl$error), logical(1))
if (any(failed)) {
  stop("geoExposeR call(s) failed: ", paste(names(calls)[failed],
                                             collapse = ", "))
}

# Rows analysed. A and B differ by the participants without a measured
# value; F keeps the participants that A drops for a missing covariate.
n_tab <- data.frame(
  call = c("A complete case", "B all participants", "F complete case + MICE"),
  n_analysed = c(
    n_used(h_cc, f_full, "eGFR"),
    n_used(h_all, f_full, "eGFR"),
    n_used(h_cc[, setdiff(names(h_cc), c("bmi", "smoking", "income_cat"))],
           f_full, "eGFR")
  )
)
n_tab$share_of_cohort <- round(n_tab$n_analysed / nrow(h_all), 3)
cat("\nParticipants analysed for eGFR:\n")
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
h_cc_true <- h_cc
h_cc_true[c("bmi", "smoking", "income_cat")] <- truth[
  match(h_cc$participant_id, truth$participant_id),
  .(bmi_true, smoking_true, income_true)
]
t_oracle <- proc.time()[["elapsed"]]
orc <- list(
  eGFR_cc = oracle(h_cc, f_full, "eGFR"),
  eGFR_all = oracle(h_all, f_full, "eGFR"),
  eGFR_cc_complete = oracle(h_cc_true, f_full, "eGFR"),
  ckd = oracle(h_cc, f_small, "ckd", "binomial"),
  gfr_category = oracle(h_cc, f_small, "gfr_category", "multinomial")
)
t_oracle <- proc.time()[["elapsed"]] - t_oracle

# ==============================================================================
# Step 7: Pooled estimates next to the known truth
# ==============================================================================
# Columns:
#   true        generating effect (eGFR; ckd and gfr_category are derived from
#               eGFR and the latent albuminuria, so they have none)
#   population  implied effect on the analysed outcome, from a fixed-effects
#               fit to about 500,000 simulated participants (the only value
#               the log odds ratios of ckd and gfr_category have)
#   oracle      this sample with the exposure known (same engine and rows)
#   lambda      the diagonal of the analysis's Lambda (below): the share of a
#               category's own effect that its drawn indicator keeps
#   Lambda x oracle   the expected pooled estimate, Lambda %*% (the oracle
#               estimates). Lambda is the analysis's leakage matrix
#               (analysis_attenuation() in sim_helpers.R): the Step 3 matrix
#               for the analysis's rows, with its covariates removed and, for
#               lmer (eGFR), its random intercept, weighted with the oracle's
#               variance components. For the log odds ratios (glmer,
#               mblogit) it applies the linear formula with the covariates
#               only, so there it is only a rough guide.
#   geoExposeR  the pooled estimate and its 95% interval
#   q.mi / oracle     the pooled estimate as a share of the oracle (blank
#               when the oracle's interval includes 0)
# Expect scatter around Lambda x oracle. It scales this sample's oracle, so it
# leaves out the Monte Carlo error of ndraws = 5 and any chance correlation in
# this sample between the probabilities and the outcome residuals; both are
# smaller than the pooled standard error (see the 12-cohort study in
# examples/simulated/uranium_kidney/README.md). The table after the truth
# tables shows how much each part of Lambda moves the expected value.
truth_of <- function(outcome) effects[effects$outcome == outcome, ]
res <- function(call, target) call$results[[target]]
lam_cc <- lambda_tab["sdlog 0.4, complete case", ]
# Each analysis's Lambda: its probabilities, rows and covariates, and the
# variance components of its oracle fit (lmer only)
Lam <- function(P, data, formula, target, oracle) {
  analysis_attenuation(P, data, "cat_true", formula, target, cat_label,
                       oracle = oracle)
}
Lambda <- list(
  A = Lam(P04, h_cc, f_full, "eGFR", orc$eGFR_cc),
  B = Lam(P04, h_all, f_full, "eGFR", orc$eGFR_all),
  C = Lam(P04_zna, h_cc, f_full, "eGFR", orc$eGFR_cc),
  D = Lam(P04, h_cc, f_small, "ckd", orc$ckd),
  E = Lam(P04, h_cc, f_small, "gfr_category", orc$gfr_category),
  F = Lam(P04, h_cc_true, f_full, "eGFR", orc$eGFR_cc_complete),
  G = Lam(P1, h_cc, f_full, "eGFR", orc$eGFR_cc)
)
cat("\nLeakage matrix Lambda of call A (covariates and random intercept):\n")
print(round(Lambda$A, 3))

tt <- list(
  A = truth_table(res(calls$A, "eGFR"), orc$eGFR_cc, Lambda$A,
                  truth_of("eGFR"), "A", "eGFR (mL/min/1.73 m2)"),
  D = truth_table(res(calls$D, "ckd"), orc$ckd, Lambda$D, truth_of("ckd"),
                  "D", "ckd (log OR)"),
  E = truth_table(res(calls$E, "gfr_category"), orc$gfr_category, Lambda$E,
                  truth_of("gfr_category"), "E", "gfr_category (log OR)")
)
primary <- do.call(rbind, tt)
cat("\n=== Primary analyses: complete case, default_sdlog = 0.4 ===\n")
print_truth_table(primary)
cat("true = generating effect; population = implied effect on the analysed",
    "outcome;\noracle = exposure known; Lambda x oracle = expected estimate,",
    "with the leakage between categories,\nthe covariates and (eGFR) the",
    "random intercept; for log odds ratios only a rough guide.\ngeoExposeR",
    "is expected near Lambda x oracle, give or take its standard error.\n")

# Each analysis with its Lambda, its one-category lambda (Step 3) and its
# Step 3 matrix without covariates
ch <- list(
  A = list(truth_table(res(calls$A, "eGFR"), orc$eGFR_cc, Lambda$A,
                       truth_of("eGFR"), "A complete case, sdlog 0.4",
                       "eGFR"), lam_cc, Lambda_plain$cc04),
  B = list(truth_table(res(calls$B, "eGFR"), orc$eGFR_all, Lambda$B,
                       truth_of("eGFR"), "B all participants, sdlog 0.4",
                       "eGFR"),
           lambda_tab["sdlog 0.4, all participants", ], Lambda_plain$all04),
  C = list(truth_table(res(calls$C, "eGFR"), orc$eGFR_cc, Lambda$C,
                       truth_of("eGFR"), "C zeros as missing (1.1.0)",
                       "eGFR"),
           lambda_tab["sdlog 0.4, complete case, zeros as missing", ],
           Lambda_plain$cc04_zna),
  F = list(truth_table(res(calls$F, "eGFR"), orc$eGFR_cc_complete, Lambda$F,
                       truth_of("eGFR"), "F complete case + MICE", "eGFR"),
           lam_cc, Lambda_plain$cc04),
  G = list(truth_table(res(calls$G, "eGFR"), orc$eGFR_cc, Lambda$G,
                       truth_of("eGFR"), "G complete case, sdlog 1.0",
                       "eGFR"),
           lambda_tab["sdlog 1.0, complete case", ], Lambda_plain$cc1)
)
choices <- do.call(rbind, lapply(ch, `[[`, 1))
cat("\n=== How the analysis choices move the estimate (eGFR,",
    "mL/min/1.73 m2) ===\n")
print_truth_table(choices)

# Three expected values: one category at a time (lambda x oracle), with the
# leakage but without covariates (the Step 3 matrix), and the truth tables'
# Lambda x oracle (leakage, covariates and random intercept)
expected_tab <- function(x, lam, L_plain) {
  key <- paste(x$analysis, x$outcome, x$level)
  plain <- rep(NA_real_, nrow(x))
  for (k in unique(key)) {
    i <- which(key == k)
    o <- x$oracle[i][match(colnames(L_plain), x$term[i])]
    plain[i] <- as.vector(L_plain %*% o)[match(x$term[i], rownames(L_plain))]
  }
  f <- function(v) formatC(v, digits = 2, format = "f")
  data.frame(
    analysis = sub(" .*", "", x$analysis),
    outcome = ifelse(nzchar(x$level), paste(x$outcome, x$level), x$outcome),
    term = x$term,
    oracle = f(x$oracle),
    `lambda x oracle` = f(unname(lam[x$term]) * x$oracle),
    `no covariates` = f(plain),
    `Lambda x oracle` = f(x$expected),
    geoExposeR = f(x$q.mi),
    check.names = FALSE
  )
}
# One line per row, whatever the console width
print_lines <- function(d) {
  w <- vapply(names(d), function(nm) max(nchar(c(nm, d[[nm]]))), 0)
  line <- function(v) paste0(" ", paste(sprintf("%-*s", w, v), collapse = "  "))
  cat(line(names(d)), "\n", sep = "")
  for (i in seq_len(nrow(d))) cat(line(unlist(d[i, ])), "\n", sep = "")
}
cat("\n=== Expected value, one category at a time and with leakage ===\n")
print_lines(rbind(
  do.call(rbind, lapply(ch, function(x) expected_tab(x[[1]], x[[2]],
                                                     x[[3]]))),
  expected_tab(rbind(tt$D, tt$E), lam_cc, Lambda_plain$cc04)
))
cat("no covariates = the Step 3 Lambda x oracle. The leakage moves the",
    "expected value away from 0:\nthe drawn 30+ category also goes to",
    "participants who are truly 10-30, so it picks up part\nof that",
    "category's effect. The random intercept's weighting moves it back a",
    "little: the\nprobabilities are nearly constant within a unit, so the",
    "differences between its participants'\ndraws carry almost no exposure",
    "information. For the log odds ratios (D, E) the matrices are\nrough",
    "guides. A single run with ndraws = 5 scatters around Lambda x oracle:",
    "over 12 simulated\ncohorts the SD of (estimate - Lambda x oracle) for",
    "eGFR was 0.29 (10-30) and 0.60 (30+), and 0.27 and\n0.34",
    "with 40 draws.\n")

# Odds ratios for the binary outcome
d <- res(calls$D, "ckd")
cat("\nCKD odds ratios (geoExposeR, pooled):\n")
print(data.frame(term = d$term, OR = round(exp(d$q.mi), 2),
                 OR.low = round(exp(d$conf.low), 2),
                 OR.high = round(exp(d$conf.high), 2),
                 oracle_OR = round(exp(orc$ckd$estimate), 2),
                 population_OR = round(exp(truth_of("ckd")$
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
            t_oracle, orc$gfr_category$n_mclogit_warnings[1]),
    sprintf("%.0f s.\n", proc.time()[["elapsed"]] - script_start))

lam_range <- range(lambda_tab[c("sdlog 0.4, all participants",
                                 "sdlog 0.4, complete case"), ])
cat(sprintf("
What to take away
-----------------
* The oracle recovers the true effects; geoExposeR's pooled estimates are
  attenuated toward 0 by exposure misclassification. lambda is %.2f-%.2f here
  even with the sdlog that matches the measured data, because the
  domestic-well model is weak and the weight is an area share, not each
  participant's own source. On average (the 12-cohort study in the README)
  the pooled estimates sit near Lambda x oracle and further from 0 than
  lambda x oracle: the drawn 30+ category also picks up part of the 10-30
  effect (leakage between categories). One run with 5 draws, like this one,
  scatters around Lambda x oracle by about 0.3 (10-30) and 0.6 (30+).
", lam_range[1], lam_range[2]))
cat("* Rubin's rules add the between-draw variance, so the intervals reflect
  exposure uncertainty. They are centred on the attenuated value, though, so
  an interval that includes 0 here does not mean the exposure has no effect.
* Keep measured zeros (A vs C): a 0 means every sample was below the
  detection limit, which is information. Treating it as missing (1.1.0) gives
  those participants the modeled well probabilities and lowers lambda.
* What else moves lambda: an sdlog that matches the measured data (A vs G),
  and who is analysed (A vs B). Covariate imputation (F) keeps the
  participants a complete-covariate analysis drops; it does not change the
  exposure attenuation.
* With ndraws = 5 the pooled values are noisy; in practice, run a pilot (e.g.
  ndraws = 20) and rerun with the ndraws that its message suggests.
")
cat("Outputs:", normalizePath(output_root), "\n")
