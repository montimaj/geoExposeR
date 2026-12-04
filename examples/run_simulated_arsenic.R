#' =============================================================================
#' Example: SIMULATED participant-level arsenic cohort (blood pressure)
#' =============================================================================
#'
#' SIMULATED DATA. examples/simulated/arsenic_bp/ holds a synthetic cohort of
#' adults aged 45+ nested in 1,100 synthetic geographic units. No row describes
#' a real person or place. Every generating number is calibrated to a public
#' source or is a stated design choice (see examples/simulated/arsenic_bp/
#' README.md), and the data have a KNOWN truth: blood pressure rises by a fixed
#' amount in the true 5-10 and 10+ ug/L arsenic categories.
#'
#' The input files have the structure of a participant-level cohort analysis:
#'   - arsenic_model_prob.csv (model_prob_csv): one row per participant with
#'     modeled domestic-well probabilities p_lt5, p_5to10, p_ge10.
#'   - arsenic_measured_conc.csv (conc_data_csv): the measured public-supply
#'     value pws_arsenic_ugL (NA for about 1 in 5 participants, exactly 0 when
#'     every compliance sample was below the 0.5 ug/L reporting limit) and
#'     pct_domestic_well, the area's percentage on domestic wells.
#'   - arsenic_health.txt (birth_data_txt): outcomes SBP, DBP, hypertension
#'     (0/1) and bp_stage (4 levels), covariates with missing values, rucc and
#'     unit_id.
#' The truth files (arsenic_truth.csv, arsenic_truth_effects.csv) are never
#' passed to geoExposeR; this script uses them only to score the results.
#'
#' What the script runs (ndraws = 5, one output folder per call):
#'   A. Complete case (primary): participants with a measured value, SBP and
#'      DBP, lmer, default_sdlog = 1.0 (the package default).
#'   B. Package default for missing measured data: everyone, so participants
#'      without a measured value use the modeled probabilities alone.
#'   C. sdlog sensitivity: as A with default_sdlog = 0.4, the spread the
#'      simulated compliance data actually imply.
#'   D. Binary outcome: hypertension (0/1) with glmer (binomial).
#'   E. Multi-category outcome: bp_stage (text, so it becomes a factor) with
#'      the mixed multinomial engine (mclogit::mblogit).
#'   F. Covariate imputation: SBP with impute_vars = bmi, income_cat, smoking.
#'   G. Participant-level weight: a self-reported water source in place of the
#'      area percentage.
#' It then fits each model once on the TRUE category (the "oracle") and prints
#' the pooled estimates next to the true effects.
#'
#' Run from the package root (about 40 s on a recent laptop; the glmer and
#' mblogit calls take most of it):
#'   Rscript examples/run_simulated_arsenic.R
#' Outputs go only to examples/output_simulated_arsenic/ (git-ignored).
#' To rebuild the data (byte-identical for the same seed):
#'   Rscript examples/simulated/arsenic_bp/generate_arsenic.R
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
data_dir <- file.path("examples", "simulated", "arsenic_bp")
paths <- c(
  prob = file.path(data_dir, "arsenic_model_prob.csv"),
  conc = file.path(data_dir, "arsenic_measured_conc.csv"),
  health = file.path(data_dir, "arsenic_health.txt"),
  truth = file.path(data_dir, "arsenic_truth.csv"),
  effects = file.path(data_dir, "arsenic_truth_effects.csv")
)
if (!all(file.exists(paths))) {
  stop("Simulated arsenic files not found in ", data_dir, ". Run this script ",
       "from the package root, or rebuild the data with\n  Rscript ",
       "examples/simulated/arsenic_bp/generate_arsenic.R")
}

# Every output of this script goes under one root. The package requires the
# parent of each output_dir to exist, so create the root first; each call then
# gets its own subfolder, because <target>_pooled_results.csv is overwritten.
output_root <- file.path("examples", "output_simulated_arsenic")
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
writeLines(c(
  "# Output of examples/run_simulated_arsenic.R",
  "",
  "SIMULATED DATA. Every file in this folder was computed from the synthetic",
  "cohort in examples/simulated/arsenic_bp/. Nothing here describes real",
  "people or places. The folder is git-ignored and is rewritten on every run."
), file.path(output_root, "README.md"))

ndraws <- 5     # 5 keeps the example fast; for a real analysis, run a pilot
                # (e.g. 20) and rerun with the ndraws its message suggests
seed <- 12345   # the package default
cat_label <- c("<5", "5-10", "10+")   # same length as prob_cols
cutoffs <- c(5, 10)                    # ug/L; 10 is the EPA MCL

# Formulas. The exposure enters as as.factor(ExposureLevel); unit_id is the
# random intercept and is only in the health file. rural is created by the
# package from rucc (rucc_col = "rucc": rural = rucc > 3). rural is the only
# confounder in the simulation, so any formula that includes it estimates the
# exposure effect without bias when the exposure is known.
f_full <- paste(
  "~ as.factor(ExposureLevel) + age + female + as.factor(race) +",
  "as.factor(educ) + as.factor(income_cat) + as.factor(smoking) + bmi +",
  "rural + (1 | unit_id)"
)
# glmer and mblogit dominate the run time, so D and E use a smaller set that
# still contains the confounder.
f_small <- paste(
  "~ as.factor(ExposureLevel) + age + female + as.factor(race) + rural +",
  "(1 | unit_id)"
)

# Arguments shared by every perform_sensitivity_analysis() call
common <- list(
  ndraws = ndraws,
  model_prob_csv = paths[["prob"]],
  conc_data_csv = paths[["conc"]],
  id_col = "participant_id",           # character IDs: not zero-padded
  record_id_col = "participant_id",
  prob_cols = c("p_lt5", "p_5to10", "p_ge10"),
  pop_well_col = "row_weight",         # required; unused with one row per ID
  conc_raw_col = "pws_arsenic_ugL",    # NA = no measurement, 0 = non-detect
  pwell_col = "pct_domestic_well",     # weight on the modeled probabilities
  conc_cutoffs = cutoffs,
  cat_label = cat_label,
  drop_cat_label_ref = "<5",           # one reference label
  rucc_col = "rucc",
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
health[, rural := rucc > 3]   # what rucc_col creates inside the package
health[truth, on = "participant_id", cat_true := i.cat_true]

measured <- !is.na(conc$pws_arsenic_ugL)
cc_ids <- conc$participant_id[measured]
cs <- summarize_clusters(health$unit_id)

cat("\n=== Simulated arsenic cohort ===\n")
cat(sprintf("Participants: %d in %d units (cluster size median %g, 90th",
            nrow(health), cs[["units"]], cs[["median"]]),
    sprintf("percentile %g, max %g; %.0f%% of units have 1 participant)\n",
            cs[["p90"]], cs[["max"]], 100 * cs[["singleton_share"]]))
cat(sprintf("Measured value missing: %.1f%% of participants;",
            100 * mean(!measured)),
    sprintf("exactly 0 (all samples below the 0.5 ug/L limit): %.1f%% of",
            100 * mean(conc$pws_arsenic_ugL[measured] == 0)),
    "those measured\n")
w <- conc$pct_domestic_well
cat(sprintf("pct_domestic_well: 0 for %.1f%%, 1-99 for %.1f%%, 100 for %.1f%%",
            100 * mean(w == 0), 100 * mean(w > 0 & w < 100),
            100 * mean(w == 100)),
    sprintf("of participants (mean %.1f)\n", mean(w)))
cat("Covariate missingness:",
    sprintf("bmi %.1f%%, income_cat %.1f%%, smoking %.1f%%; any %.1f%%\n",
            100 * mean(is.na(health$bmi)), 100 * mean(is.na(health$income_cat)),
            100 * mean(is.na(health$smoking)),
            100 * mean(!complete.cases(health[, .(bmi, income_cat, smoking)]))))

# The combined probabilities the package samples from, computed by the
# package's own loader (exposure_probabilities() in sim_helpers.R).
probs <- function(sdlog, pwell_col = "pct_domestic_well") {
  P <- exposure_probabilities(
    paths[["prob"]], paths[["conc"]], id_col = "participant_id",
    prob_cols = common$prob_cols, pop_well_col = "row_weight",
    conc_raw_col = "pws_arsenic_ugL", pwell_col = pwell_col,
    conc_cutoffs = cutoffs, default_sdlog = sdlog, cat_label = cat_label
  )
  out <- P[truth$participant_id, , drop = FALSE]   # truth-file order
  attr(out, "method") <- attr(P, "method")           # "package" or "replica"
  out
}
P1 <- probs(1.0)
P04 <- probs(0.4)
P1_self <- probs(1.0, "pct_domestic_selfreport")
# With the default sdlog = 1.0, a public system measured at 2 ug/L still gets
# about a 6% chance of 10+, although its true within-system spread is small,
# so the combined probabilities put too much mass on 10+. An sdlog that
# matches the measured data (about 0.4 here) is better calibrated.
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

# ATTENUATION. geoExposeR draws each participant's category from P. Given P,
# the draw is independent of the true category, so the drawn indicator for
# category k only partly agrees with the true one. For one indicator in a
# linear model the expected coefficient is lambda_k x (true effect), with
#   lambda_k = Cov(1{true = k}, P_k) / [mean(P_k) (1 - mean(P_k))].
# lambda is 1 when P puts all its mass on the true category, and 0 when P
# carries no information about it. Here the domestic-well model is about as
# weak as the published one (it flags only about a third of the wells that
# are above 10 ug/L), and the weight is an AREA share, so lambda is small. It
# is larger with the sdlog that matches the measured data (0.4), among
# participants with a measured value, and with participant-level source
# information. Rubin's rules widen the intervals for exposure uncertainty, but
# they do not undo this attenuation.
lam <- function(P, keep = rep(TRUE, nrow(P))) {
  attenuation_lambda(P[keep, ], truth$cat_true[keep], cat_label)
}
lambda_tab <- rbind(
  `sdlog 1.0, all participants` = lam(P1),
  `sdlog 1.0, complete case` = lam(P1, measured),
  `sdlog 0.4, all participants` = lam(P04),
  `sdlog 0.4, complete case` = lam(P04, measured),
  `sdlog 1.0, complete case, self-reported source` = lam(P1_self, measured)
)
cat("\nAttenuation factor lambda by category (probabilities from the",
    attr(P1, "method"), "loader):\n")
print(round(lambda_tab, 3))

# LEAKAGE BETWEEN CATEGORIES. lambda looks at one category at a time. With two
# exposed categories, the coefficient of a drawn category also picks up part
# of the OTHER category's effect: participants who are truly 5-10 often have a
# raised P(10+), and the reverse. attenuation_matrix() (sim_helpers.R) gives
# Lambda (rows: drawn category, columns: true category), and the expected
# coefficients are Lambda %*% (true effects); the off-diagonal entries are the
# leakage. Without covariates it is
#   Lambda = [diag(pbar) - pbar pbar']^-1 Cov(P, 1{true category}),
# with pbar the mean of P. Step 7 uses each analysis's own Lambda, which also
# removes the covariates and applies lmer's random-intercept weighting.
Lambda_cc1 <- attenuation_matrix(P1[measured, ], truth$cat_true[measured],
                                 cat_label)
cat("\nLeakage matrix Lambda, complete case, sdlog 1.0, no covariates (rows:",
    "drawn category;\ncolumns: true category):\n")
print(round(Lambda_cc1, 3))

# ==============================================================================
# Step 4: Complete-case health file
# ==============================================================================
# Complete case = participants with a measured value. Filter ONLY the health
# file and keep the same exposure files and seed: the package draws every
# participant's categories in probability-file order before merging, so A and
# B share each overlapping participant's draws and differ only in who is
# analysed. (Filtering the exposure files instead would shift the draws.)
health_all_txt <- paths[["health"]]
health_cc_txt <- file.path(output_root, "arsenic_health_cc.txt")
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
# A. Primary: complete case, package-default sdlog
calls$A <- call_with("A_complete_case_sdlog1",
                     birth_data_txt = health_cc_txt, targets = c("SBP", "DBP"),
                     regression_formula = f_full, default_sdlog = 1.0)
# B. Package default for missing measured data: participants without a
#    measured value keep the modeled probabilities alone
calls$B <- call_with("B_all_participants_sdlog1",
                     birth_data_txt = health_all_txt,
                     targets = c("SBP", "DBP"), regression_formula = f_full,
                     default_sdlog = 1.0)
# C. sdlog that matches the simulated compliance data (about 0.4)
calls$C <- call_with("C_complete_case_sdlog0.4",
                     birth_data_txt = health_cc_txt, targets = c("SBP", "DBP"),
                     regression_formula = f_full, default_sdlog = 0.4)
# D. Binary outcome (0/1) with glmer
calls$D <- call_with("D_hypertension_glmer",
                     birth_data_txt = health_cc_txt, targets = "hypertension",
                     model_family = "binomial", regression_formula = f_small,
                     default_sdlog = 1.0)
# E. Multi-category outcome with mclogit::mblogit. bp_stage is text, so the
#    package makes it a factor with alphabetical levels; the numeric prefixes
#    ("0_normal", "1_elevated", ...) keep 0_normal as the reference.
calls$E <- call_with("E_bp_stage_mblogit",
                     birth_data_txt = health_cc_txt, targets = "bp_stage",
                     model_family = "multinomial", regression_formula = f_small,
                     default_sdlog = 1.0)
# F. Covariate imputation with MICE. The imputed covariates are numeric or
#    integer codes. mice_covs includes the outcome and ExposureLevel, as does
#    the default (NULL: the variables of the analysis model). Exposure draw j
#    gets its own covariate imputations (mice seed = seed + j - 1). mice_m = 1:
#    each exposure draw uses one completed dataset.
calls$F <- call_with("F_mice_covariates",
                     birth_data_txt = health_cc_txt, targets = "SBP",
                     regression_formula = f_full, default_sdlog = 1.0,
                     impute_vars = c("bmi", "income_cat", "smoking"),
                     mice_covs = c("age", "female", "educ", "rucc", "SBP",
                                   "ExposureLevel"),
                     mice_m = 1, mice_maxit = 5, mice_method = "pmm")
# G. A participant-level weight: self-reported source (100 = own well,
#    0 = public supply; 5% misreported, 10% unknown and set to the area share)
calls$G <- call_with("G_selfreport_weight",
                     birth_data_txt = health_cc_txt, targets = c("SBP", "DBP"),
                     regression_formula = f_full, default_sdlog = 1.0,
                     pwell_col = "pct_domestic_selfreport")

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
    n_used(h_cc, f_full, "SBP"),
    n_used(h_all, f_full, "SBP"),
    n_used(h_cc[, setdiff(names(h_cc), c("bmi", "income_cat", "smoking"))],
           f_full, "SBP")
  )
)
n_tab$share_of_cohort <- round(n_tab$n_analysed / nrow(h_all), 3)
cat("\nParticipants analysed for SBP:\n")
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
h_cc_true[c("bmi", "income_cat", "smoking")] <- truth[
  match(h_cc$participant_id, truth$participant_id),
  .(bmi_true, income_true, smoking_true)
]
t_oracle <- proc.time()[["elapsed"]]
orc <- list(
  SBP_cc = oracle(h_cc, f_full, "SBP"),
  DBP_cc = oracle(h_cc, f_full, "DBP"),
  SBP_all = oracle(h_all, f_full, "SBP"),
  DBP_all = oracle(h_all, f_full, "DBP"),
  SBP_cc_complete = oracle(h_cc_true, f_full, "SBP"),
  hypertension = oracle(h_cc, f_small, "hypertension", "binomial"),
  bp_stage = oracle(h_cc, f_small, "bp_stage", "multinomial")
)
t_oracle <- proc.time()[["elapsed"]] - t_oracle

# ==============================================================================
# Step 7: Pooled estimates next to the known truth
# ==============================================================================
# Columns:
#   true        generating effect (on UNTREATED blood pressure for SBP/DBP)
#   population  implied effect on the analysed outcome, from a fixed-effects
#               fit to about 500,000 simulated participants. Treatment dilutes
#               the measured-BP effect; hypertension and bp_stage are derived
#               from BP, so their log odds ratios exist only as this value.
#   oracle      this sample with the exposure known (same engine and rows)
#   lambda      the diagonal of the analysis's Lambda (below): the share of a
#               category's own effect that its drawn indicator keeps
#   Lambda x oracle   the expected pooled estimate, Lambda %*% (the oracle
#               estimates). Lambda is the analysis's leakage matrix
#               (analysis_attenuation() in sim_helpers.R): it adds the leakage
#               between 5-10 and 10+ (Step 3) and accounts for the analysis's
#               rows and covariates and, for lmer (SBP, DBP), its random
#               intercept, weighted with the oracle's variance components.
#               For the log odds ratios (glmer, mblogit) it applies the linear
#               formula with the covariates only, so there it is only a rough
#               guide.
#   geoExposeR  the pooled estimate and its 95% interval
#   q.mi / oracle     the pooled estimate as a share of the oracle (blank
#               when the oracle's interval includes 0)
# Expect scatter around Lambda x oracle. It scales this sample's oracle, so it
# leaves out the Monte Carlo error of ndraws = 5 and any chance correlation in
# this sample between the probabilities and the outcome residuals; both are
# smaller than the pooled standard error. Over 12 simulated cohorts (seeds
# 1-12, 40 draws) the pooled SBP estimates averaged 0.33 (5-10) and 0.94 mmHg
# (10+), against a mean Lambda x oracle of 0.47 and 1.01 and a mean exact
# expectation over draws (from each cohort's outcome rather than its oracle)
# of 0.36 and 0.88. The one-category lambda x oracle (0.21 and 0.86) leaves
# out the leakage that pushes the 5-10 estimate away from 0; for 10+ it lands
# near the pooled mean only because that leakage and the random intercept's
# extra attenuation roughly cancel. The oracle averaged 3.9 mmHg for 10+, yet
# all 12 pooled intervals included 0 (see
# examples/simulated/arsenic_bp/README.md).
truth_of <- function(outcome) effects[effects$outcome == outcome, ]
res <- function(call, target) call$results[[target]]
# Each analysis's Lambda: its probabilities, rows and covariates, and the
# variance components of its oracle fit (lmer only)
Lam <- function(P, data, formula, target, oracle) {
  analysis_attenuation(P, data, "cat_true", formula, target, cat_label,
                       oracle = oracle)
}
Lambda <- list(
  A_SBP = Lam(P1, h_cc, f_full, "SBP", orc$SBP_cc),
  A_DBP = Lam(P1, h_cc, f_full, "DBP", orc$DBP_cc),
  B_SBP = Lam(P1, h_all, f_full, "SBP", orc$SBP_all),
  B_DBP = Lam(P1, h_all, f_full, "DBP", orc$DBP_all),
  C_SBP = Lam(P04, h_cc, f_full, "SBP", orc$SBP_cc),
  C_DBP = Lam(P04, h_cc, f_full, "DBP", orc$DBP_cc),
  D = Lam(P1, h_cc, f_small, "hypertension", orc$hypertension),
  E = Lam(P1, h_cc, f_small, "bp_stage", orc$bp_stage),
  F_SBP = Lam(P1, h_cc_true, f_full, "SBP", orc$SBP_cc_complete),
  G_SBP = Lam(P1_self, h_cc, f_full, "SBP", orc$SBP_cc),
  G_DBP = Lam(P1_self, h_cc, f_full, "DBP", orc$DBP_cc)
)
cat("\nLeakage matrix Lambda of call A (SBP; covariates and random",
    "intercept):\n")
print(round(Lambda$A_SBP, 3))

primary <- rbind(
  truth_table(res(calls$A, "SBP"), orc$SBP_cc, Lambda$A_SBP, truth_of("SBP"),
              "A", "SBP (mmHg)"),
  truth_table(res(calls$A, "DBP"), orc$DBP_cc, Lambda$A_DBP, truth_of("DBP"),
              "A", "DBP (mmHg)"),
  truth_table(res(calls$D, "hypertension"), orc$hypertension, Lambda$D,
              truth_of("hypertension"), "D", "hypertension (log OR)"),
  truth_table(res(calls$E, "bp_stage"), orc$bp_stage, Lambda$E,
              truth_of("bp_stage"), "E", "bp_stage (log OR)")
)
cat("\n=== Primary analyses: complete case, default_sdlog = 1.0 ===\n")
print_truth_table(primary)
cat("true = generating effect (untreated BP); population = implied effect on",
    "the analysed outcome;\noracle = exposure known; Lambda x oracle =",
    "expected estimate, with the leakage between categories,\nthe covariates",
    "and (SBP, DBP) the random intercept; for log odds ratios only a rough",
    "guide.\ngeoExposeR is expected near Lambda x oracle, give or take its",
    "standard error.\n")

choices <- rbind(
  truth_table(res(calls$A, "SBP"), orc$SBP_cc, Lambda$A_SBP, truth_of("SBP"),
              "A complete case, sdlog 1.0", "SBP"),
  truth_table(res(calls$B, "SBP"), orc$SBP_all, Lambda$B_SBP,
              truth_of("SBP"), "B all participants, sdlog 1.0", "SBP"),
  truth_table(res(calls$C, "SBP"), orc$SBP_cc, Lambda$C_SBP,
              truth_of("SBP"), "C complete case, sdlog 0.4", "SBP"),
  truth_table(res(calls$F, "SBP"), orc$SBP_cc_complete, Lambda$F_SBP,
              truth_of("SBP"), "F complete case + MICE", "SBP"),
  truth_table(res(calls$G, "SBP"), orc$SBP_cc, Lambda$G_SBP,
              truth_of("SBP"), "G self-reported source", "SBP"),
  truth_table(res(calls$A, "DBP"), orc$DBP_cc, Lambda$A_DBP, truth_of("DBP"),
              "A complete case, sdlog 1.0", "DBP"),
  truth_table(res(calls$B, "DBP"), orc$DBP_all, Lambda$B_DBP,
              truth_of("DBP"), "B all participants, sdlog 1.0", "DBP"),
  truth_table(res(calls$C, "DBP"), orc$DBP_cc, Lambda$C_DBP,
              truth_of("DBP"), "C complete case, sdlog 0.4", "DBP"),
  truth_table(res(calls$G, "DBP"), orc$DBP_cc, Lambda$G_DBP,
              truth_of("DBP"), "G self-reported source", "DBP")
)
cat("\n=== How the analysis choices move the estimate (SBP and DBP, mmHg)",
    "===\n")
print_truth_table(choices)

# Odds ratios for the binary outcome
d <- res(calls$D, "hypertension")
cat("\nHypertension odds ratios (geoExposeR, pooled):\n")
print(data.frame(term = d$term, OR = round(exp(d$q.mi), 2),
                 OR.low = round(exp(d$conf.low), 2),
                 OR.high = round(exp(d$conf.high), 2),
                 oracle_OR = round(exp(orc$hypertension$estimate), 2),
                 population_OR = round(exp(truth_of("hypertension")$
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
            t_oracle, orc$bp_stage$n_mclogit_warnings[1]),
    sprintf("%.0f s.\n", proc.time()[["elapsed"]] - script_start))

lam_range <- range(lambda_tab[c("sdlog 1.0, all participants",
                                 "sdlog 1.0, complete case"), ])
cat(sprintf("
What to take away
-----------------
* The oracle recovers the true effects; exposure misclassification
  attenuates geoExposeR's pooled estimates toward 0, to about
  Lambda x oracle, give or take their standard error. lambda (one category at
  a time) is %.2f-%.2f here at the default sdlog, because the domestic-well
  model is weak and the weight is an area share, not each participant's own
  source. Each drawn category also picks up part of the other category's
  effect (leakage), so the 5-10 estimate sits further from 0 than lambda
  alone suggests.
", lam_range[1], lam_range[2]))
cat("* Rubin's rules add the between-draw variance, so the intervals reflect
  exposure uncertainty. They are centred on the attenuated value, though, so
  an interval that includes 0 here does not mean the exposure has no effect.
* What moves lambda: an sdlog that matches the measured data (C), restricting
  to participants with a measured value (A vs B), and participant-level source
  information (G). Covariate imputation (F) keeps the participants a complete-
  covariate analysis drops; it does not change the exposure attenuation.
* With ndraws = 5 the pooled values are noisy; in practice, run a pilot (e.g.
  ndraws = 20) and rerun with the ndraws that its message suggests.
")
cat("Outputs:", normalizePath(output_root), "\n")
