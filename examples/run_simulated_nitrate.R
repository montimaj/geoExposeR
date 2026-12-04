#' =============================================================================
#' Example: SIMULATED participant-level nitrate birth cohort (residential moves)
#' =============================================================================
#'
#' SIMULATED DATA. examples/simulated/nitrate_birth/ holds a synthetic cohort of
#' singleton births nested in 1,100 synthetic tract-like units. No row
#' describes a real person or place. Every generating number is calibrated to a
#' public source or is a stated design choice (see
#' examples/simulated/nitrate_birth/README.md), and the data have a KNOWN
#' truth: birth weight falls, and preterm birth becomes more likely, in the true
#' 5-10 and 10+ mg/L (as N) categories of the pregnancy-average tap-water
#' nitrate.
#'
#' The input files have the structure of a participant-level birth-cohort
#' analysis with residential histories:
#'   - nitrate_model_prob.csv (model_prob_csv): one row per ADDRESS, with
#'     modeled domestic-well probabilities p_lt5, p_5to10, p_ge10 and
#'     days_at_address. A mother who moved during pregnancy (about 15%) has two
#'     rows with the same participant_id, one per address.
#'   - nitrate_measured_conc.csv (conc_data_csv): the same rows in the same
#'     order, with the measured public-supply nitrate pws_nitrate_mgL_N (NA for
#'     about 7% of rows) and pct_domestic_well, the unit's percentage on
#'     domestic wells.
#'   - nitrate_health.txt (birth_data_txt): one row per birth with BWT,
#'     preterm (0/1), ga_category (3 levels), covariates with missing values,
#'     ag_high and unit_id (the unit of the address at delivery).
#' The truth files (nitrate_truth.csv, nitrate_truth_rows.csv,
#' nitrate_truth_effects.csv) are never passed to geoExposeR; this script uses
#' them only to score the results.
#'
#' Residential moves: pop_well_col = "days_at_address", so geoExposeR averages
#' a mother's address rows weighted by the days she lived at each before it
#' draws her exposure category. The two rows must be adjacent and in the same
#' order in both exposure files.
#'
#' What the script runs (ndraws = 5, one output folder per call):
#'   A. Primary, the package default for missing measured data: all births,
#'      BWT, lmer, default_sdlog = 0.3 (the spread the simulated compliance
#'      data imply). An address without a measured value uses the modeled
#'      probabilities alone.
#'   B. sdlog sensitivity: as A with the package default default_sdlog = 1.0.
#'   C. Complete case: births with a measured value at every address.
#'   D. Binary outcome: preterm (0/1) with glmer (binomial).
#'   E. Multi-category outcome: ga_category (text, so it becomes a factor) with
#'      the mixed multinomial engine (mclogit::mblogit).
#'   F. Covariate imputation: BWT with impute_vars = bmi, educ.
#' It then fits each model once on the TRUE category of the pregnancy-average
#' concentration (the "oracle") and prints the pooled estimates next to the
#' true effects.
#'
#' Run from the package root (about 40 s on a recent laptop; the glmer and
#' mblogit calls take most of it):
#'   Rscript examples/run_simulated_nitrate.R
#' Outputs go only to examples/output_simulated_nitrate/ (git-ignored).
#' To rebuild the data (byte-identical for the same seed):
#'   Rscript examples/simulated/nitrate_birth/generate_nitrate.R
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
data_dir <- file.path("examples", "simulated", "nitrate_birth")
paths <- c(
  prob = file.path(data_dir, "nitrate_model_prob.csv"),
  conc = file.path(data_dir, "nitrate_measured_conc.csv"),
  health = file.path(data_dir, "nitrate_health.txt"),
  truth = file.path(data_dir, "nitrate_truth.csv"),
  truth_rows = file.path(data_dir, "nitrate_truth_rows.csv"),
  effects = file.path(data_dir, "nitrate_truth_effects.csv")
)
if (!all(file.exists(paths))) {
  stop("Simulated nitrate files not found in ", data_dir, ". Run this script ",
       "from the package root, or rebuild the data with\n  Rscript ",
       "examples/simulated/nitrate_birth/generate_nitrate.R")
}

# Every output of this script goes under one root. The package requires the
# parent of each output_dir to exist, so create the root first; each call then
# gets its own subfolder, because <target>_pooled_results.csv is overwritten.
output_root <- file.path("examples", "output_simulated_nitrate")
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)
writeLines(c(
  "# Output of examples/run_simulated_nitrate.R",
  "",
  "SIMULATED DATA. Every file in this folder was computed from the synthetic",
  "cohort in examples/simulated/nitrate_birth/. Nothing here describes real",
  "people or places. The folder is git-ignored and is rewritten on every run."
), file.path(output_root, "README.md"))

ndraws <- 5     # 5 keeps the example fast; for a real analysis, run a pilot
                # (e.g. 20) and rerun with the ndraws its message suggests
seed <- 12345   # the package default
cat_label <- c("<5", "5-10", "10+")   # same length as prob_cols
cutoffs <- c(5, 10)                    # mg/L as N; 10 is the EPA MCL
sdlog_cal <- 0.3   # the spread of the simulated compliance data (README)

# Formulas. The exposure enters as as.factor(ExposureLevel); unit_id (the unit
# at delivery) is the random intercept and is only in the health file. ag_high
# (an agricultural unit) is the only confounder in the simulation, so any
# formula that includes it estimates the exposure effect without bias when the
# exposure is known.
f_full <- paste(
  "~ as.factor(ExposureLevel) + mage + as.factor(race) + as.factor(educ) +",
  "as.factor(parity) + smoke + medicaid + bmi + infant_female + ag_high +",
  "(1 | unit_id)"
)
# glmer and mblogit dominate the run time, so D and E use a smaller set that
# still contains the confounder.
f_small <- paste(
  "~ as.factor(ExposureLevel) + mage + smoke + medicaid + ag_high +",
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
  pop_well_col = "days_at_address",    # weights a mover's address rows
  conc_raw_col = "pws_nitrate_mgL_N",  # NA = no measurement at that address
  pwell_col = "pct_domestic_well",     # weight on the modeled probabilities
  conc_cutoffs = cutoffs,
  cat_label = cat_label,
  drop_cat_label_ref = "<5",           # one reference label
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
truth_rows <- data.table::fread(paths[["truth_rows"]])
effects <- as.data.frame(data.table::fread(paths[["effects"]]))
stopifnot(identical(prob$participant_id, conc$participant_id),
          identical(prob$participant_id, truth_rows$participant_id),
          identical(health$participant_id, truth$participant_id))
health[truth, on = "participant_id", cat_true := i.cat_true]

# A birth is in the complete case when every one of its addresses has a
# measured value
rows_measured <- !is.na(conc$pws_nitrate_mgL_N)
complete_by_id <- tapply(rows_measured, conc$participant_id, all)
cc_ids <- names(complete_by_id)[complete_by_id]
measured <- truth$participant_id %in% cc_ids   # per birth, truth-file order
cs <- summarize_clusters(health$unit_id)

cat("\n=== Simulated nitrate birth cohort ===\n")
cat(sprintf("Births: %d in %d units at delivery (cluster size median %g, 90th",
            nrow(health), cs[["units"]], cs[["median"]]),
    sprintf("percentile %g, max %g; %.0f%% of units have 1 birth)\n",
            cs[["p90"]], cs[["max"]], 100 * cs[["singleton_share"]]))
cat(sprintf("Exposure rows: %d (one per address)\n", nrow(prob)))
cat(sprintf("Measured value missing: %.1f%% of address rows; %.1f%% of births",
            100 * mean(!rows_measured), 100 * mean(!measured)),
    "lack one at some address; exactly 0 (all quarterly samples below the",
    sprintf("0.4 mg/L limit): %d rows\n",
            sum(conc$pws_nitrate_mgL_N == 0, na.rm = TRUE)))
w <- conc$pct_domestic_well
cat(sprintf("pct_domestic_well: 0 for %.1f%%, 1-99 for %.1f%%, 100 for %.1f%%",
            100 * mean(w == 0), 100 * mean(w > 0 & w < 100),
            100 * mean(w == 100)),
    sprintf("of address rows (mean %.1f)\n", mean(w)))
cat("Covariate missingness:",
    sprintf("educ %.1f%%, bmi %.1f%%; either %.1f%%\n",
            100 * mean(is.na(health$educ)), 100 * mean(is.na(health$bmi)),
            100 * mean(is.na(health$educ) | is.na(health$bmi))))
cat(sprintf("Outcomes: mean BWT %.0f g; preterm %.1f%%", mean(health$BWT),
            100 * mean(health$preterm)),
    sprintf("(late %.1f%%, early %.1f%%)\n",
            100 * mean(health$ga_category == "1_late_preterm"),
            100 * mean(health$ga_category == "2_early_preterm")))

# --- Residential moves --------------------------------------------------------
# A mover has two adjacent rows with the same participant_id, in the same order
# in both exposure files; days_at_address (pop_well_col) gives the days at each
# address of a nominal 280-day pregnancy.
n_rows <- table(prob$participant_id)
movers <- names(n_rows)[n_rows == 2]
first_days <- prob$days_at_address[duplicated(prob$participant_id,
                                              fromLast = TRUE)]
cat(sprintf("\nResidential moves: %d births (%.1f%%) have two address rows;",
            length(movers), 100 * length(movers) / nrow(health)),
    sprintf("days at the first address: min %d, median %g, max %d\n",
            min(first_days), stats::median(first_days), max(first_days)))

# The combined probabilities the package samples from, computed by the
# package's own loader and averaged over each mother's rows with the
# days_at_address weights (exposure_probabilities() in sim_helpers.R).
probs <- function(sdlog) {
  P <- exposure_probabilities(
    paths[["prob"]], paths[["conc"]], id_col = "participant_id",
    prob_cols = common$prob_cols, pop_well_col = "days_at_address",
    conc_raw_col = "pws_nitrate_mgL_N", pwell_col = "pct_domestic_well",
    conc_cutoffs = cutoffs, default_sdlog = sdlog, cat_label = cat_label
  )
  out <- P[truth$participant_id, , drop = FALSE]   # truth-file order
  attr(out, "method") <- attr(P, "method")           # "package" or "replica"
  out
}
P1 <- probs(1.0)
P03 <- probs(sdlog_cal)

# Row-level combined probabilities (one row per address), formed the way the
# package forms them, to show how a mover's two rows become one vector
Prow03 <- combine_probabilities(
  as.matrix(prob[, .(p_lt5, p_5to10, p_ge10)]), conc$pws_nitrate_mgL_N,
  conc$pct_domestic_well, cutoffs, sdlog_cal
)
colnames(Prow03) <- cat_label
P03_days <- aggregate_by_id(Prow03, prob$participant_id,
                            prob$days_at_address)[truth$participant_id, ]
stopifnot(max(abs(P03_days - P03)) < 1e-10)

# One mover whose two addresses differ most in P(10+)
gap <- tapply(Prow03[, "10+"], prob$participant_id,
              function(x) if (length(x) == 2) abs(diff(x)) else 0)
ex_id <- names(gap)[which.max(gap)]
ex <- which(prob$participant_id == ex_id)
fmt_p <- function(p) paste(sprintf("%.3f", p), collapse = " / ")
cat(sprintf("\nExample mover %s (combined probabilities at sdlog %.1f):\n",
            ex_id, sdlog_cal))
print(data.frame(
  address = truth_rows$address[ex],
  unit = truth_rows$unit_id[ex],
  days = prob$days_at_address[ex],
  measured = conc$pws_nitrate_mgL_N[ex],
  pct_dom = conc$pct_domestic_well[ex],
  `P <5 / 5-10 / 10+` = apply(Prow03[ex, ], 1, fmt_p),
  true_source = truth_rows$source[ex],
  true_mgL = truth_rows$nitrate_true_mgL_N[ex],
  check.names = FALSE
), row.names = FALSE)
ex_w <- prob$days_at_address[ex] / sum(prob$days_at_address[ex])
cat(sprintf("Days-weighted mean (%.3f x row 1 + %.3f x row 2):  %s\n",
            ex_w[1], ex_w[2], fmt_p(colSums(Prow03[ex, ] * ex_w))))
cat(sprintf("Participant-level P from the package's loader:   %s\n",
            fmt_p(P03[ex_id, ])))
cat(sprintf("Truth: pregnancy-average %.2f mg/L, category %s\n",
            truth$nitrate_twa_true[truth$participant_id == ex_id],
            truth$cat_true[truth$participant_id == ex_id]))
# Note what the average describes. geoExposeR averages the probability
# VECTORS of a mother's addresses: a mixture over where she spent her days. The
# truth here is the category of her AVERAGE concentration. When her addresses
# straddle a cutoff the two differ: a stay above 10 mg/L and a longer one
# below 5 mg/L can average to 5-10, while the averaged vector puts its mass on
# <5 and 10+. This is one reason lambda is lower among movers (below).

# With the default sdlog = 1.0, a public system measured at 2 mg/L still gets
# about a 6% chance of 10+, although its true within-system spread is small,
# so the combined probabilities put too much mass on 10+. An sdlog that
# matches the measured data (about 0.3 here) is better calibrated.
true_share <- function(keep) {
  as.numeric(prop.table(table(factor(truth$cat_true[keep], cat_label))))
}
cat("\nMean combined probability vs true category share:\n")
print(round(rbind(
  `true share, all births` = true_share(TRUE),
  `combined P, sdlog 1.0, all births` = colMeans(P1),
  `combined P, sdlog 0.3, all births` = colMeans(P03),
  `true share, complete case` = true_share(measured),
  `combined P, sdlog 1.0, complete case` = colMeans(P1[measured, ]),
  `combined P, sdlog 0.3, complete case` = colMeans(P03[measured, ])
), 3))

# ATTENUATION. geoExposeR draws each birth's category from P. Given P, the draw
# is independent of the true category, so the drawn indicator for category k
# only partly agrees with the true one. For one indicator in a linear model the
# expected coefficient is lambda_k x (true effect), with
#   lambda_k = Cov(1{true = k}, P_k) / [mean(P_k) (1 - mean(P_k))].
# lambda is 1 when P puts all its mass on the true category, and 0 when P
# carries no information about it. Most births here are on public supply with
# a measured value, so lambda depends mostly on the sdlog given to measured
# values: about 0.15 at the package default of 1.0 for the 10+ category, and
# more than twice that at 0.3, the spread the compliance data imply. The
# weak domestic-well model and the area-level weight keep it well below 1.
# Rubin's rules widen the intervals for exposure uncertainty, but they do not
# undo this attenuation.
lam <- function(P, keep = rep(TRUE, nrow(P))) {
  attenuation_lambda(P[keep, ], truth$cat_true[keep], cat_label)
}
lambda_tab <- rbind(
  `sdlog 1.0, all births` = lam(P1),
  `sdlog 1.0, complete case` = lam(P1, measured),
  `sdlog 0.3, all births` = lam(P03),
  `sdlog 0.3, complete case` = lam(P03, measured)
)
cat("\nAttenuation factor lambda by category (probabilities from the",
    attr(P1, "method"), "loader):\n")
print(round(lambda_tab, 3))

# What the residential history adds. Among the movers, compare the days-
# weighted mean of both addresses (what geoExposeR does with pop_well_col =
# "days_at_address") with an unweighted mean (a constant pop_well_col) and with
# the delivery address alone (moves ignored, one row per birth).
P03_equal <- aggregate_by_id(Prow03, prob$participant_id)
P03_equal <- P03_equal[truth$participant_id, ]
last_row <- !duplicated(prob$participant_id, fromLast = TRUE)
P03_delivery <- Prow03[last_row, , drop = FALSE]
rownames(P03_delivery) <- prob$participant_id[last_row]
P03_delivery <- P03_delivery[truth$participant_id, ]
is_mover <- truth$participant_id %in% movers
lambda_movers <- rbind(
  `movers, both addresses weighted by days` = lam(P03, is_mover),
  `movers, both addresses weighted equally` = lam(P03_equal, is_mover),
  `movers, delivery address only` = lam(P03_delivery, is_mover),
  `all births, both addresses weighted by days` = lam(P03),
  `all births, delivery address only` = lam(P03_delivery)
)
cat(sprintf("\nLambda and the residential history (sdlog %.1f; %d movers):\n",
            sdlog_cal, sum(is_mover)))
print(round(lambda_movers, 3))

# ==============================================================================
# Step 4: Complete-case health file
# ==============================================================================
# Complete case = births with a measured value at every address. Filter ONLY
# the health file and keep the same exposure files and seed: the package draws
# every participant's categories in probability-file order before merging, so A
# and C share each overlapping birth's draws and differ only in who is
# analysed. (Filtering the exposure files instead would shift the draws.)
health_all_txt <- paths[["health"]]
health_cc_txt <- file.path(output_root, "nitrate_health_cc.txt")
health_file_cols <- setdiff(names(health), "cat_true")
data.table::fwrite(health[participant_id %in% cc_ids, ..health_file_cols],
                   health_cc_txt, sep = "\t", na = "NA")
cat(sprintf("\nComplete-case health file: %d of %d births -> %s\n",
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
# A. Primary: all births (package default for missing measured data: an
#    address without a measured value uses the modeled probabilities alone),
#    sdlog that matches the simulated compliance data
calls$A <- call_with("A_all_births_sdlog0.3",
                     birth_data_txt = health_all_txt, targets = "BWT",
                     regression_formula = f_full, default_sdlog = sdlog_cal)
# B. The package-default sdlog
calls$B <- call_with("B_all_births_sdlog1",
                     birth_data_txt = health_all_txt, targets = "BWT",
                     regression_formula = f_full, default_sdlog = 1.0)
# C. Complete case: a measured value at every address
calls$C <- call_with("C_complete_case_sdlog0.3",
                     birth_data_txt = health_cc_txt, targets = "BWT",
                     regression_formula = f_full, default_sdlog = sdlog_cal)
# D. Binary outcome (0/1) with glmer
calls$D <- call_with("D_preterm_glmer",
                     birth_data_txt = health_all_txt, targets = "preterm",
                     model_family = "binomial", regression_formula = f_small,
                     default_sdlog = sdlog_cal)
# E. Multi-category outcome with mclogit::mblogit. ga_category is text, so the
#    package makes it a factor with alphabetical levels; the numeric prefixes
#    ("0_term", "1_late_preterm", "2_early_preterm") keep 0_term as the
#    reference.
calls$E <- call_with("E_ga_category_mblogit",
                     birth_data_txt = health_all_txt, targets = "ga_category",
                     model_family = "multinomial", regression_formula = f_small,
                     default_sdlog = sdlog_cal)
# F. Covariate imputation with MICE. The imputed covariates are numeric (bmi)
#    or integer codes (educ). mice_covs includes the outcome and ExposureLevel,
#    as does the default (NULL: the variables of the analysis model). Exposure
#    draw j gets its own covariate imputations (mice seed = seed + j - 1).
#    mice_m = 1: each exposure draw uses one completed dataset.
calls$F <- call_with("F_mice_covariates",
                     birth_data_txt = health_all_txt, targets = "BWT",
                     regression_formula = f_full, default_sdlog = sdlog_cal,
                     impute_vars = c("bmi", "educ"),
                     mice_covs = c("mage", "parity", "medicaid", "BWT",
                                   "ExposureLevel"),
                     mice_m = 1, mice_maxit = 5, mice_method = "pmm")

for (cl in calls) print_call(cl, exponentiate = identical(cl, calls$D))
failed <- vapply(calls, function(cl) !is.null(cl$error), logical(1))
if (any(failed)) {
  stop("geoExposeR call(s) failed: ", paste(names(calls)[failed],
                                             collapse = ", "))
}

# Rows analysed. C drops the births without a measured value at some address;
# A drops births with a missing covariate, which F keeps by imputing them.
n_tab <- data.frame(
  call = c("A all births", "C complete case", "F all births + MICE"),
  n_analysed = c(
    n_used(h_all, f_full, "BWT"),
    n_used(h_cc, f_full, "BWT"),
    n_used(h_all[, setdiff(names(h_all), c("bmi", "educ"))], f_full, "BWT")
  )
)
n_tab$share_of_cohort <- round(n_tab$n_analysed / nrow(h_all), 3)
cat("\nBirths analysed for BWT:\n")
print(n_tab, row.names = FALSE)

# ==============================================================================
# Step 6: Oracle fits on the TRUE category
# ==============================================================================
# The same engine, formula and rows as each call, with the true category of the
# pregnancy-average concentration in place of the imputed exposure: what the
# analysis would estimate if exposure were known exactly.
oracle <- function(data, formula, target, family = NULL) {
  fit_oracle(data, "cat_true", formula, target, cat_label,
             model_family = family)
}
h_all_true <- h_all
h_all_true[c("bmi", "educ")] <- truth[
  match(h_all$participant_id, truth$participant_id), .(bmi_true, educ_true)
]
t_oracle <- proc.time()[["elapsed"]]
orc <- list(
  BWT_all = oracle(h_all, f_full, "BWT"),
  BWT_cc = oracle(h_cc, f_full, "BWT"),
  BWT_all_complete = oracle(h_all_true, f_full, "BWT"),
  preterm = oracle(h_all, f_small, "preterm", "binomial"),
  ga_category = oracle(h_all, f_small, "ga_category", "multinomial")
)
t_oracle <- proc.time()[["elapsed"]] - t_oracle

# ==============================================================================
# Step 7: Pooled estimates next to the known truth
# ==============================================================================
# Columns:
#   true        generating effect. For BWT it is the DIRECT effect, given the
#               gestational-age category; for ga_category it is the log odds
#               ratio of the generating multinomial model.
#   population  implied effect on the analysed outcome, from a fixed-effects
#               fit to about 500,000 simulated births. For BWT it is the TOTAL
#               effect: the direct effect plus earlier delivery. preterm is
#               derived from ga_category, so its log odds ratio exists only as
#               this value.
#   oracle      this sample with the exposure known (same engine and rows)
#   lambda      the diagonal of the analysis's Lambda (below): the share of a
#               category's own effect that its drawn indicator keeps
#   Lambda x oracle   the expected pooled estimate, Lambda %*% (the oracle
#               estimates). Lambda is the analysis's leakage matrix
#               (analysis_attenuation() in sim_helpers.R). lambda (Step 3) is
#               the one-category approximation: it ignores births drawn into
#               the neighbouring exposed category. With a larger effect at 10+
#               than at 5-10, a birth drawn into 5-10 is often truly 10+, so
#               the 5-10 coefficient picks up part of the 10+ effect. Lambda
#               adds this leakage and accounts for the analysis's rows and
#               covariates (ag_high in particular) and, for lmer (BWT), its
#               random intercept, weighted with the oracle's variance
#               components. For the log odds ratios (glmer, mblogit) it
#               applies the linear formula with the covariates only, so there
#               it is only a rough guide.
#   geoExposeR  the pooled estimate and its 95% interval
#   q.mi / oracle     the pooled estimate as a share of the oracle (blank
#               when the oracle's interval includes 0)
# Expect scatter around Lambda x oracle. It scales this sample's oracle, so it
# leaves out the Monte Carlo error of ndraws = 5 and any chance correlation in
# this sample between the probabilities and the outcome residuals; both are
# smaller than the pooled standard error. Over 12 simulated cohorts (seeds
# 1-12, 40 draws) the pooled BWT estimates averaged -30 (5-10) and -71 g
# (10+) against a mean Lambda x oracle of -32 and -71 g, and a mean
# one-category lambda x oracle of -22 and -60 g (see
# examples/simulated/nitrate_birth/README.md). Either way, the pooled
# estimates are a fraction of the oracle.
truth_of <- function(outcome) effects[effects$outcome == outcome, ]
res <- function(call, target) call$results[[target]]
# Each analysis's Lambda: its probabilities, rows and covariates, and the
# variance components of its oracle fit (lmer only)
Lam <- function(P, data, formula, target, oracle) {
  analysis_attenuation(P, data, "cat_true", formula, target, cat_label,
                       oracle = oracle)
}
Lambda <- list(
  A = Lam(P03, h_all, f_full, "BWT", orc$BWT_all),
  B = Lam(P1, h_all, f_full, "BWT", orc$BWT_all),
  C = Lam(P03, h_cc, f_full, "BWT", orc$BWT_cc),
  D = Lam(P03, h_all, f_small, "preterm", orc$preterm),
  E = Lam(P03, h_all, f_small, "ga_category", orc$ga_category),
  F = Lam(P03, h_all_true, f_full, "BWT", orc$BWT_all_complete)
)
cat("\nLeakage matrix Lambda of call A (rows: drawn category; columns: true",
    "category):\n")
print(round(Lambda$A, 3))

primary <- rbind(
  truth_table(res(calls$A, "BWT"), orc$BWT_all, Lambda$A, truth_of("BWT"),
              "A", "BWT (g)"),
  truth_table(res(calls$D, "preterm"), orc$preterm, Lambda$D,
              truth_of("preterm"), "D", "preterm (log OR)"),
  truth_table(res(calls$E, "ga_category"), orc$ga_category, Lambda$E,
              truth_of("ga_category"), "E", "ga_category (log OR)")
)
cat(sprintf(paste("\n=== Primary analyses: all births, default_sdlog = %.1f",
                  "===\n"), sdlog_cal))
print_truth_table(primary)
cat("true = generating effect (direct effect for BWT); population = implied",
    "effect on the analysed\noutcome (total effect for BWT); oracle = exposure",
    "known; Lambda x oracle = expected estimate,\nwith the leakage between",
    "categories, the covariates and (BWT) the random intercept; for log\nodds",
    "ratios only a rough guide. geoExposeR is expected near Lambda x oracle,",
    "give or take\nits standard error.\n")

choices <- rbind(
  truth_table(res(calls$A, "BWT"), orc$BWT_all, Lambda$A, truth_of("BWT"),
              "A all births, sdlog 0.3", "BWT"),
  truth_table(res(calls$B, "BWT"), orc$BWT_all, Lambda$B, truth_of("BWT"),
              "B all births, sdlog 1.0", "BWT"),
  truth_table(res(calls$C, "BWT"), orc$BWT_cc, Lambda$C, truth_of("BWT"),
              "C complete case, sdlog 0.3", "BWT"),
  truth_table(res(calls$F, "BWT"), orc$BWT_all_complete, Lambda$F,
              truth_of("BWT"), "F all births + MICE", "BWT")
)
cat("\n=== How the analysis choices move the estimate (BWT, grams) ===\n")
print_truth_table(choices)

# Odds ratios for the binary outcome
d <- res(calls$D, "preterm")
cat("\nPreterm odds ratios (geoExposeR, pooled):\n")
print(data.frame(term = d$term, OR = round(exp(d$q.mi), 2),
                 OR.low = round(exp(d$conf.low), 2),
                 OR.high = round(exp(d$conf.high), 2),
                 oracle_OR = round(exp(orc$preterm$estimate), 2),
                 population_OR = round(exp(truth_of("preterm")$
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
            t_oracle, orc$ga_category$n_mclogit_warnings[1]),
    sprintf("%.0f s.\n", proc.time()[["elapsed"]] - script_start))

cat(sprintf("
What to take away
-----------------
* The oracle recovers the true effects; exposure misclassification
  attenuates geoExposeR's pooled estimates toward 0, to about
  Lambda x oracle, give or take their standard error. On average
  lambda x oracle alone understates them, because lambda ignores births
  drawn into the neighbouring category. lambda for 10+ is %.2f with the sdlog
  that matches the measured data and %.2f at the package default (A vs B).
  With most births on a measured public supply, the sdlog given to measured
  values is the main lever here: over 12 simulated cohorts the pooled 10+
  estimate averaged -71 g at sdlog 0.3 and -34 g at 1.0 (40 draws), while one
  run with 5 draws, like this one, scatters around Lambda x oracle by about
  16 g.
", lambda_tab["sdlog 0.3, all births", "10+"],
lambda_tab["sdlog 1.0, all births", "10+"]))
cat("* Rubin's rules add the between-draw variance, so the intervals reflect
  exposure uncertainty. They are centred on the attenuated value, though, so
  an interval that includes 0 here does not mean the exposure has no effect.
* Residential moves: with pop_well_col = \"days_at_address\" each mother's
  address rows are averaged by days before her category is drawn. Among the
  movers, that keeps more of the exposure signal than the delivery address
  alone (Step 3); the whole-cohort gain is small because most mothers did not
  move.
* The complete case (C) keeps only births measured at every address; here it
  raises lambda a little but analyses fewer births. Covariate imputation (F)
  keeps the births a complete-covariate analysis drops; it does not change the
  exposure attenuation.
* With ndraws = 5 the pooled values are noisy; in practice, run a pilot (e.g.
  ndraws = 20) and rerun with the ndraws that its message suggests.
")
cat("Outputs:", normalizePath(output_root), "\n")
