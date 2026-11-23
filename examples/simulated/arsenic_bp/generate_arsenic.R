# =============================================================================
# generate_arsenic.R -- generator for the SIMULATED arsenic / blood-pressure
# cohort (examples/simulated/arsenic_bp/)
# =============================================================================
#
# SIMULATED DATA. Every participant, unit, well, water system and measurement
# this script writes is synthetic. No number comes from a real cohort; each
# one is calibrated to a public source or is a stated design choice (see
# README.md in this folder, which labels every parameter).
#
# The data mimic the STRUCTURE of a participant-level cohort analysis:
#   * one exposure row per participant, keyed by a character participant ID;
#   * modeled domestic-well arsenic category probabilities (USGS-style
#     random-forest-classification categories <5, 5-10, 10+ ug/L);
#   * a measured public-supply arsenic value that is sometimes NA and
#     sometimes exactly 0 (all compliance samples below the reporting limit);
#   * an area-level percentage of the population on domestic wells as the
#     weight (pwell_col), copied to every participant in the area;
#   * participants nested in synthetic geographic units (U0001, ...);
#   * blood-pressure outcomes (continuous, binary, 4-level) and covariates
#     with missing values (MAR).
#
# Truth: each participant draws a latent water source with probability equal
# to the unit's domestic-well share (the pwell weight), then a true
# concentration from that source. The exposure effect is a step function of
# the TRUE category. The truth files (arsenic_truth.csv,
# arsenic_truth_effects.csv) are never passed to geoExposeR; the example
# script uses them to show how far the pooled estimates are attenuated.
#
# Usage (from the package root):
#   Rscript examples/simulated/arsenic_bp/generate_arsenic.R
# rewrites the data files in examples/simulated/arsenic_bp/ (byte-identical
# for the same seed). From R:
#   source("examples/simulated/arsenic_bp/generate_arsenic.R")
#   d <- generate_arsenic()                     # in memory only
#   d <- generate_arsenic(out_dir = tempdir())  # also write the files
#
# Requirements: base R and data.table. The optional large-n population check
# (population_n_units > 0) also uses nnet, which ships with R.
# =============================================================================

# Folder of this script when it is run with Rscript, else NULL
arsenic_script_dir <- function() {
  script <- sub("^--file=", "",
                grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(script) == 1 && basename(script) == "generate_arsenic.R" &&
        file.exists(script)) {
    dirname(normalizePath(script))
  }
}

local({
  helpers <- file.path("examples", "simulated", "sim_helpers.R")
  if (!file.exists(helpers) && !is.null(arsenic_script_dir())) {
    helpers <- file.path(dirname(arsenic_script_dir()), "sim_helpers.R")
  }
  if (!file.exists(helpers)) {
    stop("Cannot find examples/simulated/sim_helpers.R. ",
         "Run this script from the geoExposeR package root.")
  }
  sys.source(helpers, envir = globalenv())
})

#' Simulate the arsenic / blood-pressure cohort
#'
#' @param n_units Number of geographic units. [design]
#' @param mean_per_unit Mean participants per unit (1 + negative binomial).
#' @param seed RNG seed; the same seed gives identical output.
#' @param out_dir Folder to write the data files to, or NULL (default) to
#'   return them only.
#' @param share_shape,share_zero,share_one Domestic-well share per unit:
#'   Beta(share_shape), with a fraction share_zero set to 0 (fully public)
#'   and share_one set to 1 (no public supply), in whole percentages.
#' @param model_logmean,model_logmean_sd Spread of the model's predicted
#'   domestic-well log-mean across units (m_u).
#' @param sd_model_error Berkson model error of the unit log-mean (nu_u).
#' @param sd_xi Residence-level detail the model sees (xi_i). 0 copies the
#'   unit's probabilities unchanged to every participant in it.
#' @param sd_well Well-to-well variation the model cannot see (eta_i).
#' @param pws_logmean,pws_logmean_sd Public-supply log-mean across units.
#' @param sd_pws_within Within-system variation of the true tap value.
#' @param n_samples,sd_sample,lod Measured value = mean of n_samples
#'   compliance samples exp(c_u + N(0, sd_sample)); samples below lod
#'   (ug/L) are recorded as 0.
#' @param miss_intercept,miss_slope Unit-level missingness of the measured
#'   value: P = plogis(miss_intercept + miss_slope * share); always missing
#'   when the share is 1.
#' @param selfreport_error,selfreport_missing Optional participant-level
#'   self-reported source: share misreported, and share missing (filled with
#'   the unit percentage).
#' @param effect_sbp,effect_dbp Effects on UNTREATED SBP / DBP (mmHg) of the
#'   true categories 5-10 and 10+ vs <5.
#' @param bp Named list of blood-pressure equation constants (see
#'   arsenic_bp_defaults()); entries given here replace the defaults.
#' @param population_n_units Units in the large-n check of the population
#'   effects that the generating effects imply (0 skips it).
#' @param verbose Print the calibration report.
#' @return A list: prob, conc, health, truth, truth_effects, calibration,
#'   lambda, sizes (bytes, when written) and elapsed (seconds).
generate_arsenic <- function(
  n_units = 1100,
  mean_per_unit = 5,
  seed = 20261122,
  out_dir = NULL,
  share_shape = c(0.8, 1.5),
  share_zero = 0.08,
  share_one = 0.02,
  model_logmean = log(1.5),
  model_logmean_sd = 1.2,
  sd_model_error = 0.5,
  sd_xi = 0.2,
  sd_well = 0.9,
  pws_logmean = log(1.5),
  pws_logmean_sd = 1.2,
  sd_pws_within = 0.35,
  n_samples = 3,
  sd_sample = 0.3,
  lod = 0.5,
  miss_intercept = -2.9,
  miss_slope = 3.5,
  selfreport_error = 0.05,
  selfreport_missing = 0.10,
  effect_sbp = c(2, 4),
  effect_dbp = c(1, 2),
  bp = list(),
  population_n_units = 100000,
  verbose = TRUE
) {
  knobs <- as.list(environment())
  restore <- sim_set_seed(seed)
  on.exit(restore(), add = TRUE)
  t0 <- proc.time()[["elapsed"]]
  bp <- utils::modifyList(arsenic_bp_defaults(), bp)
  cutoffs <- c(5, 10)
  labels <- c("<5", "5-10", "10+")

  # --- Units -----------------------------------------------------------------
  U <- n_units
  unit_id <- sim_ids("U", U, 4)
  p_u <- sim_unit_share(U, share_shape[1], share_shape[2], share_zero,
                        share_one)
  pct_u <- as.integer(round(100 * p_u))
  rucc_u <- sim_rucc(pct_u)
  rural_u <- rucc_u > 3
  m_u <- stats::rnorm(U, model_logmean, model_logmean_sd)
  c_u <- stats::rnorm(U, pws_logmean, pws_logmean_sd)
  meas <- sim_measured(c_u, n_samples, sd_sample, lod, digits = 2)
  pws_u <- meas$value
  pws_missing_u <- sim_missing_logit(miss_intercept + miss_slope * p_u,
                                     force = p_u >= 1)
  pws_u[pws_missing_u] <- NA
  b_sbp <- stats::rnorm(U, 0, bp$sbp_unit_sd)
  b_dbp <- stats::rnorm(U, 0, bp$dbp_unit_sd)

  # --- Participants and the latent truth -------------------------------------
  size_u <- sim_cluster_sizes(U, mean_per_unit)
  u <- rep(seq_len(U), size_u)
  n <- length(u)
  participant_id <- sim_ids("AS", n, 6)
  lat <- sim_latent_exposure(u, p_u, m_u, sd_model_error, sd_xi, sd_well,
                             c_u, sd_pws_within)
  cat_true <- categorize(lat$conc, cutoffs, labels)
  P <- category_probs(lat$model_mean, lat$model_sd, cutoffs)

  # Optional self-reported source (100 = own well, 0 = public supply)
  selfreport <- ifelse(lat$source == 1L, 100L, 0L)
  flip <- stats::runif(n) < selfreport_error
  selfreport[flip] <- 100L - selfreport[flip]
  sr_missing <- stats::runif(n) < selfreport_missing
  selfreport[sr_missing] <- pct_u[u][sr_missing]

  # --- Covariates -------------------------------------------------------------
  rural <- rural_u[u]
  age <- sim_age(n)
  female <- stats::rbinom(n, 1, 0.53)
  race <- sim_race(u, U)
  black <- as.numeric(race == "Black")
  educ <- sample.int(4, n, replace = TRUE, prob = c(0.10, 0.27, 0.28, 0.35))
  educ <- pmax(1L, educ - stats::rbinom(n, 1, 0.25 * rural))
  income <- as.integer(pmin(3, pmax(1, round(
    0.5 + 0.55 * educ + stats::rnorm(n, 0, 0.7) - 0.3 * rural
  ))))
  smoking <- sample(0:2, n, replace = TRUE, prob = c(0.52, 0.34, 0.14))
  bmi <- round(pmax(16, stats::rnorm(n, 28.8 + 0.8 * (rural - mean(rural)),
                                     6.3)), 1)

  # --- Outcomes ---------------------------------------------------------------
  k <- as.integer(cat_true)
  e1 <- stats::rnorm(n)
  e2 <- bp$resid_cor * e1 + sqrt(1 - bp$resid_cor^2) * stats::rnorm(n)
  sbp_untreated <- bp$sbp_intercept + bp$sbp_age * (age - 50) +
    bp$sbp_age60 * pmax(age - 60, 0) + 4.5 * black + 0.6 * (bmi - 28) +
    2 * rural - 1.0 * (educ - 2.5) - 2 * female * (age < 60) + b_sbp[u] +
    c(0, effect_sbp)[k] + (14 + 0.14 * (age - 45)) * e1
  dbp_untreated <- bp$dbp_intercept + bp$dbp_age * (age - 50) +
    bp$dbp_age60 * pmax(age - 60, 0) + 2 * black + 0.3 * (bmi - 28) +
    1 * rural + b_dbp[u] + c(0, effect_dbp)[k] + bp$dbp_resid_sd * e2
  bp_med <- stats::rbinom(n, 1, stats::plogis(
    bp$med_intercept + 0.06 * (sbp_untreated - 135) +
      bp$med_age * (age - 60) + 0.4 * black
  ))
  SBP <- round(sbp_untreated - bp$med_sbp_drop * bp_med)
  DBP <- round(dbp_untreated - bp$med_dbp_drop * bp_med)
  hypertension <- as.integer(SBP >= 130 | DBP >= 80 | bp_med == 1)
  bp_stage <- ifelse(SBP >= 140 | DBP >= 90, "3_stage2",
               ifelse(SBP >= 130 | DBP >= 80, "2_stage1",
                ifelse(SBP >= 120, "1_elevated", "0_normal")))

  # --- Covariate missingness (MAR on age and education, which are complete) --
  bmi_obs <- sim_mar_missing(bmi, -3.4 + 0.03 * (age - 65))
  income_obs <- sim_mar_missing(
    income, -2.3 + 0.03 * (age - 65) - 0.25 * (educ - 2.5)
  )
  smoking_obs <- sim_mar_missing(smoking, stats::qlogis(0.015))

  # --- Files ------------------------------------------------------------------
  prob <- data.frame(
    participant_id = participant_id,
    p_lt5 = P[, 1], p_5to10 = P[, 2], p_ge10 = P[, 3],
    row_weight = 1L
  )
  conc <- data.frame(
    participant_id = participant_id,
    pws_arsenic_ugL = pws_u[u],
    pct_domestic_well = pct_u[u],
    pct_domestic_selfreport = selfreport
  )
  health <- data.frame(
    participant_id = participant_id,
    unit_id = unit_id[u],
    rucc = rucc_u[u],
    SBP = as.integer(SBP), DBP = as.integer(DBP),
    hypertension = hypertension,
    bp_stage = bp_stage,
    bp_med = as.integer(bp_med),
    age = age, female = as.integer(female), race = race,
    educ = as.integer(educ), income_cat = income_obs,
    smoking = smoking_obs, bmi = bmi_obs,
    stringsAsFactors = FALSE
  )
  truth <- data.frame(
    participant_id = participant_id,
    unit_id = unit_id[u],
    source = ifelse(lat$source == 1L, "domestic", "public"),
    arsenic_true_ugL = signif(lat$conc, 4),
    cat_true = as.character(cat_true),
    SBP_untreated = round(sbp_untreated, 1),
    DBP_untreated = round(dbp_untreated, 1),
    bmi_true = bmi, income_true = income, smoking_true = smoking,
    p_u = p_u[u],
    unit_model_logmean = round(m_u[u], 4),
    unit_pws_true_ugL = signif(exp(c_u[u]), 4),
    stringsAsFactors = FALSE
  )

  # --- Attenuation factors (the package's combined probabilities) -----------
  measured <- !is.na(conc$pws_arsenic_ugL)
  lambda <- list()
  for (sdl in c(1.0, 0.4)) {
    for (w in c("pct_domestic_well", "pct_domestic_selfreport")) {
      Pc <- combine_probabilities(P, conc$pws_arsenic_ugL, conc[[w]],
                                  cutoffs, sdl)
      tag <- paste0(if (w == "pct_domestic_well") "area" else "selfreport",
                    "_sdlog", sdl)
      lambda[[paste0("all_", tag)]] <- attenuation_lambda(Pc, cat_true,
                                                           labels)
      lambda[[paste0("cc_", tag)]] <- attenuation_lambda(
        Pc[measured, ], cat_true[measured], labels
      )
    }
  }
  lambda <- do.call(rbind, lambda)

  # --- Implied population effects (large n, fixed-effects oracle) -----------
  population <- NULL
  if (population_n_units > 0) {
    pop_knobs <- utils::modifyList(knobs, list(
      n_units = population_n_units, seed = seed + 1, out_dir = NULL,
      population_n_units = 0, verbose = FALSE
    ))
    population <- arsenic_population_effects(
      do.call(generate_arsenic, pop_knobs), labels
    )
  }
  truth_effects <- arsenic_truth_effects(
    effect_sbp, effect_dbp, population, lambda, labels
  )

  # --- Calibration report -----------------------------------------------------
  calibration <- arsenic_calibration(
    prob, conc, health, truth, meas, size_u, pct_u, lat, cat_true, P,
    labels, lambda
  )
  elapsed <- proc.time()[["elapsed"]] - t0
  if (verbose) {
    calibration_report(calibration, title = sprintf(
      "Simulated arsenic cohort: %d participants in %d units (seed %s)",
      n, U, format(seed)
    ))
    cat("\nAttenuation factor lambda (5-10 / 10+), combined probabilities as",
        "geoExposeR forms them:\n")
    print(round(lambda, 3))
    if (!is.null(population)) {
      cat(sprintf("\nImplied population effects from %d simulated",
                  population$n), "participants (fixed-effects oracle):\n")
      print(truth_effects[, c("outcome", "y_level", "term", "scale",
                              "generating_effect", "population_oracle")],
            row.names = FALSE)
    }
    cat(sprintf("\nGenerated in %.1f s.\n", elapsed))
  }

  sizes <- NULL
  if (!is.null(out_dir)) {
    sizes <- write_sim_files(list(
      "arsenic_model_prob.csv" = prob,
      "arsenic_measured_conc.csv" = conc,
      "arsenic_health.txt" = health,
      "arsenic_truth.csv" = truth,
      "arsenic_truth_effects.csv" = truth_effects
    ), out_dir)
    if (verbose) {
      cat("\nFiles written to", out_dir, "\n")
      print(data.frame(file = names(sizes), kB = round(sizes / 1024, 1)),
            row.names = FALSE)
      cat(sprintf("Total: %s bytes (%.2f MiB)\n",
                  format(sum(sizes), big.mark = ","), sum(sizes) / 1024^2))
    }
  }
  invisible(list(
    prob = prob, conc = conc, health = health, truth = truth,
    truth_effects = truth_effects, calibration = do.call(rbind, calibration),
    lambda = lambda, sizes = sizes, elapsed = elapsed
  ))
}

#' Blood-pressure equation constants (see README.md for their sources).
#' The intercepts and age slopes were tuned on 60,000 simulated participants
#' to the NHANES means and treated shares in Wright et al. 2011 (NHSR 35);
#' the treatment reductions are Law et al. 2003.
arsenic_bp_defaults <- function() {
  list(
    sbp_intercept = 122.5, sbp_age = 0.55, sbp_age60 = 0.40, sbp_unit_sd = 4,
    dbp_intercept = 76, dbp_age = -0.20, dbp_age60 = -0.20, dbp_unit_sd = 2,
    dbp_resid_sd = 9, resid_cor = 0.6,
    med_intercept = -0.8, med_age = 0.04, med_sbp_drop = 9.1,
    med_dbp_drop = 5.5
  )
}

#' Implied population effects: one fixed-effects fit per outcome on a large
#' simulated sample, with the TRUE category and the adjustment sets the
#' example script uses (full set for SBP / DBP, reduced set for the binary and
#' 4-level outcomes, whose odds ratios depend on the adjustment set).
arsenic_population_effects <- function(d, labels) {
  h <- d$health
  tr <- d$truth
  h$cat <- factor(tr$cat_true, levels = labels)
  h$rural <- h$rucc > 3
  h$SBP_untreated <- tr$SBP_untreated
  h$DBP_untreated <- tr$DBP_untreated
  h$bmi_true <- tr$bmi_true
  h$income_true <- tr$income_true
  h$smoking_true <- tr$smoking_true
  full <- paste("cat + age + female + as.factor(race) + as.factor(educ) +",
                "as.factor(income_true) + as.factor(smoking_true) +",
                "bmi_true + rural")
  small <- "cat + age + female + as.factor(race) + rural"
  terms <- paste0("cat", labels[-1])
  lin <- function(y) {
    stats::coef(stats::lm(stats::as.formula(paste(y, "~", full)), h))[terms]
  }
  logit <- stats::coef(stats::glm(
    stats::as.formula(paste("hypertension ~", small)), stats::binomial(), h
  ))[terms]
  h$bp_stage <- factor(h$bp_stage)
  mn <- stats::coef(nnet::multinom(
    stats::as.formula(paste("bp_stage ~", small)), h, trace = FALSE,
    maxit = 500
  ))[, terms]
  list(
    n = nrow(h),
    linear = rbind(SBP_untreated = lin("SBP_untreated"), SBP = lin("SBP"),
                   DBP_untreated = lin("DBP_untreated"), DBP = lin("DBP")),
    hypertension = logit,
    bp_stage = mn
  )
}

#' The truth-effects table written to arsenic_truth_effects.csv
arsenic_truth_effects <- function(effect_sbp, effect_dbp, population, lambda,
                                  labels) {
  terms <- labels[-1]
  pop <- function(x) if (is.null(population)) rep(NA_real_, 2) else x
  rows <- list(
    data.frame(outcome = "SBP_untreated", y_level = NA, term = terms,
               scale = "mmHg", generating_effect = effect_sbp,
               population_oracle = pop(population$linear["SBP_untreated", ]),
               note = "generating effect; not in the health file"),
    data.frame(outcome = "SBP", y_level = NA, term = terms, scale = "mmHg",
               generating_effect = effect_sbp,
               population_oracle = pop(population$linear["SBP", ]),
               note = paste("generating effect is on untreated SBP;",
                            "treatment dilutes the measured effect")),
    data.frame(outcome = "DBP_untreated", y_level = NA, term = terms,
               scale = "mmHg", generating_effect = effect_dbp,
               population_oracle = pop(population$linear["DBP_untreated", ]),
               note = "generating effect; not in the health file"),
    data.frame(outcome = "DBP", y_level = NA, term = terms, scale = "mmHg",
               generating_effect = effect_dbp,
               population_oracle = pop(population$linear["DBP", ]),
               note = paste("generating effect is on untreated DBP;",
                            "treatment dilutes the measured effect")),
    data.frame(outcome = "hypertension", y_level = NA, term = terms,
               scale = "log odds ratio", generating_effect = NA_real_,
               population_oracle = pop(population$hypertension),
               note = "derived from measured BP and medication")
  )
  for (lev in c("1_elevated", "2_stage1", "3_stage2")) {
    rows[[length(rows) + 1]] <- data.frame(
      outcome = "bp_stage", y_level = lev, term = terms,
      scale = "log odds ratio vs 0_normal", generating_effect = NA_real_,
      population_oracle = if (is.null(population)) {
        rep(NA_real_, 2)
      } else {
        population$bp_stage[lev, ]
      },
      note = "derived from measured BP (ACC/AHA 2017)"
    )
  }
  out <- do.call(rbind, rows)
  out$population_oracle <- round(out$population_oracle, 3)
  for (nm in c("cc_area_sdlog1", "cc_area_sdlog0.4", "all_area_sdlog1",
               "all_area_sdlog0.4")) {
    col <- paste0("lambda_", sub("_area", "", sub("0.4", "04", nm)))
    out[[col]] <- round(unname(lambda[nm, out$term]), 3)
  }
  out <- out[, c(setdiff(names(out), "note"), "note")]
  rownames(out) <- NULL
  out
}

#' Calibration rows: realized value, target and source label
arsenic_calibration <- function(prob, conc, health, truth, meas, size_u,
                                pct_u, lat, cat_true, P, labels, lambda) {
  age_band <- cut(health$age, c(44, 59, Inf), labels = c("45-59", "60+"))
  by_age <- function(x) as.numeric(tapply(x, age_band, mean, na.rm = TRUE))
  dom <- lat$source == 1L
  true10 <- lat$conc >= 10
  pred10 <- P[, 3] > 0.5
  measured <- !is.na(conc$pws_arsenic_ugL)
  public_measured <- !dom & measured & conc$pws_arsenic_ugL > 0
  implied_sdlog <- stats::sd(log(lat$conc[public_measured]) -
                               log(conc$pws_arsenic_ugL[public_measured] +
                                     0.1))
  cs <- summarize_clusters(health$unit_id)
  list(
    calib("participants / units", c(nrow(health), cs[["units"]]), "",
          "[design: scaled to keep the files near 1 MB]", 0),
    calib("units with 1 participant (share)", cs[["singleton_share"]],
          "about 0.17", "[design: 1 + NegBin(mean - 1, size 1.2)]"),
    calib("cluster size median / max", c(cs[["median"]], cs[["max"]]),
          "3-4 / about 30-35", "[design]", 0),
    calib("pct_domestic_well, participant mean (%)",
          mean(conc$pct_domestic_well), "about 33",
          paste("[design: rural-enriched cohort; about 13% of the US",
                "population is self-supplied (Dieter et al. 2018)]"), 1),
    calib("units at 0% / 100% domestic (share)",
          c(mean(pct_u == 0), mean(pct_u == 100)), "about 0.10 / 0.02",
          "[design: 8% set to 0 plus Beta draws that round to 0]"),
    calib("domestic users' true shares <5 / 5-10 / 10+",
          as.numeric(prop.table(table(cat_true[dom]))),
          c(0.774, 0.107, 0.118),
          paste("[design, expected at large n: about 1.7 times the 6.8% of",
                "US domestic wells above 10 ug/L (DeSimone 2009)]")),
    calib("model at 10 ug/L, domestic users: sens / spec / accuracy",
          c(mean(pred10[dom & true10]), mean(!pred10[dom & !true10]),
            mean(pred10[dom] == true10[dom])),
          c(0.339, 0.982, 0.912),
          paste("[calibrated: Lombard et al. 2021 test set; expected here",
                "0.340 / 0.978 / 0.903 (accuracy differs with prevalence)]")),
    calib("all participants' true shares <5 / 5-10 / 10+",
          as.numeric(prop.table(table(cat_true))), c(0.814, 0.104, 0.082),
          paste("[design, expected at large n: result of the two source",
                "distributions]")),
    calib("measured value missing (participants)", mean(!measured),
          "about 0.20", "[design: logit -2.9 + 3.5 share; always at 100%]"),
    calib("measured value exactly 0 (of measured participants)",
          mean(conc$pws_arsenic_ugL[measured] == 0), "about 0.13",
          paste("[calibrated reporting limit: samples below 0.5 ug/L",
                "recorded as 0 (EPA LOD used by Nigra et al. 2020)]")),
    calib("compliance samples below 0.5 ug/L (share)",
          mean(meas$nondetect), "", "[design: follows from the PWS spread]"),
    calib("implied measured-data sdlog (public users)", implied_sdlog,
          "about 0.4", "[design: compare default_sdlog = 1.0]", 2),
    calib("age 45-54 / 55-64 / 65-74 / 75+ (share)",
          as.numeric(prop.table(table(cut(health$age,
                                           c(44, 54, 64, 74, Inf))))),
          c(0.29, 0.31, 0.24, 0.16), "[calibrated: US Census 2020, ages 45+]",
          2),
    calib("female (share)", mean(health$female), 0.53, "[design]", 2),
    calib("race White / Black / Hispanic / Other (share)",
          as.numeric(prop.table(table(factor(
            health$race, c("White", "Black", "Hispanic", "Other")
          )))), c(0.70, 0.12, 0.12, 0.06), "[design: roughly US adults 45+]",
          2),
    calib("educ 1 / 2 / 3 / 4 (share)",
          as.numeric(prop.table(table(health$educ))),
          "0.10 / 0.27 / 0.28 / 0.35 before the rural shift", "[design]", 2),
    calib("smoking never / former / current (share)",
          as.numeric(prop.table(table(truth$smoking_true))),
          c(0.52, 0.34, 0.14),
          paste("[current: calibrated, about 3 in 20 at 45-64 (CDC NHIS",
                "2022); never / former: design]"), 2),
    calib("obesity, BMI >= 30 (share)", mean(truth$bmi_true >= 30), 0.424,
          "[calibrated: Hales et al. 2020, NCHS Data Brief 360]"),
    calib("missing bmi / income_cat / smoking / any",
          c(mean(is.na(health$bmi)), mean(is.na(health$income_cat)),
            mean(is.na(health$smoking)),
            mean(!stats::complete.cases(health[, c("bmi", "income_cat",
                                                   "smoking")]))),
          "0.03 / 0.085 / 0.015 / 0.13", "[design: MAR on age and educ]"),
    calib("mean SBP, 45-59 / 60+ (mmHg)", by_age(health$SBP), c(123, 136),
          "[calibrated: Wright et al. 2011, NHSR 35 (ages 40-59 / 60+)]", 1),
    calib("SBP 5th-95th percentile, 45-59",
          stats::quantile(health$SBP[age_band == "45-59"], c(0.05, 0.95)),
          c(100, 152), "[calibrated: Wright et al. 2011 (40-59)]", 0),
    calib("SBP 5th-95th percentile, 60+",
          stats::quantile(health$SBP[age_band == "60+"], c(0.05, 0.95)),
          c(105, 177), "[calibrated: Wright et al. 2011 (60+)]", 0),
    calib("mean DBP, 45-59 / 60+ (mmHg)", by_age(health$DBP), c(75, 68),
          "[calibrated: Wright et al. 2011, NHSR 35]", 1),
    calib("on BP medication, 45-59 / 60+ (share)", by_age(health$bp_med),
          c(0.200, 0.493),
          "[calibrated: Wright et al. 2011, treated hypertension]"),
    calib("hypertension, 45-59 / 60+ (share)", by_age(health$hypertension),
          c(0.545, 0.745),
          paste("[calibrated: Ostchega et al. 2020, NCHS Data Brief 364",
                "(ages 40-59 / 60+)]")),
    calib("bp_stage normal / elevated / stage 1 / stage 2 (share)",
          as.numeric(prop.table(table(health$bp_stage))),
          "about 0.27 / 0.18 / 0.28 / 0.27",
          "[design: follows from the BP model; ACC/AHA 2017 categories]")
  )
}

# Run as a script: write the files next to this generator.
if (sys.nframe() == 0L) {
  out_dir <- arsenic_script_dir()
  if (is.null(out_dir)) out_dir <- file.path("examples", "simulated",
                                             "arsenic_bp")
  generate_arsenic(out_dir = out_dir)
}
