# =============================================================================
# generate_uranium.R -- generator for the SIMULATED uranium / kidney-function
# cohort (examples/simulated/uranium_kidney/)
# =============================================================================
#
# SIMULATED DATA. Every participant, unit, well, water system and measurement
# this script writes is synthetic. No number comes from a real cohort; each
# one is calibrated to a public source or is a stated design choice (see
# README.md in this folder, which labels every parameter).
#
# The data mimic the STRUCTURE of a participant-level cohort analysis:
#   * one exposure row per participant, keyed by a character participant ID;
#   * modeled domestic-well uranium category probabilities (<10, 10-30 and
#     30+ ug/L; 30 ug/L is the EPA maximum contaminant level);
#   * a measured public-supply uranium value that is sometimes NA and often
#     exactly 0 (all four quarterly samples below the 1 ug/L detection limit);
#   * an area-level percentage of the population on domestic wells as the
#     weight (pwell_col), copied to every participant in the area;
#   * participants nested in synthetic geographic units (K0001, ...);
#   * kidney outcomes (eGFR continuous, CKD binary, KDIGO GFR category with 3
#     levels) and covariates with missing values (MAR).
#
# Truth: each participant draws a latent water source with probability equal
# to the unit's domestic-well share (the pwell weight), then a true
# concentration from that source. The exposure effect is a step function of
# the TRUE category. The truth files (uranium_truth.csv,
# uranium_truth_effects.csv) are never passed to geoExposeR; the example
# script uses them to show how far the pooled estimates are attenuated.
#
# Usage (from the package root):
#   Rscript examples/simulated/uranium_kidney/generate_uranium.R
# rewrites the data files in examples/simulated/uranium_kidney/
# (byte-identical for the same seed). From R:
#   source("examples/simulated/uranium_kidney/generate_uranium.R")
#   d <- generate_uranium()                     # in memory only
#   d <- generate_uranium(out_dir = tempdir())  # also write the files
#
# Requirements: base R and data.table. The optional large-n population check
# (population_n_units > 0) also uses nnet, which ships with R.
# =============================================================================

# Folder of this script when it is run with Rscript, else NULL
uranium_script_dir <- function() {
  script <- sub("^--file=", "",
                grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(script) == 1 && basename(script) == "generate_uranium.R" &&
        file.exists(script)) {
    dirname(normalizePath(script))
  }
}

local({
  helpers <- file.path("examples", "simulated", "sim_helpers.R")
  if (!file.exists(helpers) && !is.null(uranium_script_dir())) {
    helpers <- file.path(dirname(uranium_script_dir()), "sim_helpers.R")
  }
  if (!file.exists(helpers)) {
    stop("Cannot find examples/simulated/sim_helpers.R. ",
         "Run this script from the geoExposeR package root.")
  }
  sys.source(helpers, envir = globalenv())
})

#' Simulate the uranium / kidney-function cohort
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
#'   quarterly samples exp(c_u + N(0, sd_sample)); samples below lod (ug/L)
#'   are recorded as 0.
#' @param miss_intercept,miss_slope Unit-level missingness of the measured
#'   value: P = plogis(miss_intercept + miss_slope * share); always missing
#'   when the share is 1.
#' @param effect_egfr Effects on eGFR (mL/min/1.73 m2) of the true categories
#'   10-30 and 30+ vs <10.
#' @param effect_log_uacr Effects on log UACR (mg/g) of the true categories
#'   10-30 and 30+ vs <10.
#' @param kidney Named list of covariate and kidney-outcome constants (see
#'   uranium_kidney_defaults()); entries given here replace the defaults.
#' @param population_n_units Units in the large-n check of the population
#'   effects that the generating effects imply (0 skips it).
#' @param verbose Print the calibration report.
#' @return A list: prob, conc, health, truth, truth_effects, calibration,
#'   lambda, sizes (bytes, when written) and elapsed (seconds).
generate_uranium <- function(
  n_units = 1100,
  mean_per_unit = 5,
  seed = 20261122,
  out_dir = NULL,
  share_shape = c(0.9, 1.4),
  share_zero = 0.06,
  share_one = 0.02,
  model_logmean = log(4),
  model_logmean_sd = 1.2,
  sd_model_error = 0.4,
  sd_xi = 0.15,
  sd_well = 0.7,
  pws_logmean = log(1.6),
  pws_logmean_sd = 1.4,
  sd_pws_within = 0.3,
  n_samples = 4,
  sd_sample = 0.3,
  lod = 1,
  miss_intercept = -3.2,
  miss_slope = 3.5,
  effect_egfr = c(-2, -4),
  effect_log_uacr = c(0.10, 0.20),
  kidney = list(),
  population_n_units = 100000,
  verbose = TRUE
) {
  knobs <- as.list(environment())
  restore <- sim_set_seed(seed)
  on.exit(restore(), add = TRUE)
  t0 <- proc.time()[["elapsed"]]
  kd <- utils::modifyList(uranium_kidney_defaults(), kidney)
  cutoffs <- c(10, 30)
  labels <- c("<10", "10-30", "30+")

  # --- Units -----------------------------------------------------------------
  U <- n_units
  unit_id <- sim_ids("K", U, 4)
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
  b_egfr <- stats::rnorm(U, 0, kd$egfr_unit_sd)
  b_uacr <- stats::rnorm(U, 0, kd$uacr_unit_sd)

  # --- Participants and the latent truth -------------------------------------
  size_u <- sim_cluster_sizes(U, mean_per_unit)
  u <- rep(seq_len(U), size_u)
  n <- length(u)
  participant_id <- sim_ids("UR", n, 6)
  lat <- sim_latent_exposure(u, p_u, m_u, sd_model_error, sd_xi, sd_well,
                             c_u, sd_pws_within)
  cat_true <- categorize(lat$conc, cutoffs, labels)
  P <- category_probs(lat$model_mean, lat$model_sd, cutoffs)

  # --- Covariates -------------------------------------------------------------
  rural <- rural_u[u]
  age <- sim_age(n)
  female <- stats::rbinom(n, 1, 0.53)
  # A rural western population: more Hispanic and fewer Black participants
  # than the US as a whole [design]
  race <- sim_race(u, U, mean_black = 0.03, mean_hispanic = 0.20,
                   other = 0.07)
  smoking <- sample(0:2, n, replace = TRUE, prob = c(0.52, 0.34, 0.14))
  bmi <- round(pmax(16, stats::rnorm(n, 28.8 + 0.8 * (rural - mean(rural)),
                                     6.3)), 1)
  income <- as.integer(pmin(3, pmax(1, round(
    2 + stats::rnorm(n, 0, 0.8) - 0.3 * rural
  ))))
  diabetes <- stats::rbinom(n, 1, stats::plogis(
    kd$diab_intercept + kd$diab_age * (age - 65) + kd$diab_bmi * (bmi - 28.8)
  ))
  hypertension <- stats::rbinom(n, 1, stats::plogis(
    kd$htn_intercept + kd$htn_age * (age - 60) + kd$htn_bmi * (bmi - 28.8)
  ))

  # --- Outcomes ---------------------------------------------------------------
  # eGFR on the CKD-EPI 2021 scale before any uranium effect; the exposure
  # effect shifts it by c(0, effect_egfr)[k]. Truncated to the reportable
  # range and rounded to whole mL/min/1.73 m2.
  k <- as.integer(cat_true)
  egfr_latent <- kd$egfr_intercept + kd$egfr_age * (age - 45) +
    kd$egfr_diabetes * diabetes + kd$egfr_hypertension * hypertension +
    kd$egfr_female * female + kd$egfr_rural * rural + b_egfr[u] +
    kd$egfr_resid_sd * stats::rnorm(n)
  clamp <- function(x) pmin(kd$egfr_max, pmax(kd$egfr_min, x))
  eGFR_noexp <- round(clamp(egfr_latent), 1)
  eGFR <- as.integer(round(clamp(egfr_latent + c(0, effect_egfr)[k])))
  # Urine albumin-to-creatinine ratio (UACR, mg/g): latent, not in the
  # health file; it enters ckd
  log_uacr <- kd$uacr_intercept + kd$uacr_age * (age - 60) +
    kd$uacr_diabetes * diabetes + kd$uacr_hypertension * hypertension +
    b_uacr[u] + c(0, effect_log_uacr)[k] + kd$uacr_resid_sd * stats::rnorm(n)
  uacr <- signif(exp(log_uacr), 3)
  ckd <- as.integer(eGFR < 60 | uacr >= 30)
  gfr_category <- ifelse(eGFR >= 90, "0_G1",
                   ifelse(eGFR >= 60, "1_G2", "2_G3plus"))

  # --- Covariate missingness (MAR on age, which is complete) -----------------
  bmi_obs <- sim_mar_missing(bmi, -3.4 + 0.03 * (age - 65))
  income_obs <- sim_mar_missing(income, -2.3 + 0.03 * (age - 65))
  smoking_obs <- sim_mar_missing(smoking, stats::qlogis(0.015))

  # --- Files ------------------------------------------------------------------
  prob <- data.frame(
    participant_id = participant_id,
    p_lt10 = P[, 1], p_10to30 = P[, 2], p_ge30 = P[, 3],
    row_weight = 1L
  )
  conc <- data.frame(
    participant_id = participant_id,
    pws_uranium_ugL = pws_u[u],
    pct_domestic_well = pct_u[u]
  )
  health <- data.frame(
    participant_id = participant_id,
    unit_id = unit_id[u],
    rucc = rucc_u[u],
    eGFR = eGFR,
    ckd = ckd,
    gfr_category = gfr_category,
    age = age, female = as.integer(female), race = race,
    diabetes = as.integer(diabetes), hypertension = as.integer(hypertension),
    bmi = bmi_obs, smoking = smoking_obs, income_cat = income_obs,
    stringsAsFactors = FALSE
  )
  truth <- data.frame(
    participant_id = participant_id,
    unit_id = unit_id[u],
    source = ifelse(lat$source == 1L, "domestic", "public"),
    uranium_true_ugL = signif(lat$conc, 4),
    cat_true = as.character(cat_true),
    eGFR_noexp = eGFR_noexp,
    log_uacr = round(log_uacr, 3),
    uacr = uacr,
    bmi_true = bmi, income_true = income, smoking_true = smoking,
    p_u = p_u[u],
    unit_model_logmean = round(m_u[u], 4),
    unit_pws_true_ugL = signif(exp(c_u[u]), 4),
    stringsAsFactors = FALSE
  )

  # --- Attenuation factors (the package's combined probabilities) -----------
  # Also with every measured 0 set to NA: geoExposeR 1.1.0 treated a measured
  # 0 as missing, so those participants used the modeled probabilities alone.
  measured <- !is.na(conc$pws_uranium_ugL)
  conc_zeros_na <- conc$pws_uranium_ugL
  conc_zeros_na[conc_zeros_na %in% 0] <- NA
  lambda <- list()
  for (sdl in c(1.0, 0.4)) {
    Pc <- combine_probabilities(P, conc$pws_uranium_ugL,
                                conc$pct_domestic_well, cutoffs, sdl)
    Pz <- combine_probabilities(P, conc_zeros_na, conc$pct_domestic_well,
                                cutoffs, sdl)
    lambda[[paste0("all_sdlog", sdl)]] <- attenuation_lambda(Pc, cat_true,
                                                              labels)
    lambda[[paste0("cc_sdlog", sdl)]] <- attenuation_lambda(
      Pc[measured, ], cat_true[measured], labels
    )
    lambda[[paste0("cc_zeros_as_missing_sdlog", sdl)]] <- attenuation_lambda(
      Pz[measured, ], cat_true[measured], labels
    )
  }
  lambda <- do.call(rbind, lambda)

  # --- Implied population effects (large n, fixed-effects oracle) -----------
  population <- NULL
  if (population_n_units > 0) {
    pop_knobs <- utils::modifyList(knobs, list(
      n_units = population_n_units, seed = seed + 1, out_dir = NULL,
      population_n_units = 0, verbose = FALSE
    ))
    population <- uranium_population_effects(
      do.call(generate_uranium, pop_knobs), labels
    )
  }
  truth_effects <- uranium_truth_effects(
    effect_egfr, effect_log_uacr, population, lambda, labels
  )

  # --- Calibration report -----------------------------------------------------
  calibration <- uranium_calibration(
    conc, health, truth, meas, pct_u, lat, cat_true, P
  )
  elapsed <- proc.time()[["elapsed"]] - t0
  if (verbose) {
    calibration_report(calibration, title = sprintf(
      "Simulated uranium cohort: %d participants in %d units (seed %s)",
      n, U, format(seed)
    ))
    cat("\nAttenuation factor lambda (10-30 / 30+), combined probabilities as",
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
      "uranium_model_prob.csv" = prob,
      "uranium_measured_conc.csv" = conc,
      "uranium_health.txt" = health,
      "uranium_truth.csv" = truth,
      "uranium_truth_effects.csv" = truth_effects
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

#' Covariate and kidney-outcome constants (see README.md for their sources).
#' The diabetes and hypertension intercepts and age slopes were tuned on
#' 600,000 simulated participants to the CDC / NCHS prevalence by age; the
#' eGFR and UACR intercepts were tuned jointly so that CKD (eGFR < 60 or
#' UACR >= 30 mg/g) matches the CDC 2023 prevalence at 45-64 and 65+. The
#' other constants are design choices.
uranium_kidney_defaults <- function() {
  list(
    diab_intercept = -1.21, diab_age = 0.031, diab_bmi = 0.07,
    htn_intercept = 0.59, htn_age = 0.051, htn_bmi = 0.05,
    egfr_intercept = 103.3, egfr_age = -0.85, egfr_diabetes = -5,
    egfr_hypertension = -3, egfr_female = 1.5, egfr_rural = -1.5,
    egfr_unit_sd = 3, egfr_resid_sd = 14, egfr_min = 5, egfr_max = 150,
    uacr_intercept = 1.73, uacr_age = 0.015, uacr_diabetes = 0.9,
    uacr_hypertension = 0.4, uacr_unit_sd = 0.15, uacr_resid_sd = 1.0
  )
}

#' Implied population effects: one fixed-effects fit per outcome on a large
#' simulated sample, with the TRUE category and the adjustment sets the
#' example script uses (full set for eGFR and log UACR, reduced set for the
#' binary and 3-level outcomes, whose odds ratios depend on the adjustment
#' set).
uranium_population_effects <- function(d, labels) {
  h <- d$health
  tr <- d$truth
  h$cat <- factor(tr$cat_true, levels = labels)
  h$rural <- h$rucc > 3
  h$log_uacr <- tr$log_uacr
  h$bmi_true <- tr$bmi_true
  h$income_true <- tr$income_true
  h$smoking_true <- tr$smoking_true
  full <- paste("cat + age + female + as.factor(race) + diabetes +",
                "hypertension + bmi_true + as.factor(smoking_true) +",
                "as.factor(income_true) + rural")
  small <- "cat + age + female + diabetes + rural"
  terms <- paste0("cat", labels[-1])
  lin <- function(y) {
    stats::coef(stats::lm(stats::as.formula(paste(y, "~", full)), h))[terms]
  }
  logit <- stats::coef(stats::glm(
    stats::as.formula(paste("ckd ~", small)), stats::binomial(), h
  ))[terms]
  h$gfr_category <- factor(h$gfr_category)
  mn <- stats::coef(nnet::multinom(
    stats::as.formula(paste("gfr_category ~", small)), h, trace = FALSE,
    maxit = 500
  ))[, terms]
  list(
    n = nrow(h),
    linear = rbind(eGFR = lin("eGFR"), log_uacr = lin("log_uacr")),
    ckd = logit,
    gfr_category = mn
  )
}

#' The truth-effects table written to uranium_truth_effects.csv
uranium_truth_effects <- function(effect_egfr, effect_log_uacr, population,
                                  lambda, labels) {
  terms <- labels[-1]
  pop <- function(x) if (is.null(population)) rep(NA_real_, 2) else x
  rows <- list(
    data.frame(outcome = "eGFR", y_level = NA, term = terms,
               scale = "mL/min/1.73 m2", generating_effect = effect_egfr,
               population_oracle = pop(population$linear["eGFR", ]),
               note = paste("generating effect on eGFR before truncation",
                            "to 5-150 and rounding")),
    data.frame(outcome = "log_uacr", y_level = NA, term = terms,
               scale = "log mg/g", generating_effect = effect_log_uacr,
               population_oracle = pop(population$linear["log_uacr", ]),
               note = paste("generating effect; latent (truth file only);",
                            "enters ckd")),
    data.frame(outcome = "ckd", y_level = NA, term = terms,
               scale = "log odds ratio", generating_effect = NA_real_,
               population_oracle = pop(population$ckd),
               note = "derived: eGFR < 60 or UACR >= 30 mg/g (KDIGO 2012)")
  )
  for (lev in c("1_G2", "2_G3plus")) {
    rows[[length(rows) + 1]] <- data.frame(
      outcome = "gfr_category", y_level = lev, term = terms,
      scale = "log odds ratio vs 0_G1", generating_effect = NA_real_,
      population_oracle = if (is.null(population)) {
        rep(NA_real_, 2)
      } else {
        population$gfr_category[lev, ]
      },
      note = "derived from eGFR (KDIGO 2012 G1 / G2 / G3-G5)"
    )
  }
  out <- do.call(rbind, rows)
  out$population_oracle <- round(out$population_oracle, 3)
  for (nm in c("cc_sdlog1", "cc_sdlog0.4", "all_sdlog1", "all_sdlog0.4")) {
    col <- paste0("lambda_", sub("0.4", "04", nm, fixed = TRUE))
    out[[col]] <- round(unname(lambda[nm, out$term]), 3)
  }
  out <- out[, c(setdiff(names(out), "note"), "note")]
  rownames(out) <- NULL
  out
}

#' Calibration rows: realized value, target and source label
uranium_calibration <- function(conc, health, truth, meas, pct_u, lat,
                                cat_true, P) {
  band_ckd <- cut(health$age, c(44, 64, Inf), labels = c("45-64", "65+"))
  band_htn <- cut(health$age, c(44, 59, Inf), labels = c("45-59", "60+"))
  by_band <- function(x, band) as.numeric(tapply(x, band, mean, na.rm = TRUE))
  dom <- lat$source == 1L
  true30 <- lat$conc >= 30
  pred30 <- P[, 3] > 0.5
  measured <- !is.na(conc$pws_uranium_ugL)
  # Unit-level measured values (every unit, before missingness), as a system
  # average over its quarterly samples
  pws_all_u <- meas$value
  public_measured <- !dom & measured & conc$pws_uranium_ugL > 0
  implied_sdlog <- stats::sd(log(lat$conc[public_measured]) -
                               log(conc$pws_uranium_ugL[public_measured] +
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
          mean(conc$pct_domestic_well), "about 38",
          paste("[design: rural western cohort; about 13% of the US",
                "population is self-supplied (Dieter et al. 2018)]"), 1),
    calib("units at 0% / 100% domestic (share)",
          c(mean(pct_u == 0), mean(pct_u == 100)), "about 0.07 / 0.02",
          "[design: 6% set to 0 plus Beta draws that round to 0]"),
    calib("domestic users' true shares <10 / 10-30 / 30+",
          as.numeric(prop.table(table(cat_true[dom]))),
          c(0.736, 0.181, 0.083),
          paste("[design, expected at large n: a cohort drawn from",
                "uranium-bearing aquifers]")),
    calib("model at 30 ug/L, domestic users: sens / spec / accuracy",
          c(mean(pred30[dom & true30]), mean(!pred30[dom & !true30]),
            mean(pred30[dom] == true30[dom])),
          c(0.405, 0.984, 0.936),
          paste("[design, expected at large n: no published national",
                "uranium model benchmark]")),
    calib("all participants' true shares <10 / 10-30 / 30+",
          as.numeric(prop.table(table(cat_true))), c(0.837, 0.119, 0.044),
          paste("[design, expected at large n: result of the two source",
                "distributions]")),
    calib("measured value, mean over units (ug/L; non-detects as 0)",
          mean(pws_all_u), 4.37,
          paste("[calibrated: Ravalli et al. 2022, CWS mean 4.37 ug/L;",
                "expected here about 4.3]"), 2),
    calib("measured value above 30 ug/L (share of units)",
          mean(pws_all_u > 30), 0.021,
          paste("[calibrated: Ravalli et al. 2022, 2.1% of CWSs above the",
                "MCL; expected here 0.020]")),
    calib("quarterly samples below 1 ug/L (share)", mean(meas$nondetect),
          0.369,
          paste("[calibrated: Ravalli et al. 2022, 63.1% of records",
                "detectable; 1 ug/L is the EPA detection limit]")),
    calib("measured value missing (participants)", mean(!measured),
          "about 0.18", "[design: logit -3.2 + 3.5 share; always at 100%]"),
    calib("measured value exactly 0 (of measured participants)",
          mean(conc$pws_uranium_ugL[measured] == 0), "about 0.29",
          paste("[design: follows from the public-supply distribution and",
                "the 1 ug/L limit]")),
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
          )))), c(0.70, 0.03, 0.20, 0.07),
          "[design: a rural western population]", 2),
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
          "0.03 / 0.09 / 0.015 / 0.13", "[design: MAR on age]"),
    calib("diabetes, 45-64 / 65+ (share)",
          by_band(health$diabetes, band_ckd), c(0.189, 0.292),
          paste("[calibrated: CDC National Diabetes Statistics Report,",
                "total diabetes, NHANES 2017-March 2020]")),
    calib("hypertension, 45-59 / 60+ (share)",
          by_band(health$hypertension, band_htn), c(0.545, 0.745),
          paste("[calibrated: Ostchega et al. 2020, NCHS Data Brief 364",
                "(ages 40-59 / 60+)]")),
    calib("CKD (eGFR < 60 or UACR >= 30), 45-64 / 65+ (share)",
          by_band(health$ckd, band_ckd), c(0.13, 0.34),
          paste("[calibrated: CDC, Chronic Kidney Disease in the United",
                "States, 2023 (NHANES 2021-2023)]")),
    calib("mean eGFR, 45-64 / 65+ (mL/min/1.73 m2)",
          by_band(health$eGFR, band_ckd), c(91.8, 74.4),
          "[design, expected at large n]", 1),
    calib("eGFR < 60, 45-64 / 65+ (share)",
          by_band(health$eGFR < 60, band_ckd), c(0.019, 0.174),
          "[design, expected at large n]"),
    calib("UACR >= 30 mg/g, 45-64 / 65+ (share)",
          by_band(truth$uacr >= 30, band_ckd), c(0.115, 0.218),
          "[design, expected at large n]"),
    calib("gfr_category G1 / G2 / G3+ (share)",
          as.numeric(prop.table(table(health$gfr_category))),
          c(0.402, 0.517, 0.081),
          "[design, expected at large n; KDIGO 2012 categories]")
  )
}

# Run as a script: write the files next to this generator.
if (sys.nframe() == 0L) {
  out_dir <- uranium_script_dir()
  if (is.null(out_dir)) out_dir <- file.path("examples", "simulated",
                                             "uranium_kidney")
  generate_uranium(out_dir = out_dir)
}
