# =============================================================================
# generate_pm25.R -- generator for the SIMULATED PM2.5 / lung-function cohort
# (examples/simulated/pm25_lung/)
# =============================================================================
#
# SIMULATED DATA. Every participant, unit, monitor and measurement this script
# writes is synthetic. No number comes from a real cohort; each one is
# calibrated to a public source or is a stated design choice (see README.md in
# this folder, which labels every parameter).
#
# The data mimic the STRUCTURE of a participant-level cohort analysis of air
# pollution:
#   * one exposure row per participant, keyed by a character participant ID;
#   * modeled category probabilities of the annual PM2.5 mean (<9, 9-12,
#     12+ ug/m3; 9.0 and 12.0 are the 2024 and 2012 annual NAAQS) from a
#     model surface aggregated to a ZCTA-like unit, so everyone in a unit
#     shares one probability row;
#   * the annual mean of the nearest regulatory monitor, missing for the
#     two thirds of participants with no monitor within about 25 km;
#   * a SYNTHETIC unit-level weight, pct_model_represented: the share of the
#     unit's population better represented by the model surface than by the
#     monitor (100 without a monitor, more weight on the model the farther
#     away the monitor is). No published quantity corresponds to it; the
#     package uses it as pwell_col;
#   * participants nested in synthetic units (Z0001, ...), not real ZCTAs;
#   * lung outcomes (FEV1 % predicted, current asthma 0/1, a 3-level FEV1
#     band) and covariates with missing values (MAR).
#
# Truth: each unit's true log annual mean is the model's prediction plus a
# Berkson model error; each participant's residence adds its own variation.
# The exposure effect is a step function of the TRUE category. The truth files
# (pm25_truth.csv, pm25_truth_effects.csv) are never passed to geoExposeR;
# the example script uses them to show how far the pooled estimates are
# attenuated.
#
# Usage (from the package root):
#   Rscript examples/simulated/pm25_lung/generate_pm25.R
# rewrites the data files in examples/simulated/pm25_lung/ (byte-identical for
# the same seed). From R:
#   source("examples/simulated/pm25_lung/generate_pm25.R")
#   d <- generate_pm25()                     # in memory only
#   d <- generate_pm25(out_dir = tempdir())  # also write the files
#
# Requirements: base R and data.table. The optional large-n population check
# (population_n_units > 0) also uses nnet, which ships with R.
# =============================================================================

# Folder of this script when it is run with Rscript, else NULL
pm25_script_dir <- function() {
  script <- sub("^--file=", "",
                grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(script) == 1 && basename(script) == "generate_pm25.R" &&
        file.exists(script)) {
    dirname(normalizePath(script))
  }
}

local({
  helpers <- file.path("examples", "simulated", "sim_helpers.R")
  if (!file.exists(helpers) && !is.null(pm25_script_dir())) {
    helpers <- file.path(dirname(pm25_script_dir()), "sim_helpers.R")
  }
  if (!file.exists(helpers)) {
    stop("Cannot find examples/simulated/sim_helpers.R. ",
         "Run this script from the geoExposeR package root.")
  }
  sys.source(helpers, envir = globalenv())
})

#' Simulate the PM2.5 / lung-function cohort
#'
#' @param n_units Number of ZCTA-like units. [design]
#' @param mean_per_unit Mean participants per unit (1 + negative binomial).
#' @param seed RNG seed; the same seed gives identical output.
#' @param out_dir Folder to write the data files to, or NULL (default) to
#'   return them only.
#' @param urban_share Share of urban units.
#' @param model_logmean,urban_logdiff,model_logmean_sd The model's predicted
#'   log annual mean of a unit (m_u): model_logmean + urban_logdiff * urban +
#'   N(0, model_logmean_sd).
#' @param sd_model_error Berkson model error of the unit log-mean (nu_u): the
#'   true unit log-mean is m_u + nu_u.
#' @param sd_xi Residence detail the model sees (xi_i). 0 (default) copies the
#'   unit's probabilities unchanged to every participant in it, as for model
#'   output aggregated to the unit.
#' @param sd_residence Residence-level variation the model cannot see (eta_i).
#' @param monitor_prob Probability that a unit has a regulatory monitor within
#'   about 25 km: c(rural, urban).
#' @param monitor_km Range of the monitor distance (whole km, uniform).
#' @param sd_monitor Error of the monitor's annual mean as a stand-in for the
#'   unit's true mean, on the log scale: sd_monitor[1] + sd_monitor[2] *
#'   distance_km.
#' @param weight_base,weight_per_km The synthetic weight: pct_model_represented
#'   = min(100, weight_base + weight_per_km * distance_km) where there is a
#'   monitor, else 100.
#' @param effect_fev1 Effects on FEV1 % predicted (percentage points) of the
#'   true categories 9-12 and 12+ vs <9.
#' @param or_asthma Odds ratios of current asthma for 9-12 and 12+ vs <9.
#' @param lung Named list of outcome equation constants (see
#'   pm25_lung_defaults()); entries given here replace the defaults.
#' @param population_n_units Units in the large-n check of the population
#'   effects that the generating effects imply (0 skips it).
#' @param verbose Print the calibration report.
#' @return A list: prob, conc, health, truth, truth_effects, calibration,
#'   lambda, sizes (bytes, when written) and elapsed (seconds).
generate_pm25 <- function(
  n_units = 1200,
  mean_per_unit = 5,
  seed = 20261122,
  out_dir = NULL,
  urban_share = 0.6,
  model_logmean = log(7.6),
  urban_logdiff = 0.18,
  model_logmean_sd = 0.25,
  sd_model_error = 0.12,
  sd_xi = 0,
  sd_residence = 0.08,
  monitor_prob = c(0.12, 0.45),
  monitor_km = c(1, 25),
  sd_monitor = c(0.04, 0.006),
  weight_base = 20,
  weight_per_km = 3,
  effect_fev1 = c(-1.5, -3.0),
  or_asthma = c(1.2, 1.6),
  lung = list(),
  population_n_units = 100000,
  verbose = TRUE
) {
  knobs <- as.list(environment())
  restore <- sim_set_seed(seed)
  on.exit(restore(), add = TRUE)
  t0 <- proc.time()[["elapsed"]]
  lung <- utils::modifyList(pm25_lung_defaults(), lung)
  cutoffs <- c(9, 12)
  labels <- c("<9", "9-12", "12+")

  # --- Units -----------------------------------------------------------------
  U <- n_units
  unit_id <- sim_ids("Z", U, 4)
  urban_u <- stats::rbinom(U, 1, urban_share)
  m_u <- stats::rnorm(U, model_logmean + urban_logdiff * urban_u,
                      model_logmean_sd)
  has_monitor_u <- stats::runif(U) < monitor_prob[urban_u + 1]
  km <- seq(monitor_km[1], monitor_km[2])
  dist_u <- km[sample.int(length(km), U, replace = TRUE)]
  pct_model_u <- as.integer(ifelse(
    has_monitor_u, pmin(100, weight_base + weight_per_km * dist_u), 100
  ))
  b_fev1 <- stats::rnorm(U, 0, lung$fev1_unit_sd)
  b_asthma <- stats::rnorm(U, 0, lung$asthma_unit_sd)

  # --- Participants and the latent truth -------------------------------------
  size_u <- sim_cluster_sizes(U, mean_per_unit)
  u <- rep(seq_len(U), size_u)
  n <- length(u)
  participant_id <- sim_ids("PM", n, 6)
  # One modeled source for everyone (p_u = 1): log PM = m_u + nu_u + xi + eta
  lat <- sim_latent_exposure(u, rep(1, U), m_u, sd_model_error, sd_xi,
                             sd_residence)
  cat_true <- categorize(lat$conc, cutoffs, labels)
  P <- category_probs(lat$model_mean, lat$model_sd, cutoffs)
  # The nearest monitor's annual mean: the unit's true mean with an error
  # that grows with the distance to the monitor (one value per unit)
  meas <- sim_measured(lat$true_logmean_u, n_samples = 1,
                       sd_sample = sd_monitor[1] + sd_monitor[2] * dist_u,
                       lod = 0, digits = 1)
  monitor_u <- meas$value
  monitor_u[!has_monitor_u] <- NA

  # --- Covariates -------------------------------------------------------------
  urban <- urban_u[u]
  age <- 40L + as.integer(floor(stats::runif(n) * 40))
  female <- stats::rbinom(n, 1, 0.52)
  race <- sim_race(u, U)
  band <- findInterval(age, c(45, 65)) + 1L   # 40-44, 45-64, 65-79
  p_current <- lung$current_smoking[band]
  p_former <- lung$former_smoking[band]
  r <- stats::runif(n)
  smoking <- ifelse(r < p_current, 2L, ifelse(r < p_current + p_former, 1L,
                                              0L))
  bmi <- round(pmax(16, stats::rnorm(n, lung$bmi_mean, lung$bmi_sd)), 1)
  income <- as.integer(findInterval(
    stats::rnorm(n) - lung$income_current_shift * (smoking == 2L),
    lung$income_breaks
  ) + 1L)

  # --- Outcomes ---------------------------------------------------------------
  k <- as.integer(cat_true)
  fev1 <- lung$fev1_intercept + c(0, effect_fev1)[k] -
    lung$fev1_current * (smoking == 2L) - lung$fev1_former * (smoking == 1L) -
    lung$fev1_obese_slope * pmax(0, bmi - 30) +
    lung$fev1_income * (income - 2) - lung$fev1_urban * urban + b_fev1[u] +
    stats::rnorm(n, 0, lung$fev1_resid_sd)
  FEV1_pctpred <- round(fev1, 1)
  asthma <- stats::rbinom(n, 1, stats::plogis(
    lung$asthma_intercept + c(0, log(or_asthma))[k] +
      lung$asthma_female * female +
      lung$asthma_bmi_slope * pmax(0, bmi - 25) +
      lung$asthma_current * (smoking == 2L) + b_asthma[u]
  ))
  fev1_severity <- ifelse(FEV1_pctpred >= 80, "0_normal",
                          ifelse(FEV1_pctpred >= 70, "1_mild",
                                 "2_moderate_plus"))

  # --- Covariate missingness (MAR on age, which is complete) -----------------
  bmi_obs <- sim_mar_missing(bmi, lung$bmi_miss_intercept +
                               lung$miss_age_slope * (age - 60))
  income_obs <- sim_mar_missing(income, lung$income_miss_intercept +
                                  lung$miss_age_slope * (age - 60))

  # --- Files ------------------------------------------------------------------
  prob <- data.frame(
    participant_id = participant_id,
    p_lt9 = P[, 1], p_9to12 = P[, 2], p_ge12 = P[, 3],
    row_weight = 1L
  )
  conc <- data.frame(
    participant_id = participant_id,
    monitor_pm25_ugm3 = monitor_u[u],
    pct_model_represented = pct_model_u[u]
  )
  health <- data.frame(
    participant_id = participant_id,
    unit_id = unit_id[u],
    urban = as.integer(urban),
    FEV1_pctpred = FEV1_pctpred,
    asthma = as.integer(asthma),
    fev1_severity = fev1_severity,
    age = age, female = as.integer(female), race = race,
    smoking = smoking, bmi = bmi_obs, income_cat = income_obs,
    stringsAsFactors = FALSE
  )
  truth <- data.frame(
    participant_id = participant_id,
    unit_id = unit_id[u],
    pm25_true_ugm3 = signif(lat$conc, 4),
    cat_true = as.character(cat_true),
    unit_true_logmean = round(lat$true_logmean_u[u], 4),
    unit_model_logmean = round(m_u[u], 4),
    has_monitor = as.integer(has_monitor_u[u]),
    distance_km = ifelse(has_monitor_u, dist_u, NA)[u],
    bmi_true = bmi, income_true = income,
    stringsAsFactors = FALSE
  )

  # --- Attenuation factors (the package's combined probabilities) -----------
  measured <- !is.na(conc$monitor_pm25_ugm3)
  lambda <- list()
  for (sdl in c(1.0, 0.5, 0.15)) {
    Pc <- combine_probabilities(P, conc$monitor_pm25_ugm3,
                                conc$pct_model_represented, cutoffs, sdl)
    lambda[[paste0("all_sdlog", sdl)]] <- attenuation_lambda(Pc, cat_true,
                                                             labels)
    lambda[[paste0("cc_sdlog", sdl)]] <- attenuation_lambda(
      Pc[measured, ], cat_true[measured], labels
    )
  }
  lambda[["all_model_only"]] <- attenuation_lambda(P, cat_true, labels)
  lambda <- do.call(rbind, lambda)

  # --- Implied population effects (large n, fixed-effects oracle) -----------
  population <- NULL
  if (population_n_units > 0) {
    pop_knobs <- utils::modifyList(knobs, list(
      n_units = population_n_units, seed = seed + 1, out_dir = NULL,
      population_n_units = 0, verbose = FALSE
    ))
    population <- pm25_population_effects(
      do.call(generate_pm25, pop_knobs), labels
    )
  }
  truth_effects <- pm25_truth_effects(effect_fev1, or_asthma, population,
                                      lambda, labels)

  # --- Calibration report -----------------------------------------------------
  calibration <- pm25_calibration(
    prob, conc, health, truth, lat, m_u, u, size_u, urban_u, has_monitor_u,
    cat_true, labels
  )
  elapsed <- proc.time()[["elapsed"]] - t0
  if (verbose) {
    calibration_report(calibration, title = sprintf(
      "Simulated PM2.5 cohort: %d participants in %d units (seed %s)",
      n, U, format(seed)
    ))
    cat("\nAttenuation factor lambda (9-12 / 12+), combined probabilities as",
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
      "pm25_model_prob.csv" = prob,
      "pm25_measured_conc.csv" = conc,
      "pm25_health.txt" = health,
      "pm25_truth.csv" = truth,
      "pm25_truth_effects.csv" = truth_effects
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

#' Outcome and covariate constants (see README.md for their labels and
#' sources). The asthma intercept and sex coefficient were tuned on about 2.4
#' million simulated participants (4 seeds) to the CDC adult current-asthma
#' prevalence by sex (NHIS 2024); current smoking by age is NHIS 2022; mean
#' BMI gives the NHANES 2017-2018 obesity prevalence at ages 40-79.
pm25_lung_defaults <- function() {
  list(
    # FEV1 % predicted
    fev1_intercept = 97, fev1_current = 9, fev1_former = 3,
    fev1_obese_slope = 0.25, fev1_income = 1.2, fev1_urban = 1,
    fev1_unit_sd = 2.5, fev1_resid_sd = 13,
    # current asthma (log odds)
    asthma_intercept = -3.05, asthma_female = 0.57, asthma_bmi_slope = 0.03,
    asthma_current = 0.3, asthma_unit_sd = 0.3,
    # covariates: smoking by age band (40-44, 45-64, 65-79)
    current_smoking = c(0.125, 0.151, 0.087),
    former_smoking = c(0.20, 0.27, 0.40),
    bmi_mean = 29.0, bmi_sd = 6.5,
    income_breaks = c(-0.55, 0.50), income_current_shift = 0.5,
    # missingness: logit intercepts at age 60, common age slope
    bmi_miss_intercept = -3.9, income_miss_intercept = -2.2,
    miss_age_slope = 0.02
  )
}

#' Implied population effects: one fixed-effects fit per outcome on a large
#' simulated sample, with the TRUE category and the adjustment sets the
#' example script uses (full set for FEV1, reduced set for asthma and the
#' FEV1 band, whose odds ratios depend on the adjustment set).
pm25_population_effects <- function(d, labels) {
  h <- d$health
  tr <- d$truth
  h$cat <- factor(tr$cat_true, levels = labels)
  h$bmi_true <- tr$bmi_true
  h$income_true <- tr$income_true
  full <- paste("cat + age + female + as.factor(race) +",
                "as.factor(smoking) + bmi_true + as.factor(income_true) +",
                "urban")
  small <- "cat + age + female + as.factor(smoking) + urban"
  terms <- paste0("cat", labels[-1])
  fev1 <- stats::coef(stats::lm(
    stats::as.formula(paste("FEV1_pctpred ~", full)), h
  ))[terms]
  asthma <- stats::coef(stats::glm(
    stats::as.formula(paste("asthma ~", small)), stats::binomial(), h
  ))[terms]
  h$fev1_severity <- factor(h$fev1_severity)
  severity <- stats::coef(nnet::multinom(
    stats::as.formula(paste("fev1_severity ~", small)), h, trace = FALSE,
    maxit = 500
  ))[, terms]
  list(n = nrow(h), fev1 = fev1, asthma = asthma, severity = severity)
}

#' The truth-effects table written to pm25_truth_effects.csv
pm25_truth_effects <- function(effect_fev1, or_asthma, population, lambda,
                               labels) {
  terms <- labels[-1]
  pop <- function(x) if (is.null(population)) rep(NA_real_, 2) else x
  rows <- list(
    data.frame(outcome = "FEV1_pctpred", y_level = NA, term = terms,
               scale = "percentage points of predicted",
               generating_effect = effect_fev1,
               population_oracle = pop(population$fev1),
               note = "generating effect on FEV1 % predicted"),
    data.frame(outcome = "asthma", y_level = NA, term = terms,
               scale = "log odds ratio",
               generating_effect = round(log(or_asthma), 3),
               population_oracle = pop(population$asthma),
               note = paste("generating log odds ratio is conditional on",
                            "the unit effect and BMI; population value is",
                            "marginal over them"))
  )
  for (lev in c("1_mild", "2_moderate_plus")) {
    rows[[length(rows) + 1]] <- data.frame(
      outcome = "fev1_severity", y_level = lev, term = terms,
      scale = "log odds ratio vs 0_normal", generating_effect = NA_real_,
      population_oracle = if (is.null(population)) {
        rep(NA_real_, 2)
      } else {
        population$severity[lev, ]
      },
      note = "derived from FEV1 % predicted (80 / 70 cut-offs)"
    )
  }
  out <- do.call(rbind, rows)
  out$population_oracle <- round(out$population_oracle, 3)
  for (nm in c("cc_sdlog1", "cc_sdlog0.15", "all_sdlog1", "all_sdlog0.15")) {
    col <- paste0("lambda_", sub("0.15", "015", nm, fixed = TRUE))
    out[[col]] <- round(unname(lambda[nm, out$term]), 3)
  }
  out <- out[, c(setdiff(names(out), "note"), "note")]
  rownames(out) <- NULL
  out
}

#' Calibration rows: realized value, target and source label
pm25_calibration <- function(prob, conc, health, truth, lat, m_u, u, size_u,
                             urban_u, has_monitor_u, cat_true, labels) {
  measured <- !is.na(conc$monitor_pm25_ugm3)
  pm <- lat$conc
  true_u <- lat$true_logmean_u
  implied_sdlog <- stats::sd(log(pm[measured]) -
                               log(conc$monitor_pm25_ugm3[measured] + 0.1))
  # Model skill for the unit annual mean (linear scale), over units
  r2_unit <- stats::cor(exp(m_u), exp(true_u))^2
  # Classification of the participant's true category by the most likely one
  pred_cat <- labels[max.col(as.matrix(prob[, c("p_lt9", "p_9to12",
                                               "p_ge12")]),
                              ties.method = "first")]
  never <- health$smoking == 0
  age_band <- cut(health$age, c(39, 59, Inf), labels = c("40-59", "60-79"))
  smoke_band <- cut(health$age, c(39, 44, 64, Inf),
                    labels = c("40-44", "45-64", "65-79"))
  cs <- summarize_clusters(health$unit_id)
  list(
    calib("participants / units", c(nrow(health), cs[["units"]]), "",
          "[design: scaled to keep the files near 1 MB]", 0),
    calib("units with 1 participant (share)", cs[["singleton_share"]],
          "about 0.17", "[design: 1 + NegBin(mean - 1, size 1.2)]"),
    calib("cluster size median / max", c(cs[["median"]], cs[["max"]]),
          "3-4 / about 30-35", "[design]", 0),
    calib("urban (share of participants)", mean(health$urban), 0.6,
          "[design: urban units have higher PM2.5 and lower FEV1]", 2),
    calib("true PM2.5, participant mean / median (ug/m3)",
          c(mean(pm), stats::median(pm)), "about 8.9 / 8.5",
          paste("[design: somewhat above the 2023 US population-weighted",
                "mean of 8.2 ug/m3 (AQLI 2025 US fact sheet)]"), 2),
    calib("true shares <9 / 9-12 / 12+",
          as.numeric(prop.table(table(cat_true))), c(0.576, 0.298, 0.126),
          "[design, expected at large n]"),
    calib("model R2 for the unit annual mean (linear scale)", r2_unit,
          "about 0.82",
          paste("[design: below the 0.89 cross-validated annual R2 at",
                "monitors of Di et al. 2019]")),
    calib("most likely modeled category = true category (share)",
          mean(pred_cat == as.character(cat_true)), "",
          "[design: follows from the model error]"),
    calib("monitor value missing (participants)", mean(!measured),
          "about 0.68",
          paste("[design: sparse monitoring; 81% of US counties, home to",
                "36% of the population, have no PM2.5 monitor (NRDC 2023",
                "analysis of EPA data)]")),
    calib("urban share, monitored / unmonitored participants",
          c(mean(health$urban[measured]), mean(health$urban[!measured])),
          "", "[design: monitors are mostly urban]", 2),
    calib("pct_model_represented, monitored participants: mean / range",
          c(mean(conc$pct_model_represented[measured]),
            range(conc$pct_model_represented[measured])),
          "about 59 / 23-95", "[design: SYNTHETIC, 20 + 3 x distance_km]",
          0),
    calib("implied measured-data sdlog (monitored participants)",
          implied_sdlog, "about 0.15",
          "[design: compare default_sdlog = 1.0]", 2),
    calib("age 40-79, mean", mean(health$age), 59.5,
          "[design: uniform 40-79]", 1),
    calib("female (share)", mean(health$female), 0.52, "[design]", 2),
    calib("race White / Black / Hispanic / Other (share)",
          as.numeric(prop.table(table(factor(
            health$race, c("White", "Black", "Hispanic", "Other")
          )))), c(0.70, 0.12, 0.12, 0.06), "[design]", 2),
    calib("current smoking, 40-44 / 45-64 / 65-79 (share)",
          as.numeric(tapply(health$smoking == 2, smoke_band, mean)),
          c(0.125, 0.151, 0.087),
          paste("[calibrated: NHIS 2022, ages 25-44 / 45-64 / 65+",
                "(American Lung Association tables)]")),
    calib("smoking never / former / current (share)",
          as.numeric(prop.table(table(health$smoking))), "",
          "[former by age: design]", 2),
    calib("obesity, BMI >= 30, 40-59 / 60-79 (share)",
          as.numeric(tapply(truth$bmi_true >= 30, age_band, mean)),
          c(0.448, 0.428),
          paste("[calibrated: Hales et al. 2020, NCHS Data Brief 360",
                "(ages 40-59 / 60+)]")),
    calib("missing bmi / income_cat / either",
          c(mean(is.na(health$bmi)), mean(is.na(health$income_cat)),
            mean(is.na(health$bmi) | is.na(health$income_cat))),
          "0.02 / 0.10 / 0.12", "[design: MAR on age]"),
    calib("income_cat 1 / 2 / 3 (share)",
          as.numeric(prop.table(table(truth$income_true))),
          "about 0.30 / 0.40 / 0.30", "[design]", 2),
    calib("FEV1 % predicted, mean / SD", c(mean(health$FEV1_pctpred),
                                          stats::sd(health$FEV1_pctpred)),
          "about 93 / 13.6",
          paste("[design: intercept 97 for a non-obese never-smoker;",
                "GLI-2012 predicts 100 for healthy never-smokers]"), 1),
    calib("FEV1 % predicted, never-smokers: mean / 5th percentile",
          c(mean(health$FEV1_pctpred[never]),
            stats::quantile(health$FEV1_pctpred[never], 0.05)),
          "", "[design: residual SD 13 points]", 1),
    calib("current asthma, men / women / all adults (share)",
          c(mean(health$asthma[health$female == 0]),
            mean(health$asthma[health$female == 1]), mean(health$asthma)),
          c(0.064, 0.107, 0.086),
          "[calibrated: CDC, NHIS 2024, adults 18+]"),
    calib("fev1_severity normal / mild / moderate+ (share)",
          as.numeric(prop.table(table(health$fev1_severity))),
          "about 0.83 / 0.12 / 0.05",
          "[design: follows from the FEV1 model]")
  )
}

# Run as a script: write the files next to this generator.
if (sys.nframe() == 0L) {
  out_dir <- pm25_script_dir()
  if (is.null(out_dir)) out_dir <- file.path("examples", "simulated",
                                             "pm25_lung")
  generate_pm25(out_dir = out_dir)
}
