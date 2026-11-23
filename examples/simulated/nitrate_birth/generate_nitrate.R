# =============================================================================
# generate_nitrate.R -- generator for the SIMULATED nitrate / birth-outcome
# cohort (examples/simulated/nitrate_birth/)
# =============================================================================
#
# SIMULATED DATA. Every birth, mother, address, unit, well, water system and
# measurement this script writes is synthetic. No number comes from a real
# cohort; each one is calibrated to a public source or is a stated design
# choice (see README.md in this folder, which labels every parameter).
#
# The data mimic the STRUCTURE of a participant-level birth-cohort analysis of
# tap-water nitrate with residential histories:
#   * one exposure row per ADDRESS. A mother who moved during pregnancy has two
#     rows with the same participant ID, adjacent and in the same order in both
#     exposure files, weighted by the days she lived at each address
#     (pop_well_col = "days_at_address"); geoExposeR averages a participant's
#     rows with these weights;
#   * modeled domestic-well nitrate category probabilities (<5, 5-10, 10+ mg/L
#     as N), the same for every address in a unit (a tract-level model value);
#   * a measured public-supply nitrate value (the mean of quarterly compliance
#     samples) that is sometimes NA and, rarely, exactly 0;
#   * the unit's percentage of the population on domestic wells as the weight
#     (pwell_col), on every address row;
#   * births nested in synthetic tract-like units (T0001, ...) by the address
#     at delivery;
#   * birth weight (continuous), preterm birth (0/1) and a 3-level
#     gestational-age category, with covariates that are sometimes missing.
#
# Truth: at each address the mother uses a domestic well with probability
# equal to the unit's domestic-well share (the pwell weight), and otherwise the
# public supply. Her true exposure is the time-weighted average (TWA)
# concentration over her addresses, and the category of that average drives
# the outcomes (step effects). The truth files (nitrate_truth.csv,
# nitrate_truth_rows.csv, nitrate_truth_effects.csv) are never passed to
# geoExposeR; the example script uses them to show how far the pooled
# estimates are attenuated.
#
# Usage (from the package root):
#   Rscript examples/simulated/nitrate_birth/generate_nitrate.R
# rewrites the data files in examples/simulated/nitrate_birth/ (byte-identical
# for the same seed). From R:
#   source("examples/simulated/nitrate_birth/generate_nitrate.R")
#   d <- generate_nitrate()                     # in memory only
#   d <- generate_nitrate(out_dir = tempdir())  # also write the files
#
# Requirements: base R and data.table. The optional large-n population check
# (population_n_units > 0) also uses nnet, which ships with R.
# =============================================================================

# Folder of this script when it is run with Rscript, else NULL
nitrate_script_dir <- function() {
  script <- sub("^--file=", "",
                grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(script) == 1 && basename(script) == "generate_nitrate.R" &&
        file.exists(script)) {
    dirname(normalizePath(script))
  }
}

local({
  helpers <- file.path("examples", "simulated", "sim_helpers.R")
  if (!file.exists(helpers) && !is.null(nitrate_script_dir())) {
    helpers <- file.path(dirname(nitrate_script_dir()), "sim_helpers.R")
  }
  if (!file.exists(helpers)) {
    stop("Cannot find examples/simulated/sim_helpers.R. ",
         "Run this script from the geoExposeR package root.")
  }
  sys.source(helpers, envir = globalenv())
})

#' Simulate the nitrate / birth-outcome cohort
#'
#' @param n_units Number of tract-like units. [design]
#' @param mean_per_unit Mean births per unit (1 + negative binomial), counted
#'   by the address at delivery.
#' @param seed RNG seed; the same seed gives identical output.
#' @param out_dir Folder to write the data files to, or NULL (default) to
#'   return them only.
#' @param ag_shape,ag_high_cut Agricultural intensity a_u ~ Beta(ag_shape) per
#'   unit; ag_high = a_u > ag_high_cut is the only confounder.
#' @param share_shape,share_zero,share_one Domestic-well share per unit:
#'   Beta(share_shape), with a fraction share_zero set to 0 (fully public)
#'   and share_one set to 1 (no public supply), in whole percentages.
#' @param model_logmean,model_ag_slope,model_logmean_sd The model's predicted
#'   domestic-well log-mean per unit: m_u = model_logmean + model_ag_slope a_u
#'   + N(0, model_logmean_sd).
#' @param sd_model_error Berkson model error of the unit log-mean (nu_u).
#' @param sd_xi Address-level detail the model sees (xi_i). 0 (default) gives
#'   every address in a unit the unit's probabilities.
#' @param sd_well Well-to-well variation the model cannot see (eta_i).
#' @param pws_logmean,pws_ag_slope,pws_logmean_sd Public-supply log-mean per
#'   unit: c_u = pws_logmean + pws_ag_slope a_u + N(0, pws_logmean_sd).
#' @param sd_pws_within Within-system variation of the true tap value.
#' @param n_samples,sd_sample,lod Measured value = mean of n_samples
#'   quarterly compliance samples exp(c_u + N(0, sd_sample)); samples below
#'   lod (mg/L as N) are recorded as 0.
#' @param miss_intercept,miss_slope Unit-level missingness of the measured
#'   value: P = plogis(miss_intercept + miss_slope * share); always missing
#'   when the share is 1.
#' @param mover_share,move_day_range,pregnancy_days Share of mothers who move
#'   once during pregnancy, from a random other unit to the delivery unit, on
#'   a day drawn uniformly from move_day_range of a nominal pregnancy of
#'   pregnancy_days days.
#' @param effect_bwt Direct effect on birth weight (g) of the true categories
#'   5-10 and 10+ vs <5, given the gestational-age category.
#' @param or_late,or_early Odds ratios of late (34-36 weeks) and early (< 34
#'   weeks) preterm birth vs term for the true categories 5-10 and 10+.
#' @param birth Named list of covariate and outcome constants (see
#'   nitrate_birth_defaults()); entries given here replace the defaults.
#' @param population_n_units Units in the large-n check of the population
#'   effects that the generating effects imply (0 skips it).
#' @param verbose Print the calibration report.
#' @return A list: prob, conc, health, truth, truth_rows, truth_effects,
#'   calibration, lambda, sizes (bytes, when written) and elapsed (seconds).
generate_nitrate <- function(
  n_units = 1100,
  mean_per_unit = 5,
  seed = 20261122,
  out_dir = NULL,
  ag_shape = c(2, 3),
  ag_high_cut = 0.5,
  share_shape = c(0.4, 2.6),
  share_zero = 0.25,
  share_one = 0.02,
  model_logmean = log(1.2),
  model_ag_slope = 2.2,
  model_logmean_sd = 0.6,
  sd_model_error = 0.5,
  sd_xi = 0,
  sd_well = 0.8,
  pws_logmean = log(0.9),
  pws_ag_slope = 2.0,
  pws_logmean_sd = 0.8,
  sd_pws_within = 0.25,
  n_samples = 4,
  sd_sample = 0.25,
  lod = 0.4,
  miss_intercept = -3.0,
  miss_slope = 3,
  mover_share = 0.15,
  move_day_range = c(40, 240),
  pregnancy_days = 280,
  effect_bwt = c(-50, -100),
  or_late = c(1.10, 1.15),
  or_early = c(1.5, 2.5),
  birth = list(),
  population_n_units = 100000,
  verbose = TRUE
) {
  knobs <- as.list(environment())
  restore <- sim_set_seed(seed)
  on.exit(restore(), add = TRUE)
  t0 <- proc.time()[["elapsed"]]
  birth <- utils::modifyList(nitrate_birth_defaults(), birth)
  cutoffs <- c(5, 10)
  labels <- c("<5", "5-10", "10+")

  # --- Units -----------------------------------------------------------------
  U <- n_units
  unit_id <- sim_ids("T", U, 4)
  a_u <- stats::rbeta(U, ag_shape[1], ag_shape[2])
  ag_high_u <- as.integer(a_u > ag_high_cut)
  p_u <- sim_unit_share(U, share_shape[1], share_shape[2], share_zero,
                        share_one)
  pct_u <- as.integer(round(100 * p_u))
  m_u <- model_logmean + model_ag_slope * a_u +
    stats::rnorm(U, 0, model_logmean_sd)
  c_u <- pws_logmean + pws_ag_slope * a_u + stats::rnorm(U, 0, pws_logmean_sd)
  meas <- sim_measured(c_u, n_samples, sd_sample, lod, digits = 2)
  pws_u <- meas$value
  pws_missing_u <- sim_missing_logit(miss_intercept + miss_slope * p_u,
                                     force = p_u >= 1)
  pws_u[pws_missing_u] <- NA
  b_bwt <- stats::rnorm(U, 0, birth$bwt_unit_sd)
  b_late <- stats::rnorm(U, 0, birth$ga_unit_sd)
  b_early <- stats::rnorm(U, 0, birth$ga_unit_sd)

  # --- Births, residential moves and address rows ---------------------------
  size_u <- sim_cluster_sizes(U, mean_per_unit)
  u <- rep(seq_len(U), size_u)   # unit of the address at delivery
  n <- length(u)
  participant_id <- sim_ids("NB", n, 6)
  mover <- stats::runif(n) < mover_share
  n_mv <- sum(mover)
  # A mover's first address is in a random unit other than the delivery unit
  u_from <- sample.int(U - 1L, n_mv, replace = TRUE)
  u_from <- u_from + as.integer(u_from >= u[mover])
  move_day <- as.integer(round(stats::runif(n_mv, move_day_range[1],
                                            move_day_range[2])))
  n_addr <- ifelse(mover, 2L, 1L)
  b_row <- rep(seq_len(n), n_addr)   # birth of each address row
  address <- sequence(n_addr)        # 1 = first address, 2 = after the move
  unit_row <- u[b_row]
  days_row <- rep(as.integer(pregnancy_days), length(b_row))
  first_mv <- address == 1L & mover[b_row]
  unit_row[first_mv] <- u_from
  days_row[first_mv] <- move_day
  days_row[address == 2L] <- as.integer(pregnancy_days) - move_day

  # --- Latent truth at every address, and the pregnancy average -------------
  lat <- sim_latent_exposure(unit_row, p_u, m_u, sd_model_error, sd_xi,
                             sd_well, c_u, sd_pws_within)
  conc_row <- signif(lat$conc, 4)
  twa <- signif(
    as.vector(rowsum(conc_row * days_row, b_row, reorder = FALSE)) /
      as.vector(rowsum(days_row, b_row, reorder = FALSE)), 4
  )
  cat_true <- categorize(twa, cutoffs, labels)
  P_row <- category_probs(lat$model_mean, lat$model_sd, cutoffs)

  # --- Covariates (at the delivery unit) --------------------------------------
  ag_high <- ag_high_u[u]
  mage <- as.integer(pmin(45, pmax(15, round(
    stats::rnorm(n, birth$mage_mean, birth$mage_sd)
  ))))
  race <- sim_race(u, U, mean_black = birth$race_black,
                   mean_hispanic = birth$race_hispanic,
                   other = birth$race_other)
  black <- as.numeric(race == "Black")
  educ_z <- birth$educ_mage * (mage - birth$mage_mean) +
    birth$educ_ag * ag_high + stats::rnorm(n)
  educ <- as.integer(findInterval(educ_z, birth$educ_cuts) + 1L)
  parity <- sample(0:2, n, replace = TRUE, prob = birth$parity_shares)
  smoke <- stats::rbinom(n, 1, birth$smoke_share)
  medicaid <- stats::rbinom(n, 1, stats::plogis(
    birth$medicaid_intercept + birth$medicaid_ag * ag_high +
      birth$medicaid_educ * (educ - 2.5) +
      birth$medicaid_mage * (mage - birth$mage_mean)
  ))
  bmi <- round(pmax(15, exp(stats::rnorm(n, birth$bmi_logmean,
                                         birth$bmi_logsd))), 1)
  infant_female <- stats::rbinom(n, 1, birth$female_share)

  # --- Outcomes ---------------------------------------------------------------
  # Gestational-age category: multinomial logit vs term, with unit random
  # effects. The exposure acts through the TRUE category of the TWA.
  k <- as.integer(cat_true)
  eta_late <- birth$late_intercept + log(c(1, or_late))[k] +
    birth$late_smoke * smoke + birth$late_medicaid * medicaid +
    birth$late_mage * (mage - birth$mage_mean) + birth$late_black * black +
    birth$late_ag * ag_high + b_late[u]
  eta_early <- birth$early_intercept + log(c(1, or_early))[k] +
    birth$early_smoke * smoke + birth$early_medicaid * medicaid +
    birth$early_mage * (mage - birth$mage_mean) + birth$early_black * black +
    birth$early_ag * ag_high + b_early[u]
  pr <- cbind(1, exp(eta_late), exp(eta_early))
  pr <- pr / rowSums(pr)
  r <- stats::runif(n)
  ga <- 1L + as.integer(r > pr[, 1]) + as.integer(r > pr[, 1] + pr[, 2])
  ga_category <- c("0_term", "1_late_preterm", "2_early_preterm")[ga]
  preterm <- as.integer(ga > 1L)
  # Birth weight: shorter gestation, the direct exposure effect and the
  # covariates
  bwt <- birth$bwt_intercept - birth$bwt_late * (ga == 2L) -
    birth$bwt_early * (ga == 3L) + c(0, effect_bwt)[k] +
    birth$bwt_smoke * smoke + birth$bwt_bmi * (bmi - 27.5) +
    birth$bwt_female * infant_female + birth$bwt_parous * (parity > 0) +
    birth$bwt_medicaid * medicaid + birth$bwt_black * black +
    birth$bwt_ag * ag_high + b_bwt[u] +
    stats::rnorm(n, 0, birth$bwt_resid_sd)
  BWT <- as.integer(round(pmax(birth$bwt_min, bwt)))

  # --- Covariate missingness (MAR on maternal age, which is complete) --------
  educ_obs <- sim_mar_missing(
    educ, birth$educ_miss_intercept + birth$educ_miss_mage *
      (mage - birth$mage_mean)
  )
  bmi_obs <- sim_mar_missing(
    bmi, birth$bmi_miss_intercept + birth$bmi_miss_mage *
      (mage - birth$mage_mean)
  )

  # --- Files ------------------------------------------------------------------
  ids_row <- participant_id[b_row]
  prob <- data.frame(
    participant_id = ids_row,
    p_lt5 = P_row[, 1], p_5to10 = P_row[, 2], p_ge10 = P_row[, 3],
    days_at_address = days_row
  )
  conc <- data.frame(
    participant_id = ids_row,
    pws_nitrate_mgL_N = pws_u[unit_row],
    pct_domestic_well = pct_u[unit_row]
  )
  health <- data.frame(
    participant_id = participant_id,
    unit_id = unit_id[u],
    BWT = BWT, preterm = preterm, ga_category = ga_category,
    mage = mage, race = race, educ = educ_obs,
    parity = as.integer(parity), smoke = as.integer(smoke),
    medicaid = as.integer(medicaid), bmi = bmi_obs,
    infant_female = as.integer(infant_female), ag_high = ag_high,
    stringsAsFactors = FALSE
  )
  truth <- data.frame(
    participant_id = participant_id,
    mover = as.integer(mover),
    nitrate_twa_true = twa,
    cat_true = as.character(cat_true),
    bmi_true = bmi, educ_true = educ,
    stringsAsFactors = FALSE
  )
  truth_rows <- data.frame(
    participant_id = ids_row,
    address = address,
    unit_id = unit_id[unit_row],
    days = days_row,
    source = ifelse(lat$source == 1L, "domestic", "public"),
    nitrate_true_mgL_N = conc_row,
    stringsAsFactors = FALSE
  )

  # --- Attenuation factors (the package's combined probabilities) -----------
  # Rows are combined as geoExposeR combines them, then a participant's rows
  # are averaged with the days_at_address weights, as the package does.
  measured_row <- !is.na(conc$pws_nitrate_mgL_N)
  cc <- as.vector(tapply(measured_row, b_row, all))   # every address measured
  delivery_row <- address == n_addr[b_row]
  lambda <- list()
  for (sdl in c(1.0, 0.3)) {
    Pc_row <- combine_probabilities(P_row, conc$pws_nitrate_mgL_N,
                                    conc$pct_domestic_well, cutoffs, sdl)
    variants <- list(
      days = aggregate_by_id(Pc_row, ids_row, days_row),   # the package
      equal = aggregate_by_id(Pc_row, ids_row),   # constant pop_well_col
      delivery = Pc_row[delivery_row, , drop = FALSE]   # moves ignored
    )
    tag <- paste0("sdlog", sdl)
    lam <- function(P, keep) {
      attenuation_lambda(P[keep, , drop = FALSE], cat_true[keep], labels)
    }
    everyone <- rep(TRUE, n)
    lambda[[paste0("all_", tag)]] <- lam(variants$days, everyone)
    lambda[[paste0("cc_", tag)]] <- lam(variants$days, cc)
    lambda[[paste0("all_delivery_", tag)]] <- lam(variants$delivery, everyone)
    lambda[[paste0("movers_", tag)]] <- lam(variants$days, mover)
    lambda[[paste0("movers_equal_", tag)]] <- lam(variants$equal, mover)
    lambda[[paste0("movers_delivery_", tag)]] <- lam(variants$delivery,
                                                     mover)
  }
  lambda <- do.call(rbind, lambda)

  # --- Implied population effects (large n, fixed-effects oracle) -----------
  population <- NULL
  if (population_n_units > 0) {
    pop_knobs <- utils::modifyList(knobs, list(
      n_units = population_n_units, seed = seed + 1, out_dir = NULL,
      population_n_units = 0, verbose = FALSE
    ))
    population <- nitrate_population_effects(
      do.call(generate_nitrate, pop_knobs), labels
    )
  }
  truth_effects <- nitrate_truth_effects(
    effect_bwt, or_late, or_early, population, lambda, labels
  )

  # --- Calibration report -----------------------------------------------------
  calibration <- nitrate_calibration(
    prob, conc, health, truth, truth_rows, meas, pct_u, lat, cat_true, cc,
    labels
  )
  elapsed <- proc.time()[["elapsed"]] - t0
  if (verbose) {
    calibration_report(calibration, title = sprintf(
      paste("Simulated nitrate birth cohort: %d births (%d address rows)",
            "in %d units (seed %s)"),
      n, nrow(prob), U, format(seed)
    ))
    cat("\nAttenuation factor lambda (5-10 / 10+), combined probabilities as",
        "geoExposeR forms them:\n")
    print(round(lambda, 3))
    if (!is.null(population)) {
      cat(sprintf("\nImplied population effects from %d simulated",
                  population$n), "births (fixed-effects oracle):\n")
      print(truth_effects[, c("outcome", "y_level", "term", "scale",
                              "generating_effect", "population_oracle")],
            row.names = FALSE)
    }
    cat(sprintf("\nGenerated in %.1f s.\n", elapsed))
  }

  sizes <- NULL
  if (!is.null(out_dir)) {
    sizes <- write_sim_files(list(
      "nitrate_model_prob.csv" = prob,
      "nitrate_measured_conc.csv" = conc,
      "nitrate_health.txt" = health,
      "nitrate_truth.csv" = truth,
      "nitrate_truth_rows.csv" = truth_rows,
      "nitrate_truth_effects.csv" = truth_effects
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
    truth_rows = truth_rows, truth_effects = truth_effects,
    calibration = do.call(rbind, calibration), lambda = lambda,
    sizes = sizes, elapsed = elapsed
  ))
}

#' Covariate and outcome constants (see README.md for their sources).
#' The intercepts were tuned on about 500,000 simulated births to the
#' singleton early and late preterm shares of NVSR 73(2) Table B and to the
#' Medicaid share; the other values are labelled in README.md.
nitrate_birth_defaults <- function() {
  list(
    # Covariates
    mage_mean = 29.5, mage_sd = 5.8,
    race_black = 0.08, race_hispanic = 0.35, race_other = 0.10,
    educ_mage = 0.08, educ_ag = -0.5, educ_cuts = c(-1.48, -0.50, 0.28),
    parity_shares = c(0.385, 0.318, 0.297),
    smoke_share = 0.037,
    medicaid_intercept = -0.32, medicaid_ag = 0.6, medicaid_educ = -0.8,
    medicaid_mage = -0.04,
    bmi_logmean = 3.2712, bmi_logsd = 0.235,
    female_share = 0.488,
    # Gestational-age category (log odds vs term)
    late_intercept = -2.87, early_intercept = -4.22,
    late_smoke = 0.35, early_smoke = 0.5,
    late_medicaid = 0.2, early_medicaid = 0.3,
    late_mage = 0.02, early_mage = 0.03,
    late_black = 0.35, early_black = 0.75,
    late_ag = 0.15, early_ag = 0.2,
    ga_unit_sd = 0.25,
    # Birth weight (g)
    bwt_intercept = 3460, bwt_late = 700, bwt_early = 1700,
    bwt_smoke = -180, bwt_bmi = 9, bwt_female = -110, bwt_parous = 60,
    bwt_medicaid = -40, bwt_black = -150, bwt_ag = -50,
    bwt_unit_sd = 60, bwt_resid_sd = 450, bwt_min = 400,
    # Covariate missingness (logit; MAR on maternal age)
    educ_miss_intercept = stats::qlogis(0.02), educ_miss_mage = -0.06,
    bmi_miss_intercept = stats::qlogis(0.04), bmi_miss_mage = -0.04
  )
}

#' Implied population effects: one fixed-effects fit per outcome on a large
#' simulated sample, with the TRUE category and the adjustment sets the
#' example script uses (full set for BWT, reduced set for preterm and
#' ga_category, whose odds ratios depend on the adjustment set).
nitrate_population_effects <- function(d, labels) {
  h <- d$health
  tr <- d$truth
  h$cat <- factor(tr$cat_true, levels = labels)
  h$bmi_true <- tr$bmi_true
  h$educ_true <- tr$educ_true
  full <- paste("cat + mage + as.factor(race) + as.factor(educ_true) +",
                "as.factor(parity) + smoke + medicaid + bmi_true +",
                "infant_female + ag_high")
  small <- "cat + mage + smoke + medicaid + ag_high"
  terms <- paste0("cat", labels[-1])
  lin <- function(rhs) {
    stats::coef(stats::lm(stats::as.formula(paste("BWT ~", rhs)), h))[terms]
  }
  logit <- stats::coef(stats::glm(
    stats::as.formula(paste("preterm ~", small)), stats::binomial(), h
  ))[terms]
  h$ga_category <- factor(h$ga_category)
  mn <- stats::coef(nnet::multinom(
    stats::as.formula(paste("ga_category ~", small)), h, trace = FALSE,
    maxit = 500
  ))[, terms]
  list(
    n = nrow(h),
    bwt = lin(full),
    bwt_direct = lin(paste(full, "+ ga_category")),
    preterm = logit,
    ga_category = mn
  )
}

#' The truth-effects table written to nitrate_truth_effects.csv
nitrate_truth_effects <- function(effect_bwt, or_late, or_early, population,
                                  lambda, labels) {
  terms <- labels[-1]
  pop <- function(x) if (is.null(population)) rep(NA_real_, 2) else unname(x)
  rows <- list(
    data.frame(outcome = "BWT_direct", y_level = NA, term = terms,
               scale = "grams", generating_effect = effect_bwt,
               population_oracle = pop(population$bwt_direct),
               note = paste("direct effect (adjusted for ga_category);",
                            "not an analysis in the example")),
    data.frame(outcome = "BWT", y_level = NA, term = terms, scale = "grams",
               generating_effect = effect_bwt,
               population_oracle = pop(population$bwt),
               note = paste("generating effect is the direct effect; the",
                            "total effect adds earlier delivery")),
    data.frame(outcome = "preterm", y_level = NA, term = terms,
               scale = "log odds ratio", generating_effect = NA_real_,
               population_oracle = pop(population$preterm),
               note = "derived: ga_category is not 0_term")
  )
  levs <- c("1_late_preterm", "2_early_preterm")
  gen <- list(log(or_late), log(or_early))
  for (i in seq_along(levs)) {
    rows[[length(rows) + 1]] <- data.frame(
      outcome = "ga_category", y_level = levs[i], term = terms,
      scale = "log odds ratio vs 0_term", generating_effect = gen[[i]],
      population_oracle = if (is.null(population)) {
        rep(NA_real_, 2)
      } else {
        unname(population$ga_category[levs[i], ])
      },
      note = paste("generating effect is conditional on the unit random",
                   "effect and covariates")
    )
  }
  out <- do.call(rbind, rows)
  out$generating_effect <- round(out$generating_effect, 3)
  out$population_oracle <- round(out$population_oracle, 3)
  for (nm in c("cc_sdlog1", "cc_sdlog0.3", "all_sdlog1", "all_sdlog0.3")) {
    col <- paste0("lambda_", sub("0.3", "03", nm, fixed = TRUE))
    out[[col]] <- round(unname(lambda[nm, out$term]), 3)
  }
  out <- out[, c(setdiff(names(out), "note"), "note")]
  rownames(out) <- NULL
  out
}

#' Calibration rows: realized value, target and source label
nitrate_calibration <- function(prob, conc, health, truth, truth_rows, meas,
                                pct_u, lat, cat_true, cc, labels) {
  cs <- summarize_clusters(health$unit_id)
  dom <- lat$source == 1L
  measured_row <- !is.na(conc$pws_nitrate_mgL_N)
  mv <- truth$mover == 1L
  first_days <- prob$days_at_address[truth_rows$address == 1L &
                                       duplicated(prob$participant_id,
                                                  fromLast = TRUE)]
  meas_u <- meas$value
  public_measured <- !dom & measured_row & conc$pws_nitrate_mgL_N > 0
  implied_sdlog <- stats::sd(log(lat$conc[public_measured]) -
                               log(conc$pws_nitrate_mgL_N[public_measured] +
                                     0.1))
  r2 <- stats::cor(lat$model_mean[dom], log(lat$conc[dom]))^2
  share <- function(x, levels) {
    as.numeric(prop.table(table(factor(x, levels))))
  }
  list(
    calib("births / units", c(nrow(health), cs[["units"]]), "",
          "[design: scaled to keep the files near 1 MB]", 0),
    calib("units with 1 birth (share)", cs[["singleton_share"]],
          "about 0.17", "[design: 1 + NegBin(mean - 1, size 1.2)]"),
    calib("cluster size median / max", c(cs[["median"]], cs[["max"]]),
          "3-4 / about 30-35", "[design]", 0),
    calib("mothers who moved during pregnancy (share)", mean(mv), 0.15,
          paste("[calibrated range: 9-32% move during pregnancy (Bell and",
                "Belanger 2012); 15% by design]")),
    calib("movers: days at the first address, min / median / max",
          c(min(first_days), stats::median(first_days), max(first_days)),
          "uniform 40-240 of 280",
          "[design: moves mostly in the second trimester (Bell and Belanger)]",
          0),
    calib("address rows / births", c(nrow(prob), nrow(health)), "", "", 0),
    calib("pct_domestic_well, mean over address rows (%)",
          mean(conc$pct_domestic_well), "about 11",
          paste("[design: a measured-dominant setting; about 13% of the US",
                "population is self-supplied (Dieter et al. 2018)]"), 1),
    calib("units at 0% / 100% domestic (share)",
          c(mean(pct_u == 0), mean(pct_u == 100)), "about 0.39 / 0.02",
          "[design: 25% set to 0 plus Beta draws that round to 0]"),
    calib("address rows on a domestic well (share)", mean(dom), "about 0.11",
          "[design: the latent source, Bernoulli(share)]"),
    calib("domestic wells >= 10 mg/L (share of domestic rows)",
          mean(lat$conc[dom] >= 10), "",
          paste("[design: an agricultural region; nitrate, arsenic and three",
                "other contaminants each exceeded benchmarks in about 5-7%",
                "of US domestic wells (DeSimone 2009)]")),
    calib("model R2 for log domestic-well nitrate", r2, "",
          paste("[design; for context, the USGS 1-km model's hold-out R2",
                "is 0.49 (Ransom et al. 2022)]"), 2),
    calib("measured systems averaging >= 5 / >= 10 mg/L (share)",
          c(mean(meas_u >= 5), mean(meas_u >= 10)), "about 0.15 / 0.04",
          paste("[design: an agricultural region; nationally 1,647 of",
                "39,466 systems (4.2%) averaged >= 5 mg/L in 2010-2014",
                "(Schaider et al. 2019)]")),
    calib("measured value missing (address rows / births with a gap)",
          c(mean(!measured_row), mean(!cc)), "about 0.09",
          "[design: logit -3.0 + 3 share; always missing at 100%]"),
    calib("measured value exactly 0 (of measured rows)",
          mean(conc$pws_nitrate_mgL_N[measured_row] == 0), "about 0.02",
          paste("[calibrated reporting limit: quarterly samples below",
                "0.4 mg/L as N recorded as 0 (California DLR, State Water",
                "Board GAMA fact sheet); share by design: nitrate is usually",
                "detected]")),
    calib("quarterly samples below 0.4 mg/L (share)", mean(meas$nondetect),
          "", "[design: follows from the public-supply spread]"),
    calib("implied measured-data sdlog (public users)", implied_sdlog,
          "about 0.3", "[design: compare default_sdlog = 1.0]", 2),
    calib("true TWA category <5 / 5-10 / 10+ (births)",
          share(cat_true, labels), "",
          "[design: follows from the two source distributions and moves]"),
    calib("true category, domestic-well rows <5 / 5-10 / 10+",
          share(categorize(lat$conc[dom], c(5, 10), labels), labels), "",
          "[design]"),
    calib("maternal age mean / SD (years)",
          c(mean(health$mage), stats::sd(health$mage)), "29.5 / 5.8",
          paste("[design: mean age at first birth was 27.4 in 2022 (NVSR",
                "73(2)); all births are older on average]"), 1),
    calib("race White / Black / Hispanic / Other (share)",
          share(health$race, c("White", "Black", "Hispanic", "Other")),
          c(0.47, 0.08, 0.35, 0.10),
          "[design: an agricultural region with a large Hispanic population]",
          2),
    calib("educ 1 / 2 / 3 / 4 (share)", share(truth$educ_true, 1:4),
          "about 0.12 / 0.26 / 0.27 / 0.35", "[design]", 2),
    calib("parity 0 / 1 / 2+ (share)", share(health$parity, 0:2),
          c(0.385, 0.318, 0.297),
          "[calibrated: live-birth order 2022, NVSR 73(2) Table 3]"),
    calib("smoked during pregnancy (share)", mean(health$smoke), 0.037,
          "[calibrated: 3.7% in 2022, NVSR 73(2)]"),
    calib("Medicaid paid for the delivery (share)", mean(health$medicaid),
          0.413, "[calibrated: 41.3% in 2022, NVSR 73(2)]"),
    calib("prepregnancy BMI mean; obesity, BMI >= 30 (share)",
          c(mean(truth$bmi_true), mean(truth$bmi_true >= 30)),
          c(NA, 0.290),
          paste("[obesity calibrated: 29.0% in 2019, Driscoll and Gregory",
                "2020 (NCHS Data Brief 392); mean by design]")),
    calib("infant female (share)", mean(health$infant_female), 0.488,
          "[design: about 105 boys per 100 girls at birth]"),
    calib("missing educ / bmi / either",
          c(mean(is.na(health$educ)), mean(is.na(health$bmi)),
            mean(is.na(health$educ) | is.na(health$bmi))),
          "0.02 / 0.04 / 0.06", "[design: MAR on maternal age]"),
    calib("preterm, < 37 weeks (share)", mean(health$preterm), 0.0867,
          "[calibrated: singleton births 2022, NVSR 73(2) Table B]", 4),
    calib("early (< 34) / late (34-36 weeks) preterm (share)",
          c(mean(health$ga_category == "2_early_preterm"),
            mean(health$ga_category == "1_late_preterm")),
          c(0.0216, 0.0651),
          paste("[calibrated: singletons 2022, NVSR 73(2) Table B (late =",
                "8.67 - 2.16%)]"), 4),
    calib("birth weight mean / SD (g)",
          c(mean(health$BWT), stats::sd(health$BWT)), "about 3,300 / 550",
          "[design: roughly US singletons]", 0),
    calib("birth weight by gestation: term / late / early preterm (g)",
          as.numeric(tapply(health$BWT, health$ga_category, mean)),
          "about 3,380 / 2,670 / 1,650", "[design]", 0),
    calib("low birth weight, < 2,500 g (share)", mean(health$BWT < 2500),
          0.0701, "[calibrated: singleton births 2022, NVSR 73(2) Table B]",
          4)
  )
}

# Run as a script: write the files next to this generator.
if (sys.nframe() == 0L) {
  out_dir <- nitrate_script_dir()
  if (is.null(out_dir)) out_dir <- file.path("examples", "simulated",
                                             "nitrate_birth")
  generate_nitrate(out_dir = out_dir)
}
