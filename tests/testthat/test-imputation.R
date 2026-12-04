# Tests for R/imputation.R: exposure imputation (impute_exposure()), covariate
# imputation with MICE (impute_additional_variables()) and the checks on the
# imputed datasets (validate_imputed_datasets()).

cats3 <- c("<5", "5-10", "10+")

# Run impute_exposure() on a small probability matrix. `ids` gives the unit of
# each probability row and `weights` its population weight.
run_impute_exposure <- function(ids, probs, weights, births, ndraws = 20,
                                cat_label = cats3, fallback = FALSE) {
  geoExposeR:::impute_exposure(
    datmatx_prob = data.frame(GEOID10 = ids, stringsAsFactors = FALSE),
    rasterprob_combined = probs,
    cellpop = weights,
    births = births,
    ndraws = ndraws,
    cat_label = cat_label,
    id_col = "GEOID10",
    record_id_col = "FIPS",
    exposure_level_col = "ExposureLevel",
    apply_imputation_fallback = fallback
  )
}

# Count, per category, the draws in which the first record of `unit` got that
# category
unit_draws <- function(datasets, unit, cat_label = cats3) {
  drawn <- vapply(datasets, function(d) {
    as.character(d$ExposureLevel[d$FIPS == unit][1])
  }, character(1))
  as.vector(table(factor(drawn, levels = cat_label)))
}

# Evaluate `expr`, muffling and collecting its warnings
collect_warnings <- function(expr) {
  messages <- character(0)
  value <- withCallingHandlers(expr, warning = function(w) {
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = messages)
}

# Write a small set of pipeline inputs: 10 counties, one probability row each
# unless `prob_df` is given, and a health file whose text column `smoke` and
# numeric column `MAGE_R` have missing values (written as "NA")
write_pipeline_inputs <- function(dir, prob_df = NULL, conc_df = NULL,
                                  n_births = 200) {
  set.seed(7)
  units <- sprintf("%05d", 1:10)
  if (is.null(prob_df)) {
    probs <- matrix(stats::runif(30), ncol = 3)
    probs <- probs / rowSums(probs)
    prob_df <- data.frame(
      GEOID10 = units, prob_C1 = probs[, 1], prob_C2 = probs[, 2],
      prob_C3 = probs[, 3], Wells_2010 = sample(50:500, 10)
    )
  }
  if (is.null(conc_df)) {
    conc_df <- data.frame(
      GEOID10 = prob_df$GEOID10,
      conc_meanlog = stats::runif(nrow(prob_df), 0.5, 2.5),
      conc_sdlog = stats::runif(nrow(prob_df), 0.2, 0.8),
      PWELL_private_pct = stats::runif(nrow(prob_df), 10, 90)
    )
  }
  smoke <- sample(c("Y", "N"), n_births, replace = TRUE)
  smoke[sample.int(n_births, 20)] <- NA
  mage <- sample(18:45, n_births, replace = TRUE)
  mage[sample.int(n_births, 20)] <- NA
  births <- data.frame(
    FIPS = sample(units, n_births, replace = TRUE),
    BWT = round(stats::rnorm(n_births, 3400, 450)),
    pm = stats::rnorm(n_births, 8, 2),
    smoke = smoke,
    MAGE_R = mage
  )
  files <- list(
    prob = file.path(dir, "prob.csv"),
    conc = file.path(dir, "conc.csv"),
    births = file.path(dir, "births.txt")
  )
  data.table::fwrite(prob_df, files$prob)
  data.table::fwrite(conc_df, files$conc)
  data.table::fwrite(births, files$births, sep = "\t", na = "NA")
  files
}

# Run perform_sensitivity_analysis() and return the imputed datasets it
# fitted, stacked with an `.id` column (fit_target_dataset() is wrapped to
# record each dataset). The records of a unit share its exposure, so the
# fixed-effects warning about it is muffled.
run_pipeline_to_regression <- function(files, output_dir, seed = 12345,
                                       ...) {
  captured <- list()
  fit_dataset <- geoExposeR:::fit_target_dataset
  testthat::local_mocked_bindings(
    fit_target_dataset = function(data, ...) {
      captured[[length(captured) + 1]] <<- as.data.frame(data)
      fit_dataset(data, ...)
    },
    .package = "geoExposeR"
  )
  withCallingHandlers(
    suppressMessages(perform_sensitivity_analysis(
      ndraws = 3,
      model_prob_csv = files$prob,
      conc_data_csv = files$conc,
      birth_data_txt = files$births,
      regression_formula = "~ as.factor(ExposureLevel) + smoke + MAGE_R",
      output_dir = output_dir,
      model_type = "fixed",
      targets = "BWT",
      seed = seed,
      ...
    )),
    warning = function(w) {
      if (grepl("^model_type = \"fixed\"", conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    }
  )
  data.table::rbindlist(captured, idcol = ".id")
}

# ===== impute_exposure(): probability vector of each unit =====

test_that("impute_exposure weights the rows of a unit by cellpop", {
  births <- data.frame(FIPS = "A", BWT = 1)
  probs <- rbind(c(1, 0, 0), c(0, 0, 1))
  set.seed(1)
  r <- run_impute_exposure(c("A", "A"), probs, c(1, 0), births)
  expect_equal(unit_draws(r, "A"), c(20, 0, 0))
  set.seed(1)
  r <- run_impute_exposure(c("A", "A"), probs, c(NA, 5), births)
  expect_equal(unit_draws(r, "A"), c(0, 0, 20))
  # Weights 100 and 300 give "<5" a probability of 0.25
  set.seed(1)
  r <- run_impute_exposure(c("A", "A"), probs, c(100, 300), births,
                           ndraws = 400)
  drawn <- unit_draws(r, "A")
  expect_equal(drawn[2], 0)
  expect_lt(abs(drawn[1] / 400 - 0.25), 0.06)
})

test_that("impute_exposure leaves a NoData row out of its unit", {
  # A row with every probability missing (a NoData cell) used to make its
  # whole unit invalid, whatever the row's weight
  births <- data.frame(FIPS = "A", BWT = 1)
  probs <- rbind(c(NA, NA, NA), c(1, 0, 0))
  for (weights in list(c(0, 100), c(NA, 100), c(50, 100))) {
    set.seed(1)
    expect_no_warning(
      r <- run_impute_exposure(c("A", "A"), probs, weights, births)
    )
    expect_equal(unit_draws(r, "A"), c(20, 0, 0))
  }
})

test_that("impute_exposure leaves negative weights out of the weighted mean", {
  births <- data.frame(FIPS = "A", BWT = 1)
  probs <- rbind(c(1, 0, 0), c(0, 0, 1))
  # Used to fall back to the unweighted mean
  set.seed(1)
  r <- run_impute_exposure(c("A", "A"), probs, c(100, -9999), births)
  expect_equal(unit_draws(r, "A"), c(20, 0, 0))
  # Used to fail with "negative probability"
  set.seed(1)
  r <- run_impute_exposure(c("A", "A"), probs, c(10000, -9999), births)
  expect_equal(unit_draws(r, "A"), c(20, 0, 0))
  set.seed(1)
  r <- run_impute_exposure(rep("A", 3), diag(3), c(100, 50, -10), births,
                           ndraws = 200)
  drawn <- unit_draws(r, "A")
  expect_equal(drawn[3], 0)
  expect_true(drawn[1] > 0 && drawn[2] > 0)
})

test_that("impute_exposure averages rows without weights if none is usable", {
  births <- data.frame(FIPS = "A", BWT = 1)
  # The only positive weight belongs to the NoData row
  set.seed(1)
  expect_no_warning(
    r <- run_impute_exposure(
      rep("A", 3), rbind(c(NA, NA, NA), c(1, 0, 0), c(0, 0, 1)),
      c(100, 0, NA), births, ndraws = 200
    )
  )
  drawn <- unit_draws(r, "A")
  expect_true(drawn[1] > 0 && drawn[3] > 0)
  expect_equal(drawn[2], 0)
  # Infinite weights are not usable either (their sum used to be NaN)
  set.seed(1)
  r <- run_impute_exposure(c("A", "A"), rbind(c(1, 0, 0), c(0, 0, 1)),
                           c(Inf, -Inf), births, ndraws = 200)
  drawn <- unit_draws(r, "A")
  expect_true(drawn[1] > 0 && drawn[3] > 0)
})

test_that("impute_exposure treats a row with a missing category as invalid", {
  births <- data.frame(FIPS = c("06001", "06003"), BWT = 1:2)
  # A single-row unit: used to stop the run with "NA in probability vector"
  set.seed(1)
  expect_warning(
    r <- run_impute_exposure(
      c("06001", "06003"), rbind(c(0.5, NA, 0.5), c(0.2, 0.3, 0.5)), c(1, 1),
      births, ndraws = 2
    ),
    "1 in units without a valid probability vector \\(06001\\)\\."
  )
  expect_equal(vapply(r, nrow, integer(1)), c(1L, 1L))
  expect_equal(vapply(r, function(d) d$FIPS, character(1)), c("06003", "06003"))
  # A unit with several rows uses its other rows
  set.seed(1)
  expect_no_warning(
    r <- run_impute_exposure(
      c("A", "A"), rbind(c(0.5, NA, 0.5), c(1, 0, 0)), c(100, 100),
      data.frame(FIPS = "A", BWT = 1)
    )
  )
  expect_equal(unit_draws(r, "A"), c(20, 0, 0))
})

test_that("impute_exposure rejects infinite or negative probabilities", {
  births <- data.frame(FIPS = c("A", "B", "C"), BWT = 1:3)
  probs <- rbind(c(Inf, 0, 0), c(-0.2, 0.6, 0.6), c(0.2, 0.3, 0.5))
  set.seed(1)
  expect_warning(
    r <- run_impute_exposure(c("A", "B", "C"), probs, c(1, 1, 1), births,
                             ndraws = 2),
    "2 in units without a valid probability vector \\(A, B\\)"
  )
  expect_equal(vapply(r, nrow, integer(1)), c(1L, 1L))
  # Inf and -Inf in one row (their sum is NaN)
  set.seed(1)
  expect_warning(
    r <- run_impute_exposure(
      c("A", "B"), rbind(c(Inf, -Inf, 0), c(1, 0, 0)), c(1, 1),
      data.frame(FIPS = c("A", "B"), BWT = 1:2), ndraws = 2
    ),
    "1 in units without a valid probability vector \\(A\\)"
  )
  expect_equal(vapply(r, nrow, integer(1)), c(1L, 1L))
})

# ===== impute_exposure(): health records without an exposure =====

test_that("impute_exposure names records without an exposure", {
  births <- data.frame(FIPS = c("A", "Z1", "Z2", "Z1", "B"), BWT = 1:5)
  probs <- rbind(c(0.2, 0.3, 0.5), c(NA, NA, NA))
  set.seed(1)
  expect_warning(
    r <- run_impute_exposure(c("A", "B"), probs, c(1, 1), births, ndraws = 2),
    paste0(
      "4 of 5 health records \\(80\\.0%\\) have no imputed exposure: 3 with ",
      "a 'FIPS' value absent from the exposure data \\(Z1, Z2\\) and 1 in ",
      "units without a valid probability vector \\(B\\)\\. They are dropped"
    )
  )
  expect_equal(vapply(r, nrow, integer(1)), c(1L, 1L))
})

test_that("impute_exposure stops when no record can receive an exposure", {
  births <- data.frame(FIPS = c("A", "B"), BWT = 1:2)
  for (fallback in c(TRUE, FALSE)) {
    # No usable identifier in the probability data: the fallback used to give
    # every record the first label, and FALSE used to return empty datasets
    expect_error(
      run_impute_exposure(c(NA, NA), rbind(c(1, 0, 0), c(0, 1, 0)), c(1, 1),
                          births, ndraws = 2, fallback = fallback),
      paste0(
        "None of the 2 health records can receive an imputed exposure: 2 ",
        "with a 'FIPS' value absent from the exposure data \\(A, B\\)"
      )
    )
    # No unit with a valid probability vector (a missing row and a zero row)
    expect_error(
      run_impute_exposure(c("A", "B"), rbind(rep(NA, 3), rep(0, 3)), c(1, 1),
                          births, ndraws = 2, fallback = fallback),
      paste0(
        "None of the 2 health records.*0 with a 'FIPS' value absent.*2 in ",
        "units without a valid probability vector \\(A, B\\)"
      )
    )
  }
})

test_that("the fallback uses each draw's most common category", {
  births <- data.frame(FIPS = c("A", "A", "A", "B", "Z", "Z"), BWT = 1:6)
  set.seed(1)
  r <- suppressMessages(suppressWarnings(
    run_impute_exposure(c("A", "B"), rbind(c(1, 0, 0), c(0, 1, 0)), c(1, 1),
                        births, ndraws = 3, fallback = TRUE)
  ))
  for (d in r) {
    expect_equal(as.character(d$ExposureLevel[d$FIPS == "Z"]), c("<5", "<5"))
  }
  # One record "10+", one "5-10": a tie goes to "5-10", the earlier label.
  # The health data are a data.table, as in the pipeline.
  births <- data.table::data.table(FIPS = c("A", "B", "Z"), BWT = 1:3)
  r <- suppressMessages(suppressWarnings(
    run_impute_exposure(c("A", "B"), rbind(c(0, 0, 1), c(0, 1, 0)), c(1, 1),
                        births, ndraws = 2, fallback = TRUE)
  ))
  for (d in r) {
    expect_equal(as.character(d$ExposureLevel[d$FIPS == "Z"]), "5-10")
    expect_equal(levels(d$ExposureLevel), cats3)
  }
})

test_that("dropping records ignores health columns named like variables", {
  probs <- rbind(c(0.5, 0.5, 0), c(0.2, 0.8, 0))
  for (col in c("j", "imputed_datasets", "exposure_level_col")) {
    births <- data.table::data.table(FIPS = c("A", "B", "Z"), BWT = 1:3)
    data.table::set(births, j = col, value = 1:3)
    set.seed(1)
    expect_warning(
      r <- run_impute_exposure(c("A", "B"), probs, c(1, 1), births,
                               ndraws = 2),
      "1 of 3 health records"
    )
    expect_equal(vapply(r, nrow, integer(1)), c(2L, 2L))
    for (d in r) {
      expect_setequal(d$FIPS, c("A", "B"))
    }
  }
})

test_that("a NoData cell keeps its unit's exposure in the pipeline", {
  temp_dir <- tempfile(pattern = "test_imputation_nodata_")
  dir.create(temp_dir)
  on.exit(unlink(temp_dir, recursive = TRUE), add = TRUE)
  # Three cells per county; the first cell of county 00001 is NoData (no
  # modeled probabilities, no wells) and its measured row is missing too
  units <- rep(sprintf("%05d", 1:10), each = 3)
  set.seed(11)
  probs <- matrix(stats::runif(90), ncol = 3)
  probs <- probs / rowSums(probs)
  probs[1, ] <- NA
  prob_df <- data.frame(
    GEOID10 = units, prob_C1 = probs[, 1], prob_C2 = probs[, 2],
    prob_C3 = probs[, 3], Wells_2010 = c(0, sample(50:500, 29))
  )
  conc_df <- data.frame(
    GEOID10 = units,
    conc_meanlog = c(NA, stats::runif(29, 0.5, 2.5)),
    conc_sdlog = 0.5,
    PWELL_private_pct = stats::runif(30, 10, 90)
  )
  files <- write_pipeline_inputs(temp_dir, prob_df = prob_df,
                                 conc_df = conc_df)
  out <- collect_warnings(
    run_pipeline_to_regression(files, file.path(temp_dir, "out"))
  )
  expect_false(any(grepl("no imputed exposure", out$warnings)))
  expect_equal(nrow(out$value), 3 * 200)
  expect_false(anyNA(out$value$ExposureLevel))
})

test_that("a populated NoData cell is left out of its measured unit in the pipeline", {
  temp_dir <- tempfile(pattern = "test_imputation_nodata_pop_")
  dir.create(temp_dir)
  on.exit(unlink(temp_dir, recursive = TRUE), add = TRUE)
  # Two populated cells per county, with the county's measured row repeated
  # for both, as the concentration file must be; every measurement is
  # certainly "10+". Counties 00001-00005 have a modeled cell that is
  # certainly "<5" (all private wells, so the measurement has no weight
  # there) and a NoData cell; counties 00006-00010 have NoData cells only.
  county <- rep(1:10, each = 2)
  modeled <- rep(c(TRUE, FALSE), 10) & county <= 5
  prob_df <- data.frame(
    GEOID10 = sprintf("%05d", county),
    prob_C1 = ifelse(modeled, 1, NA),
    prob_C2 = ifelse(modeled, 0, NA),
    prob_C3 = ifelse(modeled, 0, NA),
    Wells_2010 = 100
  )
  conc_df <- data.frame(
    GEOID10 = prob_df$GEOID10,
    conc_meanlog = log(1000),
    conc_sdlog = 0.1,
    PWELL_private_pct = 100
  )
  files <- write_pipeline_inputs(temp_dir, prob_df = prob_df,
                                 conc_df = conc_df)
  out <- collect_warnings(
    run_pipeline_to_regression(files, file.path(temp_dir, "out"))
  )
  expect_false(any(grepl("no imputed exposure", out$warnings)))
  exposure <- as.character(out$value$ExposureLevel)
  modeled_county <- out$value$FIPS %in% sprintf("%05d", 1:5)
  expect_true(any(modeled_county) && any(!modeled_county))
  # The NoData cell used to enter its county's mean with the measured
  # probabilities alone, so half of these draws were "10+"
  expect_true(all(exposure[modeled_county] == "<5"))
  # A county without a modeled cell keeps the measured probabilities
  expect_true(all(exposure[!modeled_county] == "10+"))
})

# ===== validate_imputed_datasets() =====

test_that("validate_imputed_datasets needs the exposure column", {
  expect_error(
    geoExposeR:::validate_imputed_datasets(
      list(data.frame(ExposureLevel.x = "a", ExposureLevel.y = "<5")),
      "ExposureLevel", cats3
    ),
    "Exposure level column 'ExposureLevel' not found in draw 1"
  )
  # This happens when the health data already have the exposure column:
  # merge() then splits it into .x and .y
  births <- data.frame(FIPS = c("A", "B"), BWT = 1:2, ExposureLevel = "x")
  set.seed(1)
  r <- run_impute_exposure(c("A", "B"), rbind(c(1, 0, 0), c(0, 1, 0)),
                           c(1, 1), births, ndraws = 2)
  expect_error(
    geoExposeR:::validate_imputed_datasets(r, "ExposureLevel", cats3),
    "rename it or choose another exposure_level_col"
  )
})

test_that("validate_imputed_datasets needs records", {
  expect_error(
    geoExposeR:::validate_imputed_datasets(
      list(
        data.frame(ExposureLevel = factor("<5", cats3)),
        data.frame(ExposureLevel = factor(character(0), cats3))
      ),
      "ExposureLevel", cats3
    ),
    "No health records with an imputed exposure in draw 2"
  )
})

# ===== impute_additional_variables() =====

test_that("impute_additional_variables imputes text variables as text", {
  set.seed(3)
  n <- 120
  smoke <- sample(c("Y", "N"), n, replace = TRUE)
  smoke[1:15] <- NA
  educ <- sample(c("HS", "College", "Graduate"), n, replace = TRUE)
  educ[16:30] <- NA
  d <- data.table::data.table(FIPS = "A", pm = stats::rnorm(n), smoke = smoke,
                              educ = educ)
  # The default mice_method ("pmm") handles the two- and three-level factors
  expect_no_warning(
    r <- geoExposeR:::impute_additional_variables(
      list(d), c("smoke", "educ"), d, "pm", 1, 3, "pmm", 1
    )
  )
  expect_false(anyNA(r[[1]]$smoke))
  expect_false(anyNA(r[[1]]$educ))
  expect_type(r[[1]]$smoke, "character")
  expect_type(r[[1]]$educ, "character")
  expect_true(all(r[[1]]$smoke %in% c("Y", "N")))
  expect_true(all(r[[1]]$educ %in% c("HS", "College", "Graduate")))
  # Observed values are kept
  expect_identical(r[[1]]$smoke[16:n], smoke[16:n])
  expect_identical(r[[1]]$educ[31:n], educ[31:n])
})

test_that("impute_additional_variables uses text covariates", {
  set.seed(5)
  n <- 200
  race <- sample(c("White", "Black"), n, replace = TRUE)
  mage <- ifelse(race == "White", 32, 22) + round(stats::rnorm(n))
  missing_rows <- 1:40
  mage[missing_rows] <- NA
  d <- data.table::data.table(FIPS = "A", race = race, pm = stats::rnorm(n),
                              MAGE_R = mage)
  r <- geoExposeR:::impute_additional_variables(
    list(d), "MAGE_R", d, c("race", "pm"), 1, 5, "pmm", 1
  )
  expect_false(anyNA(r[[1]]$MAGE_R))
  # With race as a predictor, every imputed age falls on its race's side of 27
  expect_equal(r[[1]]$MAGE_R[missing_rows] > 27,
               race[missing_rows] == "White")
  expect_type(r[[1]]$race, "character")
})

test_that("impute_additional_variables reports values MICE leaves", {
  set.seed(3)
  # A flag whose observed values are all the same is dropped by mice as
  # constant: its missing values used to stay missing without a warning
  d <- data.frame(FIPS = "A", pm = stats::rnorm(80), x = stats::rnorm(80),
                  flag = c(rep(NA, 30), rep(1, 50)))
  expect_warning(
    r <- geoExposeR:::impute_additional_variables(
      list(d), "flag", d, c("pm", "x"), 1, 3, "pmm", 1
    ),
    paste0("MICE left 30 missing value\\(s\\) in variable flag in draw 1 ",
           "\\(mice logged it as constant\\)")
  )
  expect_equal(sum(is.na(r[[1]]$flag)), 30)
  # A numeric method cannot impute a text variable; nothing is logged
  smoke <- sample(c("Y", "N"), 80, replace = TRUE)
  smoke[1:15] <- NA
  d <- data.frame(FIPS = "A", pm = stats::rnorm(80), smoke = smoke)
  expect_warning(
    r <- geoExposeR:::impute_additional_variables(
      list(d), "smoke", d, "pm", 1, 2, "norm", 1
    ),
    "^MICE left 15 missing value\\(s\\) in variable smoke in draw 1$"
  )
  expect_equal(sum(is.na(r[[1]]$smoke)), 15)
  expect_type(r[[1]]$smoke, "character")
})

test_that("impute_additional_variables skips complete variables", {
  # Used to warn that no MICE covariates were available, once per draw
  d <- data.frame(FIPS = "A", MAGE_R = 20:29)
  expect_no_warning(
    r <- geoExposeR:::impute_additional_variables(
      list(d, d), "MAGE_R", d, "pm", 1, 3, "pmm", 1
    )
  )
  expect_identical(r, list(d, d))
})

test_that("impute_additional_variables never uses a variable to predict itself", {
  set.seed(3)
  d <- data.frame(FIPS = "A",
                  MAGE_R = c(NA, NA, round(stats::rnorm(38, 28, 5))))
  # Used to fail inside mice with "No predictors were left"
  expect_warning(
    geoExposeR:::impute_additional_variables(
      list(d), "MAGE_R", d, "MAGE_R", 1, 3, "pmm", 1
    ),
    "No MICE covariates available for variable MAGE_R in draw 1"
  )
  # The other covariates are used, and absent names are ignored
  d$pm <- stats::rnorm(40)
  expect_no_warning(
    r <- geoExposeR:::impute_additional_variables(
      list(d), "MAGE_R", d, c("MAGE_R", "pm", "absent"), 1, 3, "pmm", 1
    )
  )
  expect_false(anyNA(r[[1]]$MAGE_R))
})

test_that("impute_additional_variables accepts seed = NULL", {
  set.seed(3)
  d <- data.frame(FIPS = "A", pm = stats::rnorm(60),
                  MAGE_R = c(rep(NA, 10), round(stats::rnorm(50, 28, 5))))
  # Used to warn "argument is of length zero" and leave every value missing
  expect_no_warning(
    r <- geoExposeR:::impute_additional_variables(
      list(d), "MAGE_R", d, "pm", 1, 3, "pmm", NULL
    )
  )
  expect_false(anyNA(r[[1]]$MAGE_R))
})

test_that("impute_additional_variables seeds each draw's mice call", {
  # Draw j is imputed with seed + j - 1, from the first of the mice_m
  # completed datasets, so identical draws get different covariates
  set.seed(3)
  n <- 100
  d <- data.frame(FIPS = "A", pm = stats::rnorm(n),
                  MAGE_R = c(rep(NA, 20), round(stats::rnorm(n - 20, 28, 5))))
  r <- geoExposeR:::impute_additional_variables(
    list(d, d), "MAGE_R", d, "pm", 3, 3, "pmm", 12345
  )
  first_completion <- function(seed) {
    mids <- suppressWarnings(mice::mice(
      d[c("MAGE_R", "pm")], m = 3, maxit = 3, method = "pmm", seed = seed,
      printFlag = FALSE
    ))
    mice::complete(mids, 1)$MAGE_R
  }
  expect_identical(r[[1]]$MAGE_R, first_completion(12345))
  expect_identical(r[[2]]$MAGE_R, first_completion(12346))
  expect_false(identical(r[[2]]$MAGE_R, r[[1]]$MAGE_R))
  # draw_ids sets the draw numbers, and so the seeds
  r5 <- geoExposeR:::impute_additional_variables(
    list(d), "MAGE_R", d, "pm", 3, 3, "pmm", 12345, draw_ids = 5
  )
  expect_identical(r5[[1]]$MAGE_R, first_completion(12349))
})

test_that("draw_seed gives each draw its own seed within the integer range", {
  expect_identical(geoExposeR:::draw_seed(12345, 1), 12345L)
  expect_identical(geoExposeR:::draw_seed(12345, 3), 12347L)
  expect_identical(geoExposeR:::draw_seed(-5, 2), -4L)
  expect_identical(geoExposeR:::draw_seed(.Machine$integer.max, 1),
                   .Machine$integer.max)
  expect_identical(geoExposeR:::draw_seed(.Machine$integer.max, 2), 1L)
  expect_identical(geoExposeR:::draw_seed(NULL, 4), NA)
})

test_that("impute_additional_variables returns an empty list unchanged", {
  expect_identical(
    geoExposeR:::impute_additional_variables(
      list(), "MAGE_R", data.frame(MAGE_R = 1), "pm", 1, 3, "pmm", 1
    ),
    list()
  )
})

test_that("the pipeline imputes text covariates from the health file", {
  temp_dir <- tempfile(pattern = "test_imputation_text_")
  dir.create(temp_dir)
  on.exit(unlink(temp_dir, recursive = TRUE), add = TRUE)
  files <- write_pipeline_inputs(temp_dir)
  out <- collect_warnings(run_pipeline_to_regression(
    files, file.path(temp_dir, "out"),
    impute_vars = c("smoke", "MAGE_R"), mice_covs = c("pm", "smoke", "MAGE_R")
  ))
  expect_false(any(grepl("MICE", out$warnings)))
  imputed <- out$value
  expect_equal(nrow(imputed), 3 * 200)
  expect_type(imputed$smoke, "character")
  expect_false(anyNA(imputed$smoke))
  expect_false(anyNA(imputed$MAGE_R))
})

test_that("the seed argument, not the caller's RNG state, fixes imputations", {
  temp_dir <- tempfile(pattern = "test_imputation_seed_")
  dir.create(temp_dir)
  on.exit(unlink(temp_dir, recursive = TRUE), add = TRUE)
  files <- write_pipeline_inputs(temp_dir)
  run <- function(global_seed, seed) {
    set.seed(global_seed)
    run_pipeline_to_regression(
      files, file.path(temp_dir, "out"), seed = seed,
      impute_vars = c("smoke", "MAGE_R"), mice_covs = c("pm", "BWT")
    )
  }
  first <- run(1, 42)
  expect_identical(run(999, 42), first)
  expect_false(identical(run(1, 43), first))
})

test_that("draw_exposure_categories flags the records of every dataset", {
  births <- data.frame(FIPS = c("A", "B", "Z", "A"), y = 1:4)
  probs <- rbind(c(0.2, 0.3, 0.5), c(NA, NA, NA))
  run <- function(fallback) {
    suppressMessages(suppressWarnings(geoExposeR:::draw_exposure_categories(
      datmatx_prob = data.frame(GEOID10 = c("A", "B")),
      rasterprob_combined = probs, cellpop = c(1, 1), births = births,
      ndraws = 4, cat_label = cats3, id_col = "GEOID10",
      record_id_col = "FIPS", apply_imputation_fallback = fallback
    )))
  }
  dropped <- run(FALSE)
  expect_identical(dropped$retained, c(TRUE, FALSE, FALSE, TRUE))
  expect_identical(dropped$valid_units, "A")
  expect_true(all(is.na(dropped$draws[2, ])))
  expect_identical(dim(dropped$draws), c(2L, 4L))
  expect_true(all(run(TRUE)$retained))
})

test_that("default_mice_covs uses the variables of the analysis model", {
  expect_identical(
    geoExposeR:::default_mice_covs(
      "~ as.factor(ExposureLevel) + MAGE_R + log(pm) + (1 | FIPS) + (age | st)",
      c("BWT", "OEGEST"), "FIPS"
    ),
    c("BWT", "OEGEST", "ExposureLevel", "MAGE_R", "pm")
  )
  # A formula object, and an identifier entered as a fixed effect
  expect_identical(
    geoExposeR:::default_mice_covs(
      BWT ~ as.factor(ExposureLevel) + FIPS, "BWT", "FIPS"
    ),
    c("BWT", "ExposureLevel")
  )
})

test_that("covariates are imputed from the analysis variables by default", {
  temp_dir <- tempfile(pattern = "test_imputation_default_covs_")
  dir.create(temp_dir)
  on.exit(unlink(temp_dir, recursive = TRUE), add = TRUE)
  files <- write_pipeline_inputs(temp_dir)
  imputed <- run_pipeline_to_regression(
    files, file.path(temp_dir, "out"), impute_vars = c("smoke", "MAGE_R")
  )
  expect_false(anyNA(imputed$smoke))
  expect_false(anyNA(imputed$MAGE_R))
  # The message names the predictors (suppressed in the helper above)
  msgs <- character(0)
  withCallingHandlers(
    suppressWarnings(perform_sensitivity_analysis(
      ndraws = 2, model_prob_csv = files$prob, conc_data_csv = files$conc,
      birth_data_txt = files$births,
      regression_formula = "~ as.factor(ExposureLevel) + smoke + MAGE_R",
      output_dir = file.path(temp_dir, "out2"), model_type = "fixed",
      targets = "BWT", impute_vars = c("smoke", "MAGE_R")
    )),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl(paste0(
    "Imputing smoke, MAGE_R with mice from the variables of the analysis ",
    "model: BWT, ExposureLevel, smoke, MAGE_R"
  ), msgs)))
  # Each draw has its own covariate imputation
  draws <- split(imputed$MAGE_R, imputed$.id)
  expect_false(identical(draws[[1]], draws[[2]]))
})

test_that("each exposure draw has its own covariate imputation in the pipeline", {
  temp_dir <- tempfile(pattern = "test_imputation_draw_seeds_")
  dir.create(temp_dir)
  on.exit(unlink(temp_dir, recursive = TRUE), add = TRUE)
  files <- write_pipeline_inputs(temp_dir)
  # Predictors without the exposure: the data given to mice are the same in
  # every draw, so only the per-draw seeds make the imputations differ
  imputed <- run_pipeline_to_regression(
    files, file.path(temp_dir, "out"), impute_vars = "MAGE_R",
    mice_covs = c("pm", "BWT")
  )
  births <- read.delim(files$births, colClasses = c(FIPS = "character"))
  missing <- is.na(births$MAGE_R)
  draws <- split(imputed, imputed$.id)
  expect_length(draws, 3)
  for (j in seq_along(draws)) {
    d <- draws[[j]]
    expect_false(anyNA(d$MAGE_R))
    # Draw j is the first completed dataset of a mice run seeded with
    # draw_seed(seed, j)
    direct <- mice::complete(mice::mice(
      births[c("MAGE_R", "pm", "BWT")], m = 1, maxit = 5,
      method = c(MAGE_R = "pmm", pm = "", BWT = ""),
      seed = geoExposeR:::draw_seed(12345, j), printFlag = FALSE
    ))$MAGE_R
    expect_equal(d$MAGE_R, direct)
  }
  expect_false(identical(draws[[1]]$MAGE_R[missing], draws[[2]]$MAGE_R[missing]))
})

test_that("mice_method applies only to the variable being imputed", {
  temp_dir <- tempfile(pattern = "test_imputation_method_")
  dir.create(temp_dir)
  on.exit(unlink(temp_dir, recursive = TRUE), add = TRUE)
  files <- write_pipeline_inputs(temp_dir)
  # An incomplete outcome among the default predictors: "logreg", meant for
  # the binary text covariate, must not be applied to it
  births <- read.delim(files$births, colClasses = c(FIPS = "character"))
  births$BWT[c(3, 50, 120)] <- NA
  data.table::fwrite(births, files$births, sep = "\t", na = "NA")
  out <- collect_warnings(run_pipeline_to_regression(
    files, file.path(temp_dir, "out"), impute_vars = "smoke",
    mice_method = "logreg"
  ))
  expect_false(any(grepl("MICE failed", out$warnings)))
  expect_false(anyNA(out$value$smoke))
  expect_setequal(unique(out$value$smoke), c("N", "Y"))
  # The outcome is imputed for mice only: the analysis keeps it missing
  expect_identical(sum(is.na(out$value$BWT)), 3L * 3L)
})

test_that("deterministic mice methods warn that they propagate no uncertainty", {
  temp_dir <- tempfile(pattern = "test_imputation_deterministic_")
  dir.create(temp_dir)
  on.exit(unlink(temp_dir, recursive = TRUE), add = TRUE)
  files <- write_pipeline_inputs(temp_dir)
  for (method in c("mean", "norm.predict")) {
    expect_warning(
      run_pipeline_to_regression(
        files, file.path(temp_dir, method), impute_vars = "MAGE_R",
        mice_method = method
      ),
      paste0("mice_method = \"", method, "\" is deterministic")
    )
  }
})

test_that("the pipeline stops on targets absent from the health data", {
  temp_dir <- tempfile(pattern = "test_imputation_targets_")
  dir.create(temp_dir)
  on.exit(unlink(temp_dir, recursive = TRUE), add = TRUE)
  files <- write_pipeline_inputs(temp_dir)
  for (family in list(NULL, "multinomial")) {
    expect_error(
      suppressMessages(perform_sensitivity_analysis(
        ndraws = 2, model_prob_csv = files$prob, conc_data_csv = files$conc,
        birth_data_txt = files$births,
        regression_formula = "~ as.factor(ExposureLevel) + pm",
        output_dir = file.path(temp_dir, "out"), model_type = "fixed",
        model_family = family, targets = c("BWT", "BWTX")
      )),
      "Target variables not found in data: BWTX"
    )
  }
})

test_that("the fixed-effects warning counts only records with an exposure unit", {
  temp_dir <- tempfile(pattern = "test_imputation_fixed_units_")
  dir.create(temp_dir)
  on.exit(unlink(temp_dir, recursive = TRUE), add = TRUE)
  files <- write_pipeline_inputs(temp_dir)
  # One record per exposure unit, plus three records of a unit that the
  # exposure files lack
  births <- read.delim(files$births, colClasses = c(FIPS = "character"))
  births <- births[!duplicated(births$FIPS), ]
  births <- rbind(births, births[rep(1, 3), ])
  births$FIPS[11:13] <- "99999"
  data.table::fwrite(births, files$births, sep = "\t", na = "NA")
  run <- function(fallback) {
    collect_warnings(suppressMessages(perform_sensitivity_analysis(
      ndraws = 2, model_prob_csv = files$prob, conc_data_csv = files$conc,
      birth_data_txt = files$births,
      regression_formula = "~ as.factor(ExposureLevel) + pm",
      output_dir = file.path(temp_dir, "out"), model_type = "fixed",
      targets = "BWT", apply_imputation_fallback = fallback
    )))$warnings
  }
  for (fallback in c(FALSE, TRUE)) {
    w <- run(fallback)
    expect_true(any(grepl("3 of 13 health records", w)))
    expect_false(any(grepl("^model_type = \"fixed\"", w)))
  }
})

test_that("the pipeline stops on impute_vars absent from the health data", {
  temp_dir <- tempfile(pattern = "test_imputation_absent_")
  dir.create(temp_dir)
  on.exit(unlink(temp_dir, recursive = TRUE), add = TRUE)
  files <- write_pipeline_inputs(temp_dir)
  expect_error(
    run_pipeline_to_regression(
      files, file.path(temp_dir, "out"), impute_vars = "not_there"
    ),
    "Variables not found in birth data: not_there"
  )
})
