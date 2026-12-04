# Tests for R/data-loading.R: loading the exposure and health files, aligning
# the two exposure files, and combining modeled and measured probabilities.

# Measured (public-supply) category probabilities for a raw concentration,
# as calculate_conc_lognormal_params() and convert_conc_to_multinomial()
# derive them with the default cutoffs (5, 10) and sdlog = 1.
measured_probs <- function(conc, cutoffs = c(5, 10), sdlog = 1) {
  p <- plnorm(cutoffs, meanlog = log(conc + 0.1), sdlog = sdlog)
  c(p[1], diff(p), 1 - p[length(p)])
}

# Write a probability and a concentration file and load them with
# load_and_process_exposure_data(), using the package's default column names.
load_exposure_files <- function(prob_df, conc_df, conc_raw_col = NULL) {
  temp_dir <- tempfile(pattern = "test_dl_exposure_")
  dir.create(temp_dir)
  on.exit(unlink(temp_dir, recursive = TRUE), add = TRUE)
  prob_file <- file.path(temp_dir, "prob.csv")
  conc_file <- file.path(temp_dir, "conc.csv")
  data.table::fwrite(prob_df, prob_file)
  data.table::fwrite(conc_df, conc_file)
  suppressMessages(geoExposeR:::load_and_process_exposure_data(
    model_prob_csv = prob_file,
    conc_data_csv = conc_file,
    prob_cols = c("prob_C1", "prob_C2", "prob_C3"),
    pop_well_col = "Wells_2010",
    conc_mean_col = "conc_meanlog",
    conc_sd_col = "conc_sdlog",
    conc_raw_col = conc_raw_col,
    default_sdlog = 1.0,
    pwell_col = "PWELL_private_pct",
    id_col = "GEOID10",
    conc_cutoffs = c(5, 10)
  ))
}

# ----------------------------------------------------------------------------
# validate_data_alignment()
# ----------------------------------------------------------------------------

test_that("validate_data_alignment reorders a data.table whose columns share its variable names", {
  # A data.table evaluates a call in `i` among its own columns, so a column
  # named 'conc_ids' or 'prob_ids' used to replace the local variable and
  # every reordered row became NA.
  prob_dt <- data.table::data.table(GEOID10 = c("A", "B", "C"))
  for (clash in c("conc_ids", "prob_ids", "row_index")) {
    conc_dt <- data.table::data.table(
      GEOID10 = c("C", "A", "B"),
      v = c(3, 1, 2)
    )
    data.table::set(conc_dt, j = clash, value = c("z", "x", "y"))
    result <- suppressMessages(
      geoExposeR:::validate_data_alignment(prob_dt, conc_dt, "GEOID10")
    )
    expect_equal(result$GEOID10, c("A", "B", "C"), info = clash)
    expect_equal(result$v, c(1, 2, 3), info = clash)
    expect_equal(result[[clash]], c("x", "y", "z"), info = clash)
  }
})

test_that("load_and_process_exposure_data weights reordered rows despite a 'conc_ids' column", {
  model <- rbind(c(0.2, 0.3, 0.5), c(0.6, 0.3, 0.1), c(0.1, 0.1, 0.8))
  prob_df <- data.frame(
    GEOID10 = c("00001", "00002", "00003"),
    prob_C1 = model[, 1], prob_C2 = model[, 2], prob_C3 = model[, 3],
    Wells_2010 = 100
  )
  # Concentration rows in another order, with a column that clashed
  conc_df <- data.frame(
    GEOID10 = c("00003", "00001", "00002"),
    raw_conc = c(12, 1, 7),
    PWELL_private_pct = c(10, 10, 10),
    conc_ids = c("c", "a", "b")
  )
  combined <- unname(
    load_exposure_files(prob_df, conc_df, "raw_conc")$rasterprob_combined
  )
  expect_equal(combined[1, ], 0.1 * model[1, ] + 0.9 * measured_probs(1))
  expect_equal(combined[2, ], 0.1 * model[2, ] + 0.9 * measured_probs(7))
  expect_equal(combined[3, ], 0.1 * model[3, ] + 0.9 * measured_probs(12))
})

test_that("validate_data_alignment names identifiers repeated a different number of times", {
  # Sorting cannot pair these rows, so the error must not suggest it.
  prob_df <- data.frame(GEOID10 = c("A", "A", "B"))
  conc_df <- data.frame(GEOID10 = c("A", "B", "B"))
  expect_error(
    geoExposeR:::validate_data_alignment(prob_df, conc_df, "GEOID10"),
    paste0(
      "repeat some 'GEOID10' values a different number of times.*",
      "A \\(2 vs 1\\), B \\(1 vs 2\\)"
    )
  )
  # Equal counts in another order still get the sorting advice.
  expect_error(
    geoExposeR:::validate_data_alignment(
      prob_df, data.frame(GEOID10 = c("B", "A", "A")), "GEOID10"
    ),
    "cannot be paired unambiguously. Sort both files"
  )
})

test_that("validate_data_alignment names the units whose row counts differ", {
  # Cell-level probabilities with one concentration row per unit, as
  # prepare_conc_data() writes it.
  prob_df <- data.frame(
    GEOID10 = c("06001", "06001", "06001", "06005", "06005")
  )
  conc_df <- data.frame(GEOID10 = c("06001", "06005"))
  expect_error(
    geoExposeR:::validate_data_alignment(prob_df, conc_df, "GEOID10"),
    paste0(
      "different numbers of rows \\(5 and 2\\).*",
      "06001 \\(3 vs 1\\), 06005 \\(2 vs 1\\).*",
      "concentration row repeated once per row"
    )
  )
})

test_that("validate_data_alignment says which units are missing from a file", {
  # Unmeasured units B and D left out of the concentration data, as raw
  # prepare_conc_data() output used to leave them: the advice is to add rows
  # with empty measurement columns, not to repeat rows per grid cell
  prob_df <- data.frame(GEOID10 = c("A", "B", "C", "D"))
  missing_conc <- tryCatch(
    geoExposeR:::validate_data_alignment(
      prob_df, data.frame(GEOID10 = c("A", "C")), "GEOID10"
    ),
    error = conditionMessage
  )
  expect_match(
    missing_conc,
    paste0(
      "different numbers of rows \\(4 and 2\\)\\. Missing from the ",
      "concentration data: B, D\\. Both files need the same units: give a ",
      "unit without a measurement a concentration row with empty ",
      "measurement columns"
    )
  )
  expect_no_match(missing_conc, "grid cell|Rows per")

  # A unit present only in the concentration data, with as many rows
  expect_error(
    geoExposeR:::validate_data_alignment(
      data.frame(GEOID10 = c("A", "B")), data.frame(GEOID10 = c("A", "Z")),
      "GEOID10"
    ),
    paste0(
      "cover different units of 'GEOID10'\\. Missing from the concentration ",
      "data: B\\..*Missing from the probability data: Z\\. Both files need ",
      "the same units: remove those concentration rows"
    )
  )

  # A missing unit next to a unit with too few rows: each gets its advice
  both <- tryCatch(
    geoExposeR:::validate_data_alignment(
      data.frame(GEOID10 = c("A", "A", "B")), data.frame(GEOID10 = "A"),
      "GEOID10"
    ),
    error = conditionMessage
  )
  expect_match(both, "Missing from the concentration data: B\\.")
  expect_match(
    both,
    "differ for: A \\(2 vs 1\\)\\. .*one per grid cell.*repeated once per row"
  )
  expect_no_match(both, "B \\(1 vs 0\\)")
})

test_that("describe_id_mismatch is empty when every identifier pairs up", {
  expect_identical(
    geoExposeR:::describe_id_mismatch(c("A", "B"), c("B", "A"), "GEOID10"),
    ""
  )
})

test_that("id_count_mismatch lists only identifiers with different row counts", {
  expect_identical(
    geoExposeR:::id_count_mismatch(c("A", "B"), c("B", "A")),
    character(0)
  )
  expect_identical(
    geoExposeR:::id_count_mismatch(character(0), character(0)),
    character(0)
  )
  expect_identical(
    geoExposeR:::id_count_mismatch(c("A", "A", NA, NA), c("A", NA, "C")),
    c("A (2 vs 1)", "NA (2 vs 1)", "C (0 vs 1)")
  )
})

# ----------------------------------------------------------------------------
# create_weighted_prob_matrix()
# ----------------------------------------------------------------------------

test_that("create_weighted_prob_matrix uses the measured probabilities when the modeled row is missing", {
  model <- rbind(
    c(NA, NA, NA),    # e.g. a unit outside the model's extent
    c(NA, 0.2, 0.7),  # partly missing: invalid as a whole
    c(0.1, 0.2, 0.7)
  )
  measured <- rbind(c(0.9, 0.1, 0), c(0.8, 0.15, 0.05), c(0.6, 0.3, 0.1))
  expect_no_warning(
    result <- geoExposeR:::create_weighted_prob_matrix(
      rasterprob_model = model,
      rasterprob_conc = measured,
      datmatx_conc = data.frame(PWELL_private_pct = c(0, 50, 50)),
      pwell_col = "PWELL_private_pct"
    )
  )
  expect_equal(result[1, ], measured[1, ])
  expect_equal(result[2, ], measured[2, ])
  expect_equal(result[3, ], 0.5 * model[3, ] + 0.5 * measured[3, ])
})

test_that("create_weighted_prob_matrix leaves a row NA when neither source is complete", {
  model <- rbind(c(NA, 0.2, 0.7), c(NA, NA, NA), c(0.1, 0.2, 0.7))
  measured <- matrix(NA_real_, nrow = 3, ncol = 3)
  result <- geoExposeR:::create_weighted_prob_matrix(
    rasterprob_model = model,
    rasterprob_conc = measured,
    datmatx_conc = data.frame(PWELL_private_pct = c(50, 50, 50)),
    pwell_col = "PWELL_private_pct"
  )
  # A partly missing modeled row is not passed on with its NA
  expect_true(all(is.na(result[1, ])))
  expect_true(all(is.na(result[2, ])))
  # A missing measurement still gives the modeled probabilities alone
  expect_equal(result[3, ], model[3, ])
})

test_that("create_weighted_prob_matrix warns when a complete row has no private-well percentage", {
  model <- rbind(
    c(0.1, 0.2, 0.7), c(0.1, 0.2, 0.7), c(NA, NA, NA), c(0.1, 0.2, 0.7)
  )
  measured <- rbind(
    c(0.9, 0.1, 0), c(NA, NA, NA), c(0.9, 0.1, 0), c(0.9, 0.1, 0)
  )
  expect_warning(
    result <- geoExposeR:::create_weighted_prob_matrix(
      rasterprob_model = model,
      rasterprob_conc = measured,
      datmatx_conc = data.frame(PWELL_private_pct = c(NA, NA, NA, 20)),
      pwell_col = "PWELL_private_pct"
    ),
    paste0(
      "pwell_col 'PWELL_private_pct' is missing for 1 row\\(s\\) that have ",
      "both modeled and measured probabilities"
    )
  )
  # Both sources complete, weight missing: the modeled probabilities alone
  expect_equal(result[1, ], model[1, ])
  # Only one source complete: the weight does not matter, and no warning
  expect_equal(result[2, ], model[2, ])
  expect_equal(result[3, ], measured[3, ])
  expect_equal(result[4, ], 0.2 * model[4, ] + 0.8 * measured[4, ])
})

test_that("a partly missing modeled row no longer stops impute_exposure", {
  # The unit has a partly missing modeled row and no measurement. It used to
  # stop the whole run with 'NA in probability vector'; it is now a unit
  # without a valid probability vector, reported and dropped.
  combined <- geoExposeR:::create_weighted_prob_matrix(
    rasterprob_model = rbind(c(NA, 0.2, 0.7), c(0.1, 0.2, 0.7)),
    rasterprob_conc = matrix(NA_real_, nrow = 2, ncol = 3),
    datmatx_conc = data.frame(PWELL_private_pct = c(50, 50)),
    pwell_col = "PWELL_private_pct"
  )
  set.seed(12345)
  expect_warning(
    imputed <- geoExposeR:::impute_exposure(
      datmatx_prob = data.frame(GEOID10 = c("00001", "00002")),
      rasterprob_combined = combined,
      cellpop = c(1, 1),
      births = data.frame(FIPS = c("00001", "00002"), BWT = c(3000, 3100)),
      ndraws = 2,
      cat_label = c("<5", "5-10", "10+"),
      id_col = "GEOID10",
      record_id_col = "FIPS",
      exposure_level_col = "ExposureLevel",
      apply_imputation_fallback = FALSE
    ),
    "without a valid probability vector"
  )
  for (imputed_data in imputed) {
    expect_equal(imputed_data$FIPS, "00002")
  }
})

test_that("load_and_process_exposure_data gives units without modeled probabilities their measured ones", {
  # Blank fields in the probability file are read as NA
  model <- rbind(
    c(0.2, 0.3, 0.5), c(NA, 0.3, 0.5), c(NA, NA, NA), c(0.6, 0.3, 0.1)
  )
  prob_df <- data.frame(
    GEOID10 = c("00001", "00002", "00003", "00004"),
    prob_C1 = model[, 1], prob_C2 = model[, 2], prob_C3 = model[, 3],
    Wells_2010 = 100
  )
  conc_df <- data.frame(
    GEOID10 = c("00001", "00002", "00003", "00004"),
    raw_conc = c(1, 7, 12, NA),
    PWELL_private_pct = 40
  )
  combined <- unname(
    load_exposure_files(prob_df, conc_df, "raw_conc")$rasterprob_combined
  )
  expect_equal(combined[1, ], 0.4 * model[1, ] + 0.6 * measured_probs(1))
  expect_equal(combined[2, ], measured_probs(7))
  expect_equal(combined[3, ], measured_probs(12))
  expect_equal(combined[4, ], model[4, ])
})

test_that("load_and_process_exposure_data leaves a NoData cell out of a unit with modeled cells", {
  # Unit 00001: a modeled cell and a populated NoData cell, with the unit's
  # measured row repeated for both, as the concentration file must be. The
  # NoData cell used to get the measured probabilities alone, which then
  # entered the unit's population-weighted mean. Unit 00002 has NoData cells
  # only, so it keeps the measured probabilities. Unit 00003 has a partly
  # missing row next to a modeled one.
  model <- rbind(
    c(0.2, 0.3, 0.5), c(NA, NA, NA),
    c(NA, NA, NA), c(NA, NA, NA),
    c(0.6, 0.3, 0.1), c(NA, 0.3, 0.5)
  )
  prob_df <- data.frame(
    GEOID10 = c("00001", "00001", "00002", "00002", "00003", "00003"),
    prob_C1 = model[, 1], prob_C2 = model[, 2], prob_C3 = model[, 3],
    Wells_2010 = 100
  )
  conc_df <- data.frame(
    GEOID10 = prob_df$GEOID10,
    raw_conc = c(1, 1, 7, 7, 12, 12),
    PWELL_private_pct = 80
  )
  # impute_exposure() leaves the NA rows out, so unit 00001 gets its modeled
  # cell's probabilities whatever the NoData cell's population
  combined <- unname(
    load_exposure_files(prob_df, conc_df, "raw_conc")$rasterprob_combined
  )
  expect_equal(combined[1, ], 0.8 * model[1, ] + 0.2 * measured_probs(1))
  expect_true(all(is.na(combined[2, ])))
  expect_equal(combined[3, ], measured_probs(7))
  expect_equal(combined[4, ], measured_probs(7))
  expect_equal(combined[5, ], 0.8 * model[5, ] + 0.2 * measured_probs(12))
  expect_true(all(is.na(combined[6, ])))
})

# ----------------------------------------------------------------------------
# load_and_process_birth_data()
# ----------------------------------------------------------------------------

test_that("load_and_process_birth_data reads empty fields as missing values", {
  temp_dir <- tempfile(pattern = "test_dl_blank_")
  dir.create(temp_dir)
  on.exit(unlink(temp_dir, recursive = TRUE), add = TRUE)
  births_file <- file.path(temp_dir, "births.txt")
  # fwrite() writes NA as an empty field, as format_health_data() does
  data.table::fwrite(
    data.frame(
      FIPS = c(6001, 6003, 6005),
      smoke = c("Y", NA, "N"),
      MAGE_R = c(25, NA, 30)
    ),
    births_file,
    sep = "\t"
  )

  result <- geoExposeR:::load_and_process_birth_data(
    birth_data_txt = births_file,
    columns_to_select = NULL,
    rucc_col = NULL,
    record_id_col = "FIPS"
  )
  # A blank text value is missing, not a category named ""
  expect_equal(result$smoke, c("Y", NA, "N"))
  expect_equal(result$MAGE_R, c(25L, NA, 30L))
  expect_equal(result$FIPS, c("06001", "06003", "06005"))
})

test_that("load_and_process_birth_data keeps record_id_col outside columns_to_select", {
  temp_dir <- tempfile(pattern = "test_dl_select_id_")
  dir.create(temp_dir)
  on.exit(unlink(temp_dir, recursive = TRUE), add = TRUE)
  births_file <- file.path(temp_dir, "births.txt")
  data.table::fwrite(
    data.frame(FIPS = c(6001, 6003), BWT = c(3200, 3100), EXTRA = 1:2),
    births_file,
    sep = "\t"
  )

  result <- geoExposeR:::load_and_process_birth_data(
    birth_data_txt = births_file,
    columns_to_select = "BWT",
    rucc_col = NULL,
    record_id_col = "FIPS"
  )
  expect_equal(names(result), c("BWT", "FIPS"))
  expect_equal(result$FIPS, c("06001", "06003"))
})

test_that("load_and_process_birth_data creates rural when columns_to_select omits rucc_col", {
  temp_dir <- tempfile(pattern = "test_dl_select_rucc_")
  dir.create(temp_dir)
  on.exit(unlink(temp_dir, recursive = TRUE), add = TRUE)
  births_file <- file.path(temp_dir, "births.txt")
  data.table::fwrite(
    data.frame(FIPS = c(6001, 6003, 6005), BWT = 1:3, RUCC = c(2, 6, NA)),
    births_file,
    sep = "\t"
  )

  result <- geoExposeR:::load_and_process_birth_data(
    birth_data_txt = births_file,
    columns_to_select = c("FIPS", "BWT"),
    rucc_col = "RUCC",
    record_id_col = "FIPS"
  )
  # rural is RUCC > 3 (nonmetro codes 4-9)
  expect_equal(result$rural, c(FALSE, TRUE, NA))
  expect_equal(names(result), c("FIPS", "BWT", "RUCC", "rural"))

  # A selection that already names both columns keeps its order
  result <- geoExposeR:::load_and_process_birth_data(
    birth_data_txt = births_file,
    columns_to_select = c("RUCC", "BWT", "FIPS"),
    rucc_col = "RUCC",
    record_id_col = "FIPS"
  )
  expect_equal(names(result), c("RUCC", "BWT", "FIPS", "rural"))
})

test_that("the loaders do not depend on parallel::detectCores()", {
  # detectCores() can return NA where the core count cannot be determined,
  # and fread() rejects nThread = NA.
  skip_if_not_installed("testthat", minimum_version = "3.1.7")
  local_mocked_bindings(
    detectCores = function(...) NA_integer_,
    .package = "parallel"
  )
  temp_dir <- tempfile(pattern = "test_dl_threads_")
  dir.create(temp_dir)
  on.exit(unlink(temp_dir, recursive = TRUE), add = TRUE)
  births_file <- file.path(temp_dir, "births.txt")
  data.table::fwrite(
    data.frame(FIPS = c(6001, 6003), BWT = c(3200, 3100)),
    births_file,
    sep = "\t"
  )

  births <- geoExposeR:::load_and_process_birth_data(
    birth_data_txt = births_file,
    columns_to_select = NULL,
    rucc_col = NULL,
    record_id_col = "FIPS"
  )
  expect_equal(births$FIPS, c("06001", "06003"))

  exposure <- load_exposure_files(
    prob_df = data.frame(
      GEOID10 = c("00001", "00002"), prob_C1 = 0.2, prob_C2 = 0.3,
      prob_C3 = 0.5, Wells_2010 = 100
    ),
    conc_df = data.frame(
      GEOID10 = c("00001", "00002"), conc_meanlog = 1, conc_sdlog = 1,
      PWELL_private_pct = 100
    )
  )
  expect_equal(
    unname(exposure$rasterprob_combined),
    rbind(c(0.2, 0.3, 0.5), c(0.2, 0.3, 0.5))
  )
})

# ----------------------------------------------------------------------------
# calculate_conc_lognormal_params()
# ----------------------------------------------------------------------------

test_that("calculate_conc_lognormal_params says when conc_raw_col is not used", {
  conc <- data.table::data.table(
    GEOID10 = c("06001", "06003"),
    conc_meanlog = c(0.5, 1.2),
    conc_sdlog = c(0.8, 0.9),
    arsenic = c(2, 14)
  )
  expect_message(
    result <- geoExposeR:::calculate_conc_lognormal_params(
      datmatx_conc = conc,
      conc_mean_col = "conc_meanlog",
      conc_sd_col = "conc_sdlog",
      conc_raw_col = "arsenic"
    ),
    paste0(
      "existing lognormal meanlog column 'conc_meanlog'; ",
      "conc_raw_col 'arsenic' is not used"
    )
  )
  expect_equal(result$conc_meanlog, c(0.5, 1.2))

  # An empty meanlog column (e.g. from a template) leaves no measurement
  empty <- data.table::data.table(
    GEOID10 = c("06001", "06003"),
    conc_meanlog = c(NA, NA),
    arsenic = c(2, 14)
  )
  expect_warning(
    result <- suppressMessages(geoExposeR:::calculate_conc_lognormal_params(
      datmatx_conc = empty,
      conc_mean_col = "conc_meanlog",
      conc_sd_col = "conc_sdlog",
      conc_raw_col = "arsenic",
      default_sdlog = 1.0
    )),
    "'conc_meanlog' is present but entirely missing"
  )
  expect_true(all(is.na(result$conc_meanlog)))
  expect_equal(result$conc_sdlog, c(1.0, 1.0))
})

test_that("calculate_conc_lognormal_params adds only sdlog when the meanlog column exists", {
  conc <- data.table::data.table(
    GEOID10 = c("06001", "06003"),
    conc_meanlog = c(0.5, 1.2),
    PWELL_private_pct = c(20, 35)
  )
  expect_message(
    result <- geoExposeR:::calculate_conc_lognormal_params(
      datmatx_conc = conc,
      conc_mean_col = "conc_meanlog",
      conc_sd_col = "conc_sdlog",
      conc_raw_col = NULL,
      default_sdlog = 0.7
    ),
    "Using default lognormal sdlog = 0.7"
  )
  expect_equal(result$conc_meanlog, c(0.5, 1.2))
  expect_equal(result$conc_sdlog, c(0.7, 0.7))
})

test_that("calculate_conc_lognormal_params keeps a supplied sdlog column", {
  conc <- data.table::data.table(
    GEOID10 = c("06001", "06003"),
    raw = c(0, 4),
    conc_sdlog = c(0.3, 0.6)
  )
  messages <- character(0)
  result <- withCallingHandlers(
    geoExposeR:::calculate_conc_lognormal_params(
      datmatx_conc = conc,
      conc_mean_col = "conc_meanlog",
      conc_sd_col = "conc_sdlog",
      conc_raw_col = "raw",
      default_sdlog = 1.0
    ),
    message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_equal(result$conc_meanlog, log(c(0, 4) + 0.1))
  expect_equal(result$conc_sdlog, c(0.3, 0.6))
  expect_false(any(grepl("default lognormal sdlog", messages)))
})

# ----------------------------------------------------------------------------
# generate_logarithmic_cutoffs()
# ----------------------------------------------------------------------------

test_that("generate_logarithmic_cutoffs keeps the cutoffs distinct for many categories", {
  # One decimal place merged neighbouring cutoffs from 37 categories on,
  # which gave zero-width categories.
  for (n in c(37, 50, 100)) {
    cutoffs <- geoExposeR:::generate_logarithmic_cutoffs(n)
    expect_length(cutoffs, n - 1)
    expect_false(
      is.unsorted(cutoffs, strictly = TRUE),
      info = paste(n, "categories")
    )
    expect_equal(range(cutoffs), c(0.5, 50), info = paste(n, "categories"))
  }
  # Fewer categories keep one decimal place, as before
  expect_equal(
    geoExposeR:::generate_logarithmic_cutoffs(8),
    c(0.5, 1.1, 2.3, 5, 10.8, 23.2, 50)
  )
  expect_equal(
    geoExposeR:::generate_logarithmic_cutoffs(36),
    round(exp(seq(log(0.5), log(50), length.out = 35)), 1)
  )
})

test_that("min_concentration floors the median of raw concentrations", {
  conc <- data.table::data.table(id = 1:4, x = c(0, 0.3, 4, NA))
  run <- function(...) {
    geoExposeR:::calculate_conc_lognormal_params(
      data.table::copy(conc), "conc_meanlog", "conc_sdlog", "x", 1, ...
    )
  }
  # The default floor changes no value
  expect_equal(suppressMessages(run())$conc_meanlog,
               c(log(0.1), log(0.4), log(4.1), NA))
  msgs <- character(0)
  withCallingHandlers(run(), message = function(m) {
    msgs <<- c(msgs, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  expect_true(any(grepl("using: log(concentration + 0.1)", msgs, fixed = TRUE)))
  expect_false(any(grepl("floored", msgs)))
  # A floor of 0.5 (half a reporting limit of 1) raises the zero and 0.3
  expect_message(
    floored <- run(min_concentration = 0.5),
    "median floored at min_concentration = 0.5 \\(2 value\\(s\\) raised"
  )
  expect_equal(floored$conc_meanlog, c(log(0.5), log(0.5), log(4.1), NA))
})

test_that("min_concentration must be a single positive number", {
  msg <- "min_concentration must be a single positive, finite number"
  for (bad in list(0, -1, NA_real_, Inf, c(0.1, 0.2), "0.5")) {
    expect_error(geoExposeR:::validate_min_concentration(bad), msg)
  }
  expect_null(geoExposeR:::validate_min_concentration(0.5))
})
