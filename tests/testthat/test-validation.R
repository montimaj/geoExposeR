# Tests for the validation layer (R/utils.R) and perform_sensitivity_analysis()
# argument checks: identifier formatting, the regression formula, the exposure
# categories, required arguments, and the values of the numeric input columns.

# Helpers ----------------------------------------------------------------------

# Writes small, valid input files for perform_sensitivity_analysis(): six units
# with one row each, and n_births health records spread evenly over them.
# Two units are almost surely in each exposure category (the modeled and the
# measured probabilities agree), so every imputed dataset has all three
# categories. `prob`, `conc` and `births` replace or add columns (NULL
# removes a column).
write_inputs <- function(dir, prob = list(), conc = list(), births = list(),
                         n_births = 300, births_sep = "\t",
                         births_file = "births.txt") {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  ids <- sprintf("%05d", c(1001, 1003, 1005, 6001, 6003, 6005))
  prob_df <- data.frame(
    GEOID10 = ids,
    prob_C1 = c(1, 1, 0, 0, 0, 0),
    prob_C2 = c(0, 0, 1, 1, 0, 0),
    prob_C3 = c(0, 0, 0, 0, 1, 1),
    Wells_2010 = 100
  )
  conc_df <- data.frame(
    GEOID10 = ids,
    PWELL_private_pct = 40,
    conc_meanlog = log(c(1, 2, 7, 7.5, 20, 30)),
    conc_sdlog = 0.1
  )
  record <- seq_len(n_births)
  births_df <- data.frame(
    FIPS = rep_len(ids, n_births),
    BWT = 3000 + 10 * (record %% 37),
    MAGE_R = 18 + record %% 25
  )
  for (nm in names(prob)) prob_df[[nm]] <- prob[[nm]]
  for (nm in names(conc)) conc_df[[nm]] <- conc[[nm]]
  for (nm in names(births)) births_df[[nm]] <- births[[nm]]

  f <- list(
    dir = dir,
    prob = file.path(dir, "prob.csv"),
    conc = file.path(dir, "conc.csv"),
    births = file.path(dir, births_file)
  )
  data.table::fwrite(prob_df, f$prob)
  data.table::fwrite(conc_df, f$conc)
  data.table::fwrite(births_df, f$births, sep = births_sep)
  f
}

# The arguments perform_sensitivity_analysis() needs for the files above;
# arguments in `...` replace them (a NULL is passed as NULL)
analysis_args <- function(f, ...) {
  args <- list(
    ndraws = 3,
    model_prob_csv = f$prob,
    conc_data_csv = f$conc,
    birth_data_txt = f$births,
    regression_formula = "~ as.factor(ExposureLevel) + MAGE_R",
    output_dir = file.path(f$dir, "out"),
    model_type = "fixed",
    targets = "BWT"
  )
  extra <- list(...)
  for (nm in names(extra)) args[nm] <- list(extra[[nm]])
  args
}

run_analysis <- function(f, ...) {
  # These fixed-effects models have several records per unit; the warning
  # about that is tested in test-regression.R
  withCallingHandlers(
    do.call(perform_sensitivity_analysis, analysis_args(f, ...)),
    warning = function(w) {
      if (grepl("^model_type = \"fixed\"", conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

# validate_all_inputs() with the arguments perform_sensitivity_analysis()
# passes for the files above
check_inputs <- function(f, ...) {
  args <- list(
    birth_data_txt = f$births,
    model_prob_csv = f$prob,
    conc_data_csv = f$conc,
    ndraws = 3,
    regression_formula = "~ as.factor(ExposureLevel) + MAGE_R",
    model_type = "fixed",
    targets = "BWT",
    output_dir = file.path(f$dir, "out"),
    mice_m = 1,
    mice_maxit = 5,
    mice_method = "pmm",
    conc_mean_col = "conc_meanlog",
    conc_sd_col = "conc_sdlog",
    seed = 12345,
    cat_label = c("<5", "5-10", "10+"),
    exposure_level_col = "ExposureLevel",
    drop_cat_label_ref = "<5",
    conc_cutoffs = c(5, 10),
    id_col = "GEOID10",
    prob_cols = c("prob_C1", "prob_C2", "prob_C3"),
    pop_well_col = "Wells_2010",
    record_id_col = "FIPS",
    pwell_col = "PWELL_private_pct"
  )
  extra <- list(...)
  for (nm in names(extra)) args[nm] <- list(extra[[nm]])
  do.call(geoExposeR:::validate_all_inputs, args)
}

# Identifier formatting (format_ids_func) ---------------------------------------

test_that("format_ids_func keeps a missing identifier missing", {
  out <- geoExposeR:::format_ids_func(data.frame(id = c(6001, NA, NaN)), "id")
  expect_identical(out$id, c("06001", NA, NA))
})

test_that("format_ids_func pads each identifier on its own", {
  fmt <- function(ids) {
    geoExposeR:::format_ids_func(data.frame(id = ids), "id")$id
  }
  # A code of 0 (unknown county) does not stop the padding of the others
  expect_identical(fmt(c(6001, 32003, 0)), c("06001", "32003", "0"))
  # The same unit gets the same text whatever else is in its file
  expect_identical(fmt(c(1, 29, 100000))[1:2], fmt(c(1, 29)))
  # Negative codes, whole numbers above 99999 and fractions are written in
  # full, without scientific notation
  expect_identical(
    fmt(c(-9, 100000, 123456, 3e5, 1.5, 1e-5, 6001)),
    c("-9", "100000", "123456", "300000", "1.5", "0.00001", "06001")
  )
  expect_identical(fmt(c(-0, 1e20)), c("0", "100000000000000000000"))
  # Integer columns as well
  expect_identical(fmt(c(6001L, NA, 0L, 100000L)), c("06001", NA, "0", "100000"))
})

test_that("format_ids_func pads short codes in a 64-bit integer column", {
  dir <- tempfile("ids64_")
  dir.create(dir)
  # fread() reads a column with 11-digit codes as integer64 when bit64 is
  # installed (as a double otherwise; the result is the same)
  path <- file.path(dir, "ids.csv")
  writeLines(c("id,v", "6001400100,1", "1001,2", ",3"), path)
  ids <- data.table::fread(path)
  out <- geoExposeR:::format_ids_func(ids, "id")
  expect_identical(out$id, c("6001400100", "01001", NA))
  unlink(dir, recursive = TRUE)
})

test_that("format_ids_func leaves character identifiers as they are", {
  out <- geoExposeR:::format_ids_func(
    data.frame(id = c("06001", NA, "PTD-001"), stringsAsFactors = FALSE), "id"
  )
  expect_identical(out$id, c("06001", NA, "PTD-001"))
})

test_that("health records with a missing identifier are reported as unmatched", {
  # An exposure row and some health records have no identifier. They must not
  # be matched to each other as the unit "000NA".
  f <- write_inputs(
    tempfile("na_ids_"),
    prob = list(GEOID10 = c(1001, 1003, 1005, 6001, 6003, NA)),
    conc = list(GEOID10 = c(1001, 1003, 1005, 6001, 6003, NA)),
    births = list(FIPS = rep_len(c(1001, 1003, 1005, 6001, 6003, NA), 300))
  )
  expect_warning(
    suppressMessages(res <- run_analysis(f)),
    "50 of 300 health records"
  )
  expect_s3_class(res$BWT, "data.frame")
  unlink(f$dir, recursive = TRUE)
})

# The regression formula ---------------------------------------------------------

test_that("regression_formula is required", {
  f <- write_inputs(tempfile("frm_null_"))
  expect_error(
    run_analysis(f, regression_formula = NULL),
    "regression_formula is required and cannot be NULL"
  )
  unlink(f$dir, recursive = TRUE)
})

test_that("a character regression_formula must be one-sided", {
  vrf <- geoExposeR:::validate_regression_formula
  expect_error(
    vrf("BWT ~ as.factor(ExposureLevel) + MAGE_R", "ExposureLevel", "fixed"),
    "regression_formula must be one-sided, e.g. '~ as.factor(ExposureLevel) + ...'",
    fixed = TRUE
  )
})

test_that("regression_formula must keep the intercept", {
  vrf <- geoExposeR:::validate_regression_formula
  msg <- "regression_formula must keep the intercept (no '- 1' or '+ 0')"
  expect_error(
    vrf("~ as.factor(ExposureLevel) + MAGE_R - 1", "ExposureLevel", "fixed"),
    msg, fixed = TRUE
  )
  expect_error(
    vrf("~ as.factor(ExposureLevel) + MAGE_R + 0", "ExposureLevel", "fixed"),
    msg, fixed = TRUE
  )
  expect_error(
    vrf("~ 0 + as.factor(ExposureLevel) + (1 | g)", "ExposureLevel", "mixed"),
    msg, fixed = TRUE
  )
  expect_error(
    vrf(~ as.factor(ExposureLevel) - 1, "ExposureLevel", "fixed"),
    msg, fixed = TRUE
  )
})

test_that("the exposure must be written as.factor(<exposure_level_col>)", {
  vrf <- geoExposeR:::validate_regression_formula
  msg <- paste0(
    "regression_formula must include 'ExposureLevel' as a factor variable, ",
    "written as.factor(ExposureLevel)"
  )
  # factor() and the bare column give no pooled results downstream
  expect_error(
    vrf("~ factor(ExposureLevel) + MAGE_R", "ExposureLevel", "fixed"),
    msg, fixed = TRUE
  )
  # Formula objects are checked like strings
  expect_error(vrf(~ ExposureLevel + MAGE_R, "ExposureLevel", "fixed"),
               msg, fixed = TRUE)
  expect_error(vrf(~ factor(ExposureLevel), "ExposureLevel", "fixed"),
               msg, fixed = TRUE)
  expect_error(vrf(~ MAGE_R, "ExposureLevel", "fixed"), msg, fixed = TRUE)
  # The exposure only inside a random-effects term is not an exposure effect
  expect_error(
    vrf("~ MAGE_R + (as.factor(ExposureLevel) | g)", "ExposureLevel", "mixed"),
    msg, fixed = TRUE
  )
})

test_that("valid spellings of the formula are accepted", {
  vrf <- geoExposeR:::validate_regression_formula
  # Spaces inside the call are valid R
  expect_silent(
    vrf("~ as.factor( ExposureLevel ) + MAGE_R", "ExposureLevel", "fixed")
  )
  # A formula object's response is replaced by each target
  expect_silent(
    vrf(BWT ~ as.factor(ExposureLevel) + MAGE_R, "ExposureLevel", "fixed")
  )
  expect_silent(
    vrf("~ as.factor(ExposureLevel) * MAGE_R + (1 | g)", "ExposureLevel",
        "mixed")
  )
  expect_silent(vrf("~ as.factor(ExposureLevel) + .", "ExposureLevel", "fixed"))
})

test_that("an exposure term written with spaces gives pooled results", {
  f <- write_inputs(tempfile("frm_spaces_"))
  res <- suppressMessages(
    run_analysis(f, regression_formula = "~ as.factor( ExposureLevel ) + MAGE_R")
  )
  expect_s3_class(res$BWT, "data.frame")
  expect_equal(as.character(res$BWT$term), c("5-10", "10+"))
  unlink(f$dir, recursive = TRUE)
})

# Exposure categories ----------------------------------------------------------

test_that("drop_cat_label_ref must be a single label", {
  labels <- c("<5", "5-10", "10+")
  msg <- "drop_cat_label_ref must be a single label"
  expect_error(
    geoExposeR:::validate_exposure_categories(labels, c("<5", "5-10")), msg
  )
  expect_error(
    geoExposeR:::validate_exposure_categories(labels, character(0)), msg
  )
  f <- write_inputs(tempfile("ref_"))
  expect_error(check_inputs(f, drop_cat_label_ref = c("<5", "10+")), msg)
  expect_error(
    run_analysis(f, drop_cat_label_ref = NULL),
    "drop_cat_label_ref is required and cannot be NULL"
  )
  unlink(f$dir, recursive = TRUE)
})

test_that("cat_label must have one label per probability column", {
  f <- write_inputs(tempfile("labels_"))
  expect_error(
    check_inputs(f, cat_label = c("low", "high"), drop_cat_label_ref = "low"),
    "cat_label must have one label per column of prob_cols: 3 columns but 2 labels",
    fixed = TRUE
  )
  expect_error(
    run_analysis(f, cat_label = NULL),
    "cat_label is required and cannot be NULL"
  )
  # Four probability columns with automatic cutoffs need four labels
  f4 <- write_inputs(
    tempfile("labels4_"),
    prob = list(
      prob_C1 = 0.4, prob_C2 = 0.3, prob_C3 = 0.2, prob_C4 = 0.1
    )
  )
  expect_error(
    run_analysis(
      f4, prob_cols = c("prob_C1", "prob_C2", "prob_C3", "prob_C4"),
      conc_cutoffs = NULL
    ),
    "cat_label must have one label per column of prob_cols: 4 columns but 3 labels",
    fixed = TRUE
  )
  unlink(c(f$dir, f4$dir), recursive = TRUE)
})

test_that("a health file that already has a column the analysis adds is rejected", {
  f <- write_inputs(tempfile("clash_"), births = list(ExposureLevel = "<5"))
  expect_error(
    check_inputs(f),
    "birth_data_txt already contains a column named 'ExposureLevel' (exposure_level_col)",
    fixed = TRUE
  )
  expect_error(
    run_analysis(f),
    "birth_data_txt already contains a column named 'ExposureLevel'"
  )
  # The check follows exposure_level_col
  expect_error(
    check_inputs(
      f, exposure_level_col = "ArsenicCategory",
      regression_formula = "~ as.factor(ArsenicCategory)"
    ),
    NA
  )
  f_other <- write_inputs(tempfile("clash_other_"), births = list(Cat = "x"))
  expect_error(
    check_inputs(
      f_other, exposure_level_col = "Cat",
      regression_formula = "~ as.factor(Cat)"
    ),
    "already contains a column named 'Cat'"
  )
  # rbindlist() numbers the imputed datasets in a column '.id'
  f_id <- write_inputs(tempfile("clash_id_"), births = list(.id = 1))
  expect_error(
    check_inputs(f_id),
    "birth_data_txt contains a column named '.id'", fixed = TRUE
  )
  unlink(c(f$dir, f_other$dir, f_id$dir), recursive = TRUE)
})

test_that("a column the analysis adds passes when columns_to_select leaves it out", {
  # Such a column is never loaded, so it cannot clash; 1.1.0 ran this
  f <- write_inputs(
    tempfile("clash_select_"), births = list(ExposureLevel = "x", .id = 9)
  )
  on.exit(unlink(f$dir, recursive = TRUE), add = TRUE)
  expect_null(check_inputs(f, columns_to_select = c("BWT", "MAGE_R")))
  res <- suppressMessages(run_analysis(f, columns_to_select = c("BWT", "MAGE_R")))
  expect_equal(as.character(res$BWT$term), c("5-10", "10+"))

  # Selected, it is still rejected
  expect_error(
    check_inputs(f, columns_to_select = c("BWT", "MAGE_R", "ExposureLevel")),
    "already contains a column named 'ExposureLevel'.*leave it out of columns_to_select"
  )
  expect_error(
    check_inputs(f, columns_to_select = c("BWT", ".id")),
    "contains a column named '.id'", fixed = TRUE
  )
  # record_id_col and rucc_col are always loaded
  expect_error(
    check_inputs(f, columns_to_select = "BWT", rucc_col = "ExposureLevel"),
    "already contains a column named 'ExposureLevel'"
  )
})

# Required arguments and argument types ------------------------------------------

test_that("perform_sensitivity_analysis rejects NULL for each required argument", {
  f <- write_inputs(tempfile("required_"))
  required <- c(
    "ndraws", "regression_formula", "output_dir", "targets", "cat_label",
    "drop_cat_label_ref", "id_col", "prob_cols", "pop_well_col",
    "record_id_col", "exposure_level_col", "conc_mean_col", "conc_sd_col",
    "pwell_col", "seed", "mice_m", "mice_maxit"
  )
  for (arg in required) {
    args <- analysis_args(f)
    args[arg] <- list(NULL)
    expect_error(
      do.call(perform_sensitivity_analysis, args),
      paste0(arg, " is required and cannot be NULL"),
      fixed = TRUE
    )
  }
  unlink(f$dir, recursive = TRUE)
})

test_that("validate_required_inputs names the first NULL argument", {
  expect_null(geoExposeR:::validate_required_inputs(a = 1, b = "x"))
  expect_error(
    geoExposeR:::validate_required_inputs(a = 1, b = NULL, c = NULL),
    "^b is required and cannot be NULL$"
  )
})

test_that("seed must be a single finite whole number in the integer range", {
  vnp <- geoExposeR:::validate_numeric_params
  expect_error(vnp(NULL, NULL, NULL, NA_real_),
               "seed must be a single finite number")
  expect_error(vnp(NULL, NULL, NULL, Inf), "seed must be a single finite number")
  expect_error(
    vnp(NULL, NULL, NULL, 2^31),
    "seed must be an integer between -2147483647 and 2147483647"
  )
  expect_silent(vnp(NULL, NULL, NULL, -2147483647))
  f <- write_inputs(tempfile("seed_"))
  expect_error(run_analysis(f, seed = NULL), "seed is required and cannot be NULL")
  unlink(f$dir, recursive = TRUE)
})

test_that("ndraws, mice_m, mice_maxit and default_sdlog must be finite", {
  vnp <- geoExposeR:::validate_numeric_params
  expect_error(vnp(Inf, NULL, NULL, NULL), "ndraws must be a positive integer")
  expect_error(vnp(NA_real_, NULL, NULL, NULL),
               "ndraws must be a positive integer")
  expect_error(vnp(NULL, NA_real_, NULL, NULL),
               "mice_m must be a positive integer")
  expect_error(vnp(NULL, NULL, Inf, NULL),
               "mice_maxit must be a positive integer")
  expect_error(geoExposeR:::validate_default_sdlog(NA_real_),
               "default_sdlog must be positive and finite")
  expect_error(geoExposeR:::validate_default_sdlog(Inf),
               "default_sdlog must be positive and finite")
})

test_that("logical flags must be TRUE or FALSE", {
  expect_error(
    geoExposeR:::validate_imputation_fallback(NA),
    "apply_imputation_fallback must be a single logical value"
  )
  f <- write_inputs(tempfile("flags_"))
  for (bad in list(NA, "yes", c(TRUE, FALSE), NULL)) {
    expect_error(
      run_analysis(f, format_ids = bad),
      "format_ids must be a single logical value (TRUE or FALSE)",
      fixed = TRUE
    )
  }
  unlink(f$dir, recursive = TRUE)
})

test_that("a NULL conc_mean_col or conc_sd_col does not break the checks", {
  f <- write_inputs(tempfile("nullcols_"))
  expect_null(
    geoExposeR:::validate_conc_lognormal_input(f$conc, NULL, "conc_sdlog", NULL)
  )
  expect_null(
    geoExposeR:::validate_conc_lognormal_input(
      f$conc, "conc_meanlog", NULL, NULL
    )
  )
  expect_null(check_inputs(f, conc_mean_col = NULL, conc_sd_col = NULL))
  unlink(f$dir, recursive = TRUE)
})

# Values of the numeric input columns ----------------------------------------------

test_that("non-numeric values are rejected, naming the column and the values", {
  six <- function(first) c(first, "1", "2", "3", "4", "5")
  # Raw concentrations with non-detect codes
  f_raw <- write_inputs(
    tempfile("nd_"),
    conc = list(
      conc_meanlog = NULL, conc_sdlog = NULL,
      nitrate = c("<1", "2.5", "ND", "6", "", "12")
    )
  )
  expect_error(
    check_inputs(f_raw, conc_raw_col = "nitrate"),
    paste0(
      "conc_raw_col must contain only numeric values: column 'nitrate' of ",
      "conc_data_csv has \"<1\", \"ND\". Encode non-detects as numbers"
    ),
    fixed = TRUE
  )
  expect_error(
    run_analysis(f_raw, conc_raw_col = "nitrate"),
    "conc_raw_col must contain only numeric values"
  )
  # The other numeric columns
  f_pwell <- write_inputs(
    tempfile("pwell_text_"), conc = list(PWELL_private_pct = six("20%"))
  )
  expect_error(
    check_inputs(f_pwell),
    paste0(
      "pwell_col must contain only numeric values: column ",
      "'PWELL_private_pct' of conc_data_csv has \"20%\""
    ),
    fixed = TRUE
  )
  f_prob <- write_inputs(
    tempfile("prob_text_"), prob = list(prob_C2 = six("n/a"))
  )
  expect_error(
    check_inputs(f_prob),
    paste0(
      "prob_cols must contain only numeric values: column 'prob_C2' of ",
      "model_prob_csv has \"n/a\""
    ),
    fixed = TRUE
  )
  f_pop <- write_inputs(
    tempfile("pop_text_"), prob = list(Wells_2010 = six("1,200"))
  )
  expect_error(
    check_inputs(f_pop),
    paste0(
      "pop_well_col must contain only numeric values: column 'Wells_2010' ",
      "of model_prob_csv has \"1,200\""
    ),
    fixed = TRUE
  )
  f_mean <- write_inputs(
    tempfile("mean_text_"), conc = list(conc_meanlog = six("N/A"))
  )
  expect_error(
    check_inputs(f_mean),
    paste0(
      "conc_mean_col must contain only numeric values: column ",
      "'conc_meanlog' of conc_data_csv has \"N/A\""
    ),
    fixed = TRUE
  )
  f_sd <- write_inputs(
    tempfile("sd_text_"), conc = list(conc_sdlog = six("one"))
  )
  expect_error(
    check_inputs(f_sd),
    paste0(
      "conc_sd_col must contain only finite numeric values. Check for ",
      "non-numeric values or extreme outliers. Column 'conc_sdlog' of ",
      "conc_data_csv has \"one\""
    ),
    fixed = TRUE
  )
  unlink(
    c(f_raw$dir, f_pwell$dir, f_prob$dir, f_pop$dir, f_mean$dir, f_sd$dir),
    recursive = TRUE
  )
})

test_that("values outside their ranges are rejected, naming the column", {
  f_pwell <- write_inputs(
    tempfile("pwell_range_"),
    conc = list(PWELL_private_pct = c(150, 40, -20, 40, 40, 40))
  )
  expect_error(
    check_inputs(f_pwell),
    paste0(
      "pwell_col must contain percentages between 0 and 100 (a 0-1 fraction ",
      "must be multiplied by 100): column 'PWELL_private_pct' of ",
      "conc_data_csv has 150, -20"
    ),
    fixed = TRUE
  )
  expect_error(run_analysis(f_pwell), "pwell_col must contain percentages")
  f_prob <- write_inputs(
    tempfile("prob_range_"),
    prob = list(prob_C2 = c(1.5, 0.3, 0.3, 0.3, 0.3, -0.2))
  )
  expect_error(
    check_inputs(f_prob),
    paste0(
      "prob_cols must contain probabilities between 0 and 1: column ",
      "'prob_C2' of model_prob_csv has 1.5, -0.2"
    ),
    fixed = TRUE
  )
  f_pop <- write_inputs(
    tempfile("pop_range_"), prob = list(Wells_2010 = c(-5, 100, 100, 0, 1, 2))
  )
  expect_error(
    check_inputs(f_pop),
    paste0(
      "pop_well_col must contain population counts that are not negative: ",
      "column 'Wells_2010' of model_prob_csv has -5"
    ),
    fixed = TRUE
  )
  # Many offending values are summarized
  f_many <- write_inputs(
    tempfile("prob_many_"), prob = list(prob_C3 = 2:7)
  )
  expect_error(
    check_inputs(f_many),
    "has 2, 3, 4, 5, 6, ... (6 distinct values)", fixed = TRUE
  )
  unlink(
    c(f_pwell$dir, f_prob$dir, f_pop$dir, f_many$dir), recursive = TRUE
  )
})

test_that("missing values and rounding error pass the value checks", {
  f <- write_inputs(
    tempfile("values_ok_"),
    prob = list(
      prob_C1 = c(NA, 0.5, 0.2, 0.3, 0.2, 0.1),
      prob_C3 = c(0.1, 0.2, 0.3, 0.4, 0.5, -1e-17),
      prob_C2 = c(0.3, 0.3, 0.5, 0.3, 0.3, 1 + 1e-12),
      Wells_2010 = c(NA, 0, 100, 100, 100, 100)
    ),
    conc = list(
      PWELL_private_pct = c(0, 100, NA, 40, 40, 40),
      conc_meanlog = c(NA, 1, 2, 3, 4, 5)
    )
  )
  expect_silent(check_inputs(f))
  # A column without any value is read as logical NA
  f_empty <- write_inputs(
    tempfile("values_empty_"), conc = list(PWELL_private_pct = NA)
  )
  expect_silent(check_inputs(f_empty))
  unlink(c(f$dir, f_empty$dir), recursive = TRUE)
})

test_that("non_numeric_values lists the values that are not numbers", {
  nnv <- geoExposeR:::non_numeric_values
  expect_identical(nnv(c("<1", "2.5", "ND", "<1", "", NA, " 0x10 ")),
                   c("<1", "ND", "0x10"))
  expect_identical(nnv(c("1e-3", "-2", ".5", "1.", "Inf", "NaN", "x")), "x")
  # A text column whose values are all written as numbers: show them all
  expect_identical(nnv(c(" 5", "6 ")), c("5", "6"))
  expect_identical(nnv(c(NA, NA)), character(0))
  expect_identical(nnv(c(TRUE, NA)), "TRUE")
})

test_that("each conc_sd_col warning is raised once", {
  f <- write_inputs(
    tempfile("sd_warn_"), conc = list(conc_sdlog = c(NA, 12, 0.5, 0.5, 0.5, 0.5))
  )
  warnings <- character(0)
  withCallingHandlers(
    check_inputs(f),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_equal(sum(grepl("conc_sd_col contains NA values", warnings)), 1)
  expect_equal(
    sum(grepl("conc_sd_col contains very large values", warnings)), 1
  )
  unlink(f$dir, recursive = TRUE)
})

# File formats -------------------------------------------------------------------

test_that("a comma-separated .txt health file passes validation", {
  # load_and_process_birth_data() detects the separator, so validation must
  # read the header the same way
  f <- write_inputs(tempfile("comma_txt_"), births_sep = ",")
  expect_equal(
    geoExposeR:::get_file_columns(f$births), c("FIPS", "BWT", "MAGE_R")
  )
  expect_silent(check_inputs(f))
  unlink(f$dir, recursive = TRUE)
})

test_that("validation reads the files when the core count is unknown", {
  # parallel::detectCores() returns NA on some platforms, and fread() stops
  # when that is passed as nThread
  f <- write_inputs(tempfile("cores_"))
  local_mocked_bindings(
    detectCores = function(...) NA_integer_, .package = "parallel"
  )
  expect_null(check_inputs(f))
  unlink(f$dir, recursive = TRUE)
})

# Branches the existing suite does not reach ---------------------------------------

test_that("raw concentrations pass validate_all_inputs and run end to end", {
  f <- write_inputs(
    tempfile("raw_e2e_"),
    conc = list(
      conc_meanlog = NULL, conc_sdlog = NULL,
      nitrate = c(0, 1, 7, 7.5, 20, 30)
    )
  )
  expect_null(
    geoExposeR:::validate_conc_lognormal_input(
      f$conc, "conc_meanlog", "conc_sdlog", "nitrate"
    )
  )
  expect_null(check_inputs(f, conc_raw_col = "nitrate"))
  expect_message(
    res <- run_analysis(f, conc_raw_col = "nitrate", default_sdlog = 0.1),
    "Calculated lognormal meanlog from 'nitrate'"
  )
  expect_s3_class(res$BWT, "data.frame")
  expect_equal(as.character(res$BWT$term), c("5-10", "10+"))
  unlink(f$dir, recursive = TRUE)
})

test_that("validate_file_contents checks rucc_col in the health file", {
  f <- write_inputs(
    tempfile("rucc_"), births = list(RUCC_2013 = rep_len(1:9, 300))
  )
  args <- list(
    birth_data_txt = f$births, model_prob_csv = f$prob,
    conc_data_csv = f$conc, rucc_col = "RUCC_2013", record_id_col = "FIPS",
    id_col = "GEOID10", prob_cols = c("prob_C1", "prob_C2", "prob_C3"),
    pop_well_col = "Wells_2010", conc_mean_col = "conc_meanlog",
    conc_sd_col = "conc_sdlog", conc_raw_col = NULL,
    pwell_col = "PWELL_private_pct"
  )
  expect_silent(do.call(geoExposeR:::validate_file_contents, args))
  args$rucc_col <- "RUCC_2003"
  expect_error(
    do.call(geoExposeR:::validate_file_contents, args),
    "missing in birth_data_txt: RUCC_2003"
  )
  # An absent conc_raw_col is not needed when the meanlog column exists
  args$rucc_col <- NULL
  args["rucc_col"] <- list(NULL)
  args$conc_raw_col <- "nitrate"
  expect_silent(do.call(geoExposeR:::validate_file_contents, args))
  unlink(f$dir, recursive = TRUE)
})

test_that("scalar validators reject vectors and wrong types", {
  vnp <- geoExposeR:::validate_numeric_params
  expect_error(geoExposeR:::validate_model_spec(1, NULL),
               "model_type must be one of")
  expect_error(vnp(NULL, c(1, 2), NULL, NULL),
               "mice_m must be a single numeric value")
  expect_error(vnp(NULL, NULL, c(5, 10), NULL),
               "mice_maxit must be a single numeric value")
  expect_error(vnp(NULL, NULL, 2.5, NULL), "mice_maxit must be a positive integer")
  expect_error(vnp(NULL, NULL, NULL, "42"), "seed must be a single numeric value")
  expect_error(
    geoExposeR:::validate_column_names(
      "ExposureLevel", NULL, c("GEOID10", "GEOID20"), NULL, NULL, NULL, NULL,
      NULL
    ),
    "id_col must be a single character string"
  )
  expect_error(geoExposeR:::validate_mice_params(c("pmm", "norm")),
               "mice_method must be a single character string")
  expect_error(geoExposeR:::validate_output_directory(c(tempdir(), tempdir())),
               "output_dir must be a single character string")
  expect_error(geoExposeR:::validate_imputation_fallback(c(TRUE, FALSE)),
               "single logical value")
})

test_that("category and cutoff validators skip checks when a partner is NULL", {
  expect_null(geoExposeR:::validate_exposure_categories(NULL, "<5"))
  expect_null(
    geoExposeR:::validate_exposure_categories(c("<5", "5-10"), "<5", NULL)
  )
  expect_null(geoExposeR:::validate_conc_cutoff_params(c(5, 10), NULL))
})

test_that("validate_conc_sd_values handles a NULL column and an all-NA column", {
  f <- write_inputs(tempfile("sd_null_"))
  expect_null(geoExposeR:::validate_conc_sd_values(f$conc, NULL))
  f_na <- write_inputs(tempfile("sd_all_na_"), conc = list(conc_sdlog = NA))
  expect_warning(
    res <- geoExposeR:::validate_conc_sd_values(f_na$conc, "conc_sdlog"),
    "contains NA values"
  )
  expect_null(res)
  unlink(c(f$dir, f_na$dir), recursive = TRUE)
})
