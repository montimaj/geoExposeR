# Tests for R/regression.R: target coding, formula construction, the
# multinomial random-effects translation, pooled output and messages.

# Stacked imputed datasets: m datasets of n records, with 20 groups nested in
# 4 states, a crossed hospital factor, a covariate and two outcomes
reg_data <- function(seed = 2024, n = 300, m = 2) {
  set.seed(seed)
  levs <- c("<5", "5-10", "10+")
  grp <- factor(rep(sprintf("g%02d", 1:20), length.out = n))
  do.call(rbind, lapply(seq_len(m), function(k) {
    data.frame(
      .id = k,
      grp = grp,
      st = factor(sprintf("s%d", (as.integer(grp) - 1) %/% 5 + 1)),
      hosp = factor(sample(sprintf("h%02d", 1:8), n, replace = TRUE)),
      ExposureLevel = factor(sample(levs, n, replace = TRUE), levels = levs),
      cov = rnorm(n),
      SBP = rnorm(n, 120, 10),
      bp_stage = sample(c("normal", "elevated", "stage2"), n, replace = TRUE),
      stringsAsFactors = FALSE
    )
  }))
}

# regression_analysis() with the usual exposure settings. mblogit prints blank
# lines, so standard output is captured; warnings and errors pass through.
run_reg <- function(births, target, formula, model_type = "fixed",
                    model_family = NULL, output_dir = NULL) {
  if (is.null(output_dir)) {
    output_dir <- tempfile("reg_test_")
    dir.create(output_dir)
    on.exit(unlink(output_dir, recursive = TRUE), add = TRUE)
  }
  utils::capture.output(res <- suppressMessages(
    geoExposeR:::regression_analysis(
      births = births,
      targets = target,
      cat_label = c("5-10", "10+"),
      exposure_level_col = "ExposureLevel",
      regression_formula = formula,
      output_dir = output_dir,
      model_type = model_type,
      model_family = model_family
    )
  ))
  res
}

# fit_multinomial_mixed() on one dataset, quietly
fit_mblogit <- function(formula, data) {
  utils::capture.output(m <- suppressWarnings(
    geoExposeR:::fit_multinomial_mixed(formula, data)
  ))
  m
}

# ---------------------------------------------------------------------------
# Target coding
# ---------------------------------------------------------------------------

test_that("random/mixed multinomial models accept integer and logical outcomes", {
  d <- reg_data()
  # Integer codes, as fread reads them: 1 elevated, 2 normal, 3 stage2
  d$bp_code <- as.integer(factor(d$bp_stage))
  f <- "~ as.factor(ExposureLevel) + (1 | grp)"
  res_int <- suppressWarnings(run_reg(d, "bp_code", f, "mixed", "multinomial"))
  expect_equal(nrow(res_int$bp_code), 4)
  expect_setequal(unique(res_int$bp_code$y.level), c("2", "3"))
  # The same estimates as the character coding of the same outcome
  res_chr <- suppressWarnings(run_reg(d, "bp_stage", f, "mixed", "multinomial"))
  expect_equal(res_int$bp_code$q.mi, res_chr$bp_stage$q.mi)
  expect_equal(res_int$bp_code$se.mi, res_chr$bp_stage$se.mi)
  # A logical outcome is modelled as TRUE against FALSE
  d$stage2 <- d$bp_stage == "stage2"
  res_lgl <- suppressWarnings(run_reg(d, "stage2", f, "random", "multinomial"))
  expect_equal(unique(res_lgl$stage2$y.level), "TRUE")
})

test_that("binomial models stop on a target with more than two categories", {
  d <- reg_data()
  d$pre <- sample(c("yes", "no", "unknown"), nrow(d), replace = TRUE)
  f <- "~ as.factor(ExposureLevel) + cov"
  expect_error(
    run_reg(d, "pre", f, "fixed", "binomial"),
    paste0("For target 'pre', the records the model uses have 3 outcome ",
           "categories \\('no', 'unknown', 'yes'\\).*contrast 'no' with all ",
           "the others combined")
  )
  # A blank field is a category too, and the message shows it
  d$high <- ifelse(d$SBP > 125, "high", "normal")
  d$high[1:3] <- ""
  expect_error(
    run_reg(d, "high", f, "fixed", "binomial"),
    "3 outcome categories \\('', 'high', 'normal'\\)"
  )
  # The same holds for a factor target and for glmer
  d$pre_f <- factor(d$pre)
  expect_error(
    run_reg(d, "pre_f", "~ as.factor(ExposureLevel) + (1 | grp)", "mixed",
            "binomial"),
    "3 outcome categories"
  )
  # Only the records the model uses count: a third category whose records all
  # lack a covariate is not an error
  d$pre2 <- ifelse(d$pre == "unknown", "no", d$pre)
  d$pre2[1:5] <- "unknown"
  d$cov[1:5] <- NA
  res <- suppressWarnings(run_reg(d, "pre2", f, "fixed", "binomial"))
  ref <- suppressWarnings(run_reg(d[-(1:5), ], "pre2", f, "fixed", "binomial"))
  expect_equal(res$pre2, ref$pre2)
})

test_that("quasibinomial models accept a character target like binomial ones", {
  d <- reg_data()
  d$high <- ifelse(d$SBP > 125, "high", "normal")
  f <- "~ as.factor(ExposureLevel) + cov"
  res_q <- run_reg(d, "high", f, "fixed", "quasibinomial")
  res_b <- run_reg(d, "high", f, "fixed", "binomial")
  expect_equal(res_q$high$q.mi, res_b$high$q.mi)
  expect_true(all(is.finite(res_q$high$se.mi)))
})

test_that("regression_analysis accepts target names that are not syntactic", {
  d <- reg_data()
  d$`Birth Weight` <- d$SBP
  d$`2hr_glucose` <- d$SBP
  ref <- run_reg(d, "SBP", "~ as.factor(ExposureLevel) + cov")
  # Character formula
  res <- run_reg(d, "Birth Weight", "~ as.factor(ExposureLevel) + cov")
  expect_equal(res[["Birth Weight"]], ref$SBP)
  # Formula object, and a mixed model
  res <- run_reg(d, "2hr_glucose", ~ as.factor(ExposureLevel) + cov)
  expect_equal(res[["2hr_glucose"]], ref$SBP)
  ref_mixed <- run_reg(d, "SBP", "~ as.factor(ExposureLevel) + (1 | grp)",
                       "mixed")
  res_mixed <- run_reg(d, "Birth Weight",
                       "~ as.factor(ExposureLevel) + (1 | grp)", "mixed")
  expect_equal(res_mixed[["Birth Weight"]], ref_mixed$SBP)
})

# ---------------------------------------------------------------------------
# Input checks and messages
# ---------------------------------------------------------------------------

test_that("regression_analysis stops clearly when there are no records", {
  levs <- c("<5", "5-10", "10+")
  births <- data.frame(
    .id = integer(0),
    ExposureLevel = factor(character(0), levels = levs),
    SBP = numeric(0)
  )
  expect_error(
    run_reg(births, "SBP", "~ as.factor(ExposureLevel)"),
    "births data has no records to fit.*apply_imputation_fallback = FALSE"
  )
})

test_that("regression_analysis requires the exposure column", {
  d <- reg_data()
  # The formula names a column that exposure_level_col does not
  names(d)[names(d) == "ExposureLevel"] <- "Exposure"
  expect_error(
    run_reg(d, "SBP", "~ as.factor(Exposure) + cov"),
    "births data must contain the exposure column 'ExposureLevel'"
  )
})

test_that("the no-exposure-terms warning names the spelling it looks for", {
  d <- reg_data()
  expect_warning(
    res <- run_reg(d, "SBP", "~ factor(ExposureLevel) + cov"),
    paste0("No exposure terms found in model for SBP.*write the exposure as ",
           "as\\.factor\\(ExposureLevel\\) in regression_formula")
  )
  expect_true("SBP" %in% names(res))
  expect_null(res$SBP)
})

test_that("the no-exposure-terms warning names aliasing when the exposure term is in the formula", {
  d <- reg_data()
  # An imputed exposure is constant within units: here within grp, so a
  # fixed effect of grp entered first aliases every exposure coefficient.
  # The warning used to advise writing the exposure as as.factor(), which
  # the formula already does.
  levs <- c("<5", "5-10", "10+")
  d$ExposureLevel <- factor(levs[as.integer(d$grp) %% 3 + 1], levels = levs)
  expect_warning(
    res <- run_reg(d, "SBP", "~ as.factor(grp) + as.factor(ExposureLevel)"),
    paste0(
      "No exposure coefficient could be estimated for SBP in any imputed ",
      "dataset: the as\\.factor\\(ExposureLevel\\) terms are aliased.*",
      "unit-level term"
    )
  )
  expect_true("SBP" %in% names(res))
  expect_null(res$SBP)
})

test_that("the skip warning covers a dataset in which the model uses no record", {
  d <- reg_data(m = 3)
  # Dataset 2 has no outcome at all, so the model uses none of its records
  d$SBP[d$.id == 2] <- NA
  f <- "~ as.factor(ExposureLevel) + cov"
  expect_warning(
    res <- run_reg(d, "SBP", f),
    paste0("1 of 3 imputed datasets were skipped because the records used by ",
           "the model fall in fewer than two exposure categories")
  )
  expect_equal(res$SBP, run_reg(d[d$.id != 2, ], "SBP", f)$SBP)
})

# ---------------------------------------------------------------------------
# Pooled output
# ---------------------------------------------------------------------------

test_that("the pooled results CSV holds the returned table", {
  d <- reg_data()
  out_dir <- tempfile("reg_csv_")
  dir.create(out_dir)
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
  read_csv <- function(target) {
    data.table::fread(file.path(out_dir, paste0(target, "_pooled_results.csv")),
                      data.table = FALSE)
  }
  res <- run_reg(d, "SBP", "~ as.factor(ExposureLevel) + cov",
                 output_dir = out_dir)
  csv <- read_csv("SBP")
  expect_named(csv, names(res$SBP))
  expect_equal(csv$term, c("5-10", "10+"))
  expect_equal(csv$q.mi, res$SBP$q.mi)
  expect_equal(csv$p.value, res$SBP$p.value)
  # Multinomial results keep the outcome level next to the category label
  res3 <- run_reg(d, "bp_stage", "~ as.factor(ExposureLevel) + cov", "fixed",
                  "multinomial", output_dir = out_dir)
  csv3 <- read_csv("bp_stage")
  expect_named(csv3, names(res3$bp_stage))
  expect_equal(csv3$term, as.character(res3$bp_stage$term))
  expect_equal(csv3$y.level, res3$bp_stage$y.level)
  expect_equal(csv3$se.mi, res3$bp_stage$se.mi)
})

test_that("pool_estimates_by_term pools a data.table by term", {
  combined <- data.frame(
    term = c("A", "A", "B", "B"),
    estimate = c(1, 1.2, 5, 5.4),
    std.error = 0.1
  )
  mock_model <- structure(list(), class = "multinom")
  res_df <- geoExposeR:::pool_estimates_by_term(
    combined, c("A", "B"), mock_model, "fixed"
  )
  # The table's `term` column must not replace the loop variable
  res_dt <- geoExposeR:::pool_estimates_by_term(
    data.table::as.data.table(combined), c("A", "B"), mock_model, "fixed"
  )
  expect_equal(res_dt$q.mi, c(1.1, 5.2))
  expect_equal(res_dt, res_df)
})

# ---------------------------------------------------------------------------
# Random effects for mclogit::mblogit
# ---------------------------------------------------------------------------

test_that("random_bar_terms keeps nested grouping and splits double bars", {
  bars <- geoExposeR:::random_bar_terms(
    y ~ as.factor(E) + (1 | st/county) + (x || g) + offset(log(z))
  )
  expect_equal(
    vapply(bars, deparse1, character(1)),
    c("1 | st/county", "1 | g", "0 + x | g")
  )
  # One-sided formulas and formulas without random effects
  expect_equal(
    vapply(geoExposeR:::random_bar_terms(~ x + (1 | g)), deparse1,
           character(1)),
    "1 | g"
  )
  expect_length(geoExposeR:::random_bar_terms(y ~ x), 0)
})

test_that("fit_multinomial_mixed fits nested random effects", {
  d <- reg_data(m = 1)
  d$y3 <- factor(d$bp_stage)
  m <- fit_mblogit(y3 ~ as.factor(ExposureLevel) + (1 | st/grp), d)
  expect_s3_class(m, "mblogit")
  expect_setequal(names(m$groups), c("st", "st:grp"))
})

test_that("fit_multinomial_mixed handles a random term longer than one deparsed line", {
  d <- reg_data(m = 1)
  d$y3 <- factor(d$bp_stage)
  d$maternal_age_years <- rnorm(nrow(d), 28, 5)
  d$gestational_age_weeks <- rnorm(nrow(d), 39, 1.5)
  d$maternal_education_years <- rnorm(nrow(d), 13, 2)
  d$prenatal_visit_count <- rpois(nrow(d), 10)
  f <- y3 ~ as.factor(ExposureLevel) +
    (1 + maternal_age_years + gestational_age_weeks + maternal_education_years +
       prenatal_visit_count | grp)
  # deparse() splits this term over two lines, before the `|`
  expect_gt(length(deparse(reformulas::findbars(f)[[1]])), 1)
  w <- character(0)
  utils::capture.output(m <- withCallingHandlers(
    geoExposeR:::fit_multinomial_mixed(f, d),
    warning = function(x) {
      w <<- c(w, conditionMessage(x))
      invokeRestart("muffleWarning")
    }
  ))
  expect_s3_class(m, "mblogit")
  expect_equal(names(m$groups), "grp")
  # The random formula is built whole, not from several lines of text
  expect_false(any(grepl("formula\\(x\\) is deprecated", w)))
})

test_that("fit_multinomial_mixed passes several random terms to mblogit as a list", {
  d <- reg_data(m = 1)
  d$y3 <- factor(d$bp_stage)
  m <- fit_mblogit(y3 ~ as.factor(ExposureLevel) + (1 | grp) + (1 | hosp), d)
  expect_s3_class(m, "mblogit")
  expect_equal(names(m$groups), c("grp", "hosp"))
  # A double-bar term becomes two independent terms
  m <- fit_mblogit(y3 ~ as.factor(ExposureLevel) + (cov || grp), d)
  expect_equal(names(m$groups), c("grp", "grp"))
  expect_length(m$VarCov, 2)
})

test_that("random/mixed multinomial fits drop a category absent from a dataset", {
  set.seed(12345)
  levels_all <- c("<5", "5-10", "10+")
  births <- do.call(rbind, lapply(1:3, function(k) {
    # The third imputed dataset draws no '10+' record
    lv <- if (k == 3) c("<5", "5-10") else levels_all
    data.frame(
      .id = k,
      grp = factor(rep(sprintf("g%02d", 1:10), length.out = 120)),
      ExposureLevel = factor(rep(lv, length.out = 120), levels = levels_all),
      y = factor(sample(c("a", "b", "c"), 120, replace = TRUE))
    )
  }))
  w <- character(0)
  res <- withCallingHandlers(
    run_reg(births, "y", "~ as.factor(ExposureLevel) + (1 | grp)", "mixed",
            "multinomial"),
    warning = function(x) {
      w <<- c(w, conditionMessage(x))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl(
    paste0("b: as.factor\\(ExposureLevel\\)10\\+ \\(2 of 3\\); ",
           "c: as.factor\\(ExposureLevel\\)10\\+ \\(2 of 3\\)"),
    w
  )))
  expect_equal(nrow(res$y), 4)
  expect_true(all(is.finite(res$y$se.mi) & res$y$se.mi > 0))
})
