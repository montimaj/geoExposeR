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

# ---------------------------------------------------------------------------
# Per-dataset fitting, skipped datasets and the fixed-effects warning
# ---------------------------------------------------------------------------

test_that("fit_target_dataset skips datasets without a contrast with the reference", {
  d <- reg_data(m = 1)
  spec <- geoExposeR:::regression_spec(
    "SBP", c("5-10", "10+"), "ExposureLevel", "~ as.factor(ExposureLevel)",
    "fixed", NULL
  )
  f <- spec$formulas$SBP
  fitted <- geoExposeR:::fit_target_dataset(d, "SBP", f, "<5", spec)
  expect_identical(fitted$status, "fitted")
  expect_identical(fitted$df, nrow(d) - 3L)
  expect_setequal(fitted$coefs$term, spec$exposure_terms)
  expect_null(geoExposeR:::fit_target_dataset(
    d, "SBP", f, "<5", spec, need_df = FALSE
  )$df)
  one <- d
  one$ExposureLevel[] <- "5-10"
  expect_identical(
    geoExposeR:::fit_target_dataset(one, "SBP", f, "<5", spec)$status,
    "single"
  )
  no_ref <- d
  no_ref$ExposureLevel[no_ref$ExposureLevel == "<5"] <- "10+"
  expect_identical(
    geoExposeR:::fit_target_dataset(no_ref, "SBP", f, "<5", spec)$status,
    "no_reference"
  )
  # A model error names the target
  bad <- d
  bad$SBP <- NA_real_
  bad$SBP[1:3] <- 1
  bad$ExposureLevel[1:3] <- c("<5", "5-10", "10+")
  spec_bad <- geoExposeR:::regression_spec(
    "SBP", c("5-10", "10+"), "ExposureLevel", "~ as.factor(ExposureLevel) + g",
    "fixed", NULL
  )
  expect_error(
    geoExposeR:::fit_target_dataset(bad, "SBP", spec_bad$formulas$SBP, "<5",
                                    spec_bad),
    "Model fitting failed for SBP"
  )
})

test_that("pool_target_fits explains when every dataset was skipped", {
  spec <- geoExposeR:::regression_spec(
    "SBP", c("5-10", "10+"), "ExposureLevel", "~ as.factor(ExposureLevel)",
    "fixed", NULL
  )
  f <- spec$formulas$SBP
  out <- tempfile("pool_skip_")
  dir.create(out)
  on.exit(unlink(out, recursive = TRUE), add = TRUE)
  single <- list(status = "single")
  no_ref <- list(status = "no_reference")
  expect_error(
    geoExposeR:::pool_target_fits(list(single, single), "SBP", f, "<5", spec,
                                  out),
    "fall in fewer than two exposure categories, so no exposure effect"
  )
  expect_error(
    geoExposeR:::pool_target_fits(list(single, no_ref, no_ref), "SBP", f, "<5",
                                  spec, out),
    paste0("\\(1 datasets\\) or include none in the reference category ",
           "'<5' \\(2 datasets\\)")
  )
})

test_that("check_binomial_outcome counts the categories of every dataset", {
  spec <- geoExposeR:::regression_spec(
    "y", c("5-10", "10+"), "ExposureLevel", "~ as.factor(ExposureLevel)",
    "fixed", "binomial"
  )
  d <- data.frame(
    y = factor(c("a", "b", "a", "b"), levels = c("a", "b", "c")),
    ExposureLevel = factor(c("<5", "5-10", "<5", "10+"))
  )
  seen <- geoExposeR:::check_binomial_outcome(d, "y", spec$formulas$y, spec)
  expect_identical(seen, c("a", "b"))
  # A third category in another dataset stops the analysis
  d2 <- d
  d2$y[1] <- "c"
  expect_error(
    geoExposeR:::check_binomial_outcome(d2, "y", spec$formulas$y, spec,
                                        seen_levels = seen),
    "3 outcome categories \\('a', 'b', 'c'\\)"
  )
  # Linear models are not checked
  spec_lin <- geoExposeR:::regression_spec(
    "y", c("5-10", "10+"), "ExposureLevel", "~ as.factor(ExposureLevel)",
    "fixed", NULL
  )
  expect_identical(
    geoExposeR:::check_binomial_outcome(d2, "y", spec_lin$formulas$y, spec_lin),
    character(0)
  )
})

test_that("warn_shared_exposure_units flags units with several records", {
  expect_warning(
    geoExposeR:::warn_shared_exposure_units(
      data.frame(id = c("a", "a", "b", NA)), "id"
    ),
    paste0("model_type = \"fixed\": 1 of 2 exposure units have more than ",
           "one health record \\(up to 2\\).*\\(1 \\| id\\)")
  )
  expect_silent(geoExposeR:::warn_shared_exposure_units(
    data.frame(id = c("a", "b", "c")), "id"
  ))
})

test_that("suggest_ndraws applies von Hippel's two-stage quadratic rule", {
  results <- list(
    y = data.frame(term = c("5-10", "10+"), fmi = c(0.5, 0.2), m = c(20L, 20L)),
    z = NULL
  )
  upper <- stats::plogis(stats::qlogis(0.5) + stats::qnorm(0.975) * sqrt(2 / 20))
  needed <- ceiling(1 + 0.5 * (upper / 0.05)^2)
  expect_message(
    out <- geoExposeR:::suggest_ndraws(results, ndraws = 20),
    paste0("Run the analysis again with ndraws = ", needed, "\\.")
  )
  expect_identical(out, as.integer(needed))
  expect_message(
    geoExposeR:::suggest_ndraws(results, ndraws = 20),
    paste0("calls for ", needed, " pooled datasets for target 'y', term ",
           "'5-10' \\(fmi 0.5, F 0.65\\), which was pooled over 20 of the 20")
  )
  # The second stage, with every one of the suggested datasets pooled: the
  # narrower confidence limit of fmi now needs fewer, so no message
  rerun <- list(y = data.frame(term = c("5-10", "10+"), fmi = c(0.5, 0.2),
                               m = rep(as.integer(needed), 2)))
  upper2 <- stats::plogis(stats::qlogis(0.5) +
                            stats::qnorm(0.975) * sqrt(2 / needed))
  needed2 <- ceiling(1 + 0.5 * (upper2 / 0.05)^2)
  expect_lte(needed2, needed)
  expect_silent(out <- geoExposeR:::suggest_ndraws(rerun, ndraws = needed))
  expect_identical(out, as.integer(needed2))
  # A smaller target coefficient of variation needs more datasets
  expect_gt(
    suppressMessages(geoExposeR:::suggest_ndraws(results, 20, cv = 0.02)),
    needed
  )
})

test_that("suggest_ndraws allows for datasets that were not pooled", {
  # 85 of 100 datasets pooled: the rule needs 91 pooled datasets, so 100
  # imputed datasets are too few, and 91 * 100 / 85 are suggested
  results <- list(y = data.frame(term = c("5-10", "10+"), fmi = c(0.6, 0.5),
                                 m = c(85L, 85L)))
  upper <- stats::plogis(stats::qlogis(0.6) + stats::qnorm(0.975) * sqrt(2 / 85))
  needed <- ceiling(1 + 0.5 * (upper / 0.05)^2)
  expect_identical(needed, 91)
  expect_message(
    out <- geoExposeR:::suggest_ndraws(results, ndraws = 100),
    "pooled over 85 of the 100 imputed datasets. Run the analysis again with ndraws = 108, which allows"
  )
  expect_identical(out, 108L)
  # The suggestion is the largest over the terms, each with its own m: a term
  # with a smaller fmi but fewer pooled datasets can set it
  results <- list(y = data.frame(term = c("5-10", "10+"), fmi = c(0.5, 0.45),
                                 m = c(20L, 3L)))
  f <- function(fmi, m) {
    upper <- stats::plogis(stats::qlogis(fmi) + stats::qnorm(0.975) * sqrt(2 / m))
    ceiling(ceiling(1 + 0.5 * (upper / 0.05)^2) * 20 / m)
  }
  expect_message(
    out <- geoExposeR:::suggest_ndraws(results, ndraws = 20),
    "term '10\\+' \\(fmi 0.45"
  )
  expect_identical(out, as.integer(max(f(0.5, 20), f(0.45, 3))))
})

test_that("suggest_ndraws labels multinomial terms and skips unpooled ones", {
  results <- list(
    y = data.frame(
      y.level = c("b", "c"), term = c("10+", "10+"),
      fmi = c(0.1, 0.6), m = c(10L, 10L)
    )
  )
  expect_message(
    geoExposeR:::suggest_ndraws(results, ndraws = 10),
    "term 'c: 10\\+'"
  )
  # A single dataset, or an fmi that is not finite, gives no suggestion
  single <- list(y = data.frame(term = "10+", fmi = NA_real_, m = 1L))
  expect_silent(out <- geoExposeR:::suggest_ndraws(single, ndraws = 1))
  expect_identical(out, NA_integer_)
  expect_identical(
    geoExposeR:::suggest_ndraws(list(y = NULL), ndraws = 5),
    NA_integer_
  )
  expect_identical(
    geoExposeR:::suggest_ndraws(
      list(y = data.frame(term = "a", fmi = NaN, m = 4L)), ndraws = 4
    ),
    NA_integer_
  )
  # An fmi of 0 (no between-imputation variance and infinite df) needs 1
  zero <- list(y = data.frame(term = "a", fmi = 0, m = 4L))
  expect_identical(geoExposeR:::suggest_ndraws(zero, ndraws = 4), 1L)
})
