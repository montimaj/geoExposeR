# Statistical validation of the workflow for a fixed-effects linear model:
# each step of perform_sensitivity_analysis() is re-implemented independently
# here, from the formulas in the documentation (Eqs. 1-5 of the paper), and
# the package's pooled results are compared with that re-implementation.

# Inputs for 12 units with 20 health records each. Unit 1 is measured at 0,
# unit 2 has no measurement, and the others have a measured concentration.
workflow_inputs <- function(dir, seed = 404) {
  set.seed(seed)
  n_units <- 12
  ids <- sprintf("U%02d", seq_len(n_units))
  model_p <- matrix(stats::runif(3 * n_units, 0.05, 1), ncol = 3)
  model_p <- round(model_p / rowSums(model_p), 4)
  model_p[, 3] <- 1 - model_p[, 1] - model_p[, 2]
  conc <- round(stats::rlnorm(n_units, log(4), 0.8), 2)
  conc[1] <- 0
  conc[2] <- NA
  pwell <- round(stats::runif(n_units, 5, 60))
  prob_df <- data.frame(
    unit = ids, p1 = model_p[, 1], p2 = model_p[, 2], p3 = model_p[, 3],
    pop = 1000
  )
  conc_df <- data.frame(unit = ids, conc = conc, pwell = pwell)
  health <- data.frame(
    unit = rep(ids, each = 20),
    x = stats::rnorm(20 * n_units)
  )
  health$y <- 1 + 0.5 * health$x + stats::rnorm(nrow(health))
  files <- list(
    prob = file.path(dir, "prob.csv"),
    conc = file.path(dir, "conc.csv"),
    health = file.path(dir, "health.txt"),
    out = file.path(dir, "out")
  )
  data.table::fwrite(prob_df, files$prob)
  data.table::fwrite(conc_df, files$conc)
  data.table::fwrite(health, files$health, sep = "\t")
  list(files = files, prob = prob_df, conc = conc_df, health = health)
}

run_workflow <- function(inp, ndraws, seed, ...) {
  suppressMessages(perform_sensitivity_analysis(
    ndraws = ndraws,
    model_prob_csv = inp$files$prob,
    conc_data_csv = inp$files$conc,
    birth_data_txt = inp$files$health,
    regression_formula = "~ as.factor(ExposureLevel) + x",
    output_dir = inp$files$out,
    model_type = "fixed",
    targets = "y",
    id_col = "unit",
    record_id_col = "unit",
    prob_cols = c("p1", "p2", "p3"),
    pop_well_col = "pop",
    conc_raw_col = "conc",
    pwell_col = "pwell",
    seed = seed,
    ...
  ))
}

test_that("the pipeline matches an independent implementation of each step", {
  dir <- tempfile("workflow_")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  inp <- workflow_inputs(dir)
  ndraws <- 8
  seed <- 2718
  cat_label <- c("<5", "5-10", "10+")
  expect_warning(
    res <- run_workflow(inp, ndraws, seed)$y,
    "model_type = \"fixed\": 12 of 12 exposure units"
  )

  # Eq. (1): lognormal category probabilities of the measured concentration,
  # median concentration + 0.1, sdlog 1
  meanlog <- log(inp$conc$conc + 0.1)
  cdf <- function(q) stats::pnorm((log(q) - meanlog) / 1)
  p_meas <- cbind(cdf(5), cdf(10) - cdf(5), 1 - cdf(10))
  # Eq. (2): weighted by the private-well share; a unit without a measurement
  # uses the modeled probabilities alone
  w <- inp$conc$pwell / 100
  p_model <- as.matrix(inp$prob[, c("p1", "p2", "p3")])
  p_comb <- w * p_model + (1 - w) * p_meas
  p_comb[is.na(inp$conc$conc), ] <- p_model[is.na(inp$conc$conc), ]
  # Draws: ndraws categories per unit, in file order, after set.seed(seed)
  set.seed(seed)
  draws <- t(apply(p_comb, 1, function(p) {
    sample.int(3, ndraws, replace = TRUE, prob = p / sum(p))
  }))
  # One linear model per imputed dataset. As documented, a dataset without
  # the reference category or with a single category is skipped, and a
  # category drawn for no record is pooled over the datasets that have it.
  unit_row <- match(inp$health$unit, inp$prob$unit)
  fits <- list()
  for (j in seq_len(ndraws)) {
    d <- inp$health
    d$ExposureLevel <- factor(cat_label[draws[unit_row, j]], levels = cat_label)
    present <- unique(as.character(d$ExposureLevel))
    if (length(present) < 2 || !"<5" %in% present) next
    fits[[length(fits) + 1]] <- stats::lm(y ~ ExposureLevel + x, data = d)
  }
  expect_gt(length(fits), 1)
  # Eqs. (4)-(5): Rubin's rules, checked with mice::pool.scalar()
  for (k in 2:3) {
    term <- paste0("ExposureLevel", cat_label[k])
    has <- vapply(fits, function(f) !is.na(stats::coef(f)[term]), logical(1))
    expect_gt(sum(has), 1)
    est <- vapply(fits[has], function(f) stats::coef(f)[[term]], numeric(1))
    se <- vapply(fits[has], function(f) sqrt(stats::vcov(f)[term, term]),
                 numeric(1))
    pooled <- mice::pool.scalar(Q = est, U = se^2, n = Inf, rule = "rubin1987")
    nu <- min(fits[[1]]$df.residual, pooled$df)
    row <- res[res$term == cat_label[k], ]
    expect_equal(row$q.mi, pooled$qbar, tolerance = 1e-10)
    expect_equal(row$se.mi, sqrt(pooled$t), tolerance = 1e-10)
    expect_equal(row$ubar, pooled$ubar, tolerance = 1e-10)
    expect_equal(row$b, pooled$b, tolerance = 1e-10)
    expect_equal(row$riv, pooled$r, tolerance = 1e-10)
    expect_equal(row$df, nu, tolerance = 1e-10)
    expect_equal(row$fmi, (pooled$r + 2 / (nu + 3)) / (pooled$r + 1),
                 tolerance = 1e-10)
    expect_equal(
      c(row$conf.low, row$conf.high),
      pooled$qbar + c(-1, 1) * stats::qt(0.975, nu) * sqrt(pooled$t),
      tolerance = 1e-10
    )
    expect_equal(
      row$p.value,
      2 * stats::pt(abs(pooled$qbar / sqrt(pooled$t)), nu, lower.tail = FALSE),
      tolerance = 1e-10
    )
    expect_identical(row$m, sum(has))
  }
})

test_that("drawn categories follow the combined probabilities", {
  births <- data.frame(FIPS = c("A", "B"), y = 1:2)
  probs <- rbind(c(0.2, 0.3, 0.5), c(0.05, 0.9, 0.05))
  set.seed(99)
  ndraws <- 5000
  datasets <- geoExposeR:::impute_exposure(
    datmatx_prob = data.frame(GEOID10 = c("A", "B")),
    rasterprob_combined = probs,
    cellpop = c(1, 1),
    births = births,
    ndraws = ndraws,
    cat_label = c("<5", "5-10", "10+"),
    id_col = "GEOID10",
    record_id_col = "FIPS",
    exposure_level_col = "ExposureLevel",
    apply_imputation_fallback = FALSE
  )
  for (u in 1:2) {
    drawn <- vapply(datasets, function(d) {
      as.integer(d$ExposureLevel[d$FIPS == c("A", "B")[u]])
    }, integer(1))
    freq <- tabulate(drawn, 3) / ndraws
    # Within 4 binomial standard errors of each probability
    expect_true(all(abs(freq - probs[u, ]) <
                      4 * sqrt(probs[u, ] * (1 - probs[u, ]) / ndraws)))
  }
})

test_that("known exposures give the complete-data fit, with no imputation variance", {
  dir <- tempfile("workflow_known_")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  inp <- workflow_inputs(dir)
  # Every unit certain of its category: modeled probabilities of 0 and 1, all
  # private wells, no measurement
  known <- rep(1:3, length.out = nrow(inp$prob))
  one_hot <- diag(3)[known, ]
  inp$prob[, c("p1", "p2", "p3")] <- one_hot
  inp$conc$conc <- NA
  inp$conc$pwell <- 100
  data.table::fwrite(inp$prob, inp$files$prob)
  data.table::fwrite(inp$conc, inp$files$conc)
  res <- suppressWarnings(run_workflow(inp, ndraws = 5, seed = 1))$y
  d <- inp$health
  d$ExposureLevel <- factor(
    c("<5", "5-10", "10+")[known[match(d$unit, inp$prob$unit)]],
    levels = c("<5", "5-10", "10+")
  )
  fit <- stats::lm(y ~ ExposureLevel + x, data = d)
  ct <- summary(fit)$coefficients[c("ExposureLevel5-10", "ExposureLevel10+"), ]
  expect_equal(res$q.mi, unname(ct[, "Estimate"]), tolerance = 1e-12)
  expect_equal(res$se.mi, unname(ct[, "Std. Error"]), tolerance = 1e-12)
  expect_equal(res$b, c(0, 0))
  expect_equal(res$df, rep(fit$df.residual, 2))
  expect_equal(res$fmi, rep(2 / (fit$df.residual + 3), 2))
  expect_equal(res$p.value, unname(ct[, "Pr(>|t|)"]), tolerance = 1e-12)
})

test_that("streaming and stacked fitting give identical pooled results", {
  dir <- tempfile("workflow_stream_")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  inp <- workflow_inputs(dir)
  seed <- 31
  res <- suppressWarnings(run_workflow(inp, ndraws = 6, seed = seed))$y
  # The same draws, built as stacked datasets and fitted by
  # regression_analysis()
  exposure <- suppressMessages(geoExposeR:::load_and_process_exposure_data(
    model_prob_csv = inp$files$prob, conc_data_csv = inp$files$conc,
    prob_cols = c("p1", "p2", "p3"), pop_well_col = "pop",
    conc_mean_col = "conc_meanlog", conc_sd_col = "conc_sdlog",
    conc_raw_col = "conc", pwell_col = "pwell", id_col = "unit",
    conc_cutoffs = c(5, 10)
  ))
  births <- geoExposeR:::load_and_process_birth_data(
    inp$files$health, NULL, NULL, "unit"
  )
  set.seed(seed)
  datasets <- geoExposeR:::impute_exposure(
    exposure$datmatx_prob, exposure$rasterprob_combined, exposure$cellpop,
    births, 6, c("<5", "5-10", "10+"), "unit", "unit", "ExposureLevel", TRUE
  )
  stacked <- data.table::rbindlist(datasets, idcol = ".id")
  out <- file.path(dir, "stacked")
  dir.create(out)
  ref <- suppressMessages(geoExposeR:::regression_analysis(
    stacked, "y", c("5-10", "10+"), "ExposureLevel",
    "~ as.factor(ExposureLevel) + x", out, model_type = "fixed"
  ))$y
  expect_identical(res, ref)
})

test_that("text and coded categorical targets give the same pooled results", {
  dir <- tempfile("workflow_categorical_")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  inp <- workflow_inputs(dir)
  # A binary outcome as text and as 0/1, and a three-category outcome as text
  # and as the integer codes 1 to 3, which sort like the text
  h <- inp$health
  h$event <- ifelse(h$y > 1, "yes", "no")
  h$event01 <- as.integer(h$y > 1)
  stage <- findInterval(h$y, stats::quantile(h$y, c(1, 2) / 3)) + 1L
  h$stage <- c("a", "b", "c")[stage]
  h$stage123 <- stage
  data.table::fwrite(h, inp$files$health, sep = "\t")
  run <- function(target, family) {
    suppressWarnings(suppressMessages(perform_sensitivity_analysis(
      ndraws = 4,
      model_prob_csv = inp$files$prob,
      conc_data_csv = inp$files$conc,
      birth_data_txt = inp$files$health,
      regression_formula = "~ as.factor(ExposureLevel) + x",
      output_dir = file.path(dir, target),
      model_type = "fixed",
      model_family = family,
      targets = target,
      id_col = "unit",
      record_id_col = "unit",
      prob_cols = c("p1", "p2", "p3"),
      pop_well_col = "pop",
      conc_raw_col = "conc",
      pwell_col = "pwell",
      seed = 8
    )))[[target]]
  }
  cols <- c("q.mi", "se.mi", "df", "m", "fmi")
  # Text targets are converted to factors with the same levels in every
  # imputed dataset, so they give the results of the coded targets
  text_bin <- run("event", "binomial")
  expect_true(all(is.finite(text_bin$q.mi)))
  expect_equal(text_bin[, cols], run("event01", "binomial")[, cols],
               tolerance = 1e-8)
  text_multi <- run("stage", "multinomial")
  coded_multi <- run("stage123", "multinomial")
  expect_identical(unique(as.character(text_multi$y.level)), c("b", "c"))
  expect_identical(unique(as.character(coded_multi$y.level)), c("2", "3"))
  expect_equal(text_multi[, cols], coded_multi[, cols], tolerance = 1e-6)
})

test_that("an analysis with too few imputed datasets suggests more", {
  dir <- tempfile("workflow_suggest_")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  inp <- workflow_inputs(dir)
  msgs <- character(0)
  res <- withCallingHandlers(
    suppressWarnings(perform_sensitivity_analysis(
      ndraws = 4,
      model_prob_csv = inp$files$prob,
      conc_data_csv = inp$files$conc,
      birth_data_txt = inp$files$health,
      regression_formula = "~ as.factor(ExposureLevel) + x + (1 | unit)",
      output_dir = inp$files$out,
      targets = "y",
      id_col = "unit",
      record_id_col = "unit",
      prob_cols = c("p1", "p2", "p3"),
      pop_well_col = "pop",
      conc_raw_col = "conc",
      pwell_col = "pwell",
      seed = 5
    )),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  hint <- grep("Run the analysis again with ndraws", msgs, value = TRUE)
  expect_length(hint, 1)
  suggested <- as.integer(sub(".*with ndraws = ([0-9]+).*", "\\1", hint))
  r <- res$y
  upper <- stats::plogis(stats::qlogis(r$fmi) + stats::qnorm(0.975) * sqrt(2 / r$m))
  needed <- ceiling(1 + 0.5 * (upper / 0.05)^2)
  expect_identical(suggested, as.integer(max(ceiling(needed * 4 / r$m))))
  expect_gt(suggested, 4)
})

test_that("the example data installed with the package run end to end", {
  d <- system.file("extdata", package = "geoExposeR")
  files <- file.path(d, c("prob_dom.csv", "conc_dom.csv", "Demographics_dom.txt"))
  expect_true(all(file.exists(files)))
  out <- tempfile("extdata_")
  on.exit(unlink(out, recursive = TRUE), add = TRUE)
  res <- suppressMessages(perform_sensitivity_analysis(
    ndraws = 3,
    model_prob_csv = files[1],
    conc_data_csv = files[2],
    birth_data_txt = files[3],
    regression_formula = "~ as.factor(ExposureLevel) + (1 | id)",
    targets = "SBP",
    output_dir = out,
    id_col = "id",
    record_id_col = "id",
    prob_cols = c("RFCprobC1", "RFCprobC2", "RFCprobC3"),
    pop_well_col = "pub_water_pop",
    conc_raw_col = "weighted_as20062008",
    pwell_col = "Dom_Pop_Percent",
    seed = 12345
  ))
  expect_identical(as.character(res$SBP$term), c("5-10", "10+"))
  expect_true(all(is.finite(res$SBP$q.mi)))
  expect_true(file.exists(file.path(out, "SBP_pooled_results.csv")))
})
