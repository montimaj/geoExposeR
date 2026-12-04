#' Perform Sensitivity Analysis for Environmental Exposure
#'
#' @description
#' This function performs a sensitivity analysis to assess the impact of
#' environmental exposure on specified health outcomes. It integrates modeled
#' probability data and measured concentration data to create a probabilistic
#' exposure model, weighted by the proportion of the population using each
#' source. It then uses multiple imputation to generate a series of datasets
#' with imputed exposure levels, fits the regression model to each of them,
#' and pools the exposure effects with Rubin's rules.
#'
#' The imputed datasets are processed one at a time: each is built, its
#' covariates imputed (if `impute_vars` is set) and every target's model
#' fitted before the next one is built, and only the exposure coefficients of
#' each fit are kept. Memory use therefore grows with `ndraws` only through
#' the drawn categories (one integer per exposure unit and draw) and those
#' coefficients.
#'
#' @param ndraws An integer specifying the number of imputed datasets to
#'   generate. Because every record's exposure is imputed, the fraction of
#'   missing information (the `fmi` column of the results) is often large, and
#'   more imputations are needed for stable standard errors than in typical
#'   missing-data problems: a message suggests a number, from von Hippel's
#'   (2020) quadratic rule, when the results call for more (see Value).
#' @param model_prob_csv A file path to the CSV containing modeled multinomial
#'   probabilities of exposure levels (e.g., from predictive models).
#' @param conc_data_csv A file path to the CSV containing measured concentration
#'   lognormal parameters and the percentage of private well users.
#' @param birth_data_txt A file path to the health (birth) data: a delimited
#'   text file (`.txt` or `.csv`) with one record per row. The columns loaded
#'   from it (see `columns_to_select`) must not include one named
#'   `exposure_level_col` or `.id`, which the analysis creates.
#' @param regression_formula Required. A one-sided formula for the right-hand
#'   side of the regression model, as a string (e.g.
#'   `"~ as.factor(ExposureLevel) + MAGE_R + (1 | FIPS)"`) or a formula object;
#'   each variable in `targets` is used as the response (a formula object's
#'   response, if any, is replaced). The formula must include the exposure
#'   written as `as.factor(<exposure_level_col>)` (not `factor()` or the bare
#'   column name), because the pooled exposure effects are read from the
#'   coefficients of that term, and it must keep the intercept (no `- 1` or
#'   `+ 0`), because those effects are contrasts with `drop_cat_label_ref`.
#'   For fixed-effects models (`model_type = "fixed"`) the formula must
#'   not contain random-effects terms; for random- and mixed-effects models it
#'   must contain at least one random-effects term such as `(1 | group)`.
#' @param output_dir A file path to the directory where output files will be
#'   saved.
#' @param model_type A character string selecting the effects structure of the
#'   regression model. Use a random intercept for the exposure units, such as
#'   `(1 | <record_id_col>)` with `"mixed"` or `"random"`, whenever units have
#'   several health records: they share one imputed exposure, so a `"fixed"`
#'   model, which treats them as independent, can understate the standard
#'   errors (a warning says so). One of:
#'   \itemize{
#'     \item `"mixed"` (default) - fixed effects plus random effects, fitted
#'       with [lme4::lmer()] (linear) or [lme4::glmer()] (non-linear).
#'     \item `"random"` - random-intercept-only models, fitted with
#'       [lme4::lmer()] / [lme4::glmer()]. Every random term must be an
#'       intercept, e.g. `(1 | group)`.
#'     \item `"fixed"` - no random effects, fitted with [stats::lm()] (linear)
#'       or [stats::glm()] (non-linear).
#'   }
#' @param model_family The error distribution and link for non-linear
#'   (generalized) models. Accepts `NULL` (default; a linear/Gaussian model), a
#'   family name such as `"binomial"` or `"poisson"`, the special value
#'   `"multinomial"`, a [stats::family()] object, or a family-generating
#'   function. When non-`NULL`, generalized models are fitted ([stats::glm()]
#'   for `model_type = "fixed"`, otherwise [lme4::glmer()]). Use
#'   `"multinomial"` for multi-level categorical outcomes (fitted with
#'   [nnet::multinom()] for `model_type = "fixed"`, or [mclogit::mblogit()] for
#'   `"random"`/`"mixed"`); the pooled results gain a `y.level` column
#'   identifying the outcome category. Character outcomes are converted to
#'   factors for `"binomial"` and `"quasibinomial"` models, and any outcome
#'   that is not a factor (character, integer or logical) is converted for
#'   `"multinomial"`. The first level, in alphabetical order for text, is the
#'   reference category. A binomial outcome with more than two categories among
#'   the records used is an error.
#' @param targets A character vector of the dependent variables (health
#'   outcomes) for the regression analysis: columns of the health data.
#'   Defaults to c("OEGEST", "BWT").
#' @param impute_vars A character vector of column names to be imputed using
#'   MICE. If NULL, no additional imputation is performed. Defaults to NULL.
#' @param cat_label A character vector of labels for the exposure
#'   concentration categories, one per column of `prob_cols`, in the same
#'   order. Defaults to c("<5", "5-10", "10+").
#' @param drop_cat_label_ref A single label from `cat_label`: the reference
#'   category of the exposure contrasts in the regression. Defaults to "<5".
#' @param columns_to_select A character vector of column names to be selected
#'   from the birth data. If NULL, all columns are used. `record_id_col` and
#'   `rucc_col` (if set) are always kept; the selection must include the
#'   targets and the variables of `regression_formula`. A column of the file
#'   named `exposure_level_col` or `.id` can be left out this way.
#' @param rucc_col A character string specifying the column name for the
#'   Rural-Urban Continuum Code. When set, a logical column `rural`
#'   (`RUCC > 3`, the nonmetro codes 4 to 9) is added to the health data, for
#'   use in `regression_formula`. Defaults to NULL.
#' @param id_col A character string specifying the column name for the
#'   Geographic Identifier in the exposure data. Supports any identifier format
#'   including county FIPS codes, census tract IDs, ZIP codes, or participant-
#'   specific IDs. The only requirement is that identifiers match between
#'   datasets. Defaults to "GEOID10".
#' @param prob_cols A character vector of column names from the probability data
#'   for the exposure probability categories, from the lowest to the highest
#'   concentration category. The values must be probabilities between 0 and 1.
#'   Defaults to c("prob_C1", "prob_C2", "prob_C3").
#' @param conc_cutoffs A numeric vector of cutoffs for categorizing exposure
#'   levels based on concentration data, with one value fewer than `prob_cols`.
#'   If NULL, a fixed scheme is chosen from the number of probability columns:
#'   c(5) for 2 categories, c(5, 10) for 3, c(2.5, 5, 10) for 4,
#'   c(1, 5, 10, 20) for 5, c(1, 3, 5, 10, 20) for 6, c(1, 2.5, 5, 7.5, 10, 20)
#'   for 7, and logarithmically spaced values from 0.5 to 50 for more. These
#'   are arsenic concentrations in micrograms per liter, so give cutoffs
#'   explicitly for other contaminants, and a `cat_label` of matching length.
#'   Defaults to c(5, 10).
#' @param pop_well_col A character string specifying the column name from the
#'   probability data for the population of well users. Defaults to "Wells_2010".
#'   It weights the rows that share an `id_col` value (for example the raster
#'   cells of one county) when their probabilities are averaged, so it has no
#'   effect for a unit with a single row; the column is required all the same.
#'   The values must not be negative (missing values are allowed). For a unit
#'   with several rows, the concentration data must repeat the unit's row once
#'   for each of its probability rows, in the same order.
#' @param record_id_col A character string specifying the column name for
#'   the geographic/participant identifier in the health data. Supports any
#'   identifier format (FIPS codes, census tracts, ZIP codes, participant IDs).
#'   Must have matching values with `id_col` in the exposure data.
#'   Defaults to "FIPS".
#' @param exposure_level_col A character string for the name of the imputed exposure
#'   level column. Defaults to "ExposureLevel". The health data must not
#'   already contain a column of this name, unless `columns_to_select` leaves
#'   it out, and `regression_formula` must include it as
#'   `as.factor(<exposure_level_col>)`.
#' @param conc_mean_col A character string for the column name of the
#'   concentration lognormal meanlog parameter. Defaults to "conc_meanlog".
#'   If this column doesn't exist and `conc_raw_col` is provided, it will
#'   be calculated automatically.
#' @param conc_sd_col A character string for the column name of the
#'   concentration lognormal sdlog parameter. Defaults to "conc_sdlog".
#'   If this column doesn't exist, `default_sdlog` will be used.
#' @param conc_raw_col A character string for the column name of raw
#'   concentration values (in measurement units). If provided and the
#'   meanlog/sdlog columns don't exist, lognormal parameters will be calculated
#'   automatically as: meanlog = log(max(concentration + 0.1,
#'   min_concentration)), sdlog = default_sdlog. A concentration of 0 (for
#'   example a non-detect recorded as 0) is a measurement, not a missing value:
#'   with the default `min_concentration` it gives meanlog = log(0.1), so
#'   nearly all of the unit's measured probability falls in the lowest
#'   category. Missing or negative concentrations give no meanlog, so those
#'   units use the modeled probabilities alone; negative values also raise a
#'   warning. The column must be numeric: replace non-detect codes such as "<1"
#'   or "ND" with numbers (for example 0 or half the detection limit) before
#'   the analysis. Defaults to NULL.
#' @param default_sdlog A numeric value for the default lognormal sdlog
#'   when the sdlog column is not provided. Defaults to 1.0, a geometric
#'   standard deviation of e (about 2.7), so that a unit's middle 95% of
#'   concentrations spans about a 50-fold range around its measured value.
#'   It is an assumption, not an estimate: supply `conc_sd_col` when the
#'   variability of the measurements is known, and repeat the analysis with
#'   other values (for example 0.5 and 1.5) to see how much the results
#'   depend on it.
#' @param min_concentration Floor, in concentration units, of the lognormal
#'   median of a raw concentration (`conc_raw_col`): meanlog =
#'   log(max(concentration + 0.1, min_concentration)). The default, 0.1,
#'   gives a measured 0 a median of 0.1 and changes no other value; a smaller
#'   floor changes nothing either. Set it, for example, to half the detection
#'   or reporting limit, to give non-detects recorded as 0 that median,
#'   together with any value whose median (concentration + 0.1) is below it.
#'   Not used for lognormal parameters supplied in `conc_mean_col` (see
#'   [prepare_conc_data()], whose own `min_concentration` floors unit means).
#' @param pwell_col A character string for the column name of the
#'   percentage of private well users, from 0 to 100 (a 0-1 fraction must be
#'   multiplied by 100). It weights the modeled probabilities (private wells)
#'   against the measured ones (public supply). Defaults to
#'   "PWELL_private_pct".
#' @param seed A single whole number for setting the random number generator
#'   seed for reproducibility. Defaults to 12345. The exposure categories are
#'   drawn after `set.seed(seed)`, and the [mice::mice()] call of exposure
#'   draw `j` is seeded with `seed + j - 1`, so each draw gets its own
#'   covariate imputation and Rubin's rules propagate the uncertainty of the
#'   covariate imputation along with that of the exposure.
#' @param mice_m An integer passed to [mice::mice()] as `m`. Covariates are
#'   imputed once per exposure draw, from the first of the `mice_m` completed
#'   datasets, so values above 1 add run time but no additional imputations:
#'   the number of imputations is `ndraws`. Defaults to 1.
#' @param mice_maxit An integer for the maximum number of iterations for mice.
#'   Defaults to 5.
#' @param mice_method A character string specifying the imputation method for
#'   covariates: one of "pmm" (predictive mean matching, the default),
#'   "logreg", "polyreg", "polr", "mean", "norm", "norm.nob", "norm.boot" or
#'   "norm.predict". It is used for the variables of `impute_vars`; other
#'   incomplete predictors are imputed alongside them with mice's default
#'   method for their type. "mean" and "norm.predict" are deterministic, so
#'   they do not propagate the uncertainty of the covariate imputation (a
#'   warning says so).
#' @param mice_covs A character vector of column names of the health data to
#'   be used as predictors when imputing `impute_vars`, or NULL (the default)
#'   for the variables of the analysis model: the targets, the imputed
#'   exposure (`exposure_level_col`) and the other variables of the
#'   fixed-effects part of `regression_formula`, without `record_id_col`.
#'   Including the outcome and the exposure keeps the covariate imputation
#'   consistent with the analysis model. Names absent from the data are
#'   ignored, and a variable is not imputed (with a warning) when none of them
#'   is present.
#' @param apply_imputation_fallback Logical indicating whether to apply fallback
#'  imputation for missing exposure levels. The fallback fills missing
#'  values with the most common category in the respective dataset (a tie
#'  goes to the category that comes first in `cat_label`). If enabled, this
#'  fallback will be applied to any missing exposure levels after the initial
#'  imputation step. Otherwise, it will remove any rows with missing exposure
#'  levels.
#' @param format_ids Logical indicating whether to apply smart identifier
#'   formatting to `id_col` and `record_id_col`. If TRUE (default), each
#'   numeric identifier is formatted on its own: a whole number from 1 to
#'   99999 is zero-padded to 5 digits (FIPS code 6001 becomes "06001"), any
#'   other number is written in full without scientific notation, and NA stays
#'   NA. Character identifiers (alphanumeric codes such as participant IDs)
#'   are used as they are. Set to FALSE to skip formatting and use identifiers
#'   as-is (converted to character). Records are matched to exposure units on
#'   the resulting text; a numeric code longer than 5 digits (such as a census
#'   tract) has lost any leading zero when read, so it matches only if both
#'   files write it the same way.
#'
#' @return A named list with one element per target. Each element is a data
#'   frame of the pooled regression results for the exposure terms, also
#'   written to `<target>_pooled_results.csv` in `output_dir`, or NULL (with a
#'   warning) when no exposure term was estimated for that target. That
#'   happens when the exposure terms are aliased: all records of a unit share
#'   its imputed exposure, so a unit-level term in `regression_formula`, such
#'   as `as.factor(<record_id_col>)`, is collinear with them. The columns are
#'   `term` (the exposure category), `q.mi` (pooled estimate), `se.mi`
#'   (pooled standard error), `statistic`, `conf.low` and `conf.high` (95%
#'   confidence limits), `p.value`, `df` (degrees of freedom of the t
#'   reference distribution), `m` (number of imputed datasets pooled for the
#'   term), `ubar` and `b` (within- and between-imputation variances), `riv`
#'   (relative increase in variance due to the imputation) and `fmi`
#'   (fraction of missing information), plus `y.level` for multinomial
#'   models. An imputed dataset is skipped, with a warning, when the records
#'   the model uses there fall in fewer than two exposure categories or
#'   include none in the reference category, so that every pooled coefficient
#'   is the same contrast with `drop_cat_label_ref`; a term estimable in only
#'   some datasets is pooled over those, with a warning, and `m` shows how
#'   many. A term estimable in only one dataset (`m` = 1 with `ndraws` > 1)
#'   is reported from that dataset alone, without between-imputation
#'   variance, so its standard error and p-value treat the imputed exposure
#'   as known; increase `ndraws` then.
#'
#'   When the standard errors would vary noticeably between analyses with
#'   different seeds, a message suggests a larger `ndraws`, from von Hippel's
#'   (2020) two-stage quadratic rule: a term needs
#'   \eqn{1 + \frac{1}{2}(F / 0.05)^2} pooled datasets, where \eqn{F} is the
#'   upper 95% confidence limit of its `fmi`,
#'   \eqn{\mathrm{logit}^{-1}(\mathrm{logit}(\mathit{fmi}) + 1.96\sqrt{2/m})}.
#'   That many give the standard errors a coefficient of variation of about
#'   5% across seeds. A term pooled over only `m` of the `ndraws` datasets
#'   needs `ndraws / m` times as many imputed datasets, and the suggestion is
#'   the largest over the targets and terms. When the message appears, run
#'   the analysis again with the suggested `ndraws`.
#'
#' @examples
#' # The simulated arsenic example of the paper, installed with the package:
#' # three-category arsenic probabilities and measured concentrations for 50
#' # counties, and systolic blood pressure (SBP) for 396 individuals
#' d <- system.file("extdata", package = "geoExposeR")
#' res <- perform_sensitivity_analysis(
#'   ndraws = 5,
#'   model_prob_csv = file.path(d, "prob_dom.csv"),
#'   conc_data_csv = file.path(d, "conc_dom.csv"),
#'   birth_data_txt = file.path(d, "Demographics_dom.txt"),
#'   regression_formula = "~ as.factor(ExposureLevel) + (1 | id)",
#'   targets = "SBP",
#'   output_dir = file.path(tempdir(), "geoExposeR_example"),
#'   id_col = "id",
#'   record_id_col = "id",
#'   prob_cols = c("RFCprobC1", "RFCprobC2", "RFCprobC3"),
#'   pop_well_col = "pub_water_pop",
#'   conc_raw_col = "weighted_as20062008",
#'   pwell_col = "Dom_Pop_Percent",
#'   seed = 12345
#' )
#' # Five imputations are too few for stable standard errors here: a message
#' # suggests a larger ndraws
#' res$SBP
#'
#' \dontrun{
#' # Basic usage with minimal parameters
#' results <- perform_sensitivity_analysis(
#'   ndraws = 10,
#'   model_prob_csv = "prob_model_data.csv",
#'   conc_data_csv = "conc_measured_data.csv",
#'   birth_data_txt = "birth_outcomes.txt",
#'   regression_formula = "~ as.factor(ExposureLevel) + maternal_age + (1|county)",
#'   output_dir = "results/",
#'   targets = c("birth_weight", "gestational_age")
#' )
#'
#' # Advanced usage with custom parameters and MICE imputation
#' results <- perform_sensitivity_analysis(
#'   ndraws = 100,
#'   model_prob_csv = "data/prob_data.csv",
#'   conc_data_csv = "data/conc_data.csv",
#'   birth_data_txt = "data/births.txt",
#'   regression_formula = "~ as.factor(ExposureLevel) + MAGE_R + rural + (1|FIPS)",
#'   output_dir = "sensitivity_results/",
#'   targets = c("OEGEST", "BWT"),
#'   rucc_col = "RUCC_2013", # adds the column rural = RUCC_2013 > 3
#'   impute_vars = c("MAGE_R", "education"),
#'   mice_covs = c("OEGEST", "BWT"),
#'   mice_maxit = 10,
#'   seed = 42
#' )
#'
#' # Linear fixed-effects model (ordinary least squares, no random effects)
#' results <- perform_sensitivity_analysis(
#'   ndraws = 10,
#'   model_prob_csv = "data/prob_data.csv",
#'   conc_data_csv = "data/conc_data.csv",
#'   birth_data_txt = "data/births.txt",
#'   regression_formula = "~ as.factor(ExposureLevel) + MAGE_R",
#'   output_dir = "results_fixed/",
#'   model_type = "fixed"
#' )
#'
#' # Linear random-intercept model
#' results <- perform_sensitivity_analysis(
#'   ndraws = 10,
#'   model_prob_csv = "data/prob_data.csv",
#'   conc_data_csv = "data/conc_data.csv",
#'   birth_data_txt = "data/births.txt",
#'   regression_formula = "~ as.factor(ExposureLevel) + (1 | FIPS)",
#'   output_dir = "results_random/",
#'   model_type = "random"
#' )
#'
#' # Non-linear (logistic) mixed-effects model for a binary outcome
#' results <- perform_sensitivity_analysis(
#'   ndraws = 10,
#'   model_prob_csv = "data/prob_data.csv",
#'   conc_data_csv = "data/conc_data.csv",
#'   birth_data_txt = "data/births.txt",
#'   regression_formula = "~ as.factor(ExposureLevel) + MAGE_R + (1 | FIPS)",
#'   output_dir = "results_logistic/",
#'   targets = "preterm",
#'   model_type = "mixed",
#'   model_family = "binomial"
#' )
#' }
#'
#' @export
perform_sensitivity_analysis <- function(
  ndraws = 10,
  model_prob_csv = NULL,
  conc_data_csv = NULL,
  birth_data_txt = NULL,
  regression_formula = NULL,
  output_dir = "sensitivity_results/",
  model_type = "mixed",
  model_family = NULL,
  targets = c("OEGEST", "BWT"),
  impute_vars = NULL,
  cat_label = c("<5", "5-10", "10+"),
  drop_cat_label_ref = c("<5"),
  columns_to_select = NULL,
  rucc_col = NULL,
  id_col = "GEOID10",
  prob_cols = c("prob_C1", "prob_C2", "prob_C3"),
  conc_cutoffs = c(5, 10),
  pop_well_col = "Wells_2010",
  record_id_col = "FIPS",
  exposure_level_col = "ExposureLevel",
  conc_mean_col = "conc_meanlog",
  conc_sd_col = "conc_sdlog",
  conc_raw_col = NULL,
  default_sdlog = 1.0,
  min_concentration = 0.1,
  pwell_col = "PWELL_private_pct",
  seed = 12345,
  mice_m = 1,
  mice_maxit = 5,
  mice_method = "pmm",
  mice_covs = NULL,
  apply_imputation_fallback = TRUE,
  format_ids = TRUE
) {

  # --- 0. Validate all input parameters ---
  validate_all_inputs(
    birth_data_txt = birth_data_txt,
    model_prob_csv = model_prob_csv,
    conc_data_csv = conc_data_csv,
    ndraws = ndraws,
    regression_formula = regression_formula,
    model_type = model_type,
    model_family = model_family,
    targets = targets,
    impute_vars = impute_vars,
    output_dir = output_dir,
    mice_m = mice_m,
    mice_maxit = mice_maxit,
    mice_method = mice_method,
    conc_mean_col = conc_mean_col,
    conc_sd_col = conc_sd_col,
    conc_raw_col = conc_raw_col,
    default_sdlog = default_sdlog,
    min_concentration = min_concentration,
    seed = seed,
    cat_label = cat_label,
    exposure_level_col = exposure_level_col,
    drop_cat_label_ref = drop_cat_label_ref,
    conc_cutoffs = conc_cutoffs,
    columns_to_select = columns_to_select,
    rucc_col = rucc_col,
    id_col = id_col,
    prob_cols = prob_cols,
    pop_well_col = pop_well_col,
    record_id_col = record_id_col,
    pwell_col = pwell_col,
    mice_covs = mice_covs,
    apply_imputation_fallback = apply_imputation_fallback,
    format_ids = format_ids
  )
  # validate_all_inputs() skips the checks of a NULL argument; the analysis
  # cannot run without these
  validate_required_inputs(
    ndraws = ndraws,
    regression_formula = regression_formula,
    output_dir = output_dir,
    targets = targets,
    cat_label = cat_label,
    drop_cat_label_ref = drop_cat_label_ref,
    id_col = id_col,
    prob_cols = prob_cols,
    pop_well_col = pop_well_col,
    record_id_col = record_id_col,
    exposure_level_col = exposure_level_col,
    conc_mean_col = conc_mean_col,
    conc_sd_col = conc_sd_col,
    pwell_col = pwell_col,
    seed = seed,
    mice_m = mice_m,
    mice_maxit = mice_maxit
  )

  set.seed(seed)
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }

  # --- 1. Load and Process Exposure Data ---
  exposure_data <- load_and_process_exposure_data(
    model_prob_csv = model_prob_csv,
    conc_data_csv = conc_data_csv,
    prob_cols = prob_cols,
    pop_well_col = pop_well_col,
    conc_mean_col = conc_mean_col,
    conc_sd_col = conc_sd_col,
    conc_raw_col = conc_raw_col,
    default_sdlog = default_sdlog,
    pwell_col = pwell_col,
    id_col = id_col,
    conc_cutoffs = conc_cutoffs,
    format_ids = format_ids,
    min_concentration = min_concentration
  )

  # --- 2. Load and Process Birth Data ---
  births <- load_and_process_birth_data(
    birth_data_txt = birth_data_txt,
    columns_to_select = columns_to_select,
    rucc_col = rucc_col,
    record_id_col = record_id_col,
    format_ids = format_ids
  )
  # Every target must be a column of the loaded health data
  missing_targets <- setdiff(targets, names(births))
  if (length(missing_targets) > 0) {
    stop(
      "Target variables not found in data: ",
      paste(missing_targets, collapse = ", "),
      call. = FALSE
    )
  }

  # --- 3. Multiple Imputation: draw every unit's exposure categories ---
  exposure_draws <- draw_exposure_categories(
    datmatx_prob = exposure_data$datmatx_prob,
    rasterprob_combined = exposure_data$rasterprob_combined,
    cellpop = exposure_data$cellpop,
    births = births,
    ndraws = ndraws,
    cat_label = cat_label,
    id_col = id_col,
    record_id_col = record_id_col,
    apply_imputation_fallback = apply_imputation_fallback
  )
  # A fixed-effects model treats the records of a unit, which share one
  # imputed exposure, as independent. Only records matched to an exposure
  # unit with valid probabilities count.
  if (model_type == "fixed") {
    warn_shared_exposure_units(births[exposure_draws$matched, ], record_id_col)
  }
  if (!is.null(impute_vars)) {
    missing_vars <- setdiff(impute_vars, names(births))
    if (length(missing_vars) > 0) {
      stop(
        "Variables not found in birth data: ",
        paste(missing_vars, collapse = ", ")
      )
    }
    # By default, the covariates are imputed from the variables of the
    # analysis model: the targets, the imputed exposure and the other
    # fixed-effects variables
    if (mice_method %in% c("mean", "norm.predict")) {
      warning(
        "mice_method = \"", mice_method, "\" is deterministic: every exposure ",
        "draw gets the same imputations unless its predictors differ, so the ",
        "uncertainty of the covariate imputation is not propagated. A ",
        "stochastic method such as \"pmm\" (the default) propagates it.",
        call. = FALSE
      )
    }
    if (is.null(mice_covs)) {
      mice_covs <- default_mice_covs(regression_formula, targets, record_id_col)
      message(
        "Imputing ", paste(impute_vars, collapse = ", "), " with mice from ",
        "the variables of the analysis model: ",
        paste(mice_covs, collapse = ", ")
      )
    }
  }

  # --- 4. Imputed datasets, one at a time: build, impute, fit ---
  # Each imputed dataset is built, its covariates imputed and every target's
  # model fitted before the next one is built, so only one imputed dataset is
  # held in memory, and only the exposure coefficients of each fit are kept.
  spec <- regression_spec(
    targets = targets,
    cat_label = base::setdiff(cat_label, drop_cat_label_ref),
    exposure_level_col = exposure_level_col,
    regression_formula = regression_formula,
    model_type = model_type,
    model_family = model_family
  )
  # Categorical targets are factors with the same levels in every imputed
  # dataset: those of the records the datasets contain
  outcome_levels <- lapply(targets, function(var) {
    if (outcome_needs_factor(births[[var]], spec)) {
      levels(factor(births[[var]][exposure_draws$retained]))
    }
  })
  names(outcome_levels) <- targets
  fits <- lapply(targets, function(var) vector("list", ndraws))
  names(fits) <- targets
  binomial_levels <- lapply(targets, function(var) character(0))
  names(binomial_levels) <- targets
  message(
    "Fitting the models of ", paste(targets, collapse = ", "), " to each of ",
    "the ", ndraws, " imputed datasets"
  )
  for (j in seq_len(ndraws)) {
    dataset <- build_imputed_dataset(
      births = births,
      exposure_draws = exposure_draws,
      j = j,
      record_id_col = record_id_col,
      exposure_level_col = exposure_level_col,
      apply_imputation_fallback = apply_imputation_fallback
    )
    # Impute additional variables if specified
    if (!is.null(impute_vars)) {
      dataset <- impute_additional_variables(
        imputed_datasets = list(dataset),
        impute_vars = impute_vars,
        births = births,
        mice_covs = mice_covs,
        mice_m = mice_m,
        mice_maxit = mice_maxit,
        mice_method = mice_method,
        seed = seed,
        check_birth_cols = FALSE,
        draw_ids = j
      )[[1]]
    }
    # Validate the imputed dataset
    validate_imputed_datasets(
      list(dataset), exposure_level_col, cat_label, draw_ids = j,
      quiet = TRUE
    )
    dataset <- as.data.frame(dataset)
    # Ensure the reference level is set correctly
    dataset[[exposure_level_col]] <- stats::relevel(
      dataset[[exposure_level_col]],
      ref = drop_cat_label_ref
    )
    for (var in targets) {
      if (!is.null(outcome_levels[[var]])) {
        dataset[[var]] <- factor(dataset[[var]], levels = outcome_levels[[var]])
      }
      binomial_levels[[var]] <- check_binomial_outcome(
        dataset, var, spec$formulas[[var]], spec, binomial_levels[[var]]
      )
      fits[[var]][[j]] <- fit_target_dataset(
        dataset, var, spec$formulas[[var]], drop_cat_label_ref, spec,
        need_df = !any_fitted(fits[[var]])
      )
    }
  }
  message("All ", ndraws, " imputed datasets validated successfully")

  # --- 5. Pooling ---
  res <- lapply(targets, function(var) {
    message("Processing target variable: ", var)
    pool_target_fits(
      fits[[var]], var, spec$formulas[[var]], drop_cat_label_ref, spec,
      output_dir
    )
  })
  names(res) <- targets
  # Suggest more imputed datasets when the standard errors would vary
  # noticeably with the seed
  suggest_ndraws(res, ndraws)
  return(res)
}

#' Warn When Fixed-Effects Records Share an Exposure Unit
#'
#' All health records of an exposure unit share its imputed exposure, so a
#' fixed-effects model, which treats them as independent, ignores their
#' correlation and can understate the standard errors of the exposure effects.
#'
#' @param births The health data.
#' @param record_id_col The identifier column of the health data.
#' @return `NULL`, invisibly; called for its warning.
#'
#' @keywords internal
warn_shared_exposure_units <- function(births, record_id_col) {
  ids <- births[[record_id_col]]
  counts <- table(ids[!is.na(ids)])
  n_shared <- sum(counts > 1)
  if (n_shared > 0) {
    warning(
      "model_type = \"fixed\": ", n_shared, " of ", length(counts),
      " exposure units have more than one health record (up to ",
      max(counts), "). The records of a unit share one imputed exposure, so ",
      "a fixed-effects model, which treats them as independent, can ",
      "understate the standard errors of the exposure effects. A random ",
      "intercept for the units, such as (1 | ", record_id_col, ") with ",
      "model_type = \"mixed\", accounts for this correlation.",
      call. = FALSE
    )
  }
  invisible(NULL)
}
