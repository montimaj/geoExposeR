#' Perform Sensitivity Analysis for Environmental Exposure
#'
#' @description
#' This function performs a sensitivity analysis to assess the impact of
#' environmental exposure on specified health outcomes. It integrates modeled
#' probability data and measured concentration data to create a probabilistic
#' exposure model, weighted by the proportion of the population using each
#' source. It then uses multiple imputation to generate a series of datasets
#' with imputed exposure levels.
#'
#' @param ndraws An integer specifying the number of imputed datasets to
#'   generate.
#' @param model_prob_csv A file path to the CSV containing modeled multinomial
#'   probabilities of exposure levels (e.g., from predictive models).
#' @param conc_data_csv A file path to the CSV containing measured concentration
#'   lognormal parameters and the percentage of private well users.
#' @param birth_data_txt A file path to the text file containing the birth data.
#' @param regression_formula A string or formula object for the regression
#'   model. For fixed-effects models (`model_type = "fixed"`) the formula must
#'   not contain random-effects terms; for random- and mixed-effects models it
#'   must contain at least one random-effects term such as `(1 | group)`.
#' @param output_dir A file path to the directory where output files will be
#'   saved.
#' @param model_type A character string selecting the effects structure of the
#'   regression model. One of:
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
#'   identifying the outcome category. Categorical outcomes supplied as
#'   character columns are coerced to factors automatically for `"binomial"`
#'   and `"multinomial"`.
#' @param targets A character vector of the dependent variables (health
#'   outcomes) for the regression analysis. Defaults to c("OEGEST", "BWT").
#' @param impute_vars A character vector of column names to be imputed using
#'   MICE. If NULL, no additional imputation is performed. Defaults to NULL.
#' @param cat_label A character vector of labels for the exposure
#'   concentration categories. Defaults to c("<5", "5-10", "10+").
#' @param drop_cat_label_ref A character vector of exposure categories to be
#'   used as the reference level in the regression. Defaults to c("<5").
#' @param columns_to_select A character vector of column names to be selected
#'   from the birth data. If NULL, all columns are used.
#' @param rucc_col A character string specifying the column name for the
#'   Rural-Urban Continuum Code. Defaults to NULL.
#' @param id_col A character string specifying the column name for the
#'   Geographic Identifier in the exposure data. Supports any identifier format
#'   including county FIPS codes, census tract IDs, ZIP codes, or participant-
#'   specific IDs. The only requirement is that identifiers match between
#'   datasets. Defaults to "GEOID10".
#' @param prob_cols A character vector of column names from the probability data
#'   for the exposure probability categories. Defaults to
#'   c("prob_C1", "prob_C2", "prob_C3").
#' @param conc_cutoffs A numeric vector of cutoffs for categorizing exposure
#' levels based on concentration data. If NULL, will be automatically determined
#' based on number of probability columns. Defaults to c(5, 10)
#' @param pop_well_col A character string specifying the column name from the
#'   probability data for the population of well users. Defaults to "Wells_2010".
#'   This has to be at the same scale as the `id_col` and `record_id_col`.
#' @param record_id_col A character string specifying the column name for
#'   the geographic/participant identifier in the health data. Supports any
#'   identifier format (FIPS codes, census tracts, ZIP codes, participant IDs).
#'   Must have matching values with `id_col` in the exposure data.
#'   Defaults to "FIPS".
#' @param exposure_level_col A character string for the name of the imputed exposure
#'   level column. Defaults to "ExposureLevel".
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
#'   automatically as: meanlog = log(concentration + 0.1), sdlog = default_sdlog.
#'   A concentration of 0 gives meanlog = log(0.1). Missing or negative
#'   concentrations give no meanlog, so those units use the modeled
#'   probabilities alone; negative values also raise a warning.
#'   Defaults to NULL.
#' @param default_sdlog A numeric value for the default lognormal sdlog
#'   when the sdlog column is not provided. Defaults to 1.0, which is typical
#'   for environmental concentration data.
#' @param pwell_col A character string for the column name of the
#'   percentage of private well users. Defaults to "PWELL_private_pct".
#' @param seed An integer for setting the random number generator seed for
#'   reproducibility. Defaults to 12345.
#' @param mice_m An integer for the number of multiple imputations for
#'   covariates. Defaults to 1.
#' @param mice_maxit An integer for the maximum number of iterations for mice.
#'   Defaults to 5.
#' @param mice_method A character string specifying the imputation method for
#'   covariates. Defaults to "pmm" (predictive mean matching).
#' @param mice_covs A character vector of column names to be used as
#'   covariates in the mice imputation process. Defaults to c("pm").
#'   Make sure these columns exist in the birth data.
#' @param apply_imputation_fallback Logical indicating whether to apply fallback
#'  imputation for missing exposure levels. The fallback fills missing
#'  values with the most common category in the respective dataset. If
#'  enabled, this fallback will be applied to any missing exposure levels
#'  after the initial imputation step. Otherwise, it will remove any rows
#'  with missing exposure levels.
#' @param format_ids Logical indicating whether to apply smart identifier
#'   formatting. If TRUE (default), numeric FIPS-like codes (1-5 digits) are
#'   zero-padded to 5 digits for consistency, while alphanumeric identifiers
#'   (census tracts, participant IDs, etc.) are preserved unchanged. Set to
#'   FALSE to skip formatting and use identifiers as-is (converted to character).
#'
#' @return A list of data frames, each containing the pooled regression results
#'   for a target health outcome.
#'
#' @examples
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
#'   impute_vars = c("MAGE_R", "education"),
#'   mice_m = 5,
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
  pwell_col = "PWELL_private_pct",
  seed = 12345,
  mice_m = 1,
  mice_maxit = 5,
  mice_method = "pmm",
  mice_covs = c("pm"),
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
    apply_imputation_fallback = apply_imputation_fallback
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
    format_ids = format_ids
  )

  # --- 2. Load and Process Birth Data ---
  births <- load_and_process_birth_data(
    birth_data_txt = birth_data_txt,
    columns_to_select = columns_to_select,
    rucc_col = rucc_col,
    record_id_col = record_id_col,
    format_ids = format_ids
  )

  # --- 3. Multiple Imputation ---
  imputed_datasets <- impute_exposure(
    datmatx_prob = exposure_data$datmatx_prob,
    rasterprob_combined = exposure_data$rasterprob_combined,
    cellpop = exposure_data$cellpop,
    births = births,
    ndraws = ndraws,
    cat_label = cat_label,
    id_col = id_col,
    record_id_col = record_id_col,
    exposure_level_col = exposure_level_col,
    apply_imputation_fallback = apply_imputation_fallback
  )
  # Impute additional variables if specified
  if (!is.null(impute_vars)) {
    imputed_datasets <- impute_additional_variables(
      imputed_datasets = imputed_datasets,
      impute_vars = impute_vars,
      births = births,
      mice_covs = mice_covs,
      mice_m = mice_m,
      mice_maxit = mice_maxit,
      mice_method = mice_method,
      seed = seed
    )
  }
  # Validate imputed datasets
  validate_imputed_datasets(imputed_datasets, exposure_level_col, cat_label)

  # --- 4. Regression and Pooling ---

  combined_births <- data.table::rbindlist(imputed_datasets, idcol = ".id")
  # Ensure the reference level is set correctly
  filtered_cat_label <- base::setdiff(cat_label, drop_cat_label_ref)
  combined_births[[exposure_level_col]] <- stats::relevel(
    combined_births[[exposure_level_col]],
    ref = drop_cat_label_ref
  )
  res <- regression_analysis(
    births = combined_births,
    targets = targets,
    cat_label = filtered_cat_label,
    exposure_level_col = exposure_level_col,
    regression_formula = regression_formula,
    output_dir = output_dir,
    model_type = model_type,
    model_family = model_family
  )
  return(res)
}
