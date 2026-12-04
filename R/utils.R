#' @importFrom data.table fread fwrite data.table as.data.table rbindlist
#'   set setnames setDT copy `:=` .SD .N
#' @importFrom dplyr `%>%` select mutate all_of
#' @importFrom rlang .data
#' @importFrom stats as.formula na.omit plnorm pt qt update
#' @importFrom stats lm glm df.residual coef
#' @importFrom stats gaussian binomial poisson Gamma inverse.gaussian
#'   quasibinomial quasipoisson quasi
#' @importFrom terra rast vect extract
#' @importFrom sf st_centroid st_crs st_transform st_read st_as_sf
#' @importFrom exactextractr exact_extract
#' @importFrom Hmisc wtd.mean wtd.var
#' @import lme4
#' @importFrom nnet multinom
#' @importFrom mclogit mblogit
#' @import broom.mixed
#' @import mice
#' @keywords internal
"_PACKAGE"

#' Format Identifiers (Smart Detection)
#'
#' Writes an identifier column as text, so that the exposure and health files
#' write each unit the same way. Numeric identifiers are formatted one value
#' at a time, so an unusual value (such as a code of 0 for an unknown county)
#' does not change how the other values are written.
#'
#' @param data_frame Data frame to format
#' @param id_col Column name for the identifier column
#' @return Data frame with formatted identifiers as character strings
#'
#' @details
#' Each numeric identifier is formatted as follows:
#' \itemize{
#'   \item a whole number from 1 to 99999 is zero-padded to 5 digits (typical
#'         for county FIPS codes: 6001 becomes "06001");
#'   \item any other number (0, a negative number, a whole number above 99999
#'         or a number with a fractional part) is written in full, without
#'         padding or scientific notation (100000 becomes "100000", not
#'         "1e+05");
#'   \item NA stays NA.
#' }
#' Character identifiers (alphanumeric codes, or codes read as text) are used
#' as they are. Units are matched between files on the resulting text. A
#' numeric code longer than 5 digits has already lost any leading zero when
#' the file was read (a census tract "06001400100" becomes "6001400100"), so
#' such codes match only if every file writes them the same way.
#'
#' @keywords internal
format_ids_func <- function(data_frame, id_col) {
  ids <- data_frame[[id_col]]

  if (inherits(ids, "integer64")) {
    # Long codes that fread() reads as 64-bit integers: as.character() is
    # exact for them and keeps NA as NA
    formatted <- as.character(ids)
    pad <- !is.na(ids) & ids >= 1 & ids <= 99999
    formatted[pad] <- sprintf("%05d", as.integer(ids[pad]))
  } else if (is.numeric(ids)) {
    formatted <- rep(NA_character_, length(ids))
    known <- !is.na(ids)
    whole <- known & is.finite(ids) & ids == trunc(ids)
    # FIPS-like codes: zero-padded to 5 digits
    pad <- whole & ids >= 1 & ids <= 99999
    formatted[pad] <- sprintf("%05d", as.integer(ids[pad]))
    # Other whole numbers in full, never in scientific notation (adding 0
    # turns a negative zero into 0)
    full <- whole & !pad
    formatted[full] <- sprintf("%.0f", ids[full] + 0)
    # Numbers with a fractional part, also in fixed notation
    fractional <- known & !whole
    formatted[fractional] <- vapply(
      ids[fractional], format, character(1),
      scientific = FALSE, trim = TRUE, digits = 15
    )
  } else {
    # Character (or other non-numeric) identifiers are used as they are
    formatted <- as.character(ids)
  }

  data_frame[[id_col]] <- formatted
  return(data_frame)
}

#' Validate Input Parameters for Sensitivity Analysis
#'
#' Checks the arguments of [perform_sensitivity_analysis()] and the contents
#' of its input files before any data are loaded. The checks of an argument
#' that is `NULL` are skipped; [validate_required_inputs()] reports the
#' arguments the analysis cannot run without.
#'
#' @param birth_data_txt Path to the health (birth) data file
#' @param model_prob_csv Path to modeled probability data CSV file
#' @param conc_data_csv Path to measured concentration data CSV file
#' @param ndraws Number of draws for sensitivity analysis
#' @param regression_formula Regression formula for modeling
#' @param targets Target variables for analysis
#' @param impute_vars Variables to impute
#' @param output_dir Output directory for results
#' @param mice_m Number of multiple imputations
#' @param mice_maxit Maximum iterations for MICE
#' @param mice_method MICE method for imputation
#' @param conc_mean_col Column name for concentration lognormal meanlog
#' @param conc_sd_col Column name for concentration lognormal sdlog
#' @param conc_raw_col Column name for raw concentration values
#' @param default_sdlog Default lognormal sdlog
#' @param min_concentration Floor of the lognormal median of a raw
#'   concentration (`conc_raw_col`)
#' @param seed Random seed for reproducibility
#' @param cat_label Exposure category labels, one per column of `prob_cols`
#' @param exposure_level_col Column name for exposure level
#' @param drop_cat_label_ref The reference exposure category: a single label
#'   of `cat_label`, matched exactly
#' @param conc_cutoffs Concentration cutoffs for exposure categories
#' @param prob_columns Optional names of probability columns, checked for
#'   type, emptiness, NA and duplicates. [perform_sensitivity_analysis()] does
#'   not pass it (it uses `prob_cols`).
#' @param columns_to_select Columns to select from the data
#' @param rucc_col Column name for RUCC classification
#' @param id_col Column name for geographic identifier
#' @param prob_cols Exposure probability columns
#' @param pop_well_col Column name for population well
#' @param record_id_col Column name for birth county
#' @param pwell_col Column name for private well percentage
#' @param mice_covs Covariates for MICE imputation
#' @param apply_imputation_fallback Whether to apply imputation fallback
#' @param model_type Effects structure of the regression model: one of
#'   `"mixed"`, `"random"`, or `"fixed"`
#' @param model_family Error distribution / link for non-linear (generalized)
#'   models, or `NULL` for a linear model
#' @param format_ids Whether to apply smart identifier formatting
#' @return NULL (throws error if validation fails)
#' @keywords internal
validate_all_inputs <- function(
  birth_data_txt = NULL,
  model_prob_csv = NULL,
  conc_data_csv = NULL,
  ndraws = NULL,
  regression_formula = NULL,
  model_type = "mixed",
  model_family = NULL,
  targets = NULL,
  impute_vars = NULL,
  output_dir = NULL,
  mice_m = NULL,
  mice_maxit = NULL,
  mice_method = NULL,
  conc_mean_col = NULL,
  conc_sd_col = NULL,
  conc_raw_col = NULL,
  default_sdlog = 1.0,
  min_concentration = 0.1,
  seed = NULL,
  cat_label = NULL,
  exposure_level_col = "ExposureLevel",
  drop_cat_label_ref = NULL,
  conc_cutoffs = NULL,
  prob_columns = NULL,
  columns_to_select = NULL,
  rucc_col = NULL,
  id_col = NULL,
  prob_cols = NULL,
  pop_well_col = NULL,
  record_id_col = NULL,
  pwell_col = NULL,
  mice_covs = NULL,
  apply_imputation_fallback = TRUE,
  format_ids = TRUE
) {

  # Validate required file paths
  validate_file_paths(birth_data_txt, model_prob_csv, conc_data_csv)

  # Validate numeric parameters
  validate_numeric_params(ndraws, mice_m, mice_maxit, seed)

  # Validate the logical flags
  validate_imputation_fallback(apply_imputation_fallback)
  validate_logical_flag(format_ids, "format_ids")

  # Validate default_sdlog
  validate_default_sdlog(default_sdlog)

  # Validate min_concentration
  validate_min_concentration(min_concentration)

  # Validate character vectors
  validate_character_vectors(
    targets = targets,
    impute_vars = impute_vars,
    cat_label = cat_label,
    mice_covs = mice_covs,
    columns_to_select = columns_to_select,
    prob_cols = prob_cols
  )

  # Validate character scalars (column names)
  validate_column_names(
    exposure_level_col, rucc_col, id_col, pop_well_col,
    record_id_col, conc_mean_col, conc_sd_col,
    pwell_col
  )

  # Validate MICE parameters
  validate_mice_params(mice_method)

  # Validate output directory
  validate_output_directory(output_dir)

  # Validate exposure category parameters
  validate_exposure_categories(cat_label, drop_cat_label_ref, prob_cols)

  # Validate concentration cutoffs
  validate_conc_cutoff_params(conc_cutoffs, prob_cols)

  # Validate concentration lognormal columns (either lognormal cols or concentration col)
  validate_conc_lognormal_input(
    conc_data_csv, conc_mean_col, conc_sd_col, conc_raw_col
  )

  # Validate probability columns
  validate_prob_columns_param(prob_columns)

  # Validate file contents: column existence and the values of the numeric
  # columns
  validate_file_contents(
    birth_data_txt, model_prob_csv, conc_data_csv,
    rucc_col, record_id_col, id_col, prob_cols,
    pop_well_col, conc_mean_col, conc_sd_col,
    conc_raw_col, pwell_col, exposure_level_col,
    columns_to_select = columns_to_select
  )

  # Validate model specification (effects structure and family)
  validate_model_spec(model_type, model_family)

  # Validate regression formula
  validate_regression_formula(
    regression_formula, exposure_level_col, model_type
  )

  invisible(NULL)
}

#' Check That Required Arguments Are Not NULL
#'
#' [validate_all_inputs()] skips the checks of an argument that is `NULL`.
#' [perform_sensitivity_analysis()] passes the arguments it cannot run without
#' to this function, so that a `NULL` stops the analysis before any data are
#' loaded, with a message that names the argument.
#'
#' @param ... Named arguments to check.
#' @return NULL (throws an error naming the first `NULL` argument)
#' @keywords internal
validate_required_inputs <- function(...) {
  args <- list(...)
  for (param_name in names(args)) {
    if (is.null(args[[param_name]])) {
      stop(param_name, " is required and cannot be NULL")
    }
  }
  invisible(NULL)
}

#' Validate Model Specification (effects structure and family)
#'
#' Checks that `model_type` is one of the supported effects structures and that
#' `model_family` is a valid family specification (or `NULL` for linear models).
#'
#' @param model_type Effects structure: one of `"mixed"`, `"random"`, `"fixed"`
#' @param model_family `NULL`, a family name, the special value `"multinomial"`,
#'   a family object, or a family-generating function
#' @return NULL (throws error if validation fails)
#' @keywords internal
validate_model_spec <- function(model_type, model_family) {
  valid_types <- c("mixed", "random", "fixed")
  if (!is.character(model_type) || length(model_type) != 1 ||
        !(model_type %in% valid_types)) {
    stop(
      "model_type must be one of: ",
      paste(valid_types, collapse = ", ")
    )
  }
  if (!is.null(model_family)) {
    if (is.character(model_family)) {
      if (length(model_family) != 1 || nchar(trimws(model_family)) == 0) {
        stop("model_family must be a single non-empty character string")
      }
      if (!is_multinomial_spec(model_family)) {
        # "multinomial" is a recognized special value (fitted with
        # nnet::multinom for fixed effects or mclogit::mblogit for
        # random-/mixed-effects); any other character value must resolve to a
        # stats family object.
        tryCatch(
          resolve_model_family(model_family),
          error = function(e) {
            stop("Invalid model_family: ", conditionMessage(e))
          }
        )
      }
    } else if (!inherits(model_family, "family") &&
                 !is.function(model_family)) {
      stop(
        "model_family must be NULL, a character string, a family object, ",
        "or a family-generating function"
      )
    }
  }
  invisible(NULL)
}

#' Validate File Paths
#' @keywords internal
validate_file_paths <- function(
    birth_data_txt, model_prob_csv,
    conc_data_csv) {
  # Check required parameters
  if (is.null(birth_data_txt)) {
    stop("birth_data_txt is required and cannot be NULL")
  }
  if (is.null(model_prob_csv)) {
    stop("model_prob_csv is required and cannot be NULL")
  }
  if (is.null(conc_data_csv)) {
    stop("conc_data_csv is required and cannot be NULL")
  }

  # Check parameter types
  file_params <- list(
    birth_data_txt = birth_data_txt,
    model_prob_csv = model_prob_csv,
    conc_data_csv = conc_data_csv
  )

  for (param_name in names(file_params)) {
    param_value <- file_params[[param_name]]
    if (!is.character(param_value) || length(param_value) != 1) {
      stop(param_name, " must be a single character string")
    }
  }

  # Check file existence
  for (param_name in names(file_params)) {
    file_path <- file_params[[param_name]]
    if (!file.exists(file_path)) {
      stop("File does not exist: ", file_path)
    }
  }
}

#' Validate Numeric Parameters
#' @keywords internal
validate_numeric_params <- function(ndraws, mice_m, mice_maxit, seed) {
  # The is.finite() checks come first, so that NA, NaN and Inf get these
  # messages rather than failing the comparisons that follow

  # Validate ndraws
  if (!is.null(ndraws)) {
    if (!is.numeric(ndraws) || length(ndraws) != 1) {
      stop("ndraws must be a single numeric value")
    }
    if (!is.finite(ndraws) || ndraws <= 0 || ndraws != round(ndraws)) {
      stop("ndraws must be a positive integer")
    }
    if (ndraws > 10000) {
      warning("ndraws is very large (", ndraws,
              "). This may take a long time to compute.")
    }
  }

  # Validate mice_m
  if (!is.null(mice_m)) {
    if (!is.numeric(mice_m) || length(mice_m) != 1) {
      stop("mice_m must be a single numeric value")
    }
    if (!is.finite(mice_m) || mice_m <= 0 || mice_m != round(mice_m)) {
      stop("mice_m must be a positive integer")
    }
    if (mice_m > 100) {
      warning("mice_m is very large (", mice_m,
              "). This may take a long time to compute.")
    }
  }

  # Validate mice_maxit
  if (!is.null(mice_maxit)) {
    if (!is.numeric(mice_maxit) || length(mice_maxit) != 1) {
      stop("mice_maxit must be a single numeric value")
    }
    if (!is.finite(mice_maxit) || mice_maxit <= 0 ||
          mice_maxit != round(mice_maxit)) {
      stop("mice_maxit must be a positive integer")
    }
  }

  # Validate seed: set.seed() needs a whole number in the integer range
  if (!is.null(seed)) {
    if (!is.numeric(seed) || length(seed) != 1) {
      stop("seed must be a single numeric value")
    }
    if (!is.finite(seed)) {
      stop("seed must be a single finite number")
    }
    if (seed != round(seed) || abs(seed) > .Machine$integer.max) {
      stop("seed must be an integer between -", .Machine$integer.max,
           " and ", .Machine$integer.max)
    }
  }
}

#' Validate Regression Formula
#'
#' A character formula must be one-sided, because [regression_analysis()]
#' puts each target in front of it as the response (a formula object's
#' response is replaced by each target). The fixed-effects part of the
#' formula, string or object, must contain the term
#' `as.factor(<exposure_level_col>)`, whose coefficients
#' [regression_analysis()] pools, and must keep the intercept: without it the
#' coefficients are category means, not contrasts with the reference category.
#'
#' @param regression_formula Regression formula (character string or formula
#'   object). `NULL` skips the checks; [validate_required_inputs()] reports it.
#' @param exposure_level_col Column name for the exposure level factor
#' @param model_type Effects structure of the model: one of `"mixed"`,
#'   `"random"`, or `"fixed"`. Controls whether random-effects terms are
#'   required or forbidden. Defaults to `"mixed"`.
#' @return NULL (throws error if validation fails)
#' @keywords internal
validate_regression_formula <- function(
  regression_formula,
  exposure_level_col,
  model_type = "mixed"
) {
  if (!is.null(regression_formula)) {
    if (!is.character(regression_formula) &&
          !inherits(regression_formula, "formula")) {
      stop("regression_formula must be a character string or formula object")
    }

    formula_obj <- regression_formula
    if (is.character(regression_formula)) {
      if (length(regression_formula) != 1) {
        stop("regression_formula must be a single character string")
      }

      if (nchar(trimws(regression_formula)) == 0) {
        stop("regression_formula cannot be empty")
      }

      # Try to convert to formula to check validity
      formula_obj <- tryCatch(
        as.formula(regression_formula),
        error = function(e) {
          stop("Invalid regression_formula: ", e$message)
        }
      )

      # The response comes from targets
      if (length(formula_obj) == 3) {
        stop(
          "regression_formula must be one-sided, e.g. '~ as.factor(",
          exposure_level_col, ") + ...': each variable in targets is used ",
          "as the response"
        )
      }
    }

    # Terms of the fixed-effects part (random-effects terms removed); a '.'
    # is kept as a name, since there is no data to expand it against here
    fixed_terms <- stats::terms(
      reformulas::nobars(formula_obj), allowDotAsName = TRUE
    )
    if (!is.null(exposure_level_col)) {
      exposure_term <- paste0("as.factor(", exposure_level_col, ")")
      if (!exposure_term %in% attr(fixed_terms, "term.labels")) {
        stop("regression_formula must include '", exposure_level_col,
             "' as a factor variable, written ", exposure_term)
      }
    }
    if (attr(fixed_terms, "intercept") != 1) {
      stop(
        "regression_formula must keep the intercept (no '- 1' or '+ 0'): ",
        "the exposure effects are contrasts with the reference category ",
        "drop_cat_label_ref"
      )
    }

    # Check random-effects terms against the requested model_type
    validate_random_effects_terms(regression_formula, model_type)
  }
}

#' Validate Random-Effects Terms Against Model Type
#'
#' Ensures the formula's random-effects structure matches `model_type`:
#' fixed-effects models must not contain random terms, random- and mixed-effects
#' models must contain at least one, and random-effects models permit
#' intercept-only random terms (e.g. `(1 | group)`).
#'
#' @param regression_formula Regression formula (character or formula object)
#' @param model_type One of `"mixed"`, `"random"`, or `"fixed"`
#' @return NULL (throws error if validation fails)
#' @keywords internal
validate_random_effects_terms <- function(regression_formula, model_type) {
  formula_string <- if (is.character(regression_formula)) {
    regression_formula
  } else {
    paste(deparse(regression_formula), collapse = " ")
  }
  # A random-effects term looks like "( ... | ... )"
  random_term_pattern <- "\\([^|()]*\\|[^()]*\\)"
  has_random <- grepl(random_term_pattern, formula_string)

  if (model_type == "fixed") {
    if (has_random) {
      stop(
        "model_type = 'fixed' does not support random-effects terms such as ",
        "'(1 | group)'. Use model_type = 'random' or 'mixed' instead."
      )
    }
    return(invisible(NULL))
  }

  # model_type is "random" or "mixed": require at least one random-effects term
  if (!has_random) {
    stop(
      "model_type = '", model_type, "' requires at least one random-effects ",
      "term such as '(1 | group)'. Use model_type = 'fixed' for models ",
      "without random effects."
    )
  }

  if (model_type == "random") {
    # Random-intercept-only: the term to the left of '|' must be just "1"
    random_terms <- regmatches(
      formula_string,
      gregexpr(random_term_pattern, formula_string)
    )[[1]]
    slopes <- vapply(random_terms, function(term) {
      lhs <- trimws(sub("\\(([^|]*)\\|.*", "\\1", term))
      lhs != "1"
    }, logical(1))
    if (any(slopes)) {
      stop(
        "model_type = 'random' supports random intercepts only ",
        "(e.g. '(1 | group)'). Use model_type = 'mixed' for random slopes."
      )
    }
  }
  invisible(NULL)
}

#' Validate Character Vector Parameters
#' @keywords internal
validate_character_vectors <- function(
    targets, impute_vars, cat_label,
    mice_covs, columns_to_select,
    prob_cols) {

  char_vector_params <- list(
    targets = targets,
    impute_vars = impute_vars,
    cat_label = cat_label,
    mice_covs = mice_covs,
    columns_to_select = columns_to_select,
    prob_cols = prob_cols
  )

  for (param_name in names(char_vector_params)) {
    param_value <- char_vector_params[[param_name]]

    if (!is.null(param_value)) {
      if (!is.character(param_value)) {
        stop(param_name, " must be a character vector or NULL")
      }

      if (length(param_value) == 0) {
        if (param_name == "impute_vars") {
          stop("impute_vars cannot be empty (use NULL instead)")
        } else {
          stop(param_name, " cannot be empty")
        }
      }

      if (any(is.na(param_value)) ||
            any(nchar(trimws(param_value)) == 0)) {
        stop(param_name, " cannot contain NA or empty values")
      }

      if (length(unique(param_value)) != length(param_value)) {
        stop(param_name, " cannot contain duplicate values")
      }
    }
  }
}

#' Validate Column Name Parameters
#' @keywords internal
validate_column_names <- function(
    exposure_level_col, rucc_col, id_col,
    pop_well_col, record_id_col,
    conc_mean_col, conc_sd_col,
    pwell_col) {

  char_scalar_params <- list(
    exposure_level_col = exposure_level_col,
    rucc_col = rucc_col,
    id_col = id_col,
    pop_well_col = pop_well_col,
    record_id_col = record_id_col,
    conc_mean_col = conc_mean_col,
    conc_sd_col = conc_sd_col,
    pwell_col = pwell_col
  )

  for (param_name in names(char_scalar_params)) {
    param_value <- char_scalar_params[[param_name]]
    if (!is.null(param_value)) {
      if (!is.character(param_value) || length(param_value) != 1) {
        stop(param_name, " must be a single character string")
      }
      if (nchar(trimws(param_value)) == 0) {
        stop(param_name, " cannot be empty")
      }
    }
  }
}

#' Validate MICE Parameters
#' @keywords internal
validate_mice_params <- function(mice_method) {
  if (!is.null(mice_method)) {
    if (!is.character(mice_method) || length(mice_method) != 1) {
      stop("mice_method must be a single character string")
    }

    valid_methods <- c(
      "pmm", "logreg", "polyreg", "polr", "mean", "norm", "norm.nob",
      "norm.boot", "norm.predict"
    )
    if (!mice_method %in% valid_methods) {
      stop("mice_method must be one of: ",
           paste(valid_methods, collapse = ", "))
    }
  }
}

#' Validate Output Directory
#' @keywords internal
validate_output_directory <- function(output_dir) {
  if (!is.null(output_dir)) {
    if (!is.character(output_dir) || length(output_dir) != 1) {
      stop("output_dir must be a single character string")
    }

    if (nchar(trimws(output_dir)) == 0) {
      stop("output_dir cannot be empty")
    }

    # Check if parent directory exists (if output_dir doesn't exist yet)
    if (!dir.exists(output_dir)) {
      parent_dir <- dirname(output_dir)
      if (!dir.exists(parent_dir)) {
        stop("Parent directory does not exist: ", parent_dir)
      }
    }
  }
}

#' Validate Exposure Category Parameters
#'
#' @param cat_label Exposure category labels
#' @param drop_cat_label_ref The reference category: a single label of
#'   `cat_label`
#' @param prob_cols Probability columns, one per category. When both are
#'   given, `cat_label` must have one label per column.
#' @return NULL (throws error if validation fails)
#' @keywords internal
validate_exposure_categories <- function(cat_label, drop_cat_label_ref,
                                         prob_cols = NULL) {
  if (!is.null(drop_cat_label_ref)) {
    if (!is.character(drop_cat_label_ref)) {
      stop("drop_cat_label_ref must be a character vector")
    }

    # Check that drop_cat_label_ref values are in cat_label
    if (!is.null(cat_label)) {
      if (!all(drop_cat_label_ref %in% cat_label)) {
        stop("All values in drop_cat_label_ref must be present in ",
             "cat_label")
      }

      # Check that we don't drop all categories
      remaining_cats <- setdiff(cat_label, drop_cat_label_ref)
      if (length(remaining_cats) == 0) {
        stop("Cannot drop all exposure categories as reference levels")
      }
    }

    # The regression needs exactly one reference level
    if (length(drop_cat_label_ref) != 1) {
      stop("drop_cat_label_ref must be a single label: the reference ",
           "category, one of cat_label")
    }
  }

  # Each probability column is one exposure category
  if (!is.null(cat_label) && !is.null(prob_cols) &&
        length(cat_label) != length(prob_cols)) {
    stop("cat_label must have one label per column of prob_cols: ",
         length(prob_cols), " columns but ", length(cat_label), " labels")
  }
}

#' Validate Concentration Cutoffs Parameter
#' @keywords internal
validate_conc_cutoff_params <- function(conc_cutoffs, prob_cols) {
  if (!is.null(conc_cutoffs)) {
    if (!is.numeric(conc_cutoffs)) {
      stop("conc_cutoffs must be a numeric vector")
    }
    if (any(is.na(conc_cutoffs))) {
      stop("conc_cutoffs cannot contain NA values")
    }
    if (any(conc_cutoffs <= 0)) {
      stop("conc_cutoffs must contain only positive values")
    }
    if (is.unsorted(conc_cutoffs)) {
      stop("conc_cutoffs must be in ascending order")
    }
    if (length(unique(conc_cutoffs)) != length(conc_cutoffs)) {
      stop("conc_cutoffs cannot contain duplicate values")
    }

    # Check alignment with prob_cols if both are provided
    if (!is.null(prob_cols)) {
      conc_categories <- length(conc_cutoffs) + 1
      if (length(prob_cols) != conc_categories) {
        stop("prob_cols must have length equal to length(conc_cutoffs) + 1")
      }
    }
  }
}

#' Validate Probability Columns Parameter
#' @keywords internal
validate_prob_columns_param <- function(prob_columns) {
  if (!is.null(prob_columns)) {
    if (!is.character(prob_columns)) {
      stop("prob_columns must be a character vector")
    }
    if (length(prob_columns) == 0) {
      stop("prob_columns cannot be empty")
    }
    if (any(is.na(prob_columns)) || any(nchar(prob_columns) == 0)) {
      stop("prob_columns cannot contain NA or empty strings")
    }
    if (length(unique(prob_columns)) != length(prob_columns)) {
      stop("prob_columns cannot contain duplicate column names")
    }
  }
}

#' Validate File Contents and Column Existence
#'
#' Checks that each file has the columns the analysis reads, that the columns
#' loaded from the health file do not include one the analysis adds, and that
#' the numeric columns of the exposure files hold numbers in their allowed
#' ranges. `NA` values are allowed in every column. The `conc_sd_col` values
#' are checked by [validate_conc_lognormal_input()].
#'
#' @param birth_data_txt,model_prob_csv,conc_data_csv Paths to the health,
#'   modeled probability and measured concentration files
#' @param rucc_col,record_id_col Health-file columns (`rucc_col` may be `NULL`)
#' @param id_col Identifier column of both exposure files
#' @param prob_cols Probability columns: numbers between 0 and 1
#' @param pop_well_col Population column of the probability file: numbers
#'   that are not negative
#' @param conc_mean_col,conc_sd_col Lognormal parameter columns of the
#'   concentration file, used when present (numbers)
#' @param conc_raw_col Raw concentration column, used when `conc_mean_col` is
#'   absent (numbers)
#' @param pwell_col Private-well percentage column of the concentration file:
#'   numbers between 0 and 100
#' @param exposure_level_col Name of the exposure column the analysis adds to
#'   the health data, or `NULL` to skip that check
#' @param columns_to_select Health-file columns the analysis loads, as in
#'   [load_and_process_birth_data()]: with `record_id_col` and `rucc_col`
#'   always added, or `NULL` for all columns. Only a loaded column named
#'   `exposure_level_col` or `.id` is rejected.
#' @return NULL (throws error if validation fails)
#' @keywords internal
validate_file_contents <- function(
    birth_data_txt, model_prob_csv,
    conc_data_csv, rucc_col, record_id_col,
    id_col, prob_cols, pop_well_col,
    conc_mean_col, conc_sd_col,
    conc_raw_col, pwell_col,
    exposure_level_col = NULL,
    columns_to_select = NULL) {

  # Define required columns for each file
  birth_cols <- c(rucc_col, record_id_col)
  if (is.null(rucc_col)) {
    birth_cols <- c(record_id_col)
  }
  prob_required_cols <- c(id_col, prob_cols, pop_well_col)

  # For concentration columns, check what's available in the file first
  conc_cols_in_file <- tryCatch(
    get_file_columns(conc_data_csv),
    error = function(e) character(0)
  )

  # Concentration required columns depend on whether lognormal cols exist or conc col
  # Handle NULL values properly
  has_meanlog <- !is.null(conc_mean_col) && conc_mean_col %in% conc_cols_in_file
  has_sdlog <- !is.null(conc_sd_col) && conc_sd_col %in% conc_cols_in_file
  has_conc <- !is.null(conc_raw_col) && conc_raw_col %in% conc_cols_in_file

  # Build concentration required columns based on available data
  conc_cols <- c(id_col, pwell_col)
  if (has_meanlog) {
    conc_cols <- c(conc_cols, conc_mean_col)
  }
  if (has_sdlog) {
    conc_cols <- c(conc_cols, conc_sd_col)
  }
  if (!has_meanlog && has_conc) {
    conc_cols <- c(conc_cols, conc_raw_col)
  }

  data_list <- list(
    birth_data_txt = birth_data_txt,
    model_prob_csv = model_prob_csv,
    conc_data_csv = conc_data_csv
  )

  data_col_checks <- list(
    birth_data_txt = birth_cols,
    model_prob_csv = prob_required_cols,
    conc_data_csv = conc_cols
  )

  # Check column existence in each file
  for (data_param in names(data_list)) {
    file_path <- data_list[[data_param]]
    required_cols <- data_col_checks[[data_param]]

    cols_in_file <- get_file_columns(file_path)

    missing_cols <- setdiff(required_cols, cols_in_file)
    if (length(missing_cols) > 0) {
      stop("The following columns are missing in ", data_param, ": ",
           paste(missing_cols, collapse = ", "))
    }
  }

  # The analysis adds these columns to the health data; a loaded column of
  # the same name would be duplicated by the merge or by the stacking of the
  # imputed datasets. Only the columns load_and_process_birth_data() keeps
  # are loaded.
  birth_cols_in_file <- get_file_columns(birth_data_txt)
  loaded_cols <- birth_cols_in_file
  if (!is.null(columns_to_select)) {
    loaded_cols <- intersect(
      union(columns_to_select, c(record_id_col, rucc_col)),
      birth_cols_in_file
    )
  }
  if (!is.null(exposure_level_col) && exposure_level_col %in% loaded_cols) {
    stop("birth_data_txt already contains a column named '",
         exposure_level_col, "' (exposure_level_col), which the analysis ",
         "creates for the imputed exposure. Rename or remove that column, ",
         "leave it out of columns_to_select, or choose another ",
         "exposure_level_col.")
  }
  if (".id" %in% loaded_cols) {
    stop("birth_data_txt contains a column named '.id', which the analysis ",
         "uses to number the imputed datasets. Rename or remove that column, ",
         "or leave it out of columns_to_select.")
  }

  # Values of the numeric columns of the probability file
  prob_values <- read_file_columns(model_prob_csv, c(prob_cols, pop_well_col))
  for (col in prob_cols) {
    validate_numeric_column(
      prob_values[[col]], "prob_cols", col, "model_prob_csv",
      lower = 0, upper = 1,
      requirement = "contain probabilities between 0 and 1"
    )
  }
  if (!is.null(pop_well_col)) {
    validate_numeric_column(
      prob_values[[pop_well_col]], "pop_well_col", pop_well_col,
      "model_prob_csv", lower = 0,
      requirement = "contain population counts that are not negative"
    )
  }

  # Values of the numeric columns of the concentration file. Raw
  # concentrations are read only when the meanlog column is absent.
  raw_used <- !has_meanlog && has_conc
  conc_values <- read_file_columns(
    conc_data_csv,
    c(pwell_col, if (has_meanlog) conc_mean_col, if (raw_used) conc_raw_col)
  )
  if (!is.null(pwell_col)) {
    validate_numeric_column(
      conc_values[[pwell_col]], "pwell_col", pwell_col, "conc_data_csv",
      lower = 0, upper = 100,
      requirement = paste0(
        "contain percentages between 0 and 100 (a 0-1 fraction must be ",
        "multiplied by 100)"
      )
    )
  }
  if (has_meanlog) {
    validate_numeric_column(
      conc_values[[conc_mean_col]], "conc_mean_col", conc_mean_col,
      "conc_data_csv"
    )
  }
  if (raw_used) {
    validate_numeric_column(
      conc_values[[conc_raw_col]], "conc_raw_col", conc_raw_col,
      "conc_data_csv",
      hint = paste0(
        "Encode non-detects as numbers (for example 0 or half the ",
        "detection limit) and missing values as NA or an empty field."
      )
    )
  }

  invisible(NULL)
}

#' Get Column Names from File
#'
#' Reads the header of a `.csv` or `.txt` file. The separator is detected the
#' way the data loaders detect it, so a `.txt` file may be tab-, comma- or
#' otherwise delimited.
#'
#' @param file_path Path to the file
#' @return Character vector of column names
#' @keywords internal
get_file_columns <- function(file_path) {
  if (!grepl("\\.(csv|txt)$", file_path, ignore.case = TRUE)) {
    stop("Unsupported file format for: ", file_path)
  }
  names(
    data.table::fread(
      file_path, nrows = 0, header = TRUE, showProgress = FALSE
    )
  )
}

#' Read Selected Columns from a File
#'
#' @param file_path Path to a `.csv` or `.txt` file
#' @param cols Names of columns present in the file (`NULL` entries are
#'   dropped)
#' @return A data.table with those columns, read as the data loaders read
#'   them, or `NULL` when `cols` is empty
#' @keywords internal
read_file_columns <- function(file_path, cols) {
  cols <- unique(cols)
  if (length(cols) == 0) {
    return(NULL)
  }
  data.table::fread(
    file_path, select = cols, header = TRUE, showProgress = FALSE
  )
}

#' Validate the Values of a Numeric Input Column
#'
#' @param values The column's values, as read from the file
#' @param arg_name Name of the argument that names the column
#' @param col_name Column name
#' @param file_arg Name of the argument that gives the file
#' @param lower,upper Allowed range. Values outside it by more than rounding
#'   error are rejected; `NA` values are allowed.
#' @param requirement What the range requires, for the error message
#' @param hint Advice added to the message for non-numeric values, or `NULL`
#' @return NULL (throws error if validation fails)
#' @keywords internal
validate_numeric_column <- function(values, arg_name, col_name, file_arg,
                                    lower = -Inf, upper = Inf,
                                    requirement = NULL, hint = NULL) {
  where <- paste0("column '", col_name, "' of ", file_arg, " has ")
  if (!is.numeric(values)) {
    # fread() reads a column as text when a value is not a number, e.g. a
    # non-detect code such as "<1" or "ND"
    bad <- non_numeric_values(values)
    if (length(bad) > 0) {
      stop(arg_name, " must contain only numeric values: ", where,
           format_value_sample(bad),
           if (!is.null(hint)) paste0(". ", hint))
    }
    # A column with no values at all is read as logical NA
    return(invisible(NULL))
  }
  tolerance <- sqrt(.Machine$double.eps)
  outside <- unique(values[
    !is.na(values) & (values < lower - tolerance | values > upper + tolerance)
  ])
  if (length(outside) > 0) {
    stop(arg_name, " must ", requirement, ": ", where,
         format_value_sample(outside))
  }
  invisible(NULL)
}

#' Find the Values of a Text Column That Are Not Numbers
#'
#' @param values A non-numeric vector, e.g. a column that fread() read as text
#' @return The distinct non-missing, non-blank values that are not written as
#'   numbers; all distinct non-blank values if each is written as a number
#'   (which fread() would not have read as text); `character(0)` if there are
#'   none
#' @keywords internal
non_numeric_values <- function(values) {
  text <- trimws(as.character(values[!is.na(values)]))
  text <- unique(text[nzchar(text)])
  number <- grepl(
    "^[-+]?(([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][-+]?[0-9]+)?|Inf|NaN)$", text
  )
  if (all(number)) text else text[!number]
}

#' Format a Sample of Values for an Error Message
#'
#' @param values Values to show; character values are quoted
#' @param n Maximum number to show
#' @return A single string
#' @keywords internal
format_value_sample <- function(values, n = 5) {
  shown <- if (is.character(values)) {
    encodeString(values, quote = "\"")
  } else {
    as.character(values)
  }
  out <- paste(shown[seq_len(min(n, length(shown)))], collapse = ", ")
  if (length(shown) > n) {
    out <- paste0(out, ", ... (", length(shown), " distinct values)")
  }
  out
}

#' Validate Concentration Standard Deviation Values
#' @keywords internal
validate_conc_sd_values <- function(conc_data_csv, conc_sd_col) {
  if (!is.null(conc_sd_col)) {
    # Check if the column exists first
    cols_in_file <- get_file_columns(conc_data_csv)
    if (!conc_sd_col %in% cols_in_file) {
      # Column doesn't exist, will be auto-generated - skip validation
      return(invisible(NULL))
    }

    # Read the column to check its values
    conc_sd_log_values <- read_file_columns(
      conc_data_csv, conc_sd_col
    )[[conc_sd_col]]

    # Check for NA values first
    if (any(is.na(conc_sd_log_values))) {
      warning("conc_sd_col contains NA values. These rows will use ",
              "fallback probability calculations.")
    }

    # Check non-numeric values (excluding NAs)
    non_na_values <- conc_sd_log_values[!is.na(conc_sd_log_values)]
    if (length(non_na_values) > 0 && !all(is.finite(non_na_values))) {
      bad <- if (is.numeric(non_na_values)) {
        unique(non_na_values[!is.finite(non_na_values)])
      } else {
        non_numeric_values(non_na_values)
      }
      stop("conc_sd_col must contain only finite numeric values. ",
           "Check for non-numeric values or extreme outliers. Column '",
           conc_sd_col, "' of conc_data_csv has ",
           format_value_sample(bad))
    }

    if (length(non_na_values) > 0 && any(non_na_values <= 0)) {
      stop("conc_sd_col must contain only positive values ")
    }

    # Check large values
    if (length(non_na_values) > 0 && any(non_na_values > 10)) {
      warning("conc_sd_col contains very large values (> 10). This may ",
              "lead to extreme probabilities in the lognormal distribution.")
    }
  }
}

#' Validate Imputation Fallback Parameter
#' @keywords internal
validate_imputation_fallback <- function(apply_imputation_fallback) {
  validate_logical_flag(apply_imputation_fallback, "apply_imputation_fallback")
}

#' Validate a Logical Flag
#'
#' @param value The argument's value
#' @param arg_name The argument's name, for the error message
#' @return NULL (throws error unless `value` is `TRUE` or `FALSE`)
#' @keywords internal
validate_logical_flag <- function(value, arg_name) {
  if (!is.logical(value) || length(value) != 1 || is.na(value)) {
    stop(arg_name, " must be a single logical value (TRUE or FALSE)")
  }
}

#' Validate Default Sdlog Parameter
#' @keywords internal
validate_default_sdlog <- function(default_sdlog) {
  if (!is.numeric(default_sdlog) || length(default_sdlog) != 1) {
    stop("default_sdlog must be a single numeric value")
  }
  if (!is.finite(default_sdlog) || default_sdlog <= 0) {
    stop("default_sdlog must be positive and finite")
  }
  if (default_sdlog > 10) {
    warning("default_sdlog is very large (> 10). This may lead to ",
            "extreme probabilities in the lognormal distribution.")
  }
}

#' Validate the Concentration Floor
#'
#' @param min_concentration Floor of the lognormal median of a raw
#'   concentration: a single positive, finite number.
#' @return NULL (throws error if validation fails)
#' @keywords internal
validate_min_concentration <- function(min_concentration) {
  if (!is.numeric(min_concentration) || length(min_concentration) != 1 ||
        !is.finite(min_concentration) || min_concentration <= 0) {
    stop("min_concentration must be a single positive, finite number")
  }
}

#' Validate Concentration Lognormal Input Parameters
#'
#' Validates that either lognormal columns exist or concentration column
#' is provided for automatic calculation, and checks the sdlog values when
#' the sdlog column exists.
#' @keywords internal
validate_conc_lognormal_input <- function(
    conc_data_csv,
    conc_mean_col,
    conc_sd_col,
    conc_raw_col
) {
  # Skip validation if concentration file path is NULL or doesn't exist, or
  # if no meanlog column is named (validate_required_inputs() reports that)
  if (is.null(conc_data_csv) || !file.exists(conc_data_csv) ||
        is.null(conc_mean_col)) {
    return(invisible(NULL))
  }

  # Try to get columns from file, skip if parsing fails
  cols_in_file <- tryCatch(
    get_file_columns(conc_data_csv),
    error = function(e) NULL
  )

  # If we couldn't parse the file, or file is not a proper CSV (e.g., test
  # files with single "test" content), skip this validation - other
  # validation functions will catch file format issues
  if (is.null(cols_in_file) || length(cols_in_file) < 2) {
    return(invisible(NULL))
  }

  has_meanlog <- conc_mean_col %in% cols_in_file
  has_sdlog <- !is.null(conc_sd_col) && conc_sd_col %in% cols_in_file

  # If meanlog doesn't exist and no concentration column provided, error
  if (!has_meanlog && is.null(conc_raw_col)) {
    stop(
      "Concentration lognormal meanlog column '", conc_mean_col, "' not found in data. ",
      "Either provide data with lognormal parameters, or specify ",
      "'conc_raw_col' to enable automatic conversion from raw ",
      "concentration values."
    )
  }

  # If concentration column specified but doesn't exist in file
  if (!is.null(conc_raw_col) && !conc_raw_col %in% cols_in_file) {
    stop(
      "Concentration column '", conc_raw_col,
      "' not found in the data."
    )
  }

  # Validate sdlog values if column exists
  if (has_sdlog) {
    validate_conc_sd_values(conc_data_csv, conc_sd_col)
  }
}
