#' Impute Exposure Levels
#'
#' Internal function to create multiple imputed datasets with
#' exposure levels based on county-level probability distributions.
#'
#' Each exposure unit (a value of `id_col`) gets one probability vector, from
#' which a category is drawn for every imputed dataset; all health records of
#' a unit share its draw. A row of `rasterprob_combined` is a valid
#' probability vector when every category holds a finite, non-negative value.
#' Any other row, such as a NoData cell with missing probabilities, is left out
#' of its unit as a whole. A unit with one valid row uses that row. A unit with
#' several valid rows uses their mean weighted by `cellpop`: a row whose weight
#' is missing, zero, negative or infinite is left out of the weighted mean, and
#' when no row has a usable weight the rows are averaged without weights. A
#' unit with no valid row, or whose probabilities sum to zero, has no valid
#' probability vector.
#'
#' Health records whose identifier matches no unit, or whose unit has no valid
#' probability vector, receive no imputed exposure. A warning gives their
#' number and a few of their identifiers. When no health record can receive an
#' exposure, the function stops with an error instead.
#'
#' The categories are drawn by [draw_exposure_categories()], and each dataset
#' is built by [build_imputed_dataset()]. [perform_sensitivity_analysis()]
#' calls those two functions itself, so that it holds one imputed dataset at a
#' time; this function builds all of them, with the same result.
#'
#' @param datmatx_prob Data frame containing probability data with geographic
#'   identifiers
#' @param rasterprob_combined Matrix of combined probability distributions,
#'   one row per row of `datmatx_prob` and one column per category
#' @param cellpop Vector of cell population weights, used only to average
#'   the rows of a unit with several rows (see Details)
#' @param births Data frame containing birth records
#' @param ndraws Number of imputed datasets to create
#' @param cat_label Character vector of exposure category labels
#' @param id_col Column name for geographic/participant identifier in probability data
#' @param record_id_col Column name for matching identifier in health data
#' @param exposure_level_col Column name for exposure level variable
#' @param apply_imputation_fallback Logical indicating whether to apply fallback
#' imputation for missing exposure levels. The fallback fills missing
#' values with the most common category in the respective dataset; a tie
#' goes to the category that comes first in `cat_label`. If
#' enabled, this fallback will be applied to any missing exposure levels
#' after the initial imputation step. Otherwise, it will remove any rows
#' with missing exposure levels.
#' @return List of imputed datasets
#'
#' @keywords internal
impute_exposure <- function(
  datmatx_prob,
  rasterprob_combined,
  cellpop,
  births,
  ndraws,
  cat_label,
  id_col,
  record_id_col,
  exposure_level_col,
  apply_imputation_fallback
) {
  exposure_draws <- draw_exposure_categories(
    datmatx_prob = datmatx_prob,
    rasterprob_combined = rasterprob_combined,
    cellpop = cellpop,
    births = births,
    ndraws = ndraws,
    cat_label = cat_label,
    id_col = id_col,
    record_id_col = record_id_col,
    apply_imputation_fallback = apply_imputation_fallback
  )
  lapply(seq_len(ndraws), function(j) {
    build_imputed_dataset(
      births = births,
      exposure_draws = exposure_draws,
      j = j,
      record_id_col = record_id_col,
      exposure_level_col = exposure_level_col,
      apply_imputation_fallback = apply_imputation_fallback
    )
  })
}

#' Draw the Exposure Categories of Every Unit
#'
#' Computes each unit's probability vector and draws one category per imputed
#' dataset (see [impute_exposure()] for the rules), then reports the health
#' records that cannot receive an imputed exposure. Only the unit-by-draw
#' matrix of category codes is kept, so the imputed datasets themselves can be
#' built one at a time with [build_imputed_dataset()].
#'
#' @inheritParams impute_exposure
#' @return A list with `unit_ids` (the units, in probability-file order),
#'   `draws` (an integer matrix of category codes, one row per unit and one
#'   column per imputed dataset; `NA` for a unit without a valid probability
#'   vector), `valid_units` (the units with a valid probability vector),
#'   `retained` (a logical vector over the rows of `births`: the records that
#'   are in every imputed dataset), `matched` (the records whose unit has a
#'   valid probability vector, and so is imputed rather than given the
#'   fallback category) and `cat_label`.
#'
#' @keywords internal
draw_exposure_categories <- function(
  datmatx_prob,
  rasterprob_combined,
  cellpop,
  births,
  ndraws,
  cat_label,
  id_col,
  record_id_col,
  apply_imputation_fallback
) {
  # Get unique counties and setup
  county_id_list <- na.omit(unique(datmatx_prob[[id_col]]))
  n_counties <- length(county_id_list)
  ncats <- length(cat_label)
  # Pre-allocate matrix with appropriate type
  exposure_temp <- matrix(NA_integer_, nrow = n_counties, ncol = ndraws)
  # Create efficient county lookup using split()
  county_lookup <- split(
    seq_len(nrow(datmatx_prob)),
    datmatx_prob[[id_col]]
  )
  # A row is a valid probability vector when every category holds a finite,
  # non-negative value. Any other row (e.g. a NoData cell, or a row with one
  # missing category) is left out of its unit as a whole.
  valid_row <- rowSums(
    !is.finite(rasterprob_combined) | rasterprob_combined < 0
  ) == 0
  # Vectorized probability calculation and sampling
  for (i in seq_len(n_counties)) {
    county_id <- county_id_list[i]
    cells_i <- county_lookup[[county_id]]
    cells_i <- cells_i[valid_row[cells_i]]
    if (length(cells_i) == 0) {
      # No valid row: the unit has no valid probability vector
      next
    }
    # Optimized probability calculation
    if (length(cells_i) == 1) {
      # Single cell - no aggregation needed
      prob_values <- rasterprob_combined[cells_i, ]
    } else {
      # Multiple cells - population-weighted mean. A cell whose weight is
      # missing, zero, negative or infinite cannot be weighted, so it is left
      # out of the weighted mean; when no cell has a usable weight, the cells
      # are averaged without weights. as.numeric() avoids integer overflow.
      weights <- as.numeric(cellpop[cells_i])
      usable <- is.finite(weights) & weights > 0
      if (any(usable)) {
        prob_values <- colSums(
          rasterprob_combined[cells_i[usable], , drop = FALSE] *
            weights[usable]
        ) / sum(weights[usable])
      } else {
        prob_values <- colMeans(rasterprob_combined[cells_i, , drop = FALSE])
      }
    }
    # Normalize probabilities (handle numerical precision). Probabilities that
    # sum to zero are not a valid probability vector.
    prob_sum <- sum(prob_values)
    if (prob_sum > 0) {
      prob_values <- prob_values / prob_sum
      # Sample all draws at once for this county
      exposure_temp[i, ] <- sample.int(
        n = ncats,
        size = ndraws,
        replace = TRUE,
        prob = prob_values
      )
    }
  }
  # Report health records that cannot receive an imputed exposure: those whose
  # identifier has no exposure unit, and those in units without a valid
  # probability vector
  record_ids <- as.character(births[[record_id_col]])
  valid_units <- as.character(
    county_id_list[rowSums(!is.na(exposure_temp)) > 0]
  )
  no_unit <- !record_ids %in% as.character(county_id_list)
  no_prob <- !no_unit & !record_ids %in% valid_units
  n_missing <- sum(no_unit | no_prob)
  if (n_missing > 0) {
    # Name a few of the identifiers involved, so that the cause can be found
    show_ids <- function(ids) {
      if (length(ids) == 0) {
        return("")
      }
      paste0(" (", format_id_sample(unique(ids)), ")")
    }
    breakdown <- paste0(
      sum(no_unit), " with a '", record_id_col, "' value absent from the ",
      "exposure data", show_ids(record_ids[no_unit]), " and ", sum(no_prob),
      " in units without a valid probability vector",
      show_ids(record_ids[no_prob]), "."
    )
    # Without a single imputed exposure there is nothing to analyse, and no
    # most common category for the fallback to use
    if (n_missing == length(record_ids)) {
      stop(
        "None of the ", length(record_ids), " health records can receive an ",
        "imputed exposure: ", breakdown, " Check that the '", record_id_col,
        "' values of the health data match the '", id_col, "' values of the ",
        "exposure data, and that those units have valid probabilities.",
        call. = FALSE
      )
    }
    warning(
      n_missing, " of ", length(record_ids), " health records (",
      sprintf("%.1f%%", 100 * n_missing / length(record_ids)),
      ") have no imputed exposure: ", breakdown, " ",
      if (apply_imputation_fallback) {
        paste0(
          "They are assigned the most common category of each imputed ",
          "dataset (apply_imputation_fallback = TRUE)."
        )
      } else {
        "They are dropped (apply_imputation_fallback = FALSE)."
      },
      call. = FALSE
    )
    # These records have no exposure in any imputed dataset
    if (apply_imputation_fallback) {
      message(
        "Some exposure levels are NA after initial imputation, ",
        "filling with most common category"
      )
    }
  }
  list(
    unit_ids = county_id_list,
    draws = exposure_temp,
    valid_units = valid_units,
    retained = apply_imputation_fallback | !(no_unit | no_prob),
    matched = !(no_unit | no_prob),
    cat_label = cat_label
  )
}

#' Build One Imputed Dataset
#'
#' Merges the categories drawn for imputed dataset `j` onto the health records.
#' A record without an imputed exposure (see [draw_exposure_categories()]) gets
#' the dataset's most common category when `apply_imputation_fallback` is
#' `TRUE` (a tie goes to the category that comes first in `cat_label`), and is
#' dropped otherwise.
#'
#' @param births Data frame containing birth records
#' @param exposure_draws The result of [draw_exposure_categories()]
#' @param j The imputed dataset to build: a column of `exposure_draws$draws`
#' @param record_id_col Column name for matching identifier in health data
#' @param exposure_level_col Column name for exposure level variable
#' @param apply_imputation_fallback Logical: fill a missing exposure with the
#'   dataset's most common category (`TRUE`) or drop the record (`FALSE`)
#' @return The imputed dataset: `births` with the exposure column added
#'
#' @keywords internal
build_imputed_dataset <- function(
  births,
  exposure_draws,
  j,
  record_id_col,
  exposure_level_col,
  apply_imputation_fallback
) {
  cat_label <- exposure_draws$cat_label
  # Create exposure assignments for this draw
  exposure_draw_df <- data.frame(
    countyID = exposure_draws$unit_ids,
    temp_as_level = factor(
      exposure_draws$draws[, j],
      levels = seq_along(cat_label),
      labels = cat_label
    ),
    stringsAsFactors = FALSE
  )
  # Set proper column name
  names(exposure_draw_df)[2] <- exposure_level_col
  # Merge with births data
  dataset <- merge(
    births,
    exposure_draw_df,
    by.x = record_id_col,
    by.y = "countyID",
    all.x = TRUE,
    sort = FALSE
  )
  na_idx <- is.na(dataset[[exposure_level_col]])
  if (!any(na_idx)) {
    return(dataset)
  }
  if (apply_imputation_fallback) {
    # Fill missing exposure levels with the most common category of this
    # dataset. The counts follow the order of cat_label (the factor levels),
    # and which.max() takes the first maximum, so a tie goes to the earlier
    # label.
    category_counts <- table(dataset[[exposure_level_col]])
    most_common_cat <- names(category_counts)[which.max(category_counts)]
    dataset[[exposure_level_col]][na_idx] <- most_common_cat
  } else {
    # Remove rows with missing exposure levels. `keep_rows` is a single
    # symbol, so data.table evaluates it in this scope rather than as a column
    # of the health data (a column named `j`, `dataset` or
    # `exposure_level_col` would otherwise be used instead of the local
    # variable).
    keep_rows <- !na_idx
    dataset <- dataset[keep_rows, , drop = FALSE]
  }
  dataset
}

#' Impute Additional Variables Using MICE
#'
#' Internal function to impute missing values in additional variables using
#' MICE.
#'
#' Each variable in `impute_vars` is imputed separately in every exposure
#' draw, by one [mice::mice()] call on that variable and the `mice_covs`
#' columns present in the draw. Text (character) columns are converted to
#' factors first, so that mice imputes them and uses them as predictors; an
#' imputed text variable is written back as text. A variable with no missing
#' values in a draw is left as it is.
#'
#' Each exposure draw gets its own covariate imputation: the mice call of draw
#' `j` is seeded with [draw_seed()]`(seed, j)`, that is `seed + j - 1`, so the
#' imputed covariate values differ between draws and Rubin's rules, applied
#' over the draws, propagate the uncertainty of the covariate imputation along
#' with that of the exposure. Only the first completed dataset of each mice
#' run is used, so `mice_m` above 1 adds run time but no imputations.
#'
#' `mice_method` is the method for the variable being imputed. Other
#' incomplete columns among its predictors (for example, an outcome with
#' missing values) are imputed alongside it with mice's default method for
#' their type, but only the variable itself is written back. The
#' deterministic methods `"mean"` and `"norm.predict"` give the same values
#' whatever the seed, so with them the draws differ only through their
#' predictors, and the uncertainty of the covariate imputation is not
#' propagated.
#'
#' A warning is raised, once per variable and draw, when no `mice_covs`
#' column is available, when mice fails, and when missing values remain after
#' imputation (for example, when mice drops a variable whose observed values
#' are all the same).
#'
#' @param imputed_datasets List of datasets with exposure already
#'   imputed
#' @param impute_vars Character vector of variables to impute
#' @param births Original birth data frame
#' @param mice_covs Character vector of covariates for MICE. Names absent
#'   from a dataset are ignored, and a variable is never used as its own
#'   covariate.
#' @param mice_m Number of MICE imputations; only the first is used (see
#'   Details)
#' @param mice_maxit Maximum MICE iterations
#' @param mice_method MICE imputation method
#' @param seed Base random seed: the mice call of draw `j` uses
#'   `draw_seed(seed, j)`. `NULL` for no seed.
#' @param check_birth_cols Logical indicating whether to check if
#'   impute_vars exist in the birth data
#' @param draw_ids The draw numbers of `imputed_datasets`, used for the seeds
#'   and in messages. Defaults to `seq_along(imputed_datasets)`.
#' @return List of datasets with additional variables imputed
#'
#' @keywords internal
impute_additional_variables <- function(
  imputed_datasets,
  impute_vars,
  births,
  mice_covs,
  mice_m,
  mice_maxit,
  mice_method,
  seed,
  check_birth_cols = TRUE,
  draw_ids = seq_along(imputed_datasets)
) {
  if (check_birth_cols) {
    # Validate input variables
    missing_vars <- setdiff(impute_vars, names(births))
    if (length(missing_vars) > 0) {
      stop(
        "Variables not found in birth data: ",
        paste(missing_vars, collapse = ", ")
      )
    }
  }

  # Process each variable to impute
  for (var in impute_vars) {
    for (j in seq_along(imputed_datasets)) {
      draw <- draw_ids[j]
      # Only impute if there are missing values
      if (var %in% names(imputed_datasets[[j]]) &&
            !anyNA(imputed_datasets[[j]][[var]])) {
        next
      }
      # Check if covariates exist in current dataset; a variable cannot
      # predict itself
      available_covs <- setdiff(
        intersect(mice_covs, names(imputed_datasets[[j]])),
        var
      )
      if (length(available_covs) == 0) {
        warning(
          "No MICE covariates available for variable ", var,
          " in draw ", draw
        )
        next
      }

      # Create subset for imputation - fix the data.table issue
      var_data <- as.data.frame(imputed_datasets[[j]])[c(var, available_covs)]
      # mice treats a character column as constant: it would neither impute
      # it nor use it as a predictor. As a factor it is both.
      var_data[] <- lapply(var_data, function(x) {
        if (is.character(x)) factor(x) else x
      })
      # mice_method imputes `var`. Other incomplete columns, such as an
      # outcome among the default predictors, are imputed alongside it with
      # mice's default method for their type, so that a method meant for
      # `var` (e.g. "logreg") is not applied to them; only `var` is kept.
      method <- mice::make.method(var_data)
      method[var] <- mice_method
      # Run MICE imputation with error handling. Each draw has its own seed,
      # so that the draws get different covariate imputations. mice() takes
      # NA, not NULL, for "no seed".
      mice_result <- tryCatch({
        suppressWarnings(
          mice::mice(
            var_data,
            m = mice_m,
            maxit = mice_maxit,
            method = method,
            seed = draw_seed(seed, draw),
            printFlag = FALSE
          )
        )
      }, error = function(e) {
        warning(
          "MICE failed for variable ", var,
          " in draw ", draw, ": ", e$message
        )
        return(NULL)
      })
      # Extract imputed values if successful
      if (!is.null(mice_result)) {
        # The first completed dataset (see Details)
        completed <- mice::complete(mice_result)[[var]]
        if (is.character(imputed_datasets[[j]][[var]])) {
          completed <- as.character(completed)
        }
        # mice leaves a variable it drops (e.g. as constant) unimputed, and
        # its warnings are suppressed above: report what is left
        n_left <- sum(is.na(completed))
        if (n_left > 0) {
          events <- mice_result$loggedEvents
          reasons <- unique(events$meth[events$out == var])
          warning(
            "MICE left ", n_left, " missing value(s) in variable ", var,
            " in draw ", draw,
            if (length(reasons) > 0) {
              paste0(
                " (mice logged it as ", paste(reasons, collapse = ", "), ")"
              )
            }
          )
        }
        imputed_datasets[[j]][[var]] <- completed
      }
    }
  }
  return(imputed_datasets)
}

#' Seed of the Covariate Imputation of One Exposure Draw
#'
#' Draw `j` uses `seed + j - 1`, wrapped back into R's integer range when that
#' sum exceeds it, so the first draw uses `seed` itself and every draw gets its
#' own seed.
#'
#' @param seed The analysis seed: a whole number in R's integer range, or
#'   `NULL`.
#' @param draw The draw number (1, 2, ...).
#' @return An integer seed for [mice::mice()], or `NA` (no seed) when `seed`
#'   is `NULL`.
#'
#' @keywords internal
draw_seed <- function(seed, draw) {
  if (is.null(seed)) {
    return(NA)
  }
  value <- as.numeric(seed) + (draw - 1)
  if (value > .Machine$integer.max) {
    value <- value - .Machine$integer.max
  }
  as.integer(value)
}

#' Default Predictors for Covariate Imputation
#'
#' The variables of the analysis model: the targets and every variable of the
#' fixed-effects part of `regression_formula` (which includes the imputed
#' exposure), without the identifier `record_id_col`. Grouping variables that
#' appear only in random-effects terms are not used.
#'
#' @param regression_formula The right-hand side of the regression model, as
#'   a string or formula.
#' @param targets The outcome variables.
#' @param record_id_col The identifier column of the health data.
#' @return A character vector of column names.
#'
#' @keywords internal
default_mice_covs <- function(regression_formula, targets, record_id_col) {
  rhs <- if (is.character(regression_formula)) {
    stats::as.formula(regression_formula)
  } else {
    regression_formula
  }
  fixed_vars <- all.vars(reformulas::nobars(rhs[[length(rhs)]]))
  setdiff(unique(c(targets, fixed_vars)), record_id_col)
}

#' Validate Imputed Datasets
#'
#' Internal function to validate that exposure imputation was
#' successful: every dataset has the exposure column, at least one record,
#' no missing exposure and only labels from `cat_label`.
#'
#' @param imputed_datasets List of imputed datasets
#' @param exposure_level_col Column name for exposure level variable
#' @param cat_label Character vector of valid exposure category labels
#' @param draw_ids The draw numbers of `imputed_datasets`, used in messages.
#'   Defaults to `seq_along(imputed_datasets)`.
#' @param quiet Logical; if `TRUE`, the success message is not printed.
#'
#' @keywords internal
validate_imputed_datasets <- function(
  imputed_datasets,
  exposure_level_col,
  cat_label,
  draw_ids = seq_along(imputed_datasets),
  quiet = FALSE
) {
  for (j in seq_along(imputed_datasets)) {
    draw <- draw_ids[j]
    # Check that the exposure column exists. merge() renames it (to .x and
    # .y) when the health data already have a column of the same name.
    if (!exposure_level_col %in% names(imputed_datasets[[j]])) {
      stop(
        "Exposure level column '", exposure_level_col, "' not found in ",
        "draw ", draw, ". If the health data already contain a column with ",
        "this name, rename it or choose another exposure_level_col."
      )
    }
    # Check that records are left to analyse
    if (nrow(imputed_datasets[[j]]) == 0) {
      stop("No health records with an imputed exposure in draw ", draw)
    }
    # Check for missing exposure levels
    if (any(is.na(imputed_datasets[[j]][[exposure_level_col]]))) {
      stop("Missing values found in exposure level column in draw ", draw)
    }
    # Check for invalid exposure levels
    dataset_levels <- as.character(imputed_datasets[[j]][[exposure_level_col]])
    if (!all(dataset_levels %in% cat_label)) {
      invalid_levels <- setdiff(dataset_levels, cat_label)
      stop(
        "Invalid exposure levels found in draw ", draw, ": ",
        paste(invalid_levels, collapse = ", ")
      )
    }
  }
  if (!quiet) {
    message(
      "All ", length(imputed_datasets),
      " imputed datasets validated successfully"
    )
  }
}
