#' Load and Process Exposure Data
#'
#' Internal function to load probability and concentration data, convert
#' concentration lognormal to multinomial, and create weighted combined
#' probability matrix.
#'
#' The two files are combined row by row (see [validate_data_alignment()] and
#' [create_weighted_prob_matrix()]). A unit may have several rows in the
#' probability data, for example one per grid cell. Its concentration row must
#' then be repeated once per probability row, and [impute_exposure()] averages
#' the unit's rows, weighted by `pop_well_col`.
#'
#' In a unit that has rows with modeled probabilities, a row without them (a
#' NoData cell, or a row with a missing category) gets a combined row of
#' `NA`, so [impute_exposure()] leaves it out whatever its `pop_well_col`
#' weight, and the unit's probabilities come from its other rows. Only a unit
#' without any row of modeled probabilities uses the measured probabilities
#' alone (see [create_weighted_prob_matrix()]). Otherwise the concentration
#' row that a measured unit repeats for every cell would give each NoData cell
#' the measured probabilities alone, weighted by the cell's population.
#'
#' This function is used within the sensitivity analysis workflow.
#' @param model_prob_csv Path to modeled probability data CSV
#' @param conc_data_csv Path to measured concentration data CSV
#' @param prob_cols Column names for exposure probability categories
#' @param pop_well_col Column name for population weights. They are used only
#'   to average several rows that share an `id_col` value (for example, the
#'   grid cells of one county), and have no effect when each unit has one row.
#' @param conc_mean_col Column name for concentration lognormal meanlog
#' @param conc_sd_col Column name for concentration lognormal sdlog
#' @param conc_raw_col Column name for raw concentration values (optional)
#' @param default_sdlog Default sdlog value when not provided (default: 1.0)
#' @param pwell_col Column name for the percentage (0-100) of the population
#'   using private wells, which is the weight of the modeled probabilities
#' @param id_col Column name for geographic identifier
#' @param conc_cutoffs A numeric vector of cutoffs for categorizing exposure
#' levels based on concentration data
#' @param format_ids Logical. Whether to apply smart identifier formatting.
#'   If TRUE (default), each identifier is formatted on its own: whole numbers
#'   from 1 to 99999 are zero-padded to five digits, other numbers are written
#'   in full, text identifiers are kept unchanged, and NA stays NA.
#' @param min_concentration Floor of the lognormal median of a raw
#'   concentration (see [calculate_conc_lognormal_params()]). Default 0.1.
#' @return List containing processed exposure data
#'
#' @keywords internal
load_and_process_exposure_data <- function(
  model_prob_csv,
  conc_data_csv,
  prob_cols,
  pop_well_col,
  conc_mean_col,
  conc_sd_col,
  conc_raw_col = NULL,
  default_sdlog = 1.0,
  pwell_col,
  id_col,
  conc_cutoffs,
  format_ids = TRUE,
  min_concentration = 0.1
) {
  # Load probability data (returns a list)
  prob_input <- load_prob_data(model_prob_csv, prob_cols, pop_well_col)

  # Load concentration data
  datmatx_conc <- data.table::fread(
    conc_data_csv,
    header = TRUE,
    showProgress = FALSE
  )

  # Auto-calculate lognormal parameters if needed
  datmatx_conc <- calculate_conc_lognormal_params(
    datmatx_conc = datmatx_conc,
    conc_mean_col = conc_mean_col,
    conc_sd_col = conc_sd_col,
    conc_raw_col = conc_raw_col,
    default_sdlog = default_sdlog,
    min_concentration = min_concentration
  )

  # Validate data alignment - the two tables are combined by row position, so
  # verify (and if necessary restore) a matching row order before using them.
  datmatx_conc <- validate_data_alignment(
    prob_input$datmatx_prob, datmatx_conc, id_col
  )
  n_prob_categories <- length(prob_cols)

  # Auto-generate concentration cutoffs based on probability column count
  if (is.null(conc_cutoffs)) {
    conc_cutoffs <- generate_default_conc_cutoffs(n_prob_categories)

    # Validate that concentration categories match probability categories
    validate_category_alignment(n_prob_categories, conc_cutoffs)

    # Process cutoffs
    cutoff_config <- validate_conc_cutoffs(conc_cutoffs)

    message("Detected ", n_prob_categories, " exposure categories\n")
    message("Using auto-generated cutoffs: ",
            paste(cutoff_config$cutoffs, collapse = ", "), "\n")
  } else {
    # User provided cutoffs are already validated and aligned
    cutoff_config <- validate_conc_cutoffs(
      conc_cutoffs, validate_cutoffs = FALSE
    )
    message("Detected ", n_prob_categories, " exposure categories\n")
    message("Using user-provided cutoffs: ",
            paste(cutoff_config$cutoffs, collapse = ", "), "\n")
  }

  # Convert concentration lognormal to multinomial
  rasterprob_conc <- convert_conc_to_multinomial(
    datmatx_conc = datmatx_conc,
    conc_mean_col = conc_mean_col,
    conc_sd_col = conc_sd_col,
    cutoff_config = cutoff_config,
    return_prob_matrix = TRUE
  )

  # Create weighted combined probability matrix
  rasterprob_combined <- create_weighted_prob_matrix(
    rasterprob_model = prob_input$rasterprob_model,  # Use the extracted matrix
    rasterprob_conc = rasterprob_conc,
    datmatx_conc = datmatx_conc,
    pwell_col = pwell_col
  )

  # Replace negative values with zero. Each row is a weighted mean of
  # probabilities, so a negative value can only be floating-point noise:
  # input validation rejects weights outside 0-100 and probabilities outside
  # 0-1.
  rasterprob_combined[rasterprob_combined < 0] <- 0

  # Format identifiers if requested
  if (format_ids) {
    formatted_prob <- format_ids_func(
      prob_input$datmatx_prob,
      id_col
    )
  } else {
    # Just ensure character type without formatting
    formatted_prob <- prob_input$datmatx_prob
    formatted_prob[[id_col]] <- as.character(formatted_prob[[id_col]])
  }

  # create_weighted_prob_matrix() gave a row without modeled probabilities
  # (e.g. a NoData cell) the measured probabilities alone. In a unit that has
  # rows with modeled probabilities, that row is set to NA instead, so that
  # impute_exposure() leaves it out: the unit's concentration row is repeated
  # for every cell, and would otherwise enter the unit's probabilities once per
  # NoData cell, weighted by the cell's population. The units are those
  # impute_exposure() uses, the formatted identifiers. The row index is
  # computed outside `[`, from plain vectors.
  unit_ids <- formatted_prob[[id_col]]
  model_ok <- rowSums(is.na(prob_input$rasterprob_model)) == 0
  nodata_rows <- !model_ok & unit_ids %in% unit_ids[model_ok]
  rasterprob_combined[nodata_rows, ] <- NA_real_

  return(list(
    datmatx_prob = formatted_prob,
    rasterprob_combined = rasterprob_combined,
    cellpop = prob_input$cellpop
  ))
}

#' Load Probability Data
#'
#' @param model_prob_csv Path to modeled probability data CSV file
#' @param prob_cols Column names for exposure probability categories
#' @param pop_well_col Column name for population weights. They are used only
#'   to average several rows that share an identifier (for example, the grid
#'   cells of one county), and have no effect when each unit has one row.
#' @return List with probability data, probability matrix, and cell populations
#'
#' @keywords internal
load_prob_data <- function(model_prob_csv, prob_cols, pop_well_col) {
  datmatx_prob <- data.table::fread(
    model_prob_csv,
    header = TRUE,
    showProgress = FALSE
  )

  # Validate required columns
  missing_cols <- setdiff(prob_cols, names(datmatx_prob))
  if (length(missing_cols) > 0) {
    stop(
      "The following columns are missing in probability data: ",
      paste(missing_cols, collapse = ", ")
    )
  }

  # Extract probability matrix and population weights
  rasterprob_model <- as.matrix(datmatx_prob[, prob_cols, with = FALSE])
  cellpop <- datmatx_prob[[pop_well_col]]

  return(list(
    datmatx_prob = datmatx_prob,
    rasterprob_model = rasterprob_model,
    cellpop = cellpop
  ))
}

#' Load and Process Birth Data
#'
#' Internal function to load birth data, select columns, create rural indicator,
#' and format county identifiers.
#'
#' Empty fields are read as `NA`, like the string `"NA"`, so a blank value in
#' a text column is a missing value rather than a category named `""`.
#'
#' @param birth_data_txt Path to birth data file
#' @param columns_to_select Column names to keep (NULL keeps all columns).
#'   `record_id_col` and, when given, `rucc_col` are always kept, because the
#'   analysis needs them.
#' @param rucc_col Column name for the Rural-Urban Continuum Code, or NULL.
#'   When given, a logical column `rural` is added: `TRUE` for nonmetro codes
#'   (RUCC > 3, i.e. codes 4-9), `FALSE` for metro codes 1-3, and `NA` where
#'   the code is missing. Use `rural` in `regression_formula` to adjust for it.
#' @param record_id_col Column name for birth county identifier
#' @param format_ids Logical. Whether to apply smart identifier formatting.
#'   If TRUE (default), each identifier is formatted on its own: whole numbers
#'   from 1 to 99999 are zero-padded to five digits, other numbers are written
#'   in full, text identifiers are kept unchanged, and NA stays NA.
#' @return Processed birth data frame
#'
#' @keywords internal
load_and_process_birth_data <- function(
  birth_data_txt,
  columns_to_select,
  rucc_col,
  record_id_col,
  format_ids = TRUE
) {
  # Load birth data. Empty fields are missing values: by default fread() reads
  # an empty field in a text column as "", which would then be a category.
  births <- data.table::fread(
    birth_data_txt,
    header = TRUE,
    na.strings = c("", "NA")
  )

  # Select specified columns if provided. The identifier is needed to match
  # exposures, and the RUCC code to create `rural`, so both are always kept.
  if (!is.null(columns_to_select)) {
    columns_to_select <- union(columns_to_select, c(record_id_col, rucc_col))
    births <- births %>% dplyr::select(dplyr::all_of(columns_to_select))
  }

  # Create rural indicator: nonmetro RUCC codes 4-9
  if (!is.null(rucc_col)) {
    births <- births %>%
      dplyr::mutate(rural = .data[[rucc_col]] > 3)
  }

  # Format identifiers if requested
  if (format_ids) {
    births <- format_ids_func(births, record_id_col)
  } else {
    # Just ensure character type without formatting
    births[[record_id_col]] <- as.character(births[[record_id_col]])
  }

  return(births)
}

#' Add Missing Concentration Lognormal Parameters
#'
#' Adds the lognormal parameter columns that the concentration data lack. A
#' missing meanlog column is calculated from the raw concentrations in
#' `conc_raw_col`. A missing sdlog column is set to the constant
#' `default_sdlog`: only the meanlog is derived from the data. Existing columns
#' are kept as they are, and an existing meanlog column takes precedence over
#' `conc_raw_col`, with a message (or a warning, if that column is entirely
#' missing, since then no unit has a measured concentration).
#'
#' The meanlog is `log(max(concentration + 0.1, min_concentration))`: the
#' measured value plus 0.1 is the median of the lognormal distribution, and
#' `min_concentration` is a floor for that median. With the default floor,
#' 0.1, a measured concentration of 0 (for example a non-detect recorded as 0)
#' gives `log(0.1)` and other values are unchanged, as with any smaller floor;
#' a larger floor, such as half the detection or reporting limit, raises every
#' median below it (that is, every concentration below the floor minus 0.1),
#' zeros included, to the floor. Missing and negative concentrations give an `NA`
#' meanlog, and [create_weighted_prob_matrix()] then gives those rows the
#' modeled probabilities alone. Negative values also raise a warning.
#'
#' @param datmatx_conc Concentration data frame
#' @param conc_mean_col Column name for concentration lognormal meanlog
#' @param conc_sd_col Column name for concentration lognormal sdlog
#' @param conc_raw_col Column name for raw concentration values (optional)
#' @param default_sdlog Default sdlog value (default: 1.0)
#' @param min_concentration Floor of the lognormal median of a raw
#'   concentration (default: 0.1, which changes no value).
#' @return Modified concentration data frame with lognormal parameters
#'
#' @keywords internal
calculate_conc_lognormal_params <- function(
  datmatx_conc,
  conc_mean_col,
  conc_sd_col,
  conc_raw_col = NULL,
  default_sdlog = 1.0,
  min_concentration = 0.1
) {
  # Check if lognormal columns already exist
  has_meanlog <- conc_mean_col %in% names(datmatx_conc)
  has_sdlog <- conc_sd_col %in% names(datmatx_conc)

  # An existing meanlog column takes precedence over conc_raw_col, so say when
  # conc_raw_col is not used
  if (has_meanlog && !is.null(conc_raw_col)) {
    if (all(is.na(datmatx_conc[[conc_mean_col]]))) {
      warning(
        "Concentration lognormal meanlog column '", conc_mean_col,
        "' is present but entirely missing, so no unit has a measured ",
        "concentration. conc_raw_col '", conc_raw_col, "' is used only when ",
        "that column is absent; remove the column to calculate the meanlog ",
        "from '", conc_raw_col, "'.",
        call. = FALSE
      )
    } else {
      message(
        "Using the existing lognormal meanlog column '", conc_mean_col,
        "'; conc_raw_col '", conc_raw_col, "' is not used."
      )
    }
  }

  # If both columns exist, return as-is
  if (has_meanlog && has_sdlog) {
    return(datmatx_conc)
  }

  # If meanlog doesn't exist, we need to calculate it
  if (!has_meanlog) {
    if (is.null(conc_raw_col)) {
      stop(
        "Concentration lognormal meanlog column '", conc_mean_col,
        "' not found. Please provide 'conc_raw_col' to specify the raw ",
        "concentration column for automatic conversion."
      )
    }

    if (!conc_raw_col %in% names(datmatx_conc)) {
      stop(
        "Concentration column '", conc_raw_col,
        "' not found in the data."
      )
    }

    # Calculate meanlog from concentration: log(conc + 0.1), with the median
    # conc + 0.1 floored at min_concentration. The 0.1 offset keeps a
    # measured 0 finite, so zero is a valid concentration. Missing and
    # negative values get no meanlog, and create_weighted_prob_matrix() then
    # gives those rows the modeled probabilities alone.
    conc_values <- datmatx_conc[[conc_raw_col]]
    negative <- !is.na(conc_values) & conc_values < 0
    usable <- !is.na(conc_values) & !negative
    conc_meanlog <- rep(NA_real_, length(conc_values))
    conc_meanlog[usable] <- log(
      pmax(conc_values[usable] + 0.1, min_concentration)
    )

    if (any(negative)) {
      warning(
        "conc_raw_col '", conc_raw_col, "' contains ", sum(negative),
        " negative value(s). They are treated as missing, and those rows ",
        "use the modeled probabilities alone.",
        call. = FALSE
      )
    }

    # Use data.table::set() to avoid shallow copy warnings
    data.table::set(
      datmatx_conc,
      j = conc_mean_col,
      value = conc_meanlog
    )

    message(
      "Calculated lognormal meanlog from '", conc_raw_col,
      "' column using: log(concentration + 0.1)",
      if (min_concentration > 0.1) {
        paste0(
          ", with the median floored at min_concentration = ",
          min_concentration, " (", sum(usable & conc_values + 0.1 <
                                         min_concentration),
          " value(s) raised to it)"
        )
      }
    )
  }

  # If sdlog doesn't exist, use default value
  if (!has_sdlog) {
    # Use data.table::set() to avoid shallow copy warnings
    data.table::set(
      datmatx_conc,
      j = conc_sd_col,
      value = default_sdlog
    )

    message(
      "Using default lognormal sdlog = ", default_sdlog
    )
  }

  return(datmatx_conc)
}

#' Validate Data Alignment
#'
#' The probability and concentration tables are combined element-wise by row
#' position (see [create_weighted_prob_matrix()]), so row `i` of one must
#' describe the same unit as row `i` of the other. When both tables carry
#' `id_col`, that assumption is verified here rather than assumed: a differing
#' row order is corrected, and a differing set of identifiers is an error.
#'
#' A unit may have several rows in the probability data, for example one per
#' grid cell. The concentration data must then repeat that unit's row once per
#' probability row, in the same order. A concentration file with one row per
#' unit, as [prepare_conc_data()] produces, therefore does not fit cell-level
#' probability data; the error names the units whose row counts differ.
#'
#' Every unit needs rows in both tables. The error names the units missing
#' from either table; a unit without a measurement needs a concentration row
#' with empty measurement columns, so that it uses the modeled probabilities
#' alone.
#'
#' @param datmatx_prob Probability data frame
#' @param datmatx_conc Concentration data frame
#' @param id_col Column name of the shared identifier. If `NULL`, or absent from
#'   either table, alignment cannot be verified and the tables are assumed to be
#'   in matching row order (the historical behavior), with a warning.
#' @return `datmatx_conc`, reordered to match the row order of `datmatx_prob`
#'   when that is possible and necessary; otherwise unchanged.
#'
#' @keywords internal
validate_data_alignment <- function(datmatx_prob, datmatx_conc, id_col = NULL) {
  has_ids <- !is.null(id_col) &&
    id_col %in% names(datmatx_prob) &&
    id_col %in% names(datmatx_conc)
  if (has_ids) {
    prob_ids <- as.character(datmatx_prob[[id_col]])
    conc_ids <- as.character(datmatx_conc[[id_col]])
  }

  if (nrow(datmatx_prob) != nrow(datmatx_conc)) {
    stop(
      "Probability and concentration data files have different numbers of ",
      "rows (", nrow(datmatx_prob), " and ", nrow(datmatx_conc), ").",
      if (has_ids) {
        describe_id_mismatch(prob_ids, conc_ids, id_col)
      } else {
        paste0(
          " The files are combined row by row, so they need the same units, ",
          "and a unit with several rows in the probability data (for ",
          "example, one per grid cell) needs its concentration row repeated ",
          "once per row, in the same order."
        )
      }
    )
  }

  # Without a shared identifier the tables can only be paired positionally.
  if (!has_ids) {
    warning(
      "Cannot verify that the probability and concentration data describe the ",
      "same units in the same order: ",
      if (is.null(id_col)) {
        "no identifier column was supplied"
      } else {
        paste0("identifier column '", id_col, "' is not present in both files")
      },
      ". They will be combined by row position. Add a matching identifier ",
      "column to both files to have this checked."
    )
    return(datmatx_conc)
  }

  # Already aligned - the common case, and the only one that tolerates
  # repeated identifiers (multiple cells per unit).
  if (identical(prob_ids, conc_ids)) {
    return(datmatx_conc)
  }

  if (!setequal(prob_ids, conc_ids)) {
    stop(
      "Probability and concentration data cover different units of '", id_col,
      "'.", describe_id_mismatch(prob_ids, conc_ids, id_col)
    )
  }

  # Same identifiers, but repeated a different number of times: no order of
  # the rows pairs them, so sorting cannot help.
  count_mismatch <- id_count_mismatch(prob_ids, conc_ids)
  if (length(count_mismatch) > 0) {
    stop(
      "Probability and concentration data repeat some '", id_col, "' values ",
      "a different number of times, so their rows cannot be paired. Rows per ",
      "value (probability vs concentration data): ",
      format_id_sample(count_mismatch), ". A unit with several rows in the ",
      "probability data needs its concentration row repeated once per row, ",
      "in the same order."
    )
  }

  # Same identifiers and counts, different order. Repeated identifiers make
  # the pairing ambiguous (which cell of a unit belongs to which), so refuse to
  # guess. With equal counts, both files repeat the same identifiers.
  if (anyDuplicated(prob_ids)) {
    stop(
      "Probability and concentration data contain the same '", id_col,
      "' values in a different row order, and both files repeat ",
      "identifiers, so the rows cannot be paired unambiguously. Sort both ",
      "files into the same order before calling this function."
    )
  }

  message(
    "Concentration data row order differs from probability data; ",
    "reordering it to match on '", id_col, "'."
  )
  # Compute the row index outside `[`: a data.table evaluates a call in `i`
  # among its own columns, so a column named like a local variable (e.g.
  # 'conc_ids') would replace it. A single symbol is evaluated in this scope.
  row_index <- match(prob_ids, conc_ids)
  # drop = FALSE so a single-column data.frame is not simplified to a vector.
  datmatx_conc[row_index, , drop = FALSE]
}

#' Identifiers Whose Row Counts Differ Between Two Tables
#'
#' @param prob_ids,conc_ids Character vectors of identifiers, one per row.
#' @return Character vector with one entry per identifier whose number of rows
#'   differs, in the form `"id (rows in prob_ids vs rows in conc_ids)"`; empty
#'   if every identifier has the same number of rows in both.
#'
#' @keywords internal
id_count_mismatch <- function(prob_ids, conc_ids) {
  ids <- unique(c(prob_ids, conc_ids))
  n_prob <- tabulate(match(prob_ids, ids), nbins = length(ids))
  n_conc <- tabulate(match(conc_ids, ids), nbins = length(ids))
  differ <- n_prob != n_conc
  sprintf("%s (%d vs %d)", ids[differ], n_prob[differ], n_conc[differ])
}

#' Describe Why Two Identifier Columns Do Not Pair Up
#'
#' Explains, for the error of [validate_data_alignment()], which identifiers
#' keep the probability and concentration data from being combined row by
#' row, and what to do about each kind.
#'
#' @param prob_ids,conc_ids Character vectors of identifiers, one per row of
#'   the probability and of the concentration data.
#' @param id_col Name of the identifier column, for the message.
#' @return A string that starts with a space, or `""` if every identifier has
#'   the same number of rows in both. It names the identifiers missing from
#'   the concentration data (a unit without a measurement needs a row with
#'   empty measurement columns), those missing from the probability data, and
#'   those present in both with different numbers of rows (a unit with several
#'   probability rows, such as grid cells, needs its concentration row
#'   repeated once per row).
#'
#' @keywords internal
describe_id_mismatch <- function(prob_ids, conc_ids, id_col) {
  ids <- unique(c(prob_ids, conc_ids))
  n_prob <- tabulate(match(prob_ids, ids), nbins = length(ids))
  n_conc <- tabulate(match(conc_ids, ids), nbins = length(ids))
  no_conc <- n_conc == 0
  no_prob <- n_prob == 0
  differ <- !no_conc & !no_prob & n_prob != n_conc
  paste0(
    if (any(no_conc)) {
      paste0(
        " Missing from the concentration data: ",
        format_id_sample(ids[no_conc]), ". Both files need the same units: ",
        "give a unit without a measurement a concentration row with empty ",
        "measurement columns (one per probability row), so that it uses the ",
        "modeled probabilities alone."
      )
    },
    if (any(no_prob)) {
      paste0(
        " Missing from the probability data: ",
        format_id_sample(ids[no_prob]), ". Both files need the same units: ",
        "remove those concentration rows, or add the units to the ",
        "probability data."
      )
    },
    if (any(differ)) {
      paste0(
        " Rows per '", id_col, "' value (probability vs concentration ",
        "data) differ for: ",
        format_id_sample(sprintf(
          "%s (%d vs %d)", ids[differ], n_prob[differ], n_conc[differ]
        )),
        ". The files are combined row by row, so a unit with several rows in ",
        "the probability data (for example, one per grid cell) needs its ",
        "concentration row repeated once per row, in the same order."
      )
    },
    collapse = ""
  )
}

#' Format a Sample of Identifiers for an Error Message
#'
#' @param ids Character vector of identifiers.
#' @param n Maximum number to show.
#' @return A single string.
#'
#' @keywords internal
format_id_sample <- function(ids, n = 5) {
  if (length(ids) == 0) {
    return("none")
  }
  shown <- paste(ids[seq_len(min(n, length(ids)))], collapse = ", ")
  if (length(ids) > n) {
    shown <- paste0(shown, ", ... (", length(ids), " total)")
  }
  shown
}

#' Convert Concentration Lognormal to Multinomial
#'
#' @param datmatx_conc Concentration data frame
#' @param conc_mean_col Column name for concentration lognormal meanlog
#' @param conc_sd_col Column name for concentration lognormal sdlog
#' @param cutoff_config List with cutoff values and number of categories
#' @param return_prob_matrix Whether to return the probability matrix. Default
#'   TRUE. If FALSE, returns the modified data frame.
#' @return Probability matrix or modified data frame
#'
#' @keywords internal
convert_conc_to_multinomial <- function(
  datmatx_conc,
  conc_mean_col,
  conc_sd_col,
  cutoff_config,
  return_prob_matrix = TRUE
) {
  cutoffs <- cutoff_config$cutoffs
  n_categories <- cutoff_config$n_categories

  # Create column names dynamically
  prob_cols <- paste0("conc_C", seq_len(n_categories), "v2")

  # Initialize probability columns
  for (col in prob_cols) {
    datmatx_conc[[col]] <- 0
  }

  # If data.frame, convert to data.table
  if (!data.table::is.data.table(datmatx_conc)) {
    datmatx_conc <- data.table::as.data.table(datmatx_conc, header = TRUE)
  }

  # Calculate probabilities for each category
  for (i in seq_len(n_categories)) {
    if (i == 1) {
      # First category: 0 to first cutoff
      lower_bound <- 0
      upper_bound <- cutoffs[1]
    } else if (i == n_categories) {
      # Last category: last cutoff to infinity
      lower_bound <- cutoffs[length(cutoffs)]
      upper_bound <- Inf
    } else {
      # Middle categories: between cutoffs
      lower_bound <- cutoffs[i - 1]
      upper_bound <- cutoffs[i]
    }

    # Calculate cumulative probabilities
    if (upper_bound == Inf) {
      prob_upper <- 1
    } else {
      prob_upper <- plnorm(
        upper_bound,
        meanlog = datmatx_conc[[conc_mean_col]],
        sdlog = datmatx_conc[[conc_sd_col]]
      )
    }

    prob_lower <- plnorm(
      lower_bound,
      meanlog = datmatx_conc[[conc_mean_col]],
      sdlog = datmatx_conc[[conc_sd_col]]
    )

    # Assign probability for this category
    datmatx_conc[[prob_cols[i]]] <- prob_upper - prob_lower
  }

  # After calculating probabilities in convert_conc_to_multinomial
  prob_cols <- paste0("conc_C", seq_len(n_categories), "v2")
  row_sums <- rowSums(datmatx_conc[, prob_cols, with = FALSE])
  for (col in prob_cols) {
    # Normalize probabilities
    datmatx_conc[[col]] <- datmatx_conc[[col]] / row_sums
  }

  # Check if normalization is needed
  # tolerance <- 1e-12
  # needs_normalization <- any(abs(row_sums - 1) > tolerance)

  # if (needs_normalization) {
  #   warning(
  #     "Row sums deviate from 1.0, applying normalization. Max deviation: ",
  #     max(abs(row_sums - 1))
  #   )

  #   # Normalize only if needed
  #   for (col in prob_cols) {
  #   # Normalize probabilities
  #   datmatx_conc[[col]] <- datmatx_conc[[col]] / row_sums
  # }
  # } else {
  #   message("Row sums are within tolerance, no normalization needed")
  # }

  if (!return_prob_matrix) {
    return(datmatx_conc)
  }
  # Extract and return the probability matrix
  rasterprob_conc <- as.matrix(datmatx_conc[, prob_cols, with = FALSE])
  return(rasterprob_conc)
}

#' Create Weighted Probability Matrix
#'
#' Combines the modeled and measured probabilities of each row, weighted by
#' the share of the population using private wells:
#' `pwell / 100 * modeled + (1 - pwell / 100) * measured`, where `pwell` is
#' the row's `pwell_col` value, a percentage from 0 to 100.
#'
#' A probability row with any missing value is missing as a whole. Rows that
#' cannot be combined use the complete source alone:
#' \itemize{
#'   \item a missing measured row (no concentration, or a missing meanlog or
#'     sdlog) gives the modeled probabilities alone;
#'   \item a missing modeled row gives the measured probabilities alone
#'     ([load_and_process_exposure_data()] then sets the row to `NA` if
#'     another row of its unit has modeled probabilities, so that only a unit
#'     without any modeled row uses the measured probabilities alone);
#'   \item if both rows are complete but the `pwell_col` value is missing,
#'     the modeled probabilities are used alone, with a warning;
#'   \item if both rows are missing, the combined row is `NA`:
#'     [impute_exposure()] leaves it out of its unit, and reports a unit
#'     without any other valid row as having no valid probability vector.
#' }
#'
#' @param rasterprob_model Modeled probability matrix
#' @param rasterprob_conc Concentration-derived probability matrix
#' @param datmatx_conc Concentration data frame
#' @param pwell_col Column name for the percentage (0-100) of the population
#'   using private wells, which is the weight of the modeled probabilities
#' @return Combined weighted probability matrix
#'
#' @keywords internal
create_weighted_prob_matrix <- function(
  rasterprob_model,
  rasterprob_conc,
  datmatx_conc,
  pwell_col
) {
  w_private <- datmatx_conc[[pwell_col]] / 100
  w_public <- 1 - w_private

  # Element-wise multiplication and addition for final weighted probability
  result <- (rasterprob_model * w_private) + (rasterprob_conc * w_public)

  # A probability row with any NA is missing as a whole. Rows that cannot be
  # combined use the complete source alone, or stay NA if neither is complete.
  model_ok <- rowSums(is.na(rasterprob_model)) == 0
  conc_ok <- rowSums(is.na(rasterprob_conc)) == 0
  no_weight <- model_ok & conc_ok & is.na(w_private)
  if (any(no_weight)) {
    warning(
      "pwell_col '", pwell_col, "' is missing for ", sum(no_weight),
      " row(s) that have both modeled and measured probabilities. Those ",
      "rows use the modeled probabilities alone.",
      call. = FALSE
    )
  }
  use_model <- model_ok & (!conc_ok | is.na(w_private))
  use_conc <- !model_ok & conc_ok
  result[use_model, ] <- rasterprob_model[use_model, , drop = FALSE]
  result[use_conc, ] <- rasterprob_conc[use_conc, , drop = FALSE]
  result[!model_ok & !conc_ok, ] <- NA_real_

  return(result)
}


#' Generate Default Concentration Cutoffs Based on Probability Categories
#'
#' Used when `conc_cutoffs` is `NULL`. The schemes are fixed values on the
#' arsenic scale, in ug/L: `c(5)` for 2 categories, `c(5, 10)` for 3,
#' `c(2.5, 5, 10)` for 4, `c(1, 5, 10, 20)` for 5, `c(1, 3, 5, 10, 20)` for 6
#' and `c(1, 2.5, 5, 7.5, 10, 20)` for 7. From 8 categories, the cutoffs are
#' spaced logarithmically from 0.5 to 50 ([generate_logarithmic_cutoffs()]).
#' They are not meaningful for other contaminants or units (for example PM2.5
#' in ug/m3 or nitrate in mg/L): supply `conc_cutoffs` for those. Either way,
#' `cat_label` needs one label per category.
#'
#' @param n_categories Number of probability categories
#' @return Numeric vector of concentration cutoffs
#'
#' @keywords internal
generate_default_conc_cutoffs <- function(n_categories) {

  # Define cutoff schemes for different numbers of categories
  cutoff_schemes <- list(
    "2" = c(5),                    # 2 categories: <5, >=5
    "3" = c(5, 10),                # 3 categories: <5, 5-10, >10 (default)
    "4" = c(2.5, 5, 10),           # 4 categories: <2.5, 2.5-5, 5-10, >10
    "5" = c(1, 5, 10, 20),         # 5 categories: <1, 1-5, 5-10, 10-20, >20
    "6" = c(1, 3, 5, 10, 20),      # 6 categories: <1, 1-3, 3-5, 5-10, 10-20, >20
    "7" = c(1, 2.5, 5, 7.5, 10, 20) # 7 categories: fine-grained
  )

  if (as.character(n_categories) %in% names(cutoff_schemes)) {
    cutoffs <- cutoff_schemes[[as.character(n_categories)]]
  } else {
    # For unusual numbers of categories, generate logarithmic spacing
    cutoffs <- generate_logarithmic_cutoffs(n_categories)
  }

  return(cutoffs)
}

#' Generate Logarithmic Cutoffs for Unusual Category Counts
#'
#' The cutoffs are rounded to one decimal place, or to as many more as needed
#' to keep them distinct (from 37 categories, one decimal place would merge
#' neighbouring cutoffs into zero-width categories).
#'
#' @param n_categories Number of categories
#' @return Numeric vector of logarithmically spaced cutoffs
#'
#' @keywords internal
generate_logarithmic_cutoffs <- function(n_categories) {

  if (n_categories < 2) {
    stop("Must have at least 2 categories")
  }

  # Generate logarithmically spaced cutoffs from 0.5 to 50 ug/L
  min_cutoff <- 0.5
  max_cutoff <- 50

  # Generate n_categories-1 cutoffs (for n_categories bins)
  log_cutoffs <- seq(
    log(min_cutoff),
    log(max_cutoff),
    length.out = n_categories - 1
  )
  cutoffs <- exp(log_cutoffs)

  # Round to reasonable precision, keeping the cutoffs distinct
  digits <- 1
  while (anyDuplicated(round(cutoffs, digits))) {
    digits <- digits + 1
  }
  cutoffs <- round(cutoffs, digits)

  return(cutoffs)
}

#' Validate and Process Concentration Cutoffs
#' @param conc_cutoffs Numeric vector of cutoff values
#' @param validate_cutoffs Whether to perform validation
#' @return List with processed cutoffs
#'
#' @keywords internal
validate_conc_cutoffs <- function(conc_cutoffs, validate_cutoffs = TRUE) {

  if (validate_cutoffs) {
    # Check cutoffs are numeric and sorted
    if (!is.numeric(conc_cutoffs)) {
      stop("conc_cutoffs must be numeric")
    }

    if (!identical(conc_cutoffs, sort(conc_cutoffs))) {
      stop("conc_cutoffs must be in ascending order")
    }

    # Check for negative values
    if (any(conc_cutoffs < 0)) {
      stop("conc_cutoffs cannot contain negative values")
    }
  }

  return(list(
    cutoffs = conc_cutoffs,
    n_categories = length(conc_cutoffs) + 1
  ))
}

#' Validate Category Alignment Between Probability and Concentration Data
#'
#' @param n_prob_categories Number of probability categories
#' @param conc_cutoffs Concentration cutoff values
#' @return TRUE if aligned, otherwise stops with error
#'
#' @keywords internal
validate_category_alignment <- function(n_prob_categories, conc_cutoffs) {

  n_conc_categories <- length(conc_cutoffs) + 1

  if (n_prob_categories != n_conc_categories) {
    stop(sprintf(
      paste0(
        "Category mismatch: probability data has %d categories but ",
        "concentration cutoffs define %d categories. ",
        "Please adjust conc_cutoffs or prob_cols to have ",
        "matching numbers of categories."
      ),
      n_prob_categories, n_conc_categories
    ))
  }

  return(TRUE)
}
