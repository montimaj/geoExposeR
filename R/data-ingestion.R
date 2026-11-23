#' Data Ingestion Functions for geoExposeR
#'
#' Functions for preparing input data from raw sources including:
#' GeoTIFF probability rasters, measured concentration data,
#' health outcome data formatting, and Census/population data integration.
#'
#' @name data-ingestion
#' @keywords internal
NULL

# Declare global variables for data.table/dplyr NSE
utils::globalVariables(c(
  ".", ".N", "FIPS", "mean_conc", "sd_conc", "conc_sdlog", "conc_meanlog",
  "prob_cat1", "prob_cat2", "prob_cat3", "total", "..cols_to_keep",
  "..prob_data_cols"
))

#' Prepare Modeled Probability Data from GeoTIFFs
#'
#' Extracts exposure probability estimates from GeoTIFF rasters
#' and aggregates them by geographic unit (e.g., county) to create the
#' CSV format required by geoExposeR.
#'
#' @param prob_rasters A named list of file paths to GeoTIFF rasters containing
#'   exceedance probabilities, as fractions between 0 and 1. Names should
#'   indicate thresholds (e.g.,
#'   `list(gt1 = "prob_gt1.tif", gt5 = "prob_gt5.tif", gt10 = "prob_gt10.tif")`):
#'   each cutoff is matched to the raster whose name contains it as a whole
#'   number, so `gt1` matches a cutoff of 1 but not 10. If a cutoff matches no
#'   name, the first two rasters are used in order, with a warning. Rasters
#'   with values outside 0-1 (e.g., stored as percentages) are an error;
#'   values at most 1e-6 below 0 or above 1, such as the rounding noise of a
#'   float32 raster, are set to 0 or 1.
#' @param boundaries An sf object containing polygon boundaries (e.g., counties)
#'   for spatial aggregation.
#' @param id_col Character. Column name in `boundaries` containing the
#'   geographic identifier. Supports any identifier format (FIPS codes, census
#'   tract IDs, ZIP codes, custom IDs). Default is "GEOID".
#' @param pop_data Optional data frame with population data. Should have columns
#'   for geographic ID and private well population, with one row per unit. Its
#'   identifiers are matched to those of `boundaries` as text, ignoring the
#'   leading zeros of numeric codes (so 6001 matches "06001").
#' @param pop_id_col Character. Column name in `pop_data` for geographic ID.
#'   Default is "GEOID".
#' @param pop_well_col Character. Column name in `pop_data` for private well
#'   population. Default is "private_well_pop".
#' @param extraction_method Character. Method for extracting raster values:
#'   "centroid" (faster) or "mean" (more accurate). Default is "mean". The
#'   centroid method uses a point on the unit's surface instead for a unit
#'   whose centroid lies outside it (e.g., a concave or multipart unit).
#' @param cutoffs Numeric vector of length 2 specifying concentration
#'   cutoffs in ug/L for creating categories. Default is `c(5, 10)` for
#'   categories: <5, 5-10, >=10.
#' @param output_file Optional file path to save the resulting CSV.
#'
#' @return A data.table with one row per feature of `boundaries`, in the same
#'   order, and the columns `GEOID10` (the identifier from `id_col`) and
#'   `prob_C1`, `prob_C2` and `prob_C3` (the multinomial probabilities of the
#'   three exposure categories), plus `Wells_2010` (from `pop_well_col`) when
#'   `pop_data` is given.
#'
#' @details
#' The function converts exceedance probabilities (P(conc > threshold)) to
#' multinomial probabilities that sum to 1:
#' \itemize{
#'   \item Category 1: P(conc < lower_cutoff) = 1 - P(conc > lower_cutoff)
#'   \item Category 2: P(lower <= conc < upper) = P(conc > lower) - P(conc > upper)
#'   \item Category 3: P(conc >= upper_cutoff) = P(conc > upper_cutoff)
#' }
#'
#' A unit outside the rasters, or on their NoData cells, gets `NA` for all
#' three probabilities, with a warning that names it. Where P(conc > upper)
#' exceeds P(conc > lower) (inconsistent rasters), the middle category is set
#' to 0 and the probabilities are rescaled to sum to 1, with a warning.
#'
#' @section Required Packages:
#' This function requires the `terra` and `sf` packages, and the "mean"
#' extraction method also requires `exactextractr`.
#'
#' @examples
#' \dontrun{
#' # Load required packages
#' library(terra)
#' library(sf)
#'
#' # Define raster paths
#' rasters <- list(
#'   gt5 = "path/to/prob_gt5.tif",
#'   gt10 = "path/to/prob_gt10.tif"
#' )
#'
#' # Load county boundaries
#' counties <- st_read("path/to/counties.shp")
#'
#' # Extract and format probability data
#' prob_data <- prepare_prob_data(
#'   prob_rasters = rasters,
#'   boundaries = counties,
#'   id_col = "GEOID",
#'   cutoffs = c(5, 10),
#'   output_file = "prob_model_output.csv"
#' )
#' }
#'
#' @export
prepare_prob_data <- function(
  prob_rasters,
  boundaries,
  id_col = "GEOID",
  pop_data = NULL,
  pop_id_col = "GEOID",
  pop_well_col = "private_well_pop",
  extraction_method = c("mean", "centroid"),
  cutoffs = c(5, 10),
  output_file = NULL
) {
  # Validate inputs
 extraction_method <- match.arg(extraction_method)

  # Validate rasters input
  if (!is.list(prob_rasters) || length(prob_rasters) < 1) {
    stop("'prob_rasters' must be a non-empty list of file paths")
  }

  # The names give the thresholds, so every raster needs its own
  raster_names <- names(prob_rasters)
  if (is.null(raster_names) || anyNA(raster_names) ||
      any(raster_names == "") || anyDuplicated(raster_names) > 0) {
    stop(
      "'prob_rasters' must be a named list with a different name for each ",
      "raster, giving its threshold (e.g. list(gt5 = ..., gt10 = ...))"
    )
  }

  # Validate boundaries
  if (!inherits(boundaries, "sf")) {
    stop("'boundaries' must be an sf object")
  }

  if (!id_col %in% names(boundaries)) {
    stop(
      "Column '", id_col, "' not found in boundaries. ",
      "Available columns: ", paste(names(boundaries), collapse = ", ")
    )
  }

  # Validate cutoffs
  if (!is.numeric(cutoffs) || length(cutoffs) != 2 || anyNA(cutoffs) ||
      cutoffs[1] >= cutoffs[2]) {
    stop("'cutoffs' must be a numeric vector of length 2 with cutoffs[1] < cutoffs[2]")
  }

  for (name in raster_names) {
    path <- prob_rasters[[name]]
    if (!is.character(path) || length(path) != 1 || is.na(path)) {
      stop(
        "Each element of 'prob_rasters' must be a file path; '", name,
        "' is a ", class(path)[1], " object"
      )
    }
    if (!file.exists(path)) {
      stop("Raster file not found: ", path)
    }
  }

  if (length(prob_rasters) < 2) {
    stop("Need at least 2 probability rasters for 3-category model")
  }

  # Match each cutoff to the raster whose name contains it as a whole number
  # (gt5 matches 5, but not 15 or 1.5)
  lower_idx <- match_cutoff_raster(cutoffs[1], raster_names)
  upper_idx <- match_cutoff_raster(cutoffs[2], raster_names)

  if (length(lower_idx) == 0 || length(upper_idx) == 0) {
    lower_idx <- 1L
    upper_idx <- 2L
    warning(
      "Could not automatically match cutoffs to probability columns. ",
      "Using first two probability columns in order: '",
      raster_names[lower_idx], "' for ", cutoffs[1], " and '",
      raster_names[upper_idx], "' for ", cutoffs[2], "."
    )
  } else if (length(lower_idx) > 1 || length(upper_idx) > 1 ||
             lower_idx == upper_idx) {
    stop(
      "Could not match each cutoff to a single probability raster (",
      cutoffs[1], ": ", paste(raster_names[lower_idx], collapse = ", "), "; ",
      cutoffs[2], ": ", paste(raster_names[upper_idx], collapse = ", "),
      "). Name each raster after its own threshold, e.g. gt5 and gt10."
    )
  }
  lower_name <- raster_names[lower_idx]
  upper_name <- raster_names[upper_idx]

  # Load rasters
  message("Loading GeoTIFF rasters...")
  raster_list <- lapply(raster_names, function(name) {
    path <- prob_rasters[[name]]
    r <- terra::rast(path)
    message("  Loaded: ", name, " (", path, ")")
    return(r)
  })
  names(raster_list) <- raster_names

  # Extract values of the two rasters used, based on method
  message("Extracting probabilities using '", extraction_method, "' method...")
  used <- c(lower_name, upper_name)

  if (extraction_method == "centroid") {
    # Use centroids (faster) - suppress sf warnings about longitude/latitude
    geometry <- sf::st_geometry(boundaries)
    points <- suppressWarnings(sf::st_centroid(geometry))
    # A centroid can fall outside a concave or multipart unit (e.g. in a bay),
    # where it would read another unit's cells or NoData: use a point on the
    # unit's surface for those
    hits <- sf::st_intersects(points, geometry)
    outside <- !vapply(
      seq_along(hits), function(i) i %in% hits[[i]], logical(1)
    )
    if (any(outside)) {
      points[outside] <- suppressWarnings(
        sf::st_point_on_surface(geometry[outside])
      )
    }
    points_vect <- terra::vect(sf::st_sf(geometry = points))

    extracted <- lapply(used, function(name) {
      vals <- terra::extract(raster_list[[name]], points_vect)
      return(vals[, 2])  # Second column contains the values
    })

  } else {
    # Use polygon means (more accurate)
    extracted <- lapply(used, function(name) {
      exactextractr::exact_extract(raster_list[[name]], boundaries, fun = "mean")
    })
  }
  names(extracted) <- used

  message("Converting to multinomial probabilities...")
  ids <- boundaries[[id_col]]

  # Exceedance probabilities are fractions: a raster stored as percent would
  # otherwise be clipped into plausible-looking but wrong probabilities.
  # Values at most 1e-6 outside 0-1 are float32 rounding noise (float32
  # values near 1 are about 1.2e-7 apart) and are clamped into 0-1.
  tolerance <- 1e-6
  for (name in used) {
    values <- extracted[[name]]
    if (any(values < -tolerance | values > 1 + tolerance, na.rm = TRUE)) {
      value_range <- range(values, na.rm = TRUE)
      stop(
        "Probability raster '", name, "' has values outside 0-1 (",
        format(value_range[1], digits = 10), " to ",
        format(value_range[2], digits = 10),
        "). Exceedance probabilities must be fractions; divide a raster ",
        "stored as percent by 100."
      )
    }
    extracted[[name]] <- pmin(pmax(values, 0), 1)
  }

  # Computed from plain vectors, so no raster name can clash with a column
  p_lower <- extracted[[lower_name]]
  p_upper <- extracted[[upper_name]]

  # A unit outside the rasters (or on NoData cells) has no probabilities. A
  # partly missing row would be invalid downstream, so the whole row is NA.
  missing <- is.na(p_lower) | is.na(p_upper)
  if (any(missing)) {
    warning(
      sum(missing), " geographic unit(s) have no value in probability raster '",
      lower_name, "' or '", upper_name, "' (outside the rasters or NoData), ",
      "so their probabilities are NA: ", format_id_sample(ids[missing])
    )
  }

  # P(conc > upper) cannot exceed P(conc > lower): such units are clipped
  crossed <- !missing & p_upper > p_lower
  if (any(crossed)) {
    warning(
      sum(crossed), " geographic unit(s) have a higher exceedance probability ",
      "in '", upper_name, "' (upper cutoff) than in '", lower_name,
      "' (lower cutoff), so their middle category is set to 0 and their ",
      "probabilities are rescaled to sum to 1: ", format_id_sample(ids[crossed])
    )
  }

  # Calculate multinomial probabilities
  # Category 1: conc < lower_cutoff
  # Category 2: lower_cutoff <= conc < upper_cutoff
  # Category 3: conc >= upper_cutoff
  prob_c1 <- pmax(0, 1 - p_lower)
  prob_c2 <- pmax(0, p_lower - p_upper)
  prob_c3 <- pmax(0, p_upper)

  # Normalize to ensure sum = 1 (the sum exceeds 1 only for crossed units)
  total_prob <- prob_c1 + prob_c2 + prob_c3
  result <- data.table::data.table(
    GEOID = ids,
    prob_C1 = ifelse(missing, NA_real_, prob_c1 / total_prob),
    prob_C2 = ifelse(missing, NA_real_, prob_c2 / total_prob),
    prob_C3 = ifelse(missing, NA_real_, prob_c3 / total_prob)
  )

  # Add population data if provided
  if (!is.null(pop_data)) {
    message("Adding population data...")
    pop_dt <- data.table::as.data.table(pop_data)

    if (!pop_id_col %in% names(pop_dt)) {
      warning(
        "Population GEOID column '", pop_id_col, "' not found. ",
        "Skipping population data."
      )
    } else if (!pop_well_col %in% names(pop_dt)) {
      warning(
        "Population well column '", pop_well_col, "' not found. ",
        "Skipping population data."
      )
    } else {
      # Match identifiers as text, ignoring leading zeros, so that a table
      # read with integer IDs (6001) still matches "06001"; match() keeps the
      # row order and count of the boundaries
      pop_keys <- id_merge_keys(pop_dt[[pop_id_col]])
      unit_keys <- id_merge_keys(result$GEOID)
      stop_on_repeated_ids(
        pop_keys, unit_keys, pop_dt[[pop_id_col]], "pop_data", pop_id_col
      )
      idx <- match(unit_keys, pop_keys, incomparables = NA)
      data.table::set(result, j = "Wells_2010", value = pop_dt[[pop_well_col]][idx])

      n_matched <- sum(!is.na(idx))
      message(
        "  ", n_matched, "/", nrow(result),
        " geographic units matched in population data"
      )
      if (n_matched == 0 && nrow(result) > 0) {
        warning(
          "No geographic unit matched an identifier in population column '",
          pop_id_col, "', so Wells_2010 is NA for every unit."
        )
      }
    }
  }

  # Rename GEOID to GEOID10 for compatibility
  data.table::setnames(result, "GEOID", "GEOID10")

  # Save to file if requested
  if (!is.null(output_file)) {
    message("Saving to: ", output_file)
    data.table::fwrite(result, output_file)
  }

  message("Done! Created probability data with ", nrow(result), " geographic units.")
  return(result)
}


#' Prepare Measured Concentration Data with Lognormal Parameters
#'
#' Processes measured concentration data and converts to lognormal
#' distribution parameters required by geoExposeR.
#'
#' @param conc_data A data frame containing concentration measurements. Can be
#'   raw measurements or summary statistics. The concentration, population,
#'   mean, SD and private-well columns must be numeric: text such as "<1" is
#'   an error that shows the offending values.
#' @param id_col Character. Column name containing geographic identifiers.
#'   Default is "county_fips".
#' @param concentration_col Character. Column name containing
#'   concentrations. Default is "concentration".
#' @param population_col Optional character. Column name for population served
#'   by each water system, used for weighted averaging of raw input. The
#'   populations are used as numbers of people (frequency weights), so give
#'   them in persons rather than thousands or shares: the weighted standard
#'   deviation divides by the total population minus 1. A name that is not a
#'   column of `conc_data` is an error.
#' @param private_well_pct_col Optional character. Column name containing
#'   private well percentage (0-100), returned as `PWELL_private_pct`. For raw
#'   input, each unit gets the first non-missing value of its rows (including
#'   rows without a usable concentration), with a warning if a unit's values
#'   differ. A name that is not a column of `conc_data` is an error. If NULL,
#'   must be provided separately or merged from another source (e.g., with
#'   [add_well_percentages()]); summary input then keeps a
#'   `PWELL_private_pct` column it already has.
#' @param input_type Character. Type of input data: "raw" for individual
#'   measurements, "summary" for pre-aggregated statistics. Default is "raw".
#' @param mean_col Character. For summary input, column name for mean
#'   concentration. Default is "mean_concentration".
#' @param sd_col Character. For summary input, column name for standard
#'   deviation. Default is "sd_concentration".
#' @param default_sdlog Numeric. Fallback sdlog, used only when the conversion
#'   gives a missing, non-finite or zero sdlog for a measured unit (for
#'   example, a standard deviation so small relative to the mean that sdlog
#'   rounds to 0).
#'   A unit without a usable standard deviation instead gets one of half its
#'   mean (see Details). Default is 1.0.
#' @param min_concentration Numeric. Floor applied to each unit's mean
#'   concentration before conversion, so that a unit measured only as 0 can
#'   still be converted. Default is 0.1.
#' @param output_file Optional file path to save the resulting CSV.
#'
#' @return A data.table with the columns `GEOID10` (the identifier from
#'   `id_col`), `conc_meanlog` and `conc_sdlog` (the mean and standard
#'   deviation of log concentration), `PWELL_private_pct` when a private-well
#'   percentage is available (see `private_well_pct_col`), and `n_systems`
#'   (the number of measurements of each unit used, 0 for a unit without a
#'   usable concentration) for raw input, or when summary input already has
#'   that column. Raw input gives one row per unit, every unit of the input
#'   included, in order of first appearance; summary input gives one row per
#'   input row.
#'
#' @details
#' The function converts arithmetic mean and standard deviation to lognormal
#' parameters using the following formulas:
#' \deqn{meanlog = \log(\mu^2 / \sqrt{\sigma^2 + \mu^2})}
#' \deqn{sdlog = \sqrt{\log(1 + \sigma^2/\mu^2)}}
#'
#' where \eqn{\mu} is the arithmetic mean and \eqn{\sigma} is the standard
#' deviation of the concentrations.
#'
#' For raw input, zero concentrations are kept, so a measured 0 (for example,
#' a non-detect) lowers its unit's mean. Missing concentrations are dropped, and
#' negative values are dropped with a warning. A unit whose concentrations are
#' all missing or negative has no measurement: its row is kept with `NA` for
#' `conc_meanlog` and `conc_sdlog`, and a message gives the number of such
#' units. It therefore uses the modeled probabilities alone, and the file
#' still has a row for every unit, as [perform_sensitivity_analysis()]
#' requires. If no concentration at all is zero or positive, the function
#' stops.
#'
#' Each unit's mean is floored at `min_concentration` before conversion. A unit
#' without a usable standard deviation (a single measurement, identical
#' measurements, or a summary row without one) gets a standard deviation of
#' half its floored mean, so a unit whose mean is below the floor (including a
#' mean of 0) gets the floor and half of it.
#'
#' For summary input, a unit whose mean is missing has no measurement: its row
#' is kept with `NA` for `conc_meanlog` and `conc_sdlog`, and a message gives
#' the number of such units. It therefore uses the modeled probabilities alone,
#' as with `conc_raw_col` in [perform_sensitivity_analysis()].
#'
#' With `population_col`, a measurement with a missing or negative population
#' is left out of the weighted mean, with a warning, and a unit with no usable
#' population (missing, zero or negative) is averaged without weights.
#'
#' @examples
#' \dontrun{
#' # Example with raw concentration data
#' conc_raw <- data.frame(
#'   county_fips = c("06001", "06001", "06003", "06003"),
#'   concentration = c(2.5, 3.1, 8.2, 7.5),
#'   population_served = c(50000, 25000, 10000, 15000)
#' )
#'
#' conc_processed <- prepare_conc_data(
#'   conc_data = conc_raw,
#'   id_col = "county_fips",
#'   concentration_col = "concentration",
#'   population_col = "population_served",
#'   input_type = "raw",
#'   output_file = "conc_lognormal.csv"
#' )
#' }
#'
#' @export
prepare_conc_data <- function(
  conc_data,
  id_col = "county_fips",
  concentration_col = "concentration",
  population_col = NULL,
  private_well_pct_col = NULL,
  input_type = c("raw", "summary"),
  mean_col = "mean_concentration",
  sd_col = "sd_concentration",
  default_sdlog = 1.0,
  min_concentration = 0.1,
  output_file = NULL
) {
  input_type <- match.arg(input_type)

  # Convert to data.table
  dt <- data.table::as.data.table(conc_data)

  # Validate geoid column
  if (!id_col %in% names(dt)) {
    stop(
      "Geographic ID column '", id_col, "' not found. ",
      "Available columns: ", paste(names(dt), collapse = ", ")
    )
  }

  # A misspelled optional column would otherwise be ignored without notice
  if (!is.null(private_well_pct_col) && !private_well_pct_col %in% names(dt)) {
    stop(
      "Private well percentage column '", private_well_pct_col, "' not found. ",
      "Available columns: ", paste(names(dt), collapse = ", ")
    )
  }
  pwell_values <- NULL
  if (!is.null(private_well_pct_col)) {
    pwell_values <- as_numeric_column(
      dt[[private_well_pct_col]],
      paste0("private_well_pct_col '", private_well_pct_col, "'")
    )
  }

  # The computations below use only the needed columns, under fixed names, so
  # that no other column of conc_data can stand in for an argument (e.g. one
  # named min_concentration) or collide with an output column
  if (input_type == "raw") {
    # Validate concentration column
    if (!concentration_col %in% names(dt)) {
      stop(
        "Concentration column '", concentration_col, "' not found. ",
        "Available columns: ", paste(names(dt), collapse = ", ")
      )
    }
    if (!is.null(population_col) && !population_col %in% names(dt)) {
      stop(
        "Population column '", population_col, "' not found. ",
        "Available columns: ", paste(names(dt), collapse = ", ")
      )
    }

    message("Processing raw concentration measurements...")

    # Use zero and positive concentrations: a measured 0 (e.g. a non-detect)
    # lowers its unit's mean. Missing concentrations are left out, and
    # negative values are left out with a warning. A unit with no usable
    # concentration is kept, without a measurement (see below).
    conc_values <- as_numeric_column(
      dt[[concentration_col]],
      paste0("concentration_col '", concentration_col, "'")
    )
    n_negative <- sum(!is.na(conc_values) & conc_values < 0)
    if (n_negative > 0) {
      warning(
        "concentration_col '", concentration_col, "' contains ", n_negative,
        " negative value(s). They are dropped before aggregation.",
        call. = FALSE
      )
    }
    usable_rows <- !is.na(conc_values) & conc_values >= 0

    if (!any(usable_rows)) {
      stop("No non-negative concentration values found")
    }

    # Every row is kept, so that every unit gets an output row, in order of
    # first appearance; the aggregates use only the rows flagged in use_row.
    # The columns have fixed names, so no input column can replace them.
    work <- data.table::data.table(
      unit_id = dt[[id_col]],
      conc_value = conc_values,
      use_row = usable_rows
    )

    # Aggregate by geographic unit. A unit without a usable concentration
    # gets NA for its mean and SD, and 0 measurements.
    if (!is.null(population_col)) {
      # Population-weighted aggregation. A measurement with a missing or
      # negative population cannot be weighted, so it is left out of the
      # weighted mean; a unit with no usable population (missing, zero or
      # negative) is averaged without weights.
      pop_values <- as_numeric_column(
        dt[[population_col]], paste0("population_col '", population_col, "'")
      )
      n_bad_pop <- sum(usable_rows & (is.na(pop_values) | pop_values < 0))
      if (n_bad_pop > 0) {
        warning(
          "population_col '", population_col, "' is missing or negative for ",
          n_bad_pop, " measurement(s). They are left out of the ",
          "population-weighted mean; a unit with no usable population is ",
          "averaged without weights.",
          call. = FALSE
        )
      }
      message("Using population-weighted averaging...")
      data.table::set(work, j = "pop_value", value = pop_values)
      # as.numeric() avoids integer overflow in the weighted sums
      result <- work[, {
        measured_rows <- .SD[[3L]]
        conc <- as.numeric(.SD[[1L]][measured_rows])
        pop <- as.numeric(.SD[[2L]][measured_rows])
        usable <- !is.na(pop) & pop > 0
        if (length(conc) == 0) {
          list(mean_conc = NA_real_, sd_conc = NA_real_, n_systems = 0L)
        } else if (any(usable)) {
          list(
            mean_conc = stats::weighted.mean(conc[usable], pop[usable]),
            # One value, or identical values, has no usable spread, and
            # wtd.var() can return rounding noise there: leave it NA so the
            # half-mean fallback below applies
            sd_conc = if (length(unique(conc[usable])) > 1) {
              sqrt(Hmisc::wtd.var(conc[usable], pop[usable]))
            } else {
              NA_real_
            },
            n_systems = length(conc)
          )
        } else {
          list(
            mean_conc = mean(conc),
            sd_conc = stats::sd(conc),
            n_systems = length(conc)
          )
        }
      }, by = "unit_id", .SDcols = c("conc_value", "pop_value", "use_row")]
    } else {
      # Simple averaging
      result <- work[, {
        conc <- .SD[[1L]][.SD[[2L]]]
        list(
          mean_conc = if (length(conc) > 0) mean(conc) else NA_real_,
          sd_conc = stats::sd(conc),
          n_systems = length(conc)
        )
      }, by = "unit_id", .SDcols = c("conc_value", "use_row")]
    }
    unit_n_systems <- result$n_systems

    # First non-missing private-well value of each unit, from all its rows
    # (a unit without a usable concentration keeps its value too)
    unit_pwell <- NULL
    if (!is.null(pwell_values)) {
      data.table::set(work, j = "pwell_value", value = pwell_values)
      pwell_by_unit <- work[, {
        values <- .SD[[1L]][!is.na(.SD[[1L]])]
        list(first_value = values[1L], n_values = length(unique(values)))
      }, by = "unit_id", .SDcols = "pwell_value"]
      n_differing <- sum(pwell_by_unit$n_values > 1)
      if (n_differing > 0) {
        warning(
          "private_well_pct_col '", private_well_pct_col, "' has different ",
          "values within ", n_differing, " unit(s). The first non-missing ",
          "value of each unit is used.",
          call. = FALSE
        )
      }
      unit_pwell <- pwell_by_unit$first_value[
        match(result$unit_id, pwell_by_unit$unit_id)
      ]
    }

  } else {
    # Summary input type
    message("Processing summary concentration statistics...")

    # Validate required columns
    if (!mean_col %in% names(dt)) {
      stop(
        "Mean column '", mean_col, "' not found. ",
        "Available columns: ", paste(names(dt), collapse = ", ")
      )
    }
    mean_values <- as_numeric_column(
      dt[[mean_col]], paste0("mean_col '", mean_col, "'")
    )

    if (sd_col %in% names(dt)) {
      sd_values <- as_numeric_column(
        dt[[sd_col]], paste0("sd_col '", sd_col, "'")
      )
    } else {
      message("SD column not found. Using a standard deviation of half ",
              "each unit's mean.")
      sd_values <- rep(NA_real_, nrow(dt))
    }

    result <- data.table::data.table(
      unit_id = dt[[id_col]],
      mean_conc = mean_values,
      sd_conc = sd_values
    )

    # Summary input keeps the PWELL_private_pct and n_systems columns it
    # already has, as it always did
    unit_pwell <- pwell_values
    if (is.null(unit_pwell) && "PWELL_private_pct" %in% names(dt)) {
      unit_pwell <- dt[["PWELL_private_pct"]]
    }
    unit_n_systems <- dt[["n_systems"]]
  }

  # Convert to lognormal parameters
  message("Converting to lognormal parameters...")
  mean_conc <- result$mean_conc
  sd_conc <- result$sd_conc

  # A unit without a finite mean (a missing summary mean, or raw values that
  # are all missing or negative) has no measurement: its parameters stay NA,
  # so it uses the modeled probabilities alone
  measured <- is.finite(mean_conc)
  if (any(!measured)) {
    message(
      sum(!measured), " unit(s) have no ",
      if (input_type == "raw") {
        "usable concentration (all their values are missing or negative)"
      } else {
        "mean concentration"
      },
      ", so their conc_meanlog and conc_sdlog are NA and they use the ",
      "modeled probabilities alone."
    )
  }

  # Floor the mean first, so that the half-mean SD of a unit whose mean is
  # below the floor (e.g. one measured only as 0) is half the floor
  mean_conc <- pmax(mean_conc, min_concentration)
  # Handle missing/zero SD
  sd_conc <- ifelse(is.na(sd_conc) | sd_conc <= 0, mean_conc * 0.5, sd_conc)

  # Calculate lognormal parameters
  # meanlog = log(mu^2 / sqrt(sigma^2 + mu^2))
  # sdlog = sqrt(log(1 + sigma^2/mu^2))
  conc_meanlog <- log(mean_conc^2 / sqrt(sd_conc^2 + mean_conc^2))
  conc_sdlog <- sqrt(log(1 + (sd_conc^2 / mean_conc^2)))

  # Handle edge cases of measured units
  # An sdlog of 0 (an SD tiny relative to the mean, where log(1 + x) rounds
  # to 0) is invalid too
  conc_sdlog[measured & (is.na(conc_sdlog) | !is.finite(conc_sdlog) |
                           conc_sdlog <= 0)] <- default_sdlog
  conc_meanlog[measured & !is.finite(conc_meanlog)] <- log(min_concentration)
  conc_meanlog[!measured] <- NA_real_
  conc_sdlog[!measured] <- NA_real_

  # Assemble the output columns
  result <- data.table::data.table(
    GEOID10 = result$unit_id,
    conc_meanlog = conc_meanlog,
    conc_sdlog = conc_sdlog
  )
  if (!is.null(unit_pwell)) {
    data.table::set(result, j = "PWELL_private_pct", value = unit_pwell)
  }
  if (!is.null(unit_n_systems)) {
    data.table::set(result, j = "n_systems", value = unit_n_systems)
  }

  # Save to file if requested
  if (!is.null(output_file)) {
    message("Saving to: ", output_file)
    data.table::fwrite(result, output_file)
  }

  message("Done! Created concentration data with ", nrow(result), " geographic units.")
  return(result)
}


#' Format Health Outcome Data for geoExposeR
#'
#' Formats and validates health outcome data to ensure compatibility with
#' geoExposeR's requirements.
#'
#' @param health_data A data frame containing health outcomes and covariates.
#' @param id_col Character. Column name containing geographic identifiers
#'   (e.g., FIPS codes). Default is "FIPS". Identifiers made only of digits
#'   (e.g., 6001, or "6001" as text) are zero-padded to `geoid_digits`;
#'   other identifiers (e.g., "P001") are kept unchanged, and a missing
#'   identifier stays `NA`. The result is written to a column named `FIPS`.
#' @param outcome_cols Character vector. Column names of health outcome
#'   variables to include (at least one).
#' @param covariate_cols Optional character vector. Column names of covariate
#'   variables to include.
#' @param geoid_digits Integer. Number of digits that numeric identifiers are
#'   zero-padded to. Default is 5 (county level); use 11 for census tracts.
#'   Longer identifiers are kept unchanged.
#' @param validate Logical. Whether to perform validation checks. Default TRUE.
#' @param output_file Optional file path to save the resulting file.
#' @param output_format Character. Output format: "txt" (tab-delimited) or
#'   "csv". Default is "txt".
#'
#' @return A data.table with the column `FIPS` (the formatted identifiers),
#'   followed by `outcome_cols` and the `covariate_cols` that exist. `id_col`
#'   itself is not kept unless it is `FIPS`.
#'
#' @details
#' The function performs the following operations:
#' \itemize{
#'   \item Formats identifiers: numeric codes are zero-padded to
#'     `geoid_digits` digits, and other identifiers are kept unchanged
#'   \item Validates that outcome columns exist and contain valid data
#'   \item Optionally validates data ranges for common health outcomes
#' }
#' Values are otherwise kept as they are: missing-value codes such as -9 or
#' 9999 are not converted to `NA`.
#'
#' @examples
#' \dontrun{
#' health <- data.frame(
#'   FIPS = c(6001, 6003, 6005),
#'   BWT = c(3200, 3150, NA),
#'   OEGEST = c(39.2, 38.8, 40.1),
#'   MAGE = c(28, 32, 25)
#' )
#'
#' formatted <- format_health_data(
#'   health_data = health,
#'   id_col = "FIPS",
#'   outcome_cols = c("BWT", "OEGEST"),
#'   covariate_cols = c("MAGE"),
#'   output_file = "health_outcomes.txt"
#' )
#' }
#'
#' @export
format_health_data <- function(
  health_data,
  id_col = "FIPS",
  outcome_cols,
  covariate_cols = NULL,
  geoid_digits = 5,
  validate = TRUE,
  output_file = NULL,
  output_format = c("txt", "csv")
) {
  output_format <- match.arg(output_format)

  if (length(outcome_cols) == 0) {
    stop("'outcome_cols' must name at least one column")
  }
  if (!is.numeric(geoid_digits) || length(geoid_digits) != 1 ||
      is.na(geoid_digits) || geoid_digits < 1 ||
      geoid_digits != round(geoid_digits)) {
    stop("'geoid_digits' must be a single positive whole number")
  }

  # Convert to data.table
  dt <- data.table::as.data.table(health_data)

  # Validate geoid column
  if (!id_col %in% names(dt)) {
    stop(
      "Geographic ID column '", id_col, "' not found. ",
      "Available columns: ", paste(names(dt), collapse = ", ")
    )
  }

  # Validate outcome columns
  missing_outcomes <- outcome_cols[!outcome_cols %in% names(dt)]
  if (length(missing_outcomes) > 0) {
    stop(
      "Outcome columns not found: ", paste(missing_outcomes, collapse = ", "),
      ". Available columns: ", paste(names(dt), collapse = ", ")
    )
  }

  # Validate covariate columns
  if (!is.null(covariate_cols)) {
    missing_covs <- covariate_cols[!covariate_cols %in% names(dt)]
    if (length(missing_covs) > 0) {
      warning(
        "Covariate columns not found (will be skipped): ",
        paste(missing_covs, collapse = ", ")
      )
      covariate_cols <- covariate_cols[covariate_cols %in% names(dt)]
    }
  }

  message("Formatting health outcome data...")

  # Format identifiers element by element: numeric codes (e.g. FIPS 6001) are
  # zero-padded; factors give their labels, other identifiers (e.g. P001 or
  # an 11-digit tract) are kept, and NA stays NA
  data.table::set(
    dt, j = "FIPS",
    value = zero_pad_ids(ids_as_text(dt[[id_col]]), geoid_digits)
  )

  # Select columns to keep
  cols_to_keep <- c("FIPS", outcome_cols)
  if (!is.null(covariate_cols) && length(covariate_cols) > 0) {
    cols_to_keep <- c(cols_to_keep, covariate_cols)
  }

  result <- dt[, ..cols_to_keep]

  # Validation checks
  if (validate) {
    message("Performing validation checks...")

    # Check for all-NA outcomes
    for (col in outcome_cols) {
      if (all(is.na(result[[col]]))) {
        warning("Outcome column '", col, "' contains all NA values")
      }
    }

    # Check common outcome ranges
    common_outcomes <- list(
      BWT = c(200, 6000),      # Birth weight in grams
      OEGEST = c(20, 45),      # Gestational age in weeks
      SBP = c(60, 250),        # Systolic blood pressure
      DBP = c(30, 150)         # Diastolic blood pressure
    )

    for (col in outcome_cols) {
      if (col %in% names(common_outcomes)) {
        range_check <- common_outcomes[[col]]
        vals <- result[[col]][!is.na(result[[col]])]
        if (length(vals) > 0) {
          if (min(vals) < range_check[1] || max(vals) > range_check[2]) {
            warning(
              "Outcome '", col, "' has values outside expected range [",
              range_check[1], ", ", range_check[2], "]. ",
              "Actual range: [", min(vals), ", ", max(vals), "]"
            )
          }
        }
      }
    }

    # Check for duplicate FIPS codes (warn if present)
    n_unique <- length(unique(result$FIPS))
    if (n_unique < nrow(result)) {
      message(
        "Note: ", nrow(result) - n_unique, " duplicate FIPS codes found. ",
        "This is expected for individual-level data."
      )
    }

    # Report missing data summary, including missing identifiers
    for (col in c("FIPS", outcome_cols, covariate_cols)) {
      n_missing <- sum(is.na(result[[col]]))
      if (n_missing > 0) {
        pct_missing <- round(100 * n_missing / nrow(result), 1)
        message("  Column '", col, "': ", n_missing, " missing values (", pct_missing, "%)")
      }
    }
  }

  # Save to file if requested
  if (!is.null(output_file)) {
    message("Saving to: ", output_file)
    if (output_format == "txt") {
      data.table::fwrite(result, output_file, sep = "\t")
    } else {
      data.table::fwrite(result, output_file)
    }
  }

  message(
    "Done! Formatted health data with ", nrow(result), " records and ",
    length(outcome_cols), " outcomes."
  )
  return(result)
}


#' Add Private Well Population Percentages
#'
#' Merges private well percentage data into probability or concentration datasets.
#'
#' @param target_data A data.table or data frame to add well percentages to.
#' @param well_data A data frame containing private well percentages by
#'   geographic unit, with one row per unit.
#' @param target_id_col Character. Column name for geographic ID in
#'   target_data. Default is "GEOID10".
#' @param well_id_col Character. Column name for geographic ID in
#'   well_data. Default is "GEOID".
#' @param well_pct_col Character. Column name for private well percentage.
#'   Default is "private_well_pct".
#' @param output_col Character. Name for the output column. Default is
#'   "PWELL_private_pct".
#'
#' @return A data.table with the rows and columns of `target_data`, in their
#'   original order, plus `output_col`. An existing `output_col` is replaced,
#'   with a message.
#'
#' @details
#' Identifiers are matched as text, ignoring the leading zeros of numeric
#' codes, so a table read back with integer identifiers (6001) still matches
#' "06001". A row of `target_data` without a match gets `NA`. If `well_data`
#' has more than one row for an identifier of `target_data`, the function
#' stops, since the percentage would be ambiguous. A message reports how many
#' records matched, and a warning is given if none did.
#'
#' @examples
#' \dontrun{
#' # Add well percentages to concentration data
#' census_wells <- data.frame(
#'   GEOID = c("06001", "06003"),
#'   private_well_pct = c(15.2, 28.7)
#' )
#'
#' conc_with_wells <- add_well_percentages(
#'   target_data = conc_data,
#'   well_data = census_wells,
#'   well_pct_col = "private_well_pct"
#' )
#' }
#'
#' @export
add_well_percentages <- function(
  target_data,
  well_data,
  target_id_col = "GEOID10",
  well_id_col = "GEOID",
  well_pct_col = "private_well_pct",
  output_col = "PWELL_private_pct"
) {
  # Convert to data.tables
  target_dt <- data.table::as.data.table(target_data)
  well_dt <- data.table::as.data.table(well_data)

  # Validate columns
  if (!target_id_col %in% names(target_dt)) {
    stop("Column '", target_id_col, "' not found in target_data")
  }
  if (!well_id_col %in% names(well_dt)) {
    stop("Column '", well_id_col, "' not found in well_data")
  }
  if (!well_pct_col %in% names(well_dt)) {
    stop("Column '", well_pct_col, "' not found in well_data")
  }

  # Match identifiers as text, ignoring leading zeros, so that a table read
  # with integer IDs (6001) still matches "06001". match() keeps the row order
  # and count of target_data, and replaces rather than duplicates output_col.
  target_keys <- id_merge_keys(target_dt[[target_id_col]])
  well_keys <- id_merge_keys(well_dt[[well_id_col]])
  stop_on_repeated_ids(
    well_keys, target_keys, well_dt[[well_id_col]], "well_data", well_id_col
  )
  idx <- match(target_keys, well_keys, incomparables = NA)

  if (output_col %in% names(target_dt)) {
    message("Replacing the existing '", output_col, "' column of target_data.")
  }
  data.table::set(target_dt, j = output_col, value = well_dt[[well_pct_col]][idx])

  # Report merge results
  n_matched <- sum(!is.na(idx))
  n_total <- nrow(target_dt)
  message(
    "Merged well percentages: ", n_matched, "/", n_total,
    " (", round(100 * n_matched / n_total, 1), "%) records matched"
  )
  if (n_matched == 0 && n_total > 0) {
    warning(
      "No record of target_data matched an identifier in well_data. Check ",
      "that '", target_id_col, "' and '", well_id_col, "' hold the same ",
      "kind of identifier."
    )
  }

  return(target_dt)
}


#' Subset Data by Geographic Area
#'
#' Filters prepared datasets to a specific geographic subset (state, region,
#' or custom list of geographic IDs).
#'
#' @param data A data.table or data frame to subset.
#' @param id_col Character. Column name for geographic IDs. Default is "GEOID10".
#' @param state_fips Optional character vector. Two-digit state FIPS codes to
#'   include (a one-digit code, or a number such as 6, is zero-padded; anything
#'   else is an error). Data will be filtered to counties within these states.
#' @param geoid_list Optional character vector. Specific geographic IDs to
#'   include, matched ignoring the leading zeros of numeric codes.
#' @param geoid_pattern Optional character. Regular expression pattern to match
#'   geographic IDs.
#'
#' @return A subset of the input data matching the specified criteria, as a
#'   data.table with rows in their original order. A warning is given if no
#'   row matches.
#'
#' @details
#' Identifiers are compared as zero-padded text: a county code read back as a
#' number (6001, as [data.table::fread()] reads "06001") is padded to five
#' digits before the state codes, list and pattern are applied. The state
#' filter keeps identifiers whose first two digits are one of `state_fips`, so
#' it suits county codes and longer GEOIDs stored as text.
#'
#' @examples
#' \dontrun{
#' # Subset to California counties (state FIPS = "06")
#' ca_data <- subset_by_geography(
#'   data = prob_data,
#'   state_fips = "06"
#' )
#'
#' # Subset to specific counties
#' selected <- subset_by_geography(
#'   data = prob_data,
#'   geoid_list = c("06001", "06003", "06005")
#' )
#' }
#'
#' @export
subset_by_geography <- function(
  data,
  id_col = "GEOID10",
  state_fips = NULL,
  geoid_list = NULL,
  geoid_pattern = NULL
) {
  dt <- data.table::as.data.table(data)

  if (!id_col %in% names(dt)) {
    stop("Column '", id_col, "' not found in data")
  }

  original_rows <- nrow(dt)

  # Compare identifiers as zero-padded text, so that a county code read back
  # as a number (6001) is 06001 again
  ids <- zero_pad_ids(ids_as_text(dt[[id_col]]), 5)
  keep_rows <- rep(TRUE, original_rows)

  if (!is.null(state_fips)) {
    states <- ids_as_text(state_fips)
    if (length(states) == 0 || anyNA(states) ||
        !all(grepl("^[0-9]{1,2}$", states))) {
      stop(
        "'state_fips' must contain one- or two-digit state FIPS codes ",
        "(e.g. \"06\"); got: ", paste(states, collapse = ", ")
      )
    }
    states <- zero_pad_ids(states, 2)
    # Filter by state FIPS (first 2 digits of county FIPS)
    keep_rows <- keep_rows & substr(ids, 1, 2) %in% states
    message("Filtered to states: ", paste(states, collapse = ", "))
  }

  if (!is.null(geoid_list)) {
    keep_rows <- keep_rows & !is.na(ids) &
      id_merge_keys(ids) %in% id_merge_keys(geoid_list)
    message("Filtered to ", length(geoid_list), " specified geographic IDs")
  }

  if (!is.null(geoid_pattern)) {
    keep_rows <- keep_rows & grepl(geoid_pattern, ids)
    message("Filtered by pattern: ", geoid_pattern)
  }

  # A single symbol as i is evaluated here, not as a column of dt
  dt <- dt[keep_rows]

  message(
    "Subset complete: ", nrow(dt), "/", original_rows,
    " records retained (", round(100 * nrow(dt) / original_rows, 1), "%)"
  )
  if (nrow(dt) == 0 && original_rows > 0) {
    warning("No records matched the geographic filter, so the result is empty.")
  }

  return(dt)
}


#' Validate Prepared Input Files
#'
#' Performs comprehensive validation of prepared input files to ensure they
#' are ready for use with geoExposeR.
#'
#' @param prob_file Path to the prepared probability data CSV file.
#' @param conc_file Path to the prepared concentration lognormal parameters CSV file.
#' @param health_file Path to the prepared health outcome file.
#' @param prob_id_col Character. GEOID column in probability data. Default "GEOID10".
#' @param conc_id_col Character. GEOID column in concentration data. Default "GEOID10".
#' @param health_id_col Character. GEOID column in health data. Default "FIPS".
#' @param prob_data_cols Character vector. Probability column names in probability data.
#' @param fix_issues Logical. Reserved for future use: it currently has no
#'   effect (the files are only checked, never changed), and `TRUE` gives a
#'   warning. Default is FALSE.
#'
#' @return A list with validation results including:
#'   \itemize{
#'     \item valid: Logical indicating if all checks passed
#'     \item issues: Character vector of identified issues
#'     \item warnings: Character vector of warnings (non-critical)
#'     \item summary: Summary statistics for each dataset
#'   }
#'
#' @details
#' Besides missing files and columns, the issues include probability,
#' `conc_meanlog`, `conc_sdlog` and `PWELL_private_pct` columns that are not
#' numeric (e.g., text such as "<1"), a probability column with no values,
#' probabilities below 0 or above 1, sdlog values that are not positive,
#' `PWELL_private_pct` values outside 0-100, and identifiers present in only
#' one of the two exposure files: [perform_sensitivity_analysis()] needs the
#' same units in both, so a unit without a measurement needs a concentration
#' row with empty `conc_meanlog` and `conc_sdlog` (as [prepare_conc_data()]
#' writes it). The warnings include probability rows with missing values or
#' sums other than 1, a `conc_meanlog`, `conc_sdlog` or `PWELL_private_pct`
#' column with no values, `PWELL_private_pct` values that all lie between 0
#' and 1 (fractions rather than percentages), meanlog values outside -5 to 10,
#' health records without an identifier, identifiers that are not 5
#' characters long, and problems reported while reading the health file. The
#' separator of the health file is detected, so a `.txt` file may be tab-,
#' comma- or otherwise delimited, and its empty fields are read as missing
#' values.
#'
#' @examples
#' \dontrun{
#' validation <- validate_prepared_inputs(
#'   prob_file = "prob_model.csv",
#'   conc_file = "conc_params.csv",
#'   health_file = "health_outcomes.txt"
#' )
#'
#' if (validation$valid) {
#'   message("All validations passed!")
#' } else {
#'   cat("Issues found:\n")
#'   cat(paste(validation$issues, collapse = "\n"))
#' }
#' }
#'
#' @export
validate_prepared_inputs <- function(
  prob_file,
  conc_file,
  health_file,
  prob_id_col = "GEOID10",
  conc_id_col = "GEOID10",
  health_id_col = "FIPS",
  prob_data_cols = c("prob_C1", "prob_C2", "prob_C3"),
  fix_issues = FALSE
) {
  if (isTRUE(fix_issues)) {
    warning(
      "'fix_issues' is reserved for future use and has no effect: the files ",
      "are only checked, not changed.",
      call. = FALSE
    )
  }

  issues <- character(0)
  warnings <- character(0)
  summary_list <- list()

  message("Validating prepared input files...\n")

  # ===== Probability Data Validation =====
  message("Checking probability data...")
  if (!file.exists(prob_file)) {
    issues <- c(issues, paste("Probability file not found:", prob_file))
  } else {
    prob_dt <- data.table::fread(prob_file)
    summary_list$prob <- list(
      n_rows = nrow(prob_dt),
      n_cols = ncol(prob_dt),
      columns = names(prob_dt)
    )

    # Check GEOID column
    if (!prob_id_col %in% names(prob_dt)) {
      issues <- c(issues, paste("Probability data missing GEOID column:", prob_id_col))
    }

    # Check probability columns
    missing_prob <- prob_data_cols[!prob_data_cols %in% names(prob_dt)]
    if (length(missing_prob) > 0) {
      issues <- c(issues, paste(
        "Probability data missing probability columns:",
        paste(missing_prob, collapse = ", ")
      ))
    } else {
      # A column read as text (e.g. one cell "missing") cannot be checked
      # numerically: report it instead of failing
      column_issues <- character(0)
      for (col in prob_data_cols) {
        values <- prob_dt[[col]]
        if (!has_values(values)) {
          column_issues <- c(column_issues, paste0(
            "Probability data: column '", col, "' has no values"
          ))
        } else if (!is.numeric(values)) {
          column_issues <- c(column_issues, paste0(
            "Probability data: column '", col, "' is not numeric (values such as ",
            non_numeric_sample(values), ")"
          ))
        }
      }
      issues <- c(issues, column_issues)

      if (length(column_issues) == 0) {
        probs <- as.matrix(prob_dt[, ..prob_data_cols])

        # A row with a missing probability is not a valid probability vector
        complete_rows <- stats::complete.cases(probs)
        if (any(!complete_rows)) {
          warnings <- c(warnings, paste(
            "Probability data:", sum(!complete_rows),
            "rows have missing probabilities"
          ))
        }

        # Check probability sums
        prob_sums <- rowSums(probs[complete_rows, , drop = FALSE])
        bad_sums <- sum(abs(prob_sums - 1) > 0.01)
        if (bad_sums > 0) {
          warnings <- c(warnings, paste(
            "Probability data:", bad_sums, "rows have probability sums != 1"
          ))
        }

        # Check for negative probabilities, and for percentages
        if (any(probs < 0, na.rm = TRUE)) {
          issues <- c(issues, "Probability data: Negative probabilities found")
        }
        if (any(probs > 1, na.rm = TRUE)) {
          issues <- c(issues, paste(
            "Probability data: Probabilities above 1 found",
            "(they must be fractions, not percentages)"
          ))
        }
      }
    }

    message("  ", nrow(prob_dt), " geographic units")
  }

  # ===== Concentration Data Validation =====
  message("Checking concentration data...")
  if (!file.exists(conc_file)) {
    issues <- c(issues, paste("Concentration file not found:", conc_file))
  } else {
    conc_dt <- data.table::fread(conc_file)
    summary_list$conc <- list(
      n_rows = nrow(conc_dt),
      n_cols = ncol(conc_dt),
      columns = names(conc_dt)
    )

    # Check GEOID column
    if (!conc_id_col %in% names(conc_dt)) {
      issues <- c(issues, paste("Concentration data missing GEOID column:", conc_id_col))
    }

    # Check lognormal columns
    if (!"conc_meanlog" %in% names(conc_dt)) {
      issues <- c(issues, "Concentration data missing 'conc_meanlog' column")
    } else if (!has_values(conc_dt$conc_meanlog)) {
      warnings <- c(warnings, paste(
        "Concentration data: 'conc_meanlog' has no values, so no unit has a",
        "measured concentration"
      ))
    } else if (!is.numeric(conc_dt$conc_meanlog)) {
      issues <- c(issues, paste0(
        "Concentration data: 'conc_meanlog' is not numeric (values such as ",
        non_numeric_sample(conc_dt$conc_meanlog), ")"
      ))
    } else {
      # Check meanlog range
      meanlog_range <- range(conc_dt$conc_meanlog, na.rm = TRUE)
      if (meanlog_range[1] < -5 || meanlog_range[2] > 10) {
        warnings <- c(warnings, paste(
          "Concentration data: meanlog values outside typical range [-5, 10]:",
          "actual [", meanlog_range[1], ",", meanlog_range[2], "]"
        ))
      }
    }

    if (!"conc_sdlog" %in% names(conc_dt)) {
      warnings <- c(warnings, "Concentration data missing 'conc_sdlog' column (will use default)")
    } else if (!has_values(conc_dt$conc_sdlog)) {
      warnings <- c(warnings, "Concentration data: 'conc_sdlog' has no values")
    } else if (!is.numeric(conc_dt$conc_sdlog)) {
      issues <- c(issues, paste0(
        "Concentration data: 'conc_sdlog' is not numeric (values such as ",
        non_numeric_sample(conc_dt$conc_sdlog), ")"
      ))
    } else {
      # Check sdlog is positive
      if (any(conc_dt$conc_sdlog <= 0, na.rm = TRUE)) {
        issues <- c(issues, "Concentration data: sdlog must be positive")
      }
    }

    # Check private well percentage
    if (!"PWELL_private_pct" %in% names(conc_dt)) {
      warnings <- c(warnings, "Concentration data missing 'PWELL_private_pct' column")
    } else if (!has_values(conc_dt$PWELL_private_pct)) {
      warnings <- c(warnings, "Concentration data: 'PWELL_private_pct' has no values")
    } else if (!is.numeric(conc_dt$PWELL_private_pct)) {
      issues <- c(issues, paste0(
        "Concentration data: 'PWELL_private_pct' is not numeric (values such as ",
        non_numeric_sample(conc_dt$PWELL_private_pct), ")"
      ))
    } else {
      pwell_range <- range(conc_dt$PWELL_private_pct, na.rm = TRUE)
      if (pwell_range[1] < 0 || pwell_range[2] > 100) {
        issues <- c(issues, paste(
          "Concentration data: PWELL_private_pct must be between 0 and 100:",
          "actual [", pwell_range[1], ",", pwell_range[2], "]"
        ))
      } else if (pwell_range[2] <= 1) {
        warnings <- c(warnings, paste(
          "Concentration data: every PWELL_private_pct value is between 0 and",
          "1. It is a percentage (0-100), so multiply fractions by 100"
        ))
      }
    }

    message("  ", nrow(conc_dt), " geographic units")
  }

  # ===== Health Data Validation =====
  message("Checking health outcome data...")
  if (!file.exists(health_file)) {
    issues <- c(issues, paste("Health file not found:", health_file))
  } else {
    # The separator is detected, as the analysis's loader detects it, so a
    # .txt file may be tab-, comma- or otherwise delimited. keepLeadingZeros
    # keeps codes such as 06001 as text, so the FIPS check below sees all five
    # digits. Empty fields are missing values, as the analysis reads them. A
    # warning of fread() (e.g. about a malformed file) is reported as a
    # validation warning.
    health <- tryCatch({
      withCallingHandlers(
        data.table::fread(health_file, keepLeadingZeros = TRUE,
                          na.strings = c("", "NA")),
        warning = function(w) {
          warnings <<- c(warnings, paste("Health file:", conditionMessage(w)))
          invokeRestart("muffleWarning")
        }
      )
    }, error = function(e) {
      issues <<- c(issues, paste("Could not read health file:", e$message))
      return(NULL)
    })

    if (!is.null(health)) {
      summary_list$health <- list(
        n_rows = nrow(health),
        n_cols = ncol(health),
        columns = names(health)
      )

      # Check GEOID column
      if (!health_id_col %in% names(health)) {
        issues <- c(issues, paste("Health missing GEOID column:", health_id_col))
      } else {
        fips_vals <- health[[health_id_col]]
        # A record without an identifier cannot be matched to an exposure
        n_missing_ids <- sum(is.na(fips_vals))
        if (n_missing_ids > 0) {
          warnings <- c(warnings, paste0(
            "Health: ", n_missing_ids, " records have a missing '",
            health_id_col, "' value"
          ))
        }
        # Check FIPS format
        if (any(nchar(as.character(fips_vals)) != 5, na.rm = TRUE)) {
          warnings <- c(warnings, "Health: Some FIPS codes are not 5 digits")
        }
      }

      message("  ", nrow(health), " records")
    }
  }

  # ===== Cross-file validation =====
  message("Checking geographic ID alignment...")
  # inherits = FALSE: only the tables read above, never an object of the same
  # name in the calling environment
  if (exists("prob_dt", inherits = FALSE) && exists("conc_dt", inherits = FALSE) &&
      prob_id_col %in% names(prob_dt) && conc_id_col %in% names(conc_dt)) {
    # Compared as text, as perform_sensitivity_analysis() compares them
    prob_ids <- unique(as.character(prob_dt[[prob_id_col]]))
    conc_ids <- unique(as.character(conc_dt[[conc_id_col]]))

    common_ids <- intersect(prob_ids, conc_ids)
    prob_only <- setdiff(prob_ids, conc_ids)
    conc_only <- setdiff(conc_ids, prob_ids)

    # perform_sensitivity_analysis() combines the two files row by row and
    # stops when a unit is missing from either of them
    message("  ", length(common_ids), " geographic IDs in both datasets")
    if (length(prob_only) > 0) {
      issues <- c(issues, paste0(
        length(prob_only), " IDs in probability data only (",
        format_id_sample(prob_only), "). perform_sensitivity_analysis() ",
        "needs the same units in both exposure files: give a unit without a ",
        "measurement a concentration row with empty measurement columns ",
        "(conc_meanlog and conc_sdlog), so that it uses the modeled ",
        "probabilities alone"
      ))
    }
    if (length(conc_only) > 0) {
      issues <- c(issues, paste0(
        length(conc_only), " IDs in concentration data only (",
        format_id_sample(conc_only), "). perform_sensitivity_analysis() ",
        "needs the same units in both exposure files: remove those ",
        "concentration rows, or add the units to the probability data"
      ))
    }
  }

  # ===== Report results =====
  message("\n========== Validation Results ==========")

  valid <- length(issues) == 0

  if (valid) {
    message("[OK] All validation checks passed!")
  } else {
    message("[X] ", length(issues), " issue(s) found:")
    for (issue in issues) {
      message("  ERROR: ", issue)
    }
  }

  if (length(warnings) > 0) {
    message("\n", length(warnings), " warning(s):")
    for (warn in warnings) {
      message("  WARNING: ", warn)
    }
  }

  return(list(
    valid = valid,
    issues = issues,
    warnings = warnings,
    summary = summary_list
  ))
}


# ==============================================================================
# Internal helpers
# ==============================================================================

#' Match a Cutoff to Probability Raster Names
#'
#' @param cutoff A concentration cutoff.
#' @param raster_names Names of the probability rasters.
#' @return Indices of the names that contain `cutoff` as a whole number:
#'   `gt5` matches 5, but not 15 or 1.5.
#'
#' @keywords internal
match_cutoff_raster <- function(cutoff, raster_names) {
  numbers <- regmatches(
    raster_names, gregexpr("[0-9]+(\\.[0-9]+)?", raster_names)
  )
  which(vapply(
    numbers, function(x) any(abs(as.numeric(x) - cutoff) < 1e-9), logical(1)
  ))
}

#' Identifiers as Text
#'
#' Converts identifiers to character element by element: factors give their
#' labels, and numbers are written out in full (6001400100, not 6.0014e+09).
#'
#' @param x A vector of identifiers.
#' @return A character vector, with `NA` kept.
#'
#' @keywords internal
ids_as_text <- function(x) {
  if (inherits(x, "integer64") || is.integer(x) || !is.numeric(x)) {
    return(as.character(x))
  }
  text <- rep(NA_character_, length(x))
  whole <- is.finite(x) & x == round(x)
  text[whole] <- formatC(x[whole], format = "f", digits = 0)
  other <- !is.na(x) & !whole
  text[other] <- vapply(
    x[other], format, character(1), scientific = FALSE, trim = TRUE, digits = 15
  )
  text
}

#' Zero-Pad Numeric Identifiers
#'
#' @param ids A character vector of identifiers.
#' @param width Number of digits to pad to.
#' @return `ids`, with each identifier made only of digits (ignoring
#'   surrounding spaces, which are removed) and shorter than `width`
#'   left-padded with zeros. Other identifiers and `NA` are unchanged.
#'
#' @keywords internal
zero_pad_ids <- function(ids, width) {
  digits <- !is.na(ids) & grepl("^\\s*[0-9]+\\s*$", ids)
  ids[digits] <- trimws(ids[digits])
  short <- digits & nchar(ids) < width
  ids[short] <- paste0(strrep("0", width - nchar(ids[short])), ids[short])
  ids
}

#' Identifier Keys for Matching
#'
#' @param x A vector of identifiers.
#' @return A character vector of keys: the identifiers as text, with the
#'   leading zeros (and surrounding spaces) of identifiers made only of digits
#'   removed, so that 6001 and "06001" give the same key.
#'
#' @keywords internal
id_merge_keys <- function(x) {
  keys <- ids_as_text(x)
  digits <- !is.na(keys) & grepl("^\\s*[0-9]+\\s*$", keys)
  keys[digits] <- sub("^0+(?=[0-9])", "", trimws(keys[digits]), perl = TRUE)
  keys
}

#' Stop on Repeated Identifiers in a Lookup Table
#'
#' @param keys Keys of the lookup table's identifiers, from [id_merge_keys()].
#' @param used_keys Keys that will be looked up in the table.
#' @param ids The lookup table's identifiers, for the message.
#' @param table,column Names of the table and of its identifier column, for the
#'   message.
#' @return `NULL`, invisibly. Stops if a key that will be looked up occurs more
#'   than once in the table, since its value would be ambiguous.
#'
#' @keywords internal
stop_on_repeated_ids <- function(keys, used_keys, ids, table, column) {
  repeated <- unique(keys[!is.na(keys) & duplicated(keys)])
  repeated <- repeated[repeated %in% used_keys]
  if (length(repeated) > 0) {
    stop(
      table, " has more than one row for ", length(repeated),
      " identifier(s) in '", column, "': ",
      format_id_sample(unique(ids_as_text(ids)[keys %in% repeated])),
      ". Keep one row per identifier.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Whether a Column Has Any Value
#'
#' @param x A vector.
#' @return `TRUE` if `x` has a value that is neither missing nor blank.
#'
#' @keywords internal
has_values <- function(x) {
  values <- trimws(as.character(x))
  any(!is.na(values) & nzchar(values))
}

#' Sample of the Non-Numeric Values of a Column
#'
#' @param x A vector.
#' @param n Maximum number of values to show.
#' @return A string listing up to `n` distinct values of `x` that are not
#'   numbers, each in double quotes, or `""` if there are none. Missing and
#'   blank values are not counted.
#'
#' @keywords internal
non_numeric_sample <- function(x, n = 3) {
  values <- trimws(as.character(x))
  bad <- unique(values[
    !is.na(values) & nzchar(values) & is.na(suppressWarnings(as.numeric(values)))
  ])
  if (length(bad) == 0) {
    return("")
  }
  paste0("\"", bad[seq_len(min(n, length(bad)))], "\"", collapse = ", ")
}

#' Numeric Version of an Input Column
#'
#' @param x A column of an input table.
#' @param label How to name the column in an error message.
#' @return `x` if it is numeric; otherwise `x` converted to numbers, with
#'   missing and blank values as `NA`. Stops, naming the column and showing a
#'   few of the values, if `x` holds values that are not numbers (e.g., "<1").
#'
#' @keywords internal
as_numeric_column <- function(x, label) {
  if (is.numeric(x)) {
    return(x)
  }
  bad <- non_numeric_sample(x)
  if (nzchar(bad)) {
    stop(
      label, " must be numeric, but it contains non-numeric values such as ",
      bad, ". Convert them to numbers, or to NA if they are missing.",
      call. = FALSE
    )
  }
  suppressWarnings(as.numeric(as.character(x)))
}
