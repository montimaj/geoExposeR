# Tests for the data-ingestion functions (R/data-ingestion.R): regression
# tests for the 1.2.0 fixes and tests for branches the main test file does not
# reach.

# ------------------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------------------

# A new temporary directory
ingest_temp_dir <- function() {
  dir <- tempfile("ingest_")
  dir.create(dir)
  dir
}

# A 4 x 4 GeoTIFF over [-122, -121] x [37, 38], constant or with given values
ingest_raster <- function(values, dir, name) {
  r <- terra::rast(
    nrows = 4, ncols = 4, xmin = -122, xmax = -121, ymin = 37, ymax = 38,
    crs = "EPSG:4326"
  )
  terra::values(r) <- if (length(values) == 1) rep(values, 16) else values
  path <- file.path(dir, paste0(name, ".tif"))
  terra::writeRaster(r, path, overwrite = TRUE)
  path
}

# A square polygon in EPSG:4326
ingest_square <- function(xmin, xmax, ymin = 37, ymax = 38) {
  sf::st_polygon(list(matrix(
    c(xmin, ymin, xmax, ymin, xmax, ymax, xmin, ymax, xmin, ymin),
    ncol = 2, byrow = TRUE
  )))
}

# One county covering the whole raster
ingest_county <- function(id = "06001") {
  sf::st_sf(GEOID = id, geometry = sf::st_sfc(ingest_square(-122, -121), crs = 4326))
}

ingest_probs <- function(result) {
  unname(unlist(result[, c("prob_C1", "prob_C2", "prob_C3")]))
}

# Writes valid prepared probability, concentration and health files, with any
# of the three tables replaced
ingest_prepared_files <- function(dir, prob = NULL, conc = NULL, health = NULL) {
  if (is.null(prob)) {
    prob <- data.frame(
      GEOID10 = c("06001", "06003"),
      prob_C1 = c(0.6, 0.5), prob_C2 = c(0.3, 0.3), prob_C3 = c(0.1, 0.2)
    )
  }
  if (is.null(conc)) {
    conc <- data.frame(
      GEOID10 = c("06001", "06003"), conc_meanlog = c(1, 2),
      conc_sdlog = c(0.5, 0.5), PWELL_private_pct = c(10, 20)
    )
  }
  if (is.null(health)) {
    health <- data.frame(FIPS = c("06001", "06003"), BWT = c(3000, 3100))
  }
  files <- file.path(dir, c("prob.csv", "conc.csv", "health.txt"))
  data.table::fwrite(prob, files[1])
  data.table::fwrite(conc, files[2])
  data.table::fwrite(health, files[3], sep = "\t")
  files
}

ingest_validate <- function(files, ...) {
  suppressMessages(validate_prepared_inputs(files[1], files[2], files[3], ...))
}

# ------------------------------------------------------------------------------
# prepare_prob_data()
# ------------------------------------------------------------------------------

test_that("prepare_prob_data matches cutoffs to whole numbers in raster names", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  gt1 <- ingest_raster(0.7, dir, "gt1")
  gt5 <- ingest_raster(0.4, dir, "gt5")
  gt10 <- ingest_raster(0.1, dir, "gt10")
  gt15 <- ingest_raster(0.1, dir, "gt15")

  # "5" occurs in "gt15", and "1" in "gt10"
  r <- suppressMessages(prepare_prob_data(
    list(gt5 = gt5, gt15 = gt15), ingest_county(), cutoffs = c(5, 15),
    extraction_method = "centroid"
  ))
  expect_equal(ingest_probs(r), c(0.6, 0.3, 0.1), tolerance = 1e-6)

  r <- suppressMessages(prepare_prob_data(
    list(gt1 = gt1, gt10 = gt10), ingest_county(), cutoffs = c(1, 10)
  ))
  expect_equal(ingest_probs(r), c(0.3, 0.6, 0.1), tolerance = 1e-6)

  # The documented three-raster list, with each pair of cutoffs
  rasters <- list(gt1 = gt1, gt5 = gt5, gt10 = gt10)
  r <- suppressMessages(prepare_prob_data(
    rasters, ingest_county(), cutoffs = c(1, 5), extraction_method = "centroid"
  ))
  expect_equal(ingest_probs(r), c(0.3, 0.3, 0.4), tolerance = 1e-6)
  r <- suppressMessages(prepare_prob_data(
    rasters, ingest_county(), cutoffs = c(5, 10), extraction_method = "centroid"
  ))
  expect_equal(ingest_probs(r), c(0.6, 0.3, 0.1), tolerance = 1e-6)

  # Decimal thresholds, and other numbers in the names
  raster_names <- c("pm25_gt12", "gt2.5", "gt25", "gt0.5")
  expect_equal(geoExposeR:::match_cutoff_raster(2.5, raster_names), 2L)
  expect_equal(geoExposeR:::match_cutoff_raster(12, raster_names), 1L)
  expect_equal(geoExposeR:::match_cutoff_raster(25, raster_names), c(1L, 3L))
  expect_equal(geoExposeR:::match_cutoff_raster(5, raster_names), integer(0))
})

test_that("prepare_prob_data stops when a cutoff matches no single raster", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  a <- ingest_raster(0.4, dir, "a")
  b <- ingest_raster(0.3, dir, "b")
  c10 <- ingest_raster(0.1, dir, "c")

  # Two rasters for the lower cutoff
  expect_error(
    suppressMessages(prepare_prob_data(
      list(gt5_2010 = a, gt5_2020 = b, gt10 = c10), ingest_county()
    )),
    "Could not match each cutoff to a single probability raster \\(5: gt5_2010, gt5_2020; 10: gt10\\)"
  )
  # One raster for both cutoffs
  expect_error(
    suppressMessages(prepare_prob_data(
      list(gt5to10 = a, gt20 = c10), ingest_county()
    )),
    "single probability raster \\(5: gt5to10; 10: gt5to10\\)"
  )
})

test_that("prepare_prob_data requires a named list of file paths", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  gt5 <- ingest_raster(0.4, dir, "gt5")
  gt10 <- ingest_raster(0.1, dir, "gt10")

  expect_error(
    suppressMessages(prepare_prob_data(list(gt5, gt10), ingest_county())),
    "'prob_rasters' must be a named list"
  )
  expect_error(
    suppressMessages(prepare_prob_data(list(gt5 = gt5, gt5 = gt10), ingest_county())),
    "'prob_rasters' must be a named list"
  )
  # A SpatRaster instead of its file path (as the README once showed)
  expect_error(
    suppressMessages(prepare_prob_data(
      list(gt5 = terra::rast(gt5), gt10 = gt10), ingest_county()
    )),
    "must be a file path; 'gt5' is a SpatRaster object"
  )
})

test_that("prepare_prob_data validates the cutoffs before reading rasters", {
  expect_error(
    prepare_prob_data(
      list(gt5 = "a.tif", gt10 = "b.tif"), ingest_county(), cutoffs = c("5", "10")
    ),
    "must be a numeric vector of length 2"
  )
  expect_error(
    prepare_prob_data(
      list(gt5 = "a.tif", gt10 = "b.tif"), ingest_county(), cutoffs = c(5, NA)
    ),
    "must be a numeric vector of length 2"
  )
})

test_that("prepare_prob_data refuses exceedance rasters outside 0-1", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  # Stored as percent
  expect_error(
    suppressMessages(prepare_prob_data(
      list(gt5 = ingest_raster(40, dir, "gt5"), gt10 = ingest_raster(10, dir, "gt10")),
      ingest_county(), extraction_method = "centroid"
    )),
    "Probability raster 'gt5' has values outside 0-1 \\(40 to 40\\).*divide"
  )
  expect_error(
    suppressMessages(prepare_prob_data(
      list(gt5 = ingest_raster(0.4, dir, "ok5"), gt10 = ingest_raster(-0.2, dir, "neg10")),
      ingest_county()
    )),
    "Probability raster 'gt10' has values outside 0-1"
  )
})

test_that("prepare_prob_data clamps float32 rounding noise and prints the range in full", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  write_typed <- function(value, name, datatype) {
    r <- terra::rast(
      nrows = 4, ncols = 4, xmin = -122, xmax = -121, ymin = 37, ymax = 38,
      crs = "EPSG:4326"
    )
    terra::values(r) <- rep(value, 16)
    path <- file.path(dir, paste0(name, ".tif"))
    terra::writeRaster(r, path, datatype = datatype, overwrite = TRUE)
    path
  }
  # The float32 value next above 1 (1 + 2^-23) is rounding noise: it used to
  # be rejected as "outside 0-1 (1 to 1)" with advice to divide by 100
  gt5 <- write_typed(1 + 2^-23, "gt5", "FLT4S")
  expect_gt(terra::global(terra::rast(gt5), "max")[[1]], 1)
  gt10 <- write_typed(0.25, "gt10", "FLT4S")
  for (method in c("centroid", "mean")) {
    r <- suppressMessages(prepare_prob_data(
      list(gt5 = gt5, gt10 = gt10), ingest_county(),
      extraction_method = method
    ))
    expect_equal(ingest_probs(r), c(0, 0.75, 0.25), info = method)
  }

  # Beyond the tolerance, the range is printed with enough digits to show it
  expect_error(
    suppressMessages(prepare_prob_data(
      list(gt5 = write_typed(1.00001, "over5", "FLT8S"), gt10 = gt10),
      ingest_county(), extraction_method = "centroid"
    )),
    "has values outside 0-1 \\(1\\.00001 to 1\\.00001\\)"
  )
})

test_that("prepare_prob_data gives a unit outside the rasters NA probabilities with a warning", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  expect_warning(
    r <- suppressMessages(prepare_prob_data(
      list(gt5 = ingest_raster(NA_real_, dir, "gt5"), gt10 = ingest_raster(NA_real_, dir, "gt10")),
      ingest_county(), extraction_method = "mean"
    )),
    "1 geographic unit\\(s\\) have no value in probability raster 'gt5' or 'gt10'.*06001"
  )
  expect_true(all(is.na(ingest_probs(r))))

  # Only one raster is missing there: the whole row is NA, not just part of it
  expect_warning(
    r <- suppressMessages(prepare_prob_data(
      list(gt5 = ingest_raster(0.4, dir, "half5"), gt10 = ingest_raster(NA_real_, dir, "half10")),
      ingest_county(), extraction_method = "centroid"
    )),
    "no value in probability raster"
  )
  expect_true(all(is.na(ingest_probs(r))))
})

test_that("prepare_prob_data reads a concave unit inside it with the centroid method", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  # NoData (e.g. water) in the 2 x 2 core of the raster
  core <- c(6, 7, 10, 11)
  v5 <- rep(0.4, 16)
  v10 <- rep(0.1, 16)
  v5[core] <- NA
  v10[core] <- NA
  rasters <- list(
    gt5 = ingest_raster(v5, dir, "gt5"), gt10 = ingest_raster(v10, dir, "gt10")
  )
  # A U-shaped county around the core: its centroid lies in the core,
  # outside the county
  u_shape <- sf::st_polygon(list(matrix(c(
    -122, 37, -121, 37, -121, 38, -121.25, 38, -121.25, 37.25,
    -121.75, 37.25, -121.75, 38, -122, 38, -122, 37
  ), ncol = 2, byrow = TRUE)))
  county <- sf::st_sf(GEOID = "12087", geometry = sf::st_sfc(u_shape, crs = 4326))
  centroid <- suppressWarnings(sf::st_centroid(sf::st_geometry(county)))
  expect_false(sf::st_intersects(centroid, county, sparse = FALSE)[1, 1])

  r <- suppressMessages(prepare_prob_data(rasters, county, extraction_method = "centroid"))
  expect_equal(ingest_probs(r), c(0.6, 0.3, 0.1), tolerance = 1e-6)
  # The mean method agrees
  r <- suppressMessages(prepare_prob_data(rasters, county, extraction_method = "mean"))
  expect_equal(ingest_probs(r), c(0.6, 0.3, 0.1), tolerance = 1e-6)
})

test_that("prepare_prob_data warns about crossed exceedance rasters and rescales them", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  # P(conc > 10) = 0.3 exceeds P(conc > 5) = 0.2
  expect_warning(
    r <- suppressMessages(prepare_prob_data(
      list(gt5 = ingest_raster(0.2, dir, "gt5"), gt10 = ingest_raster(0.3, dir, "gt10")),
      ingest_county(), extraction_method = "centroid"
    )),
    "1 geographic unit\\(s\\) have a higher exceedance probability in 'gt10'.*06001"
  )
  expect_equal(ingest_probs(r), c(0.8, 0, 0.3) / 1.1, tolerance = 1e-6)
})

test_that("prepare_prob_data accepts rasters named like its internal columns", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  expect_warning(
    r <- suppressMessages(prepare_prob_data(
      list(cat1 = ingest_raster(0.4, dir, "cat1"), cat2 = ingest_raster(0.1, dir, "cat2")),
      ingest_county(), extraction_method = "centroid"
    )),
    "Using first two probability columns in order: 'cat1' for 5 and 'cat2' for 10"
  )
  expect_equal(ingest_probs(r), c(0.6, 0.3, 0.1), tolerance = 1e-6)
})

test_that("prepare_prob_data matches population IDs whatever their type, in boundary order", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  rasters <- list(
    gt5 = ingest_raster(0.4, dir, "gt5"), gt10 = ingest_raster(0.1, dir, "gt10")
  )
  counties <- sf::st_sf(
    GEOID = c("06003", "06001"),
    geometry = sf::st_sfc(
      ingest_square(-122, -121.5), ingest_square(-121.5, -121), crs = 4326
    )
  )

  # Integer IDs, as read by fread, in another order; 99999 is not a county here
  expect_message(
    r <- prepare_prob_data(
      rasters, counties, extraction_method = "centroid",
      pop_data = data.frame(GEOID = c(6001L, 99999L, 6003L), private_well_pop = c(100, 1, 300))
    ),
    "2/2 geographic units matched in population data"
  )
  expect_equal(r$GEOID10, c("06003", "06001"))
  expect_equal(r$Wells_2010, c(300, 100))
  expect_equal(nrow(r), 2)
})

test_that("prepare_prob_data stops on repeated population IDs and warns when none match", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  rasters <- list(
    gt5 = ingest_raster(0.4, dir, "gt5"), gt10 = ingest_raster(0.1, dir, "gt10")
  )

  expect_error(
    suppressMessages(prepare_prob_data(
      rasters, ingest_county(), extraction_method = "centroid",
      pop_data = data.frame(GEOID = c("06001", "06001"), private_well_pop = c(15000, 16000))
    )),
    "pop_data has more than one row for 1 identifier\\(s\\) in 'GEOID': 06001"
  )
  # A repeated ID of another unit does not matter
  r <- suppressMessages(prepare_prob_data(
    rasters, ingest_county(), extraction_method = "centroid",
    pop_data = data.frame(GEOID = c("06001", "06003", "06003"), private_well_pop = c(1, 2, 3))
  ))
  expect_equal(r$Wells_2010, 1)

  expect_warning(
    r <- suppressMessages(prepare_prob_data(
      rasters, ingest_county(), extraction_method = "centroid",
      pop_data = data.frame(GEOID = "32001", private_well_pop = 15000)
    )),
    "No geographic unit matched an identifier in population column 'GEOID'"
  )
  expect_true(is.na(r$Wells_2010))
})

# ------------------------------------------------------------------------------
# prepare_conc_data()
# ------------------------------------------------------------------------------

test_that("prepare_conc_data uses its arguments, not summary columns of the same name", {
  summary_data <- data.frame(
    county_fips = c("06001", "06003"),
    mean_concentration = c(0, 8),
    sd_concentration = c(0, 2),
    min_concentration = c(0, NA),
    default_sdlog = 7
  )

  r <- suppressMessages(prepare_conc_data(summary_data, input_type = "summary"))
  expect_equal(
    r$conc_meanlog,
    c(log(0.1^2 / sqrt(0.05^2 + 0.1^2)), log(8^2 / sqrt(2^2 + 8^2)))
  )
  expect_equal(r$conc_sdlog, c(sqrt(log(1 + 0.5^2)), sqrt(log(1 + 2^2 / 8^2))))

  # The min_concentration argument is applied
  r <- suppressMessages(prepare_conc_data(
    summary_data, input_type = "summary", min_concentration = 0.5
  ))
  expect_equal(r$conc_meanlog[1], log(0.5^2 / sqrt(0.25^2 + 0.5^2)))
})

test_that("prepare_conc_data keeps a summary PWELL_private_pct column", {
  summary_data <- data.frame(
    county_fips = c("06001", "06003"),
    mean_concentration = c(3, 8),
    sd_concentration = c(1, 2),
    PWELL_private_pct = c(15, 40),
    n_systems = c(4L, 2L)
  )

  # Named as the private-well column
  r <- suppressMessages(prepare_conc_data(
    summary_data, input_type = "summary", private_well_pct_col = "PWELL_private_pct"
  ))
  expect_equal(r$PWELL_private_pct, c(15, 40))

  # Not named: summary input still keeps it, and n_systems, as before
  r <- suppressMessages(prepare_conc_data(summary_data, input_type = "summary"))
  expect_equal(
    names(r),
    c("GEOID10", "conc_meanlog", "conc_sdlog", "PWELL_private_pct", "n_systems")
  )
  expect_equal(r$n_systems, c(4L, 2L))
})

test_that("prepare_conc_data leaves a missing summary mean unmeasured", {
  summary_data <- data.frame(
    county_fips = c("06001", "06003", "06005"),
    mean_concentration = c(NA, 8, NA),
    sd_concentration = c(NA, 2, 1)
  )

  expect_message(
    r <- prepare_conc_data(summary_data, input_type = "summary"),
    "2 unit\\(s\\) have no mean concentration"
  )
  expect_equal(r$GEOID10, c("06001", "06003", "06005"))
  expect_equal(r$conc_meanlog, c(NA, log(8^2 / sqrt(2^2 + 8^2)), NA))
  expect_equal(r$conc_sdlog, c(NA, sqrt(log(1 + 2^2 / 8^2)), NA))
})

test_that("prepare_conc_data stops on a misspelled population or private-well column", {
  raw <- data.frame(
    county_fips = "06001", concentration = c(1, 9), pop_served = c(9000, 1000)
  )

  expect_error(
    suppressMessages(prepare_conc_data(raw, population_col = "pop_serve")),
    "Population column 'pop_serve' not found. Available columns: county_fips, concentration, pop_served"
  )
  expect_error(
    suppressMessages(prepare_conc_data(raw, private_well_pct_col = "pwel")),
    "Private well percentage column 'pwel' not found"
  )
  expect_error(
    suppressMessages(prepare_conc_data(
      data.frame(county_fips = "06001", mean_concentration = 3),
      input_type = "summary", private_well_pct_col = "pwel"
    )),
    "Private well percentage column 'pwel' not found"
  )
})

test_that("prepare_conc_data floors the mean before the half-mean SD", {
  # Single measurements below the floor all become the floor, with a
  # standard deviation of half the floor
  raw <- data.frame(
    county_fips = c("06001", "06003", "06005", "06007"),
    concentration = c(0, 1e-10, 0.001, 0.05)
  )

  r <- suppressMessages(prepare_conc_data(raw))
  expect_equal(r$conc_meanlog, rep(log(0.1^2 / sqrt(0.05^2 + 0.1^2)), 4))
  expect_equal(r$conc_sdlog, rep(sqrt(log(1 + 0.5^2)), 4))
})

test_that("prepare_conc_data gives near-zero spread the default sdlog", {
  # sdlog rounds to 0 when the SD is tiny relative to the mean
  raw <- data.frame(county_fips = "06001", concentration = c(5, 5 + 1e-9))
  r <- suppressMessages(prepare_conc_data(raw, default_sdlog = 2))
  expect_equal(r$conc_sdlog, 2)

  summary_data <- data.frame(
    county_fips = "06001", mean_concentration = 5, sd_concentration = 1e-9
  )
  r <- suppressMessages(prepare_conc_data(
    summary_data, input_type = "summary", default_sdlog = 2
  ))
  expect_equal(r$conc_sdlog, 2)
})

test_that("prepare_conc_data takes each unit's first non-missing private-well value", {
  raw <- data.frame(
    county_fips = c("06001", "06001", "06003"),
    concentration = c(2, 4, 3),
    pwell = c(NA, 25, 30)
  )
  r <- suppressMessages(prepare_conc_data(raw, private_well_pct_col = "pwell"))
  expect_equal(r$PWELL_private_pct, c(25, 30))

  # Differing values within a unit: the first is used, with a warning
  raw$pwell <- c(15, 25, 30)
  expect_warning(
    r <- suppressMessages(prepare_conc_data(raw, private_well_pct_col = "pwell")),
    "private_well_pct_col 'pwell' has different values within 1 unit\\(s\\)"
  )
  expect_equal(r$PWELL_private_pct, c(15, 30))
})

test_that("prepare_conc_data keeps raw units in order of first appearance", {
  raw <- data.frame(
    county_fips = c("06005", "06001", "06005"),
    concentration = c(2, 3, 4),
    pwell = c(10, 20, 10)
  )

  r <- suppressMessages(prepare_conc_data(raw, private_well_pct_col = "pwell"))
  expect_equal(r$GEOID10, c("06005", "06001"))
  expect_equal(r$PWELL_private_pct, c(10, 20))
  expect_equal(r$n_systems, c(2L, 1L))
})

test_that("prepare_conc_data keeps raw units without a usable concentration", {
  # 06003 has only a missing and a negative value, and 06007 only a missing
  # one. Both used to be left out of the output, so the concentration file
  # lacked units of the probability file and the analysis stopped.
  raw <- data.frame(
    county_fips = c("06003", "06001", "06003", "06005", "06007", "06001"),
    concentration = c(NA, 2, -1, 4, NA, 6),
    pop = c(10, 100, 10, 50, 20, 300),
    pwell = c(30, 10, 30, 20, 40, 10)
  )
  for (pop_col in list(NULL, "pop")) {
    expect_message(
      r <- suppressWarnings(prepare_conc_data(
        raw, population_col = pop_col, private_well_pct_col = "pwell"
      )),
      paste0(
        "2 unit\\(s\\) have no usable concentration \\(all their values are ",
        "missing or negative\\), so their conc_meanlog and conc_sdlog are NA"
      )
    )
    # Every unit, in order of first appearance
    expect_equal(r$GEOID10, c("06003", "06001", "06005", "06007"))
    expect_equal(is.na(r$conc_meanlog), c(TRUE, FALSE, FALSE, TRUE))
    expect_equal(is.na(r$conc_sdlog), c(TRUE, FALSE, FALSE, TRUE))
    expect_equal(r$n_systems, c(0L, 2L, 1L, 0L))
    # A unit without a measurement keeps its private-well percentage
    expect_equal(r$PWELL_private_pct, c(30, 10, 20, 40))
  }
  # The measured units are aggregated as before (here with the weights)
  m <- (2 * 100 + 6 * 300) / 400
  s <- sqrt(Hmisc::wtd.var(c(2, 6), c(100, 300)))
  expect_equal(r$conc_meanlog[2], log(m^2 / sqrt(s^2 + m^2)))
  expect_equal(r$conc_sdlog[2], sqrt(log(1 + s^2 / m^2)))
})

test_that("raw prepare_conc_data output with unmeasured units passes validation and runs", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  # Six counties, each almost certainly in one exposure category; 01003 and
  # 06005 have no usable measurement
  ids <- sprintf("%05d", c(1001, 1003, 1005, 6001, 6003, 6005))
  prob <- data.frame(
    GEOID10 = ids,
    prob_C1 = c(1, 1, 0, 0, 0, 0),
    prob_C2 = c(0, 0, 1, 1, 0, 0),
    prob_C3 = c(0, 0, 0, 0, 1, 1),
    Wells_2010 = 100
  )
  raw <- data.frame(
    county_fips = rep(ids, each = 2),
    concentration = c(1, 2, NA, NA, 7, 8, 6, 9, 20, 30, -1, NA),
    pwell = 40
  )
  conc <- suppressWarnings(suppressMessages(
    prepare_conc_data(raw, private_well_pct_col = "pwell")
  ))
  expect_equal(conc$GEOID10, ids)
  health <- data.frame(
    FIPS = rep(ids, 40),
    BWT = 3000 + 10 * (seq_len(240) %% 37)
  )
  files <- ingest_prepared_files(dir, prob = prob, conc = conc, health = health)

  v <- ingest_validate(files)
  expect_true(v$valid)
  expect_length(v$issues, 0)

  res <- suppressWarnings(suppressMessages(perform_sensitivity_analysis(
    ndraws = 3,
    model_prob_csv = files[1],
    conc_data_csv = files[2],
    birth_data_txt = files[3],
    regression_formula = "~ as.factor(ExposureLevel)",
    output_dir = file.path(dir, "out"),
    model_type = "fixed",
    targets = "BWT"
  )))
  expect_s3_class(res$BWT, "data.frame")
  expect_equal(as.character(res$BWT$term), c("5-10", "10+"))
})

test_that("prepare_conc_data names a non-numeric column and its values", {
  expect_error(
    suppressMessages(prepare_conc_data(data.frame(
      county_fips = c("06001", "06003", "06003"),
      concentration = c("<1", "3", "ND")
    ))),
    "concentration_col 'concentration' must be numeric, but it contains non-numeric values such as \"<1\", \"ND\""
  )
  expect_error(
    suppressMessages(prepare_conc_data(
      data.frame(county_fips = "06001", concentration = 3, pop = "many"),
      population_col = "pop"
    )),
    "population_col 'pop' must be numeric"
  )
  expect_error(
    suppressMessages(prepare_conc_data(
      data.frame(county_fips = "06001", mean_concentration = "high"),
      input_type = "summary"
    )),
    "mean_col 'mean_concentration' must be numeric"
  )
  expect_error(
    suppressMessages(prepare_conc_data(
      data.frame(county_fips = "06001", mean_concentration = 3, sd_concentration = "?"),
      input_type = "summary"
    )),
    "sd_col 'sd_concentration' must be numeric"
  )
  expect_error(
    suppressMessages(prepare_conc_data(
      data.frame(county_fips = "06001", concentration = 3, pwell = "15%"),
      private_well_pct_col = "pwell"
    )),
    "private_well_pct_col 'pwell' must be numeric, but it contains non-numeric values such as \"15%\""
  )
})

test_that("prepare_conc_data converts numbers stored as text and empty columns", {
  as_text <- suppressMessages(prepare_conc_data(data.frame(
    county_fips = c("06001", "06003"), concentration = c("2", " 3")
  )))
  as_numbers <- suppressMessages(prepare_conc_data(data.frame(
    county_fips = c("06001", "06003"), concentration = c(2, 3)
  )))
  expect_equal(as_text, as_numbers)

  # An empty SD column (read as logical NA) gives the half-mean SD
  r <- suppressMessages(prepare_conc_data(
    data.frame(county_fips = "06001", mean_concentration = 4, sd_concentration = NA),
    input_type = "summary"
  ))
  expect_equal(r$conc_sdlog, sqrt(log(1 + 0.5^2)))
})

test_that("prepare_conc_data does not modify a data.table argument", {
  input <- data.table::data.table(
    county_fips = c("06001", "06001"),
    concentration = c(2L, 4L),
    pop = c(10L, 30L),
    pwell = c(5L, 5L)
  )
  before <- data.table::copy(input)

  r <- suppressMessages(prepare_conc_data(
    input, population_col = "pop", private_well_pct_col = "pwell"
  ))
  expect_identical(input, before)
  expect_equal(r$PWELL_private_pct, 5L)
})

# ------------------------------------------------------------------------------
# format_health_data()
# ------------------------------------------------------------------------------

test_that("format_health_data keeps factor, tract and alphanumeric identifiers", {
  r <- suppressMessages(format_health_data(
    data.frame(FIPS = factor(c("06001", "32001")), BWT = c(3000, 3100)),
    outcome_cols = "BWT"
  ))
  expect_equal(r$FIPS, c("06001", "32001"))

  tracts <- c("06001400100", "48201100000")
  r <- suppressMessages(format_health_data(
    data.frame(tract = tracts, BWT = c(3000, 3100)),
    id_col = "tract", outcome_cols = "BWT", geoid_digits = 11
  ))
  expect_equal(r$FIPS, tracts)
  # Tracts read as numbers lose the leading zero, and get it back
  r <- suppressMessages(format_health_data(
    data.frame(tract = c(6001400100, 48201100000), BWT = c(3000, 3100)),
    id_col = "tract", outcome_cols = "BWT", geoid_digits = 11
  ))
  expect_equal(r$FIPS, tracts)

  r <- suppressMessages(format_health_data(
    data.frame(pid = c("P001", "P002"), BWT = c(3000, 3100)),
    id_col = "pid", outcome_cols = "BWT"
  ))
  expect_equal(r$FIPS, c("P001", "P002"))

  # A numeric code stored as text with spaces is still padded, as before
  r <- suppressMessages(format_health_data(
    data.frame(FIPS = c(" 6001", "P1"), BWT = c(3000, 3100)), outcome_cols = "BWT"
  ))
  expect_equal(r$FIPS, c("06001", "P1"))
})

test_that("format_health_data keeps missing identifiers missing and reports them", {
  health <- data.frame(
    FIPS = c(6001, NA, 100000, 6001.5, 1),
    BWT = c(3000, 3100, 3200, 3300, 3400)
  )

  expect_message(
    r <- format_health_data(health, outcome_cols = "BWT"),
    "Column 'FIPS': 1 missing values \\(20%\\)"
  )
  # No scientific notation, and only whole numbers are padded
  expect_equal(r$FIPS, c("06001", NA, "100000", "6001.5", "00001"))
})

test_that("format_health_data validates outcome_cols and geoid_digits", {
  health <- data.frame(FIPS = 6001, BWT = 3200)

  expect_error(
    format_health_data(health, outcome_cols = character(0)),
    "'outcome_cols' must name at least one column"
  )
  for (digits in list("five", 0, 2.5, c(5, 11), NA_real_)) {
    expect_error(
      format_health_data(health, outcome_cols = "BWT", geoid_digits = digits),
      "'geoid_digits' must be a single positive whole number"
    )
  }
})

test_that("format_health_data range checks only outcomes with a known range", {
  # FEV1 has no expected range, so it is not checked
  health <- data.frame(FIPS = c(6001, 6003), FEV1 = c(-1, 99999))
  expect_no_warning(r <- suppressMessages(format_health_data(health, outcome_cols = "FEV1")))
  expect_equal(r$FEV1, c(-1, 99999))

  # A value above the range only
  health <- data.frame(FIPS = c(6001, 6003), BWT = c(3000, 7000))
  expect_warning(
    suppressMessages(format_health_data(health, outcome_cols = "BWT")),
    "Actual range: \\[3000, 7000\\]"
  )
})

# ------------------------------------------------------------------------------
# add_well_percentages()
# ------------------------------------------------------------------------------

test_that("add_well_percentages replaces an existing output column", {
  target <- data.frame(GEOID10 = c("06001", "06003"), PWELL_private_pct = c(NA, NA))
  census <- data.frame(GEOID = c("06001", "06003"), private_well_pct = c(15.2, 28.7))

  messages <- testthat::capture_messages(r <- add_well_percentages(target, census))
  expect_true(any(grepl(
    "Replacing the existing 'PWELL_private_pct' column of target_data", messages
  )))
  expect_true(any(grepl("2/2 (100%) records matched", messages, fixed = TRUE)))
  expect_equal(names(r), c("GEOID10", "PWELL_private_pct"))
  expect_equal(r$PWELL_private_pct, c(15.2, 28.7))
})

test_that("add_well_percentages stops on repeated well IDs instead of duplicating rows", {
  census <- data.frame(GEOID = c("06001", "06001", "06003"), private_well_pct = c(15, 16, 20))
  target <- data.frame(GEOID10 = c("06001", "06003"), conc_meanlog = c(1, 2))

  expect_error(
    suppressMessages(add_well_percentages(target, census)),
    "well_data has more than one row for 1 identifier\\(s\\) in 'GEOID': 06001"
  )
  # A repeated ID that target_data does not use does not matter
  r <- suppressMessages(add_well_percentages(target[2, , drop = FALSE], census))
  expect_equal(r$PWELL_private_pct, 20)
})

test_that("add_well_percentages matches identifiers read back as integers, in target order", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  prob_file <- file.path(dir, "prob.csv")
  data.table::fwrite(data.frame(
    GEOID10 = c("32001", "06001", "06003", NA),
    prob_C1 = 0.6, prob_C2 = 0.3, prob_C3 = 0.1
  ), prob_file)
  prob <- data.table::fread(prob_file)
  expect_true(is.integer(prob$GEOID10))

  census <- data.frame(
    GEOID = c("06001", "06003", "32001", NA),
    private_well_pct = c(15, 20, 30, 99)
  )
  expect_message(
    r <- add_well_percentages(prob, census),
    "3/4 \\(75%\\) records matched"
  )
  expect_equal(r$GEOID10, c(32001L, 6001L, 6003L, NA))
  # A missing ID matches nothing, not a missing ID in well_data
  expect_equal(r$PWELL_private_pct, c(30, 15, 20, NA))
})

test_that("add_well_percentages warns when no record matches", {
  census <- data.frame(GEOID = c("06001", "06003"), private_well_pct = c(15, 20))

  expect_warning(
    r <- suppressMessages(add_well_percentages(data.frame(GEOID10 = c("A1", "B2")), census)),
    "No record of target_data matched an identifier in well_data"
  )
  expect_true(all(is.na(r$PWELL_private_pct)))
})

# ------------------------------------------------------------------------------
# subset_by_geography()
# ------------------------------------------------------------------------------

test_that("subset_by_geography handles identifiers read back as integers", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  prob_file <- file.path(dir, "prob.csv")
  data.table::fwrite(data.frame(
    GEOID10 = c("06001", "06003", "32001"), prob_C1 = 0.6, prob_C2 = 0.3, prob_C3 = 0.1
  ), prob_file)
  prob <- data.table::fread(prob_file)
  expect_true(is.integer(prob$GEOID10))

  r <- suppressMessages(subset_by_geography(prob, state_fips = "06"))
  expect_equal(r$GEOID10, c(6001L, 6003L))
  r <- suppressMessages(subset_by_geography(prob, geoid_list = c("06003", "32001")))
  expect_equal(r$GEOID10, c(6003L, 32001L))
  r <- suppressMessages(subset_by_geography(prob, geoid_pattern = "^06"))
  expect_equal(nrow(r), 2)
})

test_that("subset_by_geography matches long identifiers ignoring leading zeros", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  tract_file <- file.path(dir, "tracts.csv")
  data.table::fwrite(
    data.frame(GEOID10 = c("06001400100", "48201100000", NA), v = 1:3), tract_file
  )
  tracts <- data.table::fread(tract_file)

  r <- suppressMessages(subset_by_geography(tracts, geoid_list = c("06001400100", NA)))
  expect_equal(r$v, 1L)
})

test_that("subset_by_geography pads one-digit state codes and rejects others", {
  ids <- data.frame(GEOID10 = c("01001", "01003", "10001", "12001", "06001"))

  r <- suppressMessages(subset_by_geography(ids, state_fips = "1"))
  expect_equal(r$GEOID10, c("01001", "01003"))
  r <- suppressMessages(subset_by_geography(ids, state_fips = c(6, 12)))
  expect_equal(r$GEOID10, c("12001", "06001"))

  for (bad in list("CA", "060", NA, character(0), 6.5)) {
    expect_error(
      suppressMessages(subset_by_geography(ids, state_fips = bad)),
      "'state_fips' must contain one- or two-digit state FIPS codes"
    )
  }
})

test_that("subset_by_geography warns when no record matches", {
  ids <- data.frame(GEOID10 = c("06001", "32001"))

  expect_warning(
    r <- suppressMessages(subset_by_geography(ids, state_fips = "99")),
    "No records matched the geographic filter"
  )
  expect_equal(nrow(r), 0)
})

# ------------------------------------------------------------------------------
# validate_prepared_inputs()
# ------------------------------------------------------------------------------

test_that("validate_prepared_inputs warns that fix_issues has no effect", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  files <- ingest_prepared_files(dir)

  expect_warning(
    with_fix <- ingest_validate(files, fix_issues = TRUE),
    "'fix_issues' is reserved for future use and has no effect"
  )
  expect_no_warning(without_fix <- ingest_validate(files))
  expect_identical(with_fix, without_fix)
})

test_that("validate_prepared_inputs reports non-numeric columns instead of failing", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  files <- ingest_prepared_files(dir)

  writeLines(c(
    "GEOID10,prob_C1,prob_C2,prob_C3", "06001,0.6,0.3,0.1", "06003,missing,0.3,0.2"
  ), files[1])
  writeLines(c(
    "GEOID10,conc_meanlog,conc_sdlog,PWELL_private_pct",
    "06001,1.0,0.5,10%", "06003,ND,x,20"
  ), files[2])

  v <- ingest_validate(files)
  expect_false(v$valid)
  expect_true(any(grepl(
    "column 'prob_C1' is not numeric (values such as \"missing\")", v$issues, fixed = TRUE
  )))
  expect_true(any(grepl("'conc_meanlog' is not numeric (values such as \"ND\")", v$issues, fixed = TRUE)))
  expect_true(any(grepl("'conc_sdlog' is not numeric (values such as \"x\")", v$issues, fixed = TRUE)))
  expect_true(any(grepl("'PWELL_private_pct' is not numeric (values such as \"10%\")", v$issues, fixed = TRUE)))
  expect_false(any(grepl("outside typical range", v$warnings)))
})

test_that("validate_prepared_inputs reports empty columns without R warnings", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  files <- ingest_prepared_files(dir)

  writeLines(c(
    "GEOID10,conc_meanlog,conc_sdlog,PWELL_private_pct", "06001,,,", "06003,,,"
  ), files[2])
  expect_no_warning(v <- ingest_validate(files))
  expect_true(any(grepl("'conc_meanlog' has no values", v$warnings)))
  expect_true(any(grepl("'conc_sdlog' has no values", v$warnings)))
  expect_true(any(grepl("'PWELL_private_pct' has no values", v$warnings)))

  # A probability column with no values is an issue
  writeLines(c(
    "GEOID10,prob_C1,prob_C2,prob_C3", "06001,0.6,,0.1", "06003,0.5,,0.2"
  ), files[1])
  v <- ingest_validate(files)
  expect_false(v$valid)
  expect_true(any(grepl("column 'prob_C2' has no values", v$issues)))
})

test_that("validate_prepared_inputs checks probabilities row by row", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  files <- ingest_prepared_files(dir, prob = data.frame(
    GEOID10 = c("06001", "06003", "06005"),
    prob_C1 = c(60, NA, 0.6), prob_C2 = c(30, NA, NA), prob_C3 = c(10, NA, 0.4)
  ))

  v <- ingest_validate(files)
  expect_false(v$valid)
  expect_true(any(grepl("Probabilities above 1 found", v$issues)))
  expect_true(any(grepl("2 rows have missing probabilities", v$warnings)))
  # Only the complete row is checked for its sum
  expect_true(any(grepl("1 rows have probability sums != 1", v$warnings)))
})

test_that("validate_prepared_inputs flags private-well fractions and checks both PWELL bounds", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  files <- ingest_prepared_files(dir, conc = data.frame(
    GEOID10 = c("06001", "06003"), conc_meanlog = 1, conc_sdlog = 0.5,
    PWELL_private_pct = c(0.1, 0.59)
  ))
  v <- ingest_validate(files)
  expect_true(v$valid)
  expect_true(any(grepl("every PWELL_private_pct value is between 0 and 1", v$warnings)))

  files <- ingest_prepared_files(dir, conc = data.frame(
    GEOID10 = c("06001", "06003"), conc_meanlog = 1, conc_sdlog = 0.5,
    PWELL_private_pct = c(-5, 20)
  ))
  v <- ingest_validate(files)
  expect_false(v$valid)
  expect_true(any(grepl("between 0 and 100", v$issues)))
})

test_that("validate_prepared_inputs warns on a meanlog below -5", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  files <- ingest_prepared_files(dir, conc = data.frame(
    GEOID10 = c("06001", "06003"), conc_meanlog = c(-6, 1), conc_sdlog = 0.5,
    PWELL_private_pct = 10
  ))

  v <- ingest_validate(files)
  expect_true(v$valid)
  expect_true(any(grepl("outside typical range", v$warnings)))
})

test_that("validate_prepared_inputs reads empty health identifiers as missing", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  # Read as text (leading zero) and as integers: a blank is missing in both
  for (ids in list(c("06001", NA), c("32001", NA))) {
    files <- ingest_prepared_files(
      dir, health = data.frame(FIPS = ids, BWT = c(3000, 3100))
    )
    v <- ingest_validate(files)
    expect_true(any(grepl("Health: 1 records have a missing 'FIPS' value", v$warnings)))
    expect_false(any(grepl("not 5 digits", v$warnings)))
  }
})

test_that("validate_prepared_inputs makes units in only one exposure file an issue", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  # 06003 has no concentration row (an unmeasured unit left out), and 06009
  # has no probability row. perform_sensitivity_analysis() stops on such
  # files, so they used to pass with only a warning.
  files <- ingest_prepared_files(dir, conc = data.frame(
    GEOID10 = c("06001", "06009"), conc_meanlog = 1, conc_sdlog = 0.5,
    PWELL_private_pct = 10
  ))
  v <- ingest_validate(files)
  expect_false(v$valid)
  expect_true(any(grepl(
    paste0(
      "^1 IDs in probability data only \\(6003\\)\\. ",
      "perform_sensitivity_analysis\\(\\) needs the same units in both ",
      "exposure files: give a unit without a measurement a concentration row ",
      "with empty measurement columns"
    ),
    v$issues
  )))
  expect_true(any(grepl(
    "^1 IDs in concentration data only \\(6009\\)\\. .*remove those",
    v$issues
  )))
  expect_false(any(grepl("data only", v$warnings)))

  # An unmeasured unit with a row of empty measurement columns passes
  files <- ingest_prepared_files(dir, conc = data.frame(
    GEOID10 = c("06001", "06003"), conc_meanlog = c(1, NA),
    conc_sdlog = c(0.5, NA), PWELL_private_pct = 10
  ))
  v <- ingest_validate(files)
  expect_true(v$valid)
})

test_that("validate_prepared_inputs detects the separator of a .txt health file", {
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  files <- ingest_prepared_files(dir)
  # Comma-separated, as the analysis accepts it: the file used to be read as
  # tab-separated, giving one column and "Health missing GEOID column"
  data.table::fwrite(
    data.frame(FIPS = c("06001", NA), BWT = c(3000, 3100)), files[3], sep = ","
  )
  v <- ingest_validate(files)
  expect_true(v$valid)
  expect_equal(v$summary$health$columns, c("FIPS", "BWT"))
  # Leading zeros and empty fields are still read as the analysis reads them
  expect_true(any(grepl("Health: 1 records have a missing 'FIPS' value", v$warnings)))
  expect_false(any(grepl("not 5 digits", v$warnings)))

  # A malformed file gives a validation warning rather than an R warning
  writeLines(
    c("malformed data without proper columns", "just random text"), files[3]
  )
  expect_no_warning(v <- ingest_validate(files))
  expect_false(v$valid)
  expect_true(any(grepl("^Health file: ", v$warnings)))
})

# ------------------------------------------------------------------------------
# Internal identifier helpers
# ------------------------------------------------------------------------------

test_that("ids_as_text writes identifiers in full, element by element", {
  ids_as_text <- geoExposeR:::ids_as_text
  expect_equal(
    ids_as_text(c(6001, 6001400100, 1e15, 0.5, NA, Inf)),
    c("6001", "6001400100", "1000000000000000", "0.5", NA, "Inf")
  )
  expect_equal(ids_as_text(c(6001L, NA)), c("6001", NA))
  expect_equal(ids_as_text(factor(c("06001", "P1"))), c("06001", "P1"))

  # fread reads a tract code as integer64 when bit64 is installed
  dir <- ingest_temp_dir()
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  tract_file <- file.path(dir, "tract.csv")
  writeLines(c("GEOID", "6001400100"), tract_file)
  expect_equal(ids_as_text(data.table::fread(tract_file)$GEOID), "6001400100")
})

test_that("zero_pad_ids and id_merge_keys treat only digit identifiers as numbers", {
  expect_equal(
    geoExposeR:::zero_pad_ids(
      c("1", "6001", "06001", "123456", "P1", NA, "-5", " 6001 ", " P1"), 5
    ),
    c("00001", "06001", "06001", "123456", "P1", NA, "-5", "06001", " P1")
  )
  expect_equal(
    geoExposeR:::id_merge_keys(c("06001", "6001", "0", "000", "P01", NA, " 06001")),
    c("6001", "6001", "0", "0", "P01", NA, "6001")
  )
  expect_equal(geoExposeR:::id_merge_keys(c(6001, 6001.5)), c("6001", "6001.5"))
})

test_that("non_numeric_sample lists a few distinct offending values", {
  non_numeric_sample <- geoExposeR:::non_numeric_sample
  expect_equal(non_numeric_sample(c("1", "<1", "", NA, "ND", "<1", "x", "y")), "\"<1\", \"ND\", \"x\"")
  expect_equal(non_numeric_sample(c("1", " 2 ", "", NA)), "")
})
