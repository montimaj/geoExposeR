#' =============================================================================
#' Example: Running geoExposeR for PM2.5 Air Quality Analysis
#' =============================================================================
#' 
#' This script demonstrates how to adapt geoExposeR for analyzing PM2.5
#' (fine particulate matter) exposure effects on respiratory function.
#' 
#' BACKGROUND:
#' PM2.5 refers to particulate matter with diameter less than 2.5 micrometers.
#' These fine particles can penetrate deep into lungs and bloodstream, causing
#' respiratory and cardiovascular health effects. The EPA annual standard is
#' 9 µg/m³ (updated in 2024; the 2012 standard was 12 µg/m³), while WHO
#' recommends <5 µg/m³.
#'
#' ADAPTATION NOTES:
#' - This example shows air quality data (not groundwater) demonstrating
#'   the package's broader applicability
#' - Cutoffs are customized for annual mean PM2.5: <9, 9-12, >=12 µg/m³, the
#'   2024 and 2012 EPA annual standards (see Step 3)
#' - The health file has one record per county, so the example fits a
#'   fixed-effects model (model_type = "fixed"); see Step 3
#'
#' DATA FILES:
#'   - prob_pm25.csv: Satellite/model-based PM2.5 probability estimates
#'   - conc_pm25.csv: Ground monitoring station measurements
#'   - Health_pm25.txt: Respiratory function data (FEV1 % predicted)
#'
#' For a participant-level PM2.5 cohort with known true effects (lung
#' outcomes), see examples/run_simulated_pm25.R and
#' examples/simulated/README.md.
#' 
#' Author: Dr. Sayantan Majumdar (sayantan.majumdar@dri.edu)
#' =============================================================================

# ==============================================================================
# Step 1: Load Required Packages
# ==============================================================================
if (file.exists("DESCRIPTION")) {
  devtools::load_all()
} else {
  library(geoExposeR)
}

# ==============================================================================
# Step 2: Define File Paths
# ==============================================================================
pkg_dir <- getwd()

# Data files for PM2.5 analysis
model_data_path <- file.path(pkg_dir, "examples", "input_data", "prob_pm25.csv")
monitor_data_path <- file.path(pkg_dir, "examples", "input_data", "conc_pm25.csv")
health_data_path <- file.path(pkg_dir, "examples", "input_data", "Health_pm25.txt")

# Output directory
output_dir <- file.path(pkg_dir, "examples", "output_pm25")
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Verify files exist
stopifnot(
  "Model data file not found" = file.exists(model_data_path),
  "Monitor data file not found" = file.exists(monitor_data_path),
  "Health data file not found" = file.exists(health_data_path)
)

cat("=== PM2.5 Air Quality Exposure Analysis ===\n\n")
cat("Data files:\n")
cat("  Satellite/model predictions:", model_data_path, "\n")
cat("  Ground monitoring data:", monitor_data_path, "\n")
cat("  Health outcomes:", health_data_path, "\n\n")

# ==============================================================================
# Step 3: Define PM2.5-Specific Parameters
# ==============================================================================

# PM2.5 concentration cutoffs (µg/m³) for ANNUAL mean concentrations
# Category 1: <9 µg/m³ (meets the EPA annual standard, 9.0 since 2024)
# Category 2: 9-12 µg/m³ (above the 2024 annual standard, below the 2012
#             annual standard of 12.0)
# Category 3: >=12 µg/m³ (at or above the 2012 annual standard)
# The EPA 24-hour standard (35 µg/m³) applies to daily concentrations (their
# 98th percentile), not to annual means, so it is not an annual cutoff.
# The modeled probabilities must refer to the same cutoffs: this example reads
# RFCprobC1-C3 in prob_pm25.csv (dummy data) as P(<9), P(9-12) and P(>=12).
pm25_cutoffs <- c(9, 12)

# Number of imputed datasets
ndraws <- 5

# Target health outcome
# FEV1_pct_predicted = Forced Expiratory Volume in 1 second (% of predicted)
# Lower values indicate worse respiratory function
targets <- c("FEV1_pct_predicted")

# Column containing PM2.5 concentration in concentration data
conc_col <- "weighted_pm25"

# Regression formula
# Model FEV1 as a function of PM2.5 level, adjusted for smoking status.
# Health_pm25.txt has one record per county, so there are no repeated
# observations within a county and a county random intercept, (1 | id),
# cannot be estimated. A random intercept for smoking_status would estimate a
# variance from only 3 groups, so smoking status enters as a fixed covariate
# of a fixed-effects model (stats::lm). With participant-level data nested in
# counties, use model_type = "mixed" with (1 | id), as in
# run_geoExposeR_example.R.
model_type <- "fixed"
exposure_level_col <- "ExposureLevel"  # This column name is used internally by geoExposeR
regression_formula <- paste0(
  "~ as.factor(", exposure_level_col, ") + ",
  "as.factor(smoking_status)"
)

# Category labels for PM2.5 levels (matching 3 categories from cutoffs)
cat_labels <- c("PM25<9", "PM25_9-12", "PM25_12+")

# Reference category for regression (lowest exposure)
drop_cat_label_ref <- c("PM25<9")

cat("Analysis parameters:\n")
cat("  PM2.5 cutoffs:", paste(pm25_cutoffs, collapse = ", "), "µg/m³\n")
cat("  Categories (annual means): <9 (meets the 2024 annual standard),",
    "9-12 (between the 2024 and 2012 standards), >=12 (2012 standard or above)\n")
cat("  Target outcome: FEV1_pct_predicted (lung function)\n")
cat("  Model:", model_type, "effects,", regression_formula, "\n")
cat("  Number of imputations:", ndraws, "\n\n")

# ==============================================================================
# Step 4: Run the Analysis
# ==============================================================================

cat("Running sensitivity analysis...\n\n")

results <- perform_sensitivity_analysis(
  # Number of imputed datasets
  ndraws = ndraws,
  
  # Data file paths
  # model_prob_csv = model predictions (satellite/hybrid)
  # conc_data_csv = ground monitor measurements
  model_prob_csv = model_data_path,
  conc_data_csv = monitor_data_path,
  birth_data_txt = health_data_path,
  
  # Concentration data configuration - auto-convert concentration to lognormal
  conc_raw_col = conc_col,
  default_sdlog = 0.5,  # PM2.5 typically shows lower variance than groundwater contaminants
  
  # Custom cutoffs for PM2.5
  conc_cutoffs = pm25_cutoffs,
  
  # Category labels for results display
  cat_label = cat_labels,
  drop_cat_label_ref = drop_cat_label_ref,
  
  # Column name mappings for PM2.5 data
  id_col = "id",                                    # ID column in prob/conc data
  prob_cols = c("RFCprobC1", "RFCprobC2", "RFCprobC3"),  # Probability columns
  pop_well_col = "pub_water_pop",                   # Population column (no effect with one row per county)
  record_id_col = "id",                             # ID column in health data
  pwell_col = "Dom_Pop_Percent",                # Weight (0-100) of the model predictions
  
  # Regression configuration
  regression_formula = regression_formula,
  model_type = model_type,
  exposure_level_col = exposure_level_col,
  targets = targets,
  
  # Output configuration
  output_dir = output_dir,
  
  # Identifier formatting
  format_ids = TRUE,
  
  # Imputation settings
  seed = 12345,
  mice_m = 1,
  mice_maxit = 5,
  mice_method = "pmm",
  apply_imputation_fallback = TRUE
)

# ==============================================================================
# Step 5: Display Results
# ==============================================================================

cat("\n=== Analysis Complete ===\n\n")
cat("Pooled regression results for FEV1 % predicted (lung function):\n\n")

# Access results by target name (not 'pooled_results')
if (!is.null(results) && length(results) > 0 && targets[1] %in% names(results)) {
  print(results[[targets[1]]])
  
  cat("\n\nInterpretation:\n")
  cat("- 'PM25_9-12' = Effect of PM2.5 9-12 µg/m³ vs <9 µg/m³\n")
  cat("- 'PM25_12+' = Effect of PM2.5 >=12 µg/m³ vs <9 µg/m³\n")
  cat("- NEGATIVE coefficients indicate decreased lung function (worse outcome)\n")
  cat("- FEV1 <80% predicted often indicates obstructive lung disease\n")
} else {
  cat("No pooled results generated. Check the output directory for details.\n")
}

cat("\nResults saved to:", output_dir, "\n")

# ==============================================================================
# Step 6: Summary Statistics
# ==============================================================================

cat("\n=== Summary Statistics ===\n")
cat("Exposure categories based on PM2.5 cutoffs:\n")
cat("  Category 1 (Good): <", pm25_cutoffs[1], " µg/m³ (meets the 2024 EPA annual standard)\n")
cat("  Category 2 (Moderate): ", pm25_cutoffs[1], "-", pm25_cutoffs[2], " µg/m³\n")
cat("  Category 3 (High): >=", pm25_cutoffs[2], " µg/m³ (at or above the 2012 EPA annual standard)\n\n")
cat("Reference Standards:\n")
cat("  EPA Annual Standard: 9 µg/m³ (updated 2024; 12 µg/m³ in the 2012 standard)\n")
cat("  WHO Guideline: 5 µg/m³ (annual mean)\n")
cat("  EPA 24-hour Standard: 35 µg/m³ (for daily values, not annual means)\n\n")
cat("FEV1 Interpretation (% predicted):\n")
cat("  >=80%: Normal lung function\n")
cat("  60-79%: Mild obstruction\n")
cat("  40-59%: Moderate obstruction\n")
cat("  <40%: Severe obstruction\n")

# ==============================================================================
# Step 7: Adaptation Notes
# ==============================================================================

cat("\n=== Adaptation Notes for Air Quality Studies ===\n")
cat("This example demonstrates geoExposeR's broader applicability beyond\n")
cat("groundwater contaminants. Key adaptations include:\n\n")
cat("1. DATA SOURCES:\n")
cat("   - model_prob_csv = Satellite/hybrid model predictions\n")
cat("   - conc_data_csv = Ground monitoring station measurements\n\n")
cat("2. POPULATION WEIGHTING:\n")
cat("   - pwell_col (Dom_Pop_Percent here) is the weight, 0-100, of the model\n")
cat("     predictions; the monitor data get 100 minus it\n")
cat("   - It could be the share of the population living far from a monitor\n")
cat("     (for example, the rural share)\n\n")
cat("3. CUTOFFS:\n")
cat("   - Customize conc_cutoffs for your pollutant's health thresholds\n")
cat("   - Consider regulatory standards (EPA, WHO) as category boundaries\n\n")
cat("4. HEALTH OUTCOMES:\n")
cat("   - Respiratory: FEV1, asthma incidence, COPD exacerbations\n")
cat("   - Cardiovascular: blood pressure, heart rate variability\n")
cat("   - Mortality: all-cause, cause-specific\n")
