# Example Input Data Documentation

> **⚠️ All data files in this directory are simulated dummy data** created for demonstration and testing purposes only. The county-level exposure files (`prob_dom.csv`, `conc_dom.csv`) contain 50 synthetic counties; the health file (`Demographics_dom.txt`) contains 396 synthetic individual-level records nested within those 50 counties (4 to 12 per county). The nitrate, uranium and PM2.5 files use the same 50 county codes, with one health record per county (plus one deliberately unmatched record in `Health_nitrate.txt`, described below). They have realistic column structures but randomly generated values. Actual research data cannot be shared due to data use agreements and privacy restrictions.
>
> `Demographics_dom.txt` is produced by `generate_demographics.R` (run `Rscript examples/input_data/generate_demographics.R` from the package root).
>
> These files are part of the source repository: `examples/` is excluded from the package build. Copies of the three arsenic files (`prob_dom.csv`, `conc_dom.csv` and `Demographics_dom.txt`) are installed with the package, in `system.file("extdata", package = "geoExposeR")`; the other files are not.

For larger simulated cohorts at the participant level, with known true effects, see [`examples/simulated/`](../simulated/README.md): arsenic and blood pressure, nitrate and birth outcomes, uranium and kidney function, and PM2.5 and lung function. Each has 1,100 to 1,200 synthetic units, a seeded generator and a run script (`examples/run_simulated_<pollutant>.R`), and covers complete-case and default handling of missing measurements, continuous, binary and multi-category outcomes, and covariate imputation.

## How the Example Scripts Use These Files

The `run_geoExposeR_*.R` scripts pass these columns to `perform_sensitivity_analysis()` (`run_geoExposeR_from_geotiff.R` and `run_geoExposeR_data_pipeline.R` instead build their own input files from them):

| Argument | Column | How the package uses it |
|----------|--------|-------------------------|
| `id_col`, `record_id_col` | `id` (every file) | Integer county codes 1001–1050. With `format_ids = TRUE` (the default) they are matched as the text "01001"–"01050". |
| `prob_cols` | `RFCprobC1`, `RFCprobC2`, `RFCprobC3` | Modeled probabilities of the three categories, lowest first, each between 0 and 1. |
| `pop_well_col` | `pub_water_pop` (probability files) | Required, but used only to weight several rows that share an `id` (for example, grid cells of one county). Every county here has one row, so the column has no effect, and its missing values do not matter. |
| `conc_raw_col` | `weighted_as20062008`, `weighted_nitrate`, `weighted_uranium` or `weighted_pm25` (concentration files) | Raw concentrations, converted to `meanlog = log(max(concentration + 0.1, min_concentration))` (default `min_concentration = 0.1`) with `sdlog = default_sdlog`. `NA` means no measurement, so the county uses the modeled probabilities alone; 0 is a measurement. |
| `pwell_col` | `Dom_Pop_Percent` (concentration files) | Percentage (0–100) of the population on private wells: the weight of the modeled probabilities, with 100 minus it on the measured ones. The `Dom_Pop_Percent` column of the probability files is not read. |

## Core Arsenic Data

### prob_dom.csv — Modeled Arsenic Probability Data

Multinomial probability distributions of arsenic concentration categories derived from modeled predictions (e.g., USGS machine learning predictions) for private domestic wells. This represents the **modeled probability** input.

| Column | Description | Units / Format |
|--------|-------------|----------------|
| `id` | Geographic identifier (county FIPS code) | Integer (e.g., 1001 = FIPS 01001) |
| `pub_water_pop` | Population served by public water supply in the geographic unit (passed as `pop_well_col`, where it has no effect; see above) | Count (persons); 12 values are `NA` |
| `RFCprobC1` | P(arsenic < 5 µg/L) — Probability of low arsenic concentration | Proportion (0–1) |
| `RFCprobC2` | P(5 ≤ arsenic < 10 µg/L) — Probability of moderate arsenic concentration | Proportion (0–1) |
| `RFCprobC3` | P(arsenic ≥ 10 µg/L) — Probability of high arsenic concentration (above EPA MCL) | Proportion (0–1) |
| `RFC_maxprob` | Name of the column with the highest probability for this geographic unit | Character (e.g., "RFCprobC1") |
| `RFC_maxprob_num` | Value of the highest probability | Proportion (0–1) |
| `Dom_Pop_Percent` | Percentage of population using domestic (private) wells (not read by the package, which takes the weight from `conc_dom.csv`) | Percentage (0–100) |

**Notes:** Each probability lies between 0 and 1, and `RFCprobC1 + RFCprobC2 + RFCprobC3` sums to 1.0 (within 0.0001) for each row. The EPA Maximum Contaminant Level (MCL) for arsenic is 10 µg/L.

---

### conc_dom.csv — Measured Arsenic Concentration Data

Arsenic concentrations measured in public water supply systems, aggregated at the county level. This represents the **measured concentration** input.

| Column | Description | Units / Format |
|--------|-------------|----------------|
| `id` | Geographic identifier (county FIPS code), matching probability data | Integer (e.g., 1001 = FIPS 01001) |
| `weighted_as20062008` | Population-weighted mean arsenic concentration for 2006–2008 | µg/L (micrograms per liter); 14 values are `NA` and 25 are exactly 0 |
| `county_pop_served20062008` | Total county population served by public water systems during 2006–2008 (not used by the examples) | Count (persons); 12 values are `NA` |
| `well` | Well indicator variable (not used by the examples) | Numeric (0.5 in dummy data) |
| `Dom_Pop_Percent` | Percentage of population using domestic (private) wells; the `pwell_col` weight of the modeled probabilities | Percentage (0–100) |

**Notes:** Missing `weighted_as20062008` values (14 counties) indicate counties without monitoring data. The package handles these by falling back to probability-only estimates: those counties use the modeled probabilities alone. `prepare_conc_data()`, which `run_geoExposeR_from_geotiff.R` uses instead of `conc_raw_col`, keeps them as rows with `NA` `conc_meanlog` and `conc_sdlog`, so they also use the modeled probabilities alone. A value of 0 (25 counties) is a measurement, not a missing value: `conc_raw_col` converts it to `meanlog = log(0.1)`, so nearly all of that county's public-supply probability falls below 5 µg/L, and it is combined with the modeled probabilities by `Dom_Pop_Percent` like any other measurement. (geoExposeR 1.1.0 and earlier treated a measured 0 as missing.)

---

### Demographics_dom.txt — Health Outcome Data

Tab-delimited file containing **individual-level** health outcome measurements and demographic covariates for the study population. Each row is one participant, and **multiple participants are nested within each county `id`**. This individual-within-county structure is what makes a geographic random intercept `(1 | id)` identifiable (it gives `lme4` repeated observations per county, so between-county variance can be estimated separately from within-county residual variance).

| Column | Description | Units / Format |
|--------|-------------|----------------|
| `id` | Geographic identifier (county FIPS code), matching probability and concentration data; repeats across the participants in a county | Integer (e.g., 1001 = FIPS 01001) |
| `SBP` | Systolic Blood Pressure — the primary health outcome | mmHg (millimeters of mercury) |
| `age_decade` | Age group of the participant | Character (e.g., "30-39", "40-49", "50-59", "60-69", "70-79") |

**Notes on using these columns in a model:** The recommended random effect is a geographic random intercept by county, `(1 | id)` — exposure is assigned at the county level while `SBP` is measured on individuals nested within counties. `age_decade` can instead be used as a *contextual grouping variable* via `(1 | age_decade)` (a separate baseline per age band, with **no random slope**), but it has only 5 levels, so the between-group variance is estimated from very few groups and should be interpreted with caution. To simply adjust for age, use a fixed effect, `+ as.factor(age_decade)`. The `examples/run_geoExposeR_model_variants.R` script demonstrates these options.

---

## Nitrate Data

### prob_nitrate.csv — Modeled Nitrate Probability Data

Multinomial probability distributions of nitrate concentration categories. Same column structure as `prob_dom.csv`.

| Column | Description | Units / Format |
|--------|-------------|----------------|
| `id` | Geographic identifier (county FIPS code) | Integer |
| `pub_water_pop` | Population served by public water supply (passed as `pop_well_col`, where it has no effect) | Count (persons); 12 values are `NA` |
| `RFCprobC1` | P(nitrate < 5 mg/L NO₃-N) — Probability of low nitrate | Proportion (0–1) |
| `RFCprobC2` | P(5 ≤ nitrate < 10 mg/L NO₃-N) — Probability of moderate nitrate | Proportion (0–1) |
| `RFCprobC3` | P(nitrate ≥ 10 mg/L NO₃-N) — Probability exceeding EPA MCL | Proportion (0–1) |
| `RFC_maxprob` | Column name with highest probability | Character |
| `RFC_maxprob_num` | Value of the highest probability | Proportion (0–1) |
| `Dom_Pop_Percent` | Percentage of population using domestic wells (not read by the package) | Percentage (0–100) |

**Notes:** The EPA MCL for nitrate is 10 mg/L as NO₃-N.

### conc_nitrate.csv — Measured Nitrate Concentration Data

| Column | Description | Units / Format |
|--------|-------------|----------------|
| `id` | Geographic identifier (county FIPS code) | Integer |
| `weighted_nitrate` | Population-weighted mean nitrate concentration | mg/L NO₃-N (milligrams per liter as nitrate-nitrogen); 14 values are `NA` |
| `county_pop_served` | County population served by public water | Count (persons); 12 values are `NA` |
| `well` | Well indicator variable | Numeric |
| `Dom_Pop_Percent` | Percentage of population using domestic wells; the `pwell_col` weight | Percentage (0–100) |

### Health_nitrate.txt — Infant Health Outcome Data

Tab-delimited file with infant health outcomes relevant to nitrate exposure: 51 records, one per county code.

| Column | Description | Units / Format |
|--------|-------------|----------------|
| `id` | Geographic identifier (county FIPS code) | Integer |
| `methemoglobin_pct` | Methemoglobin percentage — primary outcome for nitrate exposure | % (methemoglobin >2% is elevated in infants) |
| `infant_age_group` | Age group of the infant, a fixed-effect covariate in the example, `as.factor(infant_age_group)` (see the note on random effects below) | Character ("0-3m", "3-6m", "6-12m") |
| `birth_weight_kg` | Birth weight of the infant | kg (kilograms) |

**Unmatched record (deliberate):** the last record, `id` 1051, is in neither `prob_nitrate.csv` nor `conc_nitrate.csv`. It is kept on purpose, to show how geoExposeR reports a health record without exposure data. Every run of `run_geoExposeR_nitrate.R` warns:

```
1 of 51 health records (2.0%) have no imputed exposure: 1 with a 'id' value absent from the exposure data (01051) and 0 in units without a valid probability vector. They are assigned the most common category of each imputed dataset (apply_imputation_fallback = TRUE).
```

With `apply_imputation_fallback = TRUE`, as in the script, the record gets the most common exposure category of each imputed dataset, although nothing is known about its exposure. With `apply_imputation_fallback = FALSE`, it is dropped from the analysis instead.

---

## Uranium Data

### prob_uranium.csv — Modeled Uranium Probability Data

Multinomial probability distributions of uranium concentration categories. Same column structure as `prob_dom.csv`.

| Column | Description | Units / Format |
|--------|-------------|----------------|
| `id` | Geographic identifier (county FIPS code) | Integer |
| `pub_water_pop` | Population served by public water supply (passed as `pop_well_col`, where it has no effect) | Count (persons); 12 values are `NA` |
| `RFCprobC1` | P(uranium < 15 µg/L) — Probability of low uranium | Proportion (0–1) |
| `RFCprobC2` | P(15 ≤ uranium < 30 µg/L) — Probability of moderate uranium | Proportion (0–1) |
| `RFCprobC3` | P(uranium ≥ 30 µg/L) — Probability exceeding EPA MCL | Proportion (0–1) |
| `RFC_maxprob` | Column name with highest probability | Character |
| `RFC_maxprob_num` | Value of the highest probability | Proportion (0–1) |
| `Dom_Pop_Percent` | Percentage of population using domestic wells (not read by the package) | Percentage (0–100) |

**Notes:** The EPA MCL for uranium is 30 µg/L.

### conc_uranium.csv — Measured Uranium Concentration Data

| Column | Description | Units / Format |
|--------|-------------|----------------|
| `id` | Geographic identifier (county FIPS code) | Integer |
| `weighted_uranium` | Population-weighted mean uranium concentration | µg/L (micrograms per liter); 14 values are `NA` |
| `county_pop_served` | County population served by public water | Count (persons); 12 values are `NA` |
| `well` | Well indicator variable | Numeric |
| `Dom_Pop_Percent` | Percentage of population using domestic wells; the `pwell_col` weight | Percentage (0–100) |

### Health_uranium.txt — Kidney Function Data

Tab-delimited file with kidney function outcomes relevant to uranium exposure: 50 records, one per county.

| Column | Description | Units / Format |
|--------|-------------|----------------|
| `id` | Geographic identifier (county FIPS code) | Integer |
| `eGFR` | Estimated Glomerular Filtration Rate — primary outcome for uranium exposure | mL/min/1.73m² (eGFR <60 indicates chronic kidney disease) |
| `age_years` | Age of the participant | Years |
| `sex` | Sex of the participant, a fixed-effect covariate in the example, `as.factor(sex)` (see the note on random effects below) | Character ("M" or "F") |

---

## PM2.5 (Air Quality) Data

### prob_pm25.csv — Modeled PM2.5 Probability Data

Multinomial probability distributions of PM2.5 concentration categories from satellite/hybrid models. Same column structure as `prob_dom.csv`. This example demonstrates that the probability data slot can accept any model-based probability data, not just predictions from a specific agency.

| Column | Description | Units / Format |
|--------|-------------|----------------|
| `id` | Geographic identifier (county FIPS code) | Integer |
| `pub_water_pop` | Population in the geographic unit (passed as `pop_well_col`, where it has no effect) | Count (persons); 12 values are `NA` |
| `RFCprobC1` | P(PM2.5 < 9 µg/m³) — Probability that the annual mean meets the EPA annual standard (2024) | Proportion (0–1) |
| `RFCprobC2` | P(9 ≤ PM2.5 < 12 µg/m³) — Probability that the annual mean lies between the 2024 and 2012 annual standards | Proportion (0–1) |
| `RFCprobC3` | P(PM2.5 ≥ 12 µg/m³) — Probability that the annual mean is at or above the 2012 annual standard | Proportion (0–1) |
| `RFC_maxprob` | Column name with highest probability | Character |
| `RFC_maxprob_num` | Value of the highest probability | Proportion (0–1) |
| `Dom_Pop_Percent` | Percentage used for population weighting (not read by the package; its values differ from those in `conc_pm25.csv` for 31 of the 50 counties) | Percentage (0–100) |

**Notes:** EPA annual PM2.5 standard is 9 µg/m³ (updated 2024; 12 µg/m³ under the 2012 standard). The example uses these two annual standards as its cutoffs, `c(9, 12)`. The EPA 24-hour standard, 35 µg/m³, applies to daily concentrations, not to annual means. WHO annual guideline is 5 µg/m³.

### conc_pm25.csv — Ground Monitor PM2.5 Data

| Column | Description | Units / Format |
|--------|-------------|----------------|
| `id` | Geographic identifier (county FIPS code) | Integer |
| `weighted_pm25` | Population-weighted annual mean PM2.5 concentration from ground monitors | µg/m³ (micrograms per cubic meter); 11 values are `NA` |
| `county_pop` | County population | Count (persons); 10 values are `NA` |
| `monitoring_stations` | Number of air quality monitoring stations in the county | Count |
| `Dom_Pop_Percent` | Percentage (0–100) given to the modeled (satellite/hybrid) probabilities, with 100 minus it on the monitor-based ones; the `pwell_col` weight | Percentage (0–100) |

### Health_pm25.txt — Respiratory Function Data

Tab-delimited file with respiratory health outcomes relevant to PM2.5 exposure: 50 records, one per county.

| Column | Description | Units / Format |
|--------|-------------|----------------|
| `id` | Geographic identifier (county FIPS code) | Integer |
| `FEV1_pct_predicted` | Forced Expiratory Volume in 1 second as % of predicted value — primary outcome | % predicted (FEV1 <80% often indicates obstructive lung disease) |
| `age_years` | Age of the participant | Years |
| `smoking_status` | Smoking status, a fixed-effect covariate in the example, `as.factor(smoking_status)` (see the note on random effects below) | Character ("never", "former", "current") |

---

## Note on Random Effects in the Nitrate, Uranium and PM2.5 Examples

`Health_nitrate.txt`, `Health_uranium.txt` and `Health_pm25.txt` hold one record per county, so a county random intercept, `(1 | id)`, cannot be fitted: `lme4` stops because the grouping factor has as many levels as there are records. A random intercept over a covariate with two or three levels (`infant_age_group`, `sex`, `smoking_status`) would estimate its variance from too few groups: with `(1 | sex)`, `lme4` reports `boundary (singular) fit` (a variance of 0) in every imputed dataset. The example scripts therefore fit fixed-effects models (`model_type = "fixed"`) with the covariate as a fixed effect, for example `"~ as.factor(ExposureLevel) + as.factor(sex)"`. For a random intercept by area, use participant-level data nested in areas, as in `Demographics_dom.txt` with `(1 | id)` or in [`examples/simulated/`](../simulated/README.md).
