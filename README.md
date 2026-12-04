# geoExposeR
An R package for modeling health effects of environmental exposures, with a primary focus on groundwater contaminants, based on epidemiological studies and existing concentration models.

<!-- Package Info -->
[![Version](https://img.shields.io/badge/version-1.2.0-blue.svg)](https://code.usgs.gov/envirohealth/geoExposeR)
[![R](https://img.shields.io/badge/R-%E2%89%A5%204.4.0-blue.svg)](https://www.r-project.org/)
[![License](https://img.shields.io/badge/License-CC0%201.0-blue.svg)](https://creativecommons.org/publicdomain/zero/1.0/)

<!-- Build Status -->
[![Pipeline Status](https://code.usgs.gov/envirohealth/geoExposeR/badges/main/pipeline.svg)](https://code.usgs.gov/envirohealth/geoExposeR/-/pipelines)

<!-- Quality Metrics -->
[![Test Coverage](https://code.usgs.gov/envirohealth/geoExposeR/badges/main/coverage.svg)](https://code.usgs.gov/envirohealth/geoExposeR/-/commits/main)

<!-- Documentation and Usage -->
[![Documentation](https://img.shields.io/badge/docs-pkgdown-blue.svg)](https://envirohealth.code-pages.usgs.gov/geoExposeR/)
[![Vignettes](https://img.shields.io/badge/vignettes-available-blue.svg)](https://envirohealth.code-pages.usgs.gov/geoExposeR/articles/)
[![GitLab](https://img.shields.io/badge/GitLab-repository-blue.svg)](https://code.usgs.gov/envirohealth/geoExposeR/)

<!-- Development Status -->
[![Project Status: Active](https://www.repostatus.org/badges/latest/active.svg)](https://www.repostatus.org/#active)
[![Lifecycle: stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)

<!-- Code Quality -->
[![Code style: tidyverse](https://img.shields.io/badge/code%20style-tidyverse-blue.svg)](https://style.tidyverse.org)
[![Dependencies](https://img.shields.io/badge/dependencies-13-blue.svg)](https://code.usgs.gov/envirohealth/geoExposeR/blob/main/DESCRIPTION)

<!-- Academic -->
[![DOI](https://img.shields.io/badge/DOI-10.5066%2FP1JGUKMD-blue.svg)](https://doi.org/10.5066/P1JGUKMD)
[![SoftwareX](https://img.shields.io/badge/SoftwareX-pending-orange.svg)](https://www.sciencedirect.com/journal/softwarex)

<!-- USGS Software Release -->
**USGS IPDS Record Number:** IP-180903

<p align="center">
  <img src="man/figures/graphical_abstract.png" alt="geoExposeR at a glance: modeled and measured exposure probabilities are combined with population weights, each unit's exposure is imputed and a regression model is fit to every imputed dataset, and the exposure effects are pooled with Rubin's rules" width="800">
</p>

<p align="center"><em>geoExposeR at a glance: modeled and measured exposure probabilities are combined with population weights, each unit's exposure is imputed and a regression model is fit to every imputed dataset, and the exposure effects are pooled with Rubin's rules. Graphical abstract from the SoftwareX paper by Majumdar and others (2026).</em></p>

## Citation

If you use geoExposeR in your research, please cite the software release:

> Majumdar, S., Bartell, S. M., Lombard, M. A., Smith, R. G., and Gribble, M. O., 2026, 
> geoExposeR: An R package for modeling health effects of environmental exposures: 
> U.S. Geological Survey software release, https://doi.org/10.5066/P1JGUKMD

**BibTeX:**
```bibtex
@software{majumdar2026geoExposeR,
  title={geoExposeR: An R package for modeling health effects of environmental exposures},
  author={Majumdar, Sayantan and Bartell, Scott M and Lombard, Melissa A and Smith, Ryan G and Gribble, Matthew O},
  year={2026},
  publisher={U.S. Geological Survey},
  note={U.S. Geological Survey Software Release},
  doi={10.5066/P1JGUKMD},
  url={https://doi.org/10.5066/P1JGUKMD}
}
```

And the accompanying paper (in review at SoftwareX):

> Majumdar, S., Bartell, S. M., Lombard, M. A., Smith, R. G., and Gribble, M. O., 2026,
> geoExposeR: An R package for modeling health effects of environmental exposures, 
> SoftwareX (in review).

**BibTeX:**
```bibtex
@article{majumdar2026geoExposeRpaper,
  title={geoExposeR: An R package for modeling health effects of environmental exposures},
  author={Majumdar, Sayantan and Bartell, Scott M and Lombard, Melissa A and Smith, Ryan G and Gribble, Matthew O},
  journal={SoftwareX},
  year={2026},
  note={In review},
  url={https://code.usgs.gov/envirohealth/geoExposeR}
}
```

## Table of Contents
- [Statement of Need](#statement-of-need)
- [Workflow](#workflow)
- [Installation](#installation)
- [Quick Start](#quick-start)
- [Examples](#examples)
- [Package Structure](#package-structure)
- [Core Functions](#core-functions)
- [Regression Model Options](#regression-model-options)
- [Broader Applicability](#broader-applicability)
- [Key Features](#key-features)
- [Documentation](#documentation)
- [Data Requirements](#data-requirements)
- [Data Preparation Workflow](#data-preparation-workflow)
- [Running Tests](#running-tests)
- [Modifying the R Package](#modifying-the-r-package)
- [Contributing](#contributing)
- [Troubleshooting](#troubleshooting)
- [License](#license)

## Statement of Need

Environmental epidemiologists face a fundamental challenge: exposure to environmental contaminants is rarely measured directly for study participants. Instead, researchers must estimate exposures using predictive models, monitoring data, or biomarkers—each with inherent uncertainty. Failing to account for this uncertainty can lead to biased effect estimates and misleading conclusions about health risks (Majumdar and others, 2026).

This challenge is particularly acute for drinking water contaminants like arsenic, where about 43 million U.S. residents (about 15 percent of the population) rely on private domestic wells that most States do not require to be tested or treated (DeSimone and others, 2015). Foundational studies developed methods to address this exposure uncertainty: U.S. Geological Survey (USGS) machine learning models predict the probability that private-well arsenic falls in each concentration category, and these predictions, weighted by the population using private wells, were carried into analyses of birth outcomes through multiple imputation. geoExposeR extends this approach by also combining the predictions with U.S. Environmental Protection Agency (EPA) monitoring data for public water systems. However, implementing these methods requires specialized expertise in geospatial analysis, statistical modeling, and R programming—presenting a significant barrier for many researchers.

geoExposeR directly addresses this need by packaging the complete analytical pipeline into accessible R functions. The package automates:

1. Integration of probabilistic exposure estimates from multiple data sources
2. Population-weighted combination of exposure probabilities
3. Multiple imputation to propagate exposure uncertainty
4. Configurable regression modeling—fixed-, random-, or mixed-effects structures in linear, generalized, or multinomial form—with proper clustering adjustment
5. Result pooling via Rubin's Rules with appropriate variance estimation

**While designed for drinking water arsenic exposure assessments, the underlying statistical framework is broadly applicable to other environmental contaminants** (nitrate, uranium, manganese, PFAS) and air pollutants (PM2.5, ozone) where probabilistic exposure estimates and health outcome data are available. The package includes worked examples for nitrate (infant methemoglobinemia), uranium (kidney function), and PM2.5 (respiratory outcomes), demonstrating how the framework generalizes to other contaminants and health endpoints, and simulated participant-level cohorts with known true effects for arsenic, nitrate, uranium, and PM2.5. See the [Broader Applicability](#broader-applicability) section and example scripts for guidance on adapting the package to other domains.

By lowering technical barriers to rigorous uncertainty quantification, geoExposeR promotes reproducibility and enables wider application of state-of-the-art methods in environmental epidemiology.

For a detailed description of the methodology, see Majumdar and others (2026).

### Terminology: Two Input Data Types

> The package combines two distinct **types of input data** using population-based weights (e.g., private well vs. public water usage) to create integrated exposure probability distributions:
>
> | Parameter | Data Type | Description | Examples |
> |---|---|---|---|
> | `model_prob_csv` | **Modeled probabilistic estimates** | Multinomial probability distributions across concentration categories, typically derived from predictive models | USGS machine learning predictions, satellite-derived estimates, hybrid spatial models |
> | `conc_data_csv` | **Measured concentrations** | Point measurements or summary statistics of contaminant concentrations from monitoring stations or laboratory analyses | EPA public water system monitoring, ground-based air quality monitors, field sampling data |
>
> Any dataset that provides **modeled probabilities** can serve as the probability input (`model_prob_csv`), and any dataset that provides **measured concentrations** can serve as the concentration input (`conc_data_csv`), regardless of the originating agency.
>
> **Both files must contain `id_col` and describe the same set of units.** The two tables are combined element-wise, so row *i* of one must correspond to row *i* of the other. The package verifies this: if the identifiers match but the row order differs, the concentration data is reordered to match and a message is emitted; if the two files cover different units, or repeat identifiers in a different order, an error is raised that names the units concerned. A unit without a measurement therefore needs a row in `conc_data_csv` with empty measurement columns, so that it uses the modeled probabilities alone. `id_col` is a required column of both files and is checked before any data are loaded.
>
> A unit may have several rows in `model_prob_csv`, for example one per grid cell; they are averaged into one probability vector per unit, weighted by `pop_well_col`. The unit's row in `conc_data_csv` must then be repeated once per probability row, in the same order. When the two files have different numbers of rows for some identifiers, the error names them.

## Workflow

The figure below illustrates the complete analytical workflow implemented in geoExposeR. The pipeline integrates four input data sources through data ingestion, probability integration, multiple imputation, and statistical modeling stages to produce pooled estimates with proper uncertainty quantification.

<p align="center">
  <img src="man/figures/workflow.png" alt="geoExposeR Workflow" width="400">
</p>

<p align="center"><em>geoExposeR analytical workflow showing the data processing pipeline from input sources through statistical modeling to pooled estimates. Packages used at each stage are indicated in brackets. Pooled estimates include regression coefficients (β), standard errors (SE), 95% confidence intervals (CI), and p-values, all computed using Rubin's Rules. Adapted from Majumdar and others (2026).</em></p>

### Key Capabilities

| Category | Features |
|----------|----------|
| **Data Ingestion** | Process GeoTIFF rasters, concentration measurements, health data; geographic subsetting; input validation |
| **Exposure Modeling** | Probability/concentration data integration; population-weighted averaging; lognormal parameter estimation |
| **Statistical Analysis** | Multiple imputation of exposure categories; optional MICE imputation of covariates; fixed-/random-/mixed-effects regression (linear, generalized, or multinomial); Rubin's Rules pooling |
| **Quality Assurance** | 100% line coverage; comprehensive input validation; reproducible workflows |

Existing methods from studies like _Bulka and others (2022)_ and _Lombard and others (2021)_ provide robust statistical frameworks but require complex implementation involving:
- Integration of multiple probabilistic models (modeled probabilities and measured concentrations)
- Multiple imputation techniques for uncertain exposures
- Mixed-effects regression with proper pooling of results

**geoExposeR solves this** by packaging these sophisticated methods into user-friendly functions. This enables researchers to:

- 🔬 **Focus on science**, not statistical programming
- 📊 **Ensure reproducibility** across studies  
- ⚡ **Accelerate research** on environmental health effects
- 🎯 **Apply best practices** for uncertainty quantification
- 🗺️ **Work with multiple data formats** (GeoTIFF, CSV, shapefiles)

By democratizing access to these methods, geoExposeR promotes more rigorous and comparable environmental exposure research.

## Installation
### System Dependencies: Pandoc

To build the package vignettes, which provide detailed documentation and examples, you need to have Pandoc installed. RStudio bundles a version of Pandoc, so if you are an RStudio user, you may not need to install it separately.

If you do not have Pandoc, you can download and install it from the official website: [pandoc.org/installing.html](https://pandoc.org/installing.html).

### R Package Installation

**Prerequisites:** R (≥ 4.4.0) and [Pandoc](https://pandoc.org/installing.html) for building vignettes.

**Install from USGS GitLab:**

> **Note:** The `devtools::install_*()` helpers were deprecated in devtools 2.5.0 in favor of [pak](https://pak.r-lib.org/), so the examples below use `pak`.

```r
# Install pak if not already installed
if (!require("pak")) install.packages("pak")

# Install geoExposeR from USGS GitLab (specific tag or branch)
pak::pak("git::https://code.usgs.gov/envirohealth/geoExposeR.git@1.2.0")  # Replace with desired tag or branch (e.g. @main)

# Load the package
library(geoExposeR)
```

`pak` does not build vignettes by default. To build the vignettes locally during installation, use the non-deprecated `remotes::install_git()`, which also supports the self-hosted `code.usgs.gov` host:

```r
# install.packages("remotes")
remotes::install_git(
  "https://code.usgs.gov/envirohealth/geoExposeR.git",
  ref = "1.2.0",  # Replace with desired tag or branch (e.g. "main")
  build_vignettes = TRUE
)
```

**For development and testing (includes coverage tools):**
```r
# Install additional development dependencies
install.packages(c("pak", "testthat", "covr", "DT", "htmltools"))

# Install geoExposeR from USGS GitLab (specific tag or branch)
pak::pak("git::https://code.usgs.gov/envirohealth/geoExposeR.git@main")  # Or use a specific tag like @1.2.0
```

**Verify installation:**
```r
# Check package version
packageVersion("geoExposeR")

# View help
?perform_sensitivity_analysis
```

**Package Documentation Website:**

The complete package documentation, including detailed function references, vignettes, and examples, is available at: **https://envirohealth.code-pages.usgs.gov/geoExposeR/**

This website is automatically generated and updated whenever changes are made to the main branch, ensuring you always have access to the latest documentation.

### Local Installation from Downloaded ZIP

If you downloaded the repository as a ZIP file (e.g., from GitLab or GitHub), you can install the package locally:

1. **Extract the ZIP file** to a directory of your choice.

2. **Install from the extracted folder:**

```r
# Install remotes if not already installed
if (!require("remotes")) install.packages("remotes")

# Install from the local directory
# Replace the path with the actual path to the extracted folder
remotes::install_local(
  path = "/path/to/geoExposeR",  # Path to the extracted package folder
  build_vignettes = TRUE,
  dependencies = TRUE
)

# Load the package
library(geoExposeR)
```

**Alternative: Install from the ZIP file directly (without extracting):**

```r
# Install directly from the ZIP file
remotes::install_local(
  path = "/path/to/geoExposeR.zip",  # Path to the downloaded ZIP file
  build_vignettes = TRUE,
  dependencies = TRUE
)
```

**Using RStudio:**

You can also install the package using RStudio's GUI:
1. Go to **Tools > Install Packages...**
2. In the "Install from:" dropdown, select **Package Archive File (.zip; .tar.gz)**
3. Click **Browse** and navigate to the downloaded ZIP or tarball file
4. Click **Install**

> **Note:** Building vignettes requires [Pandoc](https://pandoc.org/installing.html). If you encounter issues, you can skip vignette building by setting `build_vignettes = FALSE`.

### Modifying the R Package
If you want to customize this package, run the following using R after you have modified the codes.
```
# Set the working directory to your package directory
setwd(<path to geoExposeR>)

# Load devtools
library(devtools)

# Generate documentation
document()

# Build the package
build()

# Install the package
install()
```

## Quick Start

```r
library(geoExposeR)

# Run sensitivity analysis with your data
results <- perform_sensitivity_analysis(
  ndraws = 10,
  model_prob_csv = "path/to/prob_data.csv",
  conc_data_csv = "path/to/conc_data.csv",
  birth_data_txt = "path/to/birth_data.txt",
  regression_formula = "~ as.factor(ExposureLevel) + MAGE_R + rural + (1|FIPS)",
  rucc_col = "RUCC_2013",   # adds the column rural = RUCC_2013 > 3
  output_dir = "results/",
  targets = c("OEGEST", "BWT")
)

# View results
print(results)
```

The three files use the default column names (see [Data Requirements](#data-requirements)). The formula is one-sided, because each column in `targets` is used as the response in turn; it must write the exposure as `as.factor(ExposureLevel)` and keep the intercept. Here `rural` comes from `rucc_col`, which adds it to the health data as `RUCC_2013 > 3` (`TRUE` for the nonmetro codes 4-9); drop `rural` from the formula if your data have no such column. The random intercept `(1|FIPS)` needs several health records per county; with one record per exposure unit, use `model_type = "fixed"` without random-effects terms (see [Regression Model Options](#regression-model-options)). The pooled results of each target are returned in a list and also written to `<target>_pooled_results.csv` in `output_dir`.

**Try It With the Bundled Example Data**

The simulated arsenic example of the SoftwareX paper (50 counties, 396 individuals) is installed with the package, so it runs without a copy of the repository:

```r
d <- system.file("extdata", package = "geoExposeR")
res <- perform_sensitivity_analysis(
  ndraws = 20,
  model_prob_csv = file.path(d, "prob_dom.csv"),
  conc_data_csv = file.path(d, "conc_dom.csv"),
  birth_data_txt = file.path(d, "Demographics_dom.txt"),
  regression_formula = "~ as.factor(ExposureLevel) + (1 | id)",
  targets = "SBP",
  output_dir = file.path(tempdir(), "geoExposeR_example"),
  id_col = "id", record_id_col = "id",
  prob_cols = c("RFCprobC1", "RFCprobC2", "RFCprobC3"),
  pop_well_col = "pub_water_pop",
  conc_raw_col = "weighted_as20062008",
  pwell_col = "Dom_Pop_Percent",
  seed = 12345
)
res$SBP
```

With 20 imputations, a message suggests running the analysis again with more (see [Choosing the Model and the Number of Imputations](#choosing-the-model-and-the-number-of-imputations)).

**Using Raw Concentration Data**

If your concentration data contains raw values instead of pre-calculated lognormal parameters, specify the concentration column and the package will automatically convert them:

```r
results <- perform_sensitivity_analysis(
  ndraws = 10,
  model_prob_csv = "path/to/prob_data.csv",
  conc_data_csv = "path/to/conc_raw.csv",     # File with raw concentrations
  conc_raw_col = "concentration",            # Column with raw values
  default_sdlog = 1.0,                      # Default sdlog value
  birth_data_txt = "path/to/birth_data.txt",
  regression_formula = "~ as.factor(ExposureLevel) + MAGE_R + rural + (1|FIPS)",
  rucc_col = "RUCC_2013",
  output_dir = "results/",
  targets = c("OEGEST", "BWT")
)
```

Each value is converted with `meanlog = log(max(concentration + 0.1, min_concentration))` and `sdlog = default_sdlog`. This is not the conversion that `prepare_conc_data()` uses, so the two give different results for the same measurements (see Step 2.3 of the [Data Preparation Workflow](#data-preparation-workflow)).

A measured 0, such as a non-detect recorded as 0, is a measurement, not a missing value: with the default `min_concentration = 0.1` its median is 0.1, so nearly all of the unit's measured probability falls in the lowest category. To give non-detects another value, set `min_concentration`, for example to half the detection or reporting limit; it raises every median below it to that value and changes no other. A value of 0.1 or less has no effect, since the smallest median, that of a measured 0, is 0.1. A missing concentration (`NA`) gives no measured distribution, so the unit uses the modeled probabilities alone. Replace text codes such as `"<1"` or `"ND"` with numbers before the analysis. `default_sdlog = 1` (a geometric standard deviation of e, about 2.7, so that a unit's middle 95% of concentrations spans about a 50-fold range) is an assumption, not an estimate: supply a `conc_sd_col` column when the variability of the measurements is known, and repeat the analysis with other values (for example 0.5 and 1.5), as `scripts/example_analyses/` does for the bundled example.

For detailed examples with dummy data, see the [vignette](vignettes/geoExposeR-vignette.Rmd); for participant-level analyses, see the [simulated cohort examples](#simulated-cohort-examples).

## Examples

The package includes multiple working examples in the `examples/` folder that demonstrate different workflows for using geoExposeR. The folder is part of the source repository but not of the installed package, so run the scripts from a clone or downloaded copy of the repository. The three data files of the main arsenic example (`prob_dom.csv`, `conc_dom.csv` and `Demographics_dom.txt`) are also installed with the package, in `system.file("extdata", package = "geoExposeR")`; `run_geoExposeR_example.R` reads them when it is run outside the repository.

### Available Examples

#### Core Arsenic Examples

| Example File | Description |
|--------------|-------------|
| `run_geoExposeR_example.R` | Basic example using pre-formatted CSV data |
| `run_geoExposeR_from_geotiff.R` | Complete GeoTIFF workflow from rasters to analysis |
| `run_geoExposeR_data_pipeline.R` | Demonstrates `prepare_conc_data()`, `format_health_data()`, `add_well_percentages()`, `subset_by_geography()`, and `validate_prepared_inputs()` |
| `run_geoExposeR_model_variants.R` | Fixed-, random-, and mixed-effects models in linear, non-linear (logistic/Poisson), and multinomial variants |
| `run_geoExposeR_fixed_multi_target.R` | Fixed-effects models over multiple targets at once, including binary categorical (character and 0/1) outcomes via logistic regression and multi-level categorical outcomes via multinomial regression |

#### Broader Application Examples

These examples demonstrate how geoExposeR can be adapted for other environmental contaminants and exposures:

| Example File | Contaminant | Health Outcome | Description |
|--------------|-------------|----------------|-------------|
| `run_geoExposeR_nitrate.R` | Nitrate | Methemoglobinemia | Groundwater nitrate effects on infant health |
| `run_geoExposeR_uranium.R` | Uranium | Kidney function (eGFR) | Groundwater uranium nephrotoxicity |
| `run_geoExposeR_pm25.R` | PM2.5 | Respiratory function (FEV1) | Air quality effects on lung function |

#### Simulated Cohort Examples

These examples run geoExposeR on simulated participant-level cohorts with known true effects. Each cohort keys its exposure files by participant ID (modeled probabilities, and a measured value that is sometimes missing), nests the participants in synthetic geographic units, and has covariates with missing values. Each script compares a complete-case analysis with the package default for missing measurements (the modeled probabilities alone); fits continuous (`lmer`), binary (`glmer`), and multi-category (mixed-effects multinomial, `mblogit`) outcomes with a random intercept for the unit; imputes covariates with MICE; and prints the pooled estimates next to the true effects, explaining the attenuation to expect. See [`examples/simulated/README.md`](examples/simulated/README.md) for the datasets, how they were generated, and run times.

| Example File | Data Folder | Exposure | Health Outcomes |
|--------------|-------------|----------|-----------------|
| `run_simulated_arsenic.R` | `simulated/arsenic_bp/` | Arsenic in drinking water: domestic-well model and public-supply measurements | Systolic and diastolic blood pressure, hypertension, blood pressure stage (4 levels) |
| `run_simulated_nitrate.R` | `simulated/nitrate_birth/` | Nitrate in tap water; some mothers move during pregnancy | Birth weight, preterm birth, gestational-age category (3 levels) |
| `run_simulated_uranium.R` | `simulated/uranium_kidney/` | Uranium in drinking water, with many measured zeros (non-detects) | eGFR, chronic kidney disease, GFR category (3 levels) |
| `run_simulated_pm25.R` | `simulated/pm25_lung/` | Annual mean PM2.5: model surface and nearest monitor | FEV1 % predicted, asthma, FEV1 severity (3 levels) |

### Running the Examples

```bash
# From the geoExposeR directory
cd /path/to/geoExposeR

# Basic example (CSV workflow)
Rscript examples/run_geoExposeR_example.R

# GeoTIFF workflow example
Rscript examples/run_geoExposeR_from_geotiff.R

# Data pipeline example (ingestion functions other than prepare_prob_data())
Rscript examples/run_geoExposeR_data_pipeline.R

# Model variants (fixed/random/mixed, linear and non-linear)
Rscript examples/run_geoExposeR_model_variants.R

# Fixed-effects models over multiple targets, including categorical outcomes
Rscript examples/run_geoExposeR_fixed_multi_target.R

# Broader application examples
Rscript examples/run_geoExposeR_nitrate.R
Rscript examples/run_geoExposeR_uranium.R
Rscript examples/run_geoExposeR_pm25.R

# Simulated participant-level cohorts with known true effects
Rscript examples/run_simulated_arsenic.R
Rscript examples/run_simulated_nitrate.R
Rscript examples/run_simulated_uranium.R
Rscript examples/run_simulated_pm25.R
```

Or in R/RStudio:
```r
# Set working directory to package root
setwd("/path/to/geoExposeR")

# Run basic example
source("examples/run_geoExposeR_example.R")

# Run GeoTIFF workflow
source("examples/run_geoExposeR_from_geotiff.R")

# Run data pipeline demo
source("examples/run_geoExposeR_data_pipeline.R")

# Run broader application examples
source("examples/run_geoExposeR_nitrate.R")
source("examples/run_geoExposeR_uranium.R")
source("examples/run_geoExposeR_pm25.R")

# Run a simulated cohort example
source("examples/run_simulated_arsenic.R")
```

### Example Data Files

The examples use data files from the `examples/input_data/` folder:

#### Core Arsenic Data

| File | Description |
|------|-------------|
| `prob_dom.csv` | Modeled multinomial probabilities of arsenic levels (50 rows) |
| `conc_dom.csv` | Measured arsenic concentration data (50 rows) |
| `Demographics_dom.txt` | Individual-level demographics with health outcome - SBP (396 rows, nested within the 50 counties) |
| `generate_demographics.R` | Reproducible generator for `Demographics_dom.txt` |

#### Broader Application Data

| File | Description |
|------|-------------|
| `prob_nitrate.csv` | Modeled nitrate probability data for infant health example (50 rows) |
| `conc_nitrate.csv` | Measured nitrate concentration data (50 rows) |
| `Health_nitrate.txt` | Infant methemoglobin and birth weight data (51 rows; record 1051 is absent from the exposure files, so each run warns that it has no imputed exposure) |
| `prob_uranium.csv` | Modeled uranium probability data for kidney function example (50 rows) |
| `conc_uranium.csv` | Measured uranium concentration data (50 rows) |
| `Health_uranium.txt` | Kidney function (eGFR) and demographic data (50 rows) |
| `prob_pm25.csv` | Modeled PM2.5 probability estimates (50 rows) |
| `conc_pm25.csv` | Measured PM2.5 concentration data (50 rows) |
| `Health_pm25.txt` | Respiratory function (FEV1) and smoking data (50 rows) |

#### Simulated Cohort Data

Each simulated cohort is in its own folder under `examples/simulated/`, with the script that generated it and a README that describes every column and generating parameter (see [`examples/simulated/README.md`](examples/simulated/README.md)).

> **⚠️ Note on Example Data:** All example data files are **simulated dummy data** created for demonstration and testing purposes only. The county-level exposure files contain 50 synthetic counties, and the health file contains ~400 synthetic individual-level records nested within those counties (multiple participants per county, which makes a geographic random intercept `(1 | id)` identifiable). They have realistic column structures but randomly generated values. The actual research data cannot be shared publicly due to data use agreements and privacy restrictions. The dummy data preserves the structure and format of the real data to allow users to understand the workflow and test the package functionality.

### Example 1: Basic CSV Workflow (`run_geoExposeR_example.R`)

Demonstrates the standard analysis workflow using pre-formatted CSV data:

1. **Data Loading**: Using custom column names to work with original data formats
2. **Automatic Lognormal Conversion**: Converting raw concentrations to lognormal parameters with `conc_raw_col`
3. **Custom Column Mapping**: Specifying non-standard column names via function parameters
4. **Sensitivity Analysis**: Running multiple imputation with mixed-effects regression
5. **Result Interpretation**: Understanding the pooled estimates and confidence intervals

### Example 2: GeoTIFF Workflow (`run_geoExposeR_from_geotiff.R`)

Demonstrates processing raw GeoTIFF raster data through the complete analysis pipeline:

1. **Creating GeoTIFF Rasters**: Generating mock probability surfaces (P(As > 5), P(As > 10))
2. **Creating Boundaries**: Building geographic polygons for extraction
3. **Extracting Probabilities**: Using `prepare_prob_data()` to extract probabilities by geographic unit
4. **Processing Concentration Data**: Using `prepare_conc_data()` to compute lognormal parameters
5. **Formatting Health Data**: Using `format_health_data()` to standardize outcomes
6. **Validating Inputs**: Using `validate_prepared_inputs()` for quality control
7. **Running Analysis**: Executing the full sensitivity analysis

It starts from the same data as Example 1, but its estimates differ: `prepare_conc_data()` and `conc_raw_col` build different lognormal distributions from the same measurement (see Step 2.3 of the [Data Preparation Workflow](#data-preparation-workflow)).

### Example 3: Data Pipeline Demo (`run_geoExposeR_data_pipeline.R`)

Demonstrates the data ingestion functions other than `prepare_prob_data()` (shown in Example 2):

- `prepare_conc_data()`: Raw vs. summary concentration input types, population weighting
- `format_health_data()`: Identifier formatting, multiple outcome support
- `add_well_percentages()`: Merging private-well percentages by identifier
- `subset_by_geography()`: Filtering by state FIPS codes or GEOID lists
- `validate_prepared_inputs()`: Input file validation

### Key Features Shown

- Using `id_col`, `prob_cols`, `pop_well_col` for probability data mapping (`pop_well_col` only weights rows that share an identifier, so it has no effect in the county-level examples, which have one row per county)
- Using `conc_raw_col` (automatic conversion), or `conc_mean_col` and `conc_sd_col`, with `pwell_col` for concentration data mapping
- Using `record_id_col`, `exposure_level_col` for health data mapping
- Setting appropriate `conc_cutoffs` for concentration categorization
- Imputing missing covariates with MICE (`impute_vars`, `mice_covs`, `mice_method`) and comparing a complete-case analysis with the package default for missing measurements (simulated cohort examples)
- Processing GeoTIFF rasters with `terra` and `sf` packages
- Geographic subsetting by state or custom GEOID lists

## Package Structure
The geoExposeR package follows the standard structure for R packages:
```
geoExposeR/
├── R/                                  # Source code
│   ├── geoExposeR.R                    # Main exported function
│   ├── data-loading.R                  # Data loading and processing
│   ├── data-ingestion.R                # Raw data preparation (GeoTIFF, concentration, health)
│   ├── imputation.R                    # Exposure draws and MICE covariate imputation
│   ├── regression.R                    # Regression analysis and pooling
│   └── utils.R                         # Validation and utility functions
├── inst/
│   └── extdata/                        # Arsenic example data installed with the package
│       ├── prob_dom.csv                # (same files as examples/input_data/)
│       ├── conc_dom.csv
│       └── Demographics_dom.txt
├── man/                                # Generated documentation (.Rd files)
│   └── figures/
│       ├── graphical_abstract.png      # Graphical abstract shown in this README
│       └── workflow.png                # Workflow diagram shown in this README
├── examples/
│   ├── run_geoExposeR_example.R        # Basic CSV workflow example
│   ├── run_geoExposeR_from_geotiff.R   # GeoTIFF raster workflow
│   ├── run_geoExposeR_data_pipeline.R  # Data ingestion functions demo
│   ├── run_geoExposeR_model_variants.R # Fixed/random/mixed model variants
│   ├── run_geoExposeR_fixed_multi_target.R # Fixed-effects, multiple targets
│   ├── run_geoExposeR_nitrate.R        # Nitrate exposure example
│   ├── run_geoExposeR_uranium.R        # Uranium exposure example
│   ├── run_geoExposeR_pm25.R           # PM2.5 air quality example
│   ├── run_simulated_arsenic.R         # Simulated cohort: arsenic and blood pressure
│   ├── run_simulated_nitrate.R         # Simulated cohort: nitrate and birth outcomes
│   ├── run_simulated_uranium.R         # Simulated cohort: uranium and kidney function
│   ├── run_simulated_pm25.R            # Simulated cohort: PM2.5 and lung function
│   ├── simulated/                      # Simulated cohort data (all simulated*)
│   │   ├── README.md                   # Overview of the four simulated datasets
│   │   ├── sim_helpers.R               # Shared simulation and analysis helpers
│   │   ├── arsenic_bp/                 # Data, generator script and README of each dataset
│   │   ├── nitrate_birth/
│   │   ├── uranium_kidney/
│   │   └── pm25_lung/
│   ├── input_data/                     # Example input data files (all dummy data*)
│   │   ├── README.md                   # Column-by-column description of the example data
│   │   ├── generate_demographics.R     # Reproducible generator for Demographics_dom.txt
│   │   ├── prob_dom.csv                # Sample arsenic probability data (dummy*)
│   │   ├── conc_dom.csv                # Sample arsenic concentration data (dummy*)
│   │   ├── Demographics_dom.txt        # Sample individual-level health data (dummy*)
│   │   ├── prob_nitrate.csv            # Sample nitrate probability data (dummy*)
│   │   ├── conc_nitrate.csv            # Sample nitrate concentration data (dummy*)
│   │   ├── Health_nitrate.txt          # Sample infant health data (dummy*)
│   │   ├── prob_uranium.csv            # Sample uranium probability data (dummy*)
│   │   ├── conc_uranium.csv            # Sample uranium concentration data (dummy*)
│   │   ├── Health_uranium.txt          # Sample kidney function data (dummy*)
│   │   ├── prob_pm25.csv              # Sample PM2.5 probability data (dummy*)
│   │   ├── conc_pm25.csv              # Sample PM2.5 concentration data (dummy*)
│   │   └── Health_pm25.txt             # Sample respiratory health data (dummy*)
├── scripts/                            # Excluded from the package build
│   ├── benchmark/                      # Memory benchmark of 1.1.0 and 1.2.0 (README, scripts)
│   ├── example_analyses/               # Further analyses of the worked example (README, script, results)
│   ├── simulation/                     # Simulation study (README, scripts, results)
│   ├── generate_graphical_abstract.py  # Draws man/figures/graphical_abstract.png
│   └── generate_workflow_figure.R      # Draws man/figures/workflow.png
├── tests/
│   ├── testthat/
│   │   ├── test-geoExposeR.R           # Main test suite (663 expectations in 246 tests)
│   │   ├── test-data-ingestion.R       # Data-ingestion functions
│   │   ├── test-data-loading.R         # Loading and combining the input files
│   │   ├── test-imputation.R           # Exposure and covariate imputation
│   │   ├── test-regression.R           # Model fitting and pooling
│   │   ├── test-validation.R           # Input validation and identifier formatting
│   │   └── test-workflow.R             # End-to-end re-implementation of the workflow
│   └── testthat.R                      # Test runner
├── vignettes/
│   └── geoExposeR-vignette.Rmd         # Package tutorial and examples
├── .gitlab-ci.yml                      # GitLab CI/CD pipeline configuration
├── .gitignore                          # Git ignore patterns
├── .Rbuildignore                       # R build ignore patterns
├── _pkgdown.yml                        # pkgdown website configuration
├── code.json                           # USGS code.json metadata
├── CONTRIBUTING.md                     # Contribution guidelines
├── DESCRIPTION                         # Package metadata and dependencies
├── DISCLAIMER.md                       # USGS disclaimer
├── LICENSE.md                          # CC0 1.0 Universal license
├── NAMESPACE                           # Package exports and imports
├── NEWS.md                             # Change log and version history
└── README.md                           # This file
```
*\*Dummy data for demonstration; actual research data cannot be shared.*

The two README figures are drawn by the scripts in `scripts/`. From the package root, run `Rscript scripts/generate_workflow_figure.R` (requires DiagrammeR, DiagrammeRsvg, rsvg, and png) and `python3 scripts/generate_graphical_abstract.py` (requires Python with Pillow and R with rsvg).

### R/ Directory Structure

The package uses a **modular architecture** with functionality organized across specialized files:

- **`geoExposeR.R`**: Main exported function `perform_sensitivity_analysis()`
- **`data-loading.R`**: Data loading and probability matrix processing
- **`data-ingestion.R`**: Functions to prepare data from raw sources (GeoTIFFs, concentration measurements, health data)
- **`imputation.R`**: Exposure imputation (each unit's category is drawn from its probability vector) and optional MICE imputation of covariates
- **`regression.R`**: Fixed-, random-, and mixed-effects regression (linear, generalized, or multinomial) and Rubin's Rules pooling
- **`utils.R`**: Input validation and utility functions

This approach provides several advantages:
- **Separation of concerns**: Each file handles a specific domain
- **Easier testing**: Functions can be tested in isolation
- **Better maintainability**: Changes are localized to specific modules
- **Clearer organization**: Easy to find relevant code

### Testing Infrastructure

The package includes comprehensive testing with 100% line coverage:

- **`tests/testthat/test-geoExposeR.R`**: Main test suite with 663 expectations in 246 tests (includes helper functions)
- **`tests/testthat/test-data-ingestion.R`, `test-data-loading.R`, `test-imputation.R`, `test-regression.R`, `test-validation.R`**: Tests for each module, including the 1.2.0 fixes (624 expectations in 162 tests)
- **`tests/testthat/test-workflow.R`**: End-to-end validation, which re-implements each step of the workflow independently for a fixed-effects linear model and compares the pooled results (45 expectations in 7 tests, for 1332 expectations in 415 tests in all)
- **`tests/testthat.R`**: Standard R package test runner
- **`.gitlab-ci.yml`**: GitLab CI/CD pipeline with automated testing and coverage reporting

### Key Internal Functions

While users primarily interact with `perform_sensitivity_analysis()`, the package includes several internal functions organized by functionality:

**Data Loading (`data-loading.R`):**
- `load_and_process_exposure_data()`: Orchestrates modeled probability and measured concentration data loading
- `load_prob_data()`: Loads modeled probability data
- `validate_data_alignment()`: Verifies that the probability and concentration files describe the same units, reordering the concentration rows by `id_col` when needed
- `convert_conc_to_multinomial()`: Converts concentration lognormal parameters to multinomial probabilities
- `create_weighted_prob_matrix()`: Creates weighted combined probability matrix
- `load_and_process_birth_data()`: Loads and processes birth/health outcome data

**Multiple Imputation (`imputation.R`):**
- `draw_exposure_categories()`: Draws every unit's exposure category for all imputed datasets, as one integer per unit and draw
- `build_imputed_dataset()`: Builds one imputed dataset from those draws, applying the fallback for records without an imputed exposure
- `impute_additional_variables()`: Imputes missing covariates (numeric, logical, or text) using MICE, with the seed of the exposure draw (`draw_seed()`) and, by default, the variables of the analysis model as predictors (`default_mice_covs()`)
- `impute_exposure()`: Creates all the imputed datasets at once, from the same draws
- `validate_imputed_datasets()`: Checks each imputed dataset for the exposure column, records, missing exposures, and valid labels

**Regression Analysis (`regression.R`):**
- `regression_spec()`: Builds each target's model formula and the exposure terms to pool
- `fit_target_dataset()`: Fits one target's model to one imputed dataset and keeps its exposure coefficients; it skips the dataset when the records the model uses fall in fewer than two exposure categories, or none in the reference category
- `pool_target_fits()`: Warns about the skipped datasets, giving their number, and pools a target's exposure coefficients over the others
- `regression_analysis()`: Fits and pools the models over a list of imputed datasets (the stacked analysis that the one-at-a-time analysis reproduces)
- `pool_estimates_by_term()`: Pools regression estimates using Rubin's Rules
- `pool_single_estimate()`: Applies Rubin's Rules to individual parameters, returning `df`, `ubar`, `b`, `riv` and `fmi` with the pooled estimate
- `suggest_ndraws()`: Applies von Hippel's (2020) two-stage quadratic rule and suggests a larger `ndraws` when the results call for one

**Data Ingestion (`data-ingestion.R`):**
- `prepare_prob_data()`: Convert probability GeoTIFF rasters to CSV format
- `prepare_conc_data()`: Process concentration data to lognormal parameters
- `format_health_data()`: Format and validate health outcome data
- `add_well_percentages()`: Merge private well population percentages
- `subset_by_geography()`: Filter data by state, region, or custom area
- `validate_prepared_inputs()`: Comprehensive validation of prepared files

**Utilities (`utils.R`):**
- `validate_all_inputs()`: Input validation and error checking
- `format_ids_func()`: Smart identifier formatting, one value at a time (zero-pads whole numbers from 1 to 99999 to 5 digits, writes other numbers in full, keeps `NA` as `NA`, and leaves text identifiers unchanged)
- Additional helper functions for data validation and formatting

## Core Functions

### Main Analysis Function

**`perform_sensitivity_analysis()`**: This is the main exported function of the package. It orchestrates the entire workflow from data loading through final analysis:

1. **Data Loading**: Checks the arguments and input files before any data are loaded (see [Input Validation](#input-validation)), then loads and processes modeled probability data, measured concentration parameters, and birth/health outcome data
2. **Probability Integration**: Combines probability and concentration models using weighted averages based on private well usage
3. **Multiple Imputation**: Creates multiple datasets with probabilistically assigned exposure levels
4. **Covariate Imputation**: Optionally imputes missing values in additional covariates using MICE (see [Covariate Imputation](#covariate-imputation))
5. **Statistical Analysis**: Fits regression models to assess exposure-outcome relationships, with selectable fixed-, random-, or mixed-effects structures in linear, non-linear (generalized), or multinomial variants (see [Regression Model Options](#regression-model-options))
6. **Results Pooling**: Applies Rubin's Rules to pool results across imputed datasets
7. **Output Generation**: Saves results and returns structured analysis output

Steps 3 to 5 run one imputed dataset at a time: each dataset is built, its covariates imputed and every target's model fitted before the next one is built, and only the exposure coefficients of each fit are kept, so memory use grows with `ndraws` only through the drawn categories (one integer per exposure unit and draw) and those coefficients.

The function is designed to handle the complex statistical methodology while providing a simple, user-friendly interface that requires minimal statistical programming expertise.

#### Covariate Imputation

Each variable in `impute_vars` is imputed in every exposure draw by one `mice::mice()` call, with the `mice_covs` columns of the health data as predictors. Numeric, logical, and text covariates can be imputed; text columns are imputed as factors and written back as text.

- **Predictors.** By default (`mice_covs = NULL`), the predictors are the variables of the analysis model: the targets, the imputed exposure (`ExposureLevel`) and the other variables of the fixed-effects part of `regression_formula`, without `record_id_col`; a message lists them. Including the outcome and the exposure keeps the covariate imputation consistent with the analysis model (Moons and others, 2006; White and others, 2011). Give `mice_covs` to use other predictors: names that are not columns of the health data are ignored, and a variable is not imputed, with a warning, when none of them is present.
- **Seeds.** The mice call of exposure draw `j` is seeded with `seed + j - 1`, so each draw gets its own covariate imputations, and Rubin's rules propagate the uncertainty of the covariate imputation together with that of the exposure.
- **One completion per draw.** Only the first completed dataset of each call is used, so covariates are imputed once per exposure draw, and the number of imputations is `ndraws`. `mice_m` values above 1 add run time but no imputations.

A warning also reports values that mice leaves missing, for example when it drops a variable whose observed values are all the same. `mice_method` must be one of `"pmm"` (the default), `"logreg"`, `"polyreg"`, `"polr"`, `"mean"`, `"norm"`, `"norm.nob"`, `"norm.boot"`, or `"norm.predict"`.

### Regression Model Options

`perform_sensitivity_analysis()` supports flexible regression model structures through two arguments, `model_type` and `model_family`. This lets you fit **fixed-effects**, **random-effects**, or **mixed-effects** models, each in a **linear** (Gaussian) or **non-linear** (generalized) variant.

**`model_type`** selects the effects structure:

| `model_type` | Effects structure | Random terms in formula |
|--------------|-------------------|--------------------------|
| `"fixed"` | Fixed effects only (no random effects) | Not allowed |
| `"random"` | Random intercepts only | Required, intercept-only, e.g. `(1 \| county)` |
| `"mixed"` (default) | Fixed effects + random effects | Required, slopes allowed, e.g. `(1 \| county)` or `(age \| county)` |

**`model_family`** selects the response distribution:

- `NULL` (default): a **linear** model (Gaussian / identity link), for continuous outcomes.
- A family name (`"binomial"`, `"poisson"`, ...), a `family` object (e.g. `poisson()`), or a family-generating function: a **non-linear** generalized model, for binary, count, or other outcomes.
- `"multinomial"`: a **multinomial logistic** model for multi-level categorical outcomes (3+ categories). Fixed-effects fits use `nnet::multinom()`; random- and mixed-effects fits use `mclogit::mblogit()`, which receives the random-effects terms of the formula as written: nested grouping such as `(1 | state/county)` works, but mblogit rejects an interaction grouping such as `(1 | state:county)`.

The combination selects the fitting engine automatically:

| `model_type` | linear (`model_family = NULL`) | non-linear (`model_family` set) | multinomial (`model_family = "multinomial"`) |
|--------------|-------------------------------|----------------------------------|-----------------------------------------------|
| `"fixed"` | `stats::lm()` | `stats::glm()` | `nnet::multinom()` |
| `"random"` | `lme4::lmer()` | `lme4::glmer()` | `mclogit::mblogit()` |
| `"mixed"` | `lme4::lmer()` | `lme4::glmer()` | `mclogit::mblogit()` |

Regardless of engine, coefficients are extracted for the exposure terms and pooled across imputed datasets using Rubin's Rules, with Rubin's degrees of freedom capped at the model's residual degrees of freedom (multinomial models, which have no residual degrees of freedom, use Rubin's value). Warnings report:

- any exposure term that could be estimated in fewer than all imputed datasets (for example, a category drawn for no record); it is pooled over the datasets that estimate it, and left out of the results if none does;
- any imputed dataset skipped because no record the model uses there has the reference category: its coefficients would be contrasts with a different category, so they are not pooled with the others;
- any imputed dataset skipped because the records the model uses fall in fewer than two exposure categories (no exposure contrast can be estimated there; the terms are pooled over the other datasets, and the analysis stops if every dataset is skipped);
- any target for which no exposure term was found (its element of the returned list is `NULL`);
- health records that received no imputed exposure, with up to five of their identifiers for each cause (the analysis stops if no record can receive one).

Each target's results have one row per non-reference exposure category (and outcome level, for multinomial models), with the columns `term`, `q.mi` (pooled estimate), `se.mi` (pooled standard error), `statistic`, `conf.low` and `conf.high` (95% confidence limits), `p.value`, `df` (degrees of freedom of the t reference distribution), `m` (number of imputed datasets pooled for the term), `ubar` and `b` (within- and between-imputation variances), `riv` (relative increase in variance due to the imputation) and `fmi` (fraction of missing information, by the formula of `mice::pool()` with the degrees of freedom in `df`). When `fmi` shows that the standard errors would change noticeably with the seed, a message suggests a larger `ndraws` (see [Choosing the Model and the Number of Imputations](#choosing-the-model-and-the-number-of-imputations)).

For non-linear models the pooled estimate `q.mi` is on the link scale (e.g. a log-odds ratio for `"binomial"`; `exp(q.mi)` gives the odds ratio). Multinomial results include an extra **`y.level`** column identifying the outcome category (relative to the reference level) that each pooled estimate refers to. Each target's table is also written, as returned, to `<target>_pooled_results.csv` in `output_dir`. The `lme4` fits use `calc.derivs = FALSE`, so lme4's gradient and Hessian convergence checks, and their warnings, are skipped; singular-fit messages are still shown.

```r
# Linear fixed-effects model (ordinary least squares)
perform_sensitivity_analysis(
  ...,
  regression_formula = "~ as.factor(ExposureLevel) + maternal_age",
  model_type = "fixed"            # model_family = NULL -> stats::lm()
)

# Linear random-intercept model
perform_sensitivity_analysis(
  ...,
  regression_formula = "~ as.factor(ExposureLevel) + (1 | county)",
  model_type = "random"          # -> lme4::lmer()
)

# Linear mixed-effects model (default)
perform_sensitivity_analysis(
  ...,
  regression_formula = "~ as.factor(ExposureLevel) + maternal_age + (1 | county)",
  model_type = "mixed"           # -> lme4::lmer()
)

# Non-linear (logistic) mixed-effects model for a binary outcome
perform_sensitivity_analysis(
  ...,
  targets = "preterm",
  regression_formula = "~ as.factor(ExposureLevel) + maternal_age + (1 | county)",
  model_type = "mixed",
  model_family = "binomial"      # -> lme4::glmer()
)

# Non-linear (Poisson) fixed-effects model for a count outcome
perform_sensitivity_analysis(
  ...,
  targets = "n_events",
  regression_formula = "~ as.factor(ExposureLevel) + maternal_age",
  model_type = "fixed",
  model_family = poisson()       # -> stats::glm()
)
```

See `examples/run_geoExposeR_model_variants.R` for a runnable demonstration of these combinations, including the multinomial fixed-, random-, and mixed-effects variants.

#### Categorical outcomes and multiple targets

A single `perform_sensitivity_analysis()` call applies one `model_family` to every target it is given, so outcomes of different types are best grouped into separate calls:

- **Continuous outcomes** use a linear model (`model_family = NULL`).
- **Binary categorical outcomes** use a logistic model (`model_family = "binomial"`). They may be supplied as a 0/1 indicator or as a two-level categorical column — a character outcome such as `"high"`/`"normal"` (as read from a text file) is automatically coerced to a factor before fitting, with the first level treated as the reference. The levels are sorted alphabetically, so for `"high"`/`"normal"` the reference is `"high"` and `q.mi` is the log-odds of `"normal"`: the opposite sign of a 0/1 indicator with 1 for high. Use 0/1 coding, or labels that sort the intended reference first. Character targets of `"quasibinomial"` models are converted the same way. A binomial target with more than two categories among the records the model uses stops the analysis with an error: recode it to two categories, or use `model_family = "multinomial"`.
- **Multi-level categorical outcomes** (3+ categories) use a multinomial model (`model_family = "multinomial"`). Any outcome that is not a factor (character, integer, or logical codes) is converted to one, and the pooled results gain a `y.level` column for the outcome category. The reference is again the first level in sorted order: for `"normal"`/`"elevated"`/`"stage2"` it is `"elevated"`, so prefix the labels (`"0_normal"`, `"1_elevated"`, `"2_stage2"`) to make `"normal"` the reference.

```r
# Continuous outcomes -> linear fixed effects
continuous <- perform_sensitivity_analysis(
  ..., targets = c("BWT", "gestational_age"),
  model_type = "fixed", model_family = NULL
)

# Binary categorical outcomes -> logistic fixed effects
binary <- perform_sensitivity_analysis(
  ..., targets = c("preterm", "bp_category"),   # 0/1 or "0_normal"/"1_high"
  model_type = "fixed", model_family = "binomial"
)

# Multi-level categorical outcome -> multinomial fixed effects
multilevel <- perform_sensitivity_analysis(
  ..., targets = "bp_stage",   # e.g. "0_normal"/"1_elevated"/"2_stage2"
  model_type = "fixed", model_family = "multinomial"
)

results <- c(continuous, binary, multilevel)
```

See `examples/run_geoExposeR_fixed_multi_target.R` for a complete fixed-effects example spanning continuous, binary, and multi-level categorical outcomes.

### Choosing the Model and the Number of Imputations

**Model.** Choose `model_family` by the outcome (continuous: `NULL`; binary: `"binomial"`; counts: `"poisson"`; unordered categories: `"multinomial"`), and `model_type` by how the health records relate to the exposure units:

- **Several records per exposure unit** (for example, births in a county): the records of a unit share its imputed exposure in every imputed dataset, and usually share unmeasured unit-level influences on the outcome as well. Use a random intercept for the unit, `(1 | <record_id_col>)`, with `model_type = "mixed"` (the default) or `"random"`. A `"fixed"` model treats the records as independent and can understate the standard errors, so `perform_sensitivity_analysis()` warns when a `"fixed"` model is used with units that have several records. In the simulation study (`scripts/simulation/`), with 20 records per unit and an intraclass correlation of 0.3, a `"fixed"` model raised the type I error of an analysis of the true exposure to 47%, against 4.9–5.6% with a random intercept. geoExposeR's conservative standard errors kept its type I error below 2% with either model, but the `"fixed"` model used up much of that margin. Even without unit-level influences on the outcome, misclassification makes the records of a unit share part of their residual when exposure has an effect, which the random intercept also allows for.
- **One record per exposure unit** (for example, participant-level probabilities): use `model_type = "fixed"`; a random intercept for the unit cannot be separated from the residual variation.
- **Unit-level terms** such as `as.factor(<record_id_col>)` are collinear with the unit-level exposure, so the exposure effects cannot be estimated (the target's result is `NULL`, with a warning). Adjust for unit characteristics with covariates or with random effects instead.
- **Random slopes** (`"mixed"`) need many units per grouping level; with few, prefer random intercepts, or fixed effects for the grouping variable.

**Number of imputations (`ndraws`).** Every record's exposure is imputed, so the fraction of missing information (`fmi`) of the exposure effects is large, and the pooled standard errors and p-values change with the seed unless `ndraws` is large. Follow von Hippel's (2020) two-stage procedure, which the package supports: run a pilot analysis with a moderate `ndraws` (for example 20); when a message suggests a larger `ndraws`, run the analysis again with it. The suggestion follows von Hippel's quadratic rule: a term needs `1 + (1/2)(F/0.05)^2` pooled datasets, where `F = plogis(qlogis(fmi) + 1.96 * sqrt(2 / m))` is the upper 95% confidence limit of its `fmi` and `m` is the number of datasets pooled for it. A term pooled over `m` of the `ndraws` datasets needs `ndraws / m` times as many imputed datasets, and the message suggests the largest number over the targets and terms, and names the term that sets it. The pooled standard errors then vary by about 5% (their coefficient of variation) between analyses with different seeds. In the bundled arsenic example, the standard errors varied by about 40% between seeds with 3 imputations, and a pilot with 20 imputations and the default seed suggests 142 (from 92 to 202 over seeds 1 to 50; see [scripts/example_analyses/README.md](scripts/example_analyses/README.md)). Memory use grows with `ndraws` only through the drawn categories (one integer per exposure unit and draw) and the exposure coefficients, because the imputed datasets are built, imputed and fitted one at a time.

**What the results mean.** The exposure of each imputed dataset is drawn from the category probabilities alone, without the outcome, so the pooled effects are associations with the imputed exposure. They are attenuated toward the null relative to the effects of the true exposure, by a factor that depends on how well the probabilities separate the categories; the confidence intervals reflect the exposure uncertainty but do not correct the attenuation (Cole and others, 2006). In the simulation study (`scripts/simulation/`), the pooled estimates converged to 70–78% of the true effects with an accurate exposure model (a correlation of 0.94 between predicted and true log-concentration), 35–44% with a moderately accurate one (0.75), and 7–13% with an inaccurate one (0.40). Because the imputation omits the outcome, Rubin's rules also overstate the variation of the estimates, so the tests are conservative: the type I error was below 2% in every scenario, against 5% nominal. A significant association therefore holds up once the exposure uncertainty is allowed for, although misclassification between categories can carry part of one category's effect into another's contrast. A non-significant one may reflect a lack of power: the power was below 5% in 52 of the 72 simulated comparisons with an effect, and near 0% with the inaccurate exposure model. Estimating the effect of the true exposure requires a measurement-error correction, such as regression calibration on the probabilities, whose validity rests on the probabilities being correct.

### Data Ingestion Functions

The package provides functions to help prepare input data from raw sources:

**`prepare_prob_data()`**: Extracts probabilities from GeoTIFF rasters and aggregates by geographic unit.

```r
library(terra)
library(sf)

prob_data <- prepare_prob_data(
  prob_rasters = list(
    gt5 = "path/to/prob_gt5.tif",
    gt10 = "path/to/prob_gt10.tif"
  ),
  boundaries = county_boundaries,
  id_col = "GEOID",
  extraction_method = "mean",
  cutoffs = c(5, 10),
  output_file = "prob_data_output.csv"
)
```

`prob_rasters` must be a named list of file paths, not `terra` raster objects; the names give the thresholds (see Step 1.2 of the [Data Preparation Workflow](#data-preparation-workflow)).

**`prepare_conc_data()`**: Processes concentration measurements and converts to lognormal parameters.

```r
conc_data <- prepare_conc_data(
  conc_data = raw_measurements,
  id_col = "county_fips",
  concentration_col = "arsenic_ug_L",
  population_col = "pop_served",
  input_type = "raw",
  output_file = "conc_lognormal.csv"
)
```

**`format_health_data()`**: Formats and validates health outcome data.

```r
health_data <- format_health_data(
  health_data = raw_health_data,
  id_col = "FIPS",
  outcome_cols = c("BWT", "OEGEST"),
  covariate_cols = c("MAGE", "rural"),
  output_file = "health_outcomes.txt"
)
```

Identifiers made only of digits are zero-padded to `geoid_digits` (5 by default; 11 for census tracts), other identifiers (such as `"P001"`) are kept unchanged, and missing identifiers stay `NA`. The result is always written to a column named `FIPS`.

**`add_well_percentages()`**: Merges private-well percentages into probability or concentration data.

```r
conc_with_wells <- add_well_percentages(
  target_data = conc_data,
  well_data = census_wells,          # one row per unit
  target_id_col = "GEOID10",
  well_id_col = "GEOID",
  well_pct_col = "private_well_pct"  # percentages (0-100), copied to PWELL_private_pct
)
```

Identifiers are matched as text, ignoring leading zeros, so a table read back with integer identifiers (6001) still matches `"06001"`. The rows keep their order, an existing `PWELL_private_pct` column is replaced, and repeated identifiers in `well_data` are an error.

**`subset_by_geography()`**: Filters data to specific states or regions.

```r
# Subset to California
ca_data <- subset_by_geography(
  data = prob_data,
  state_fips = "06"
)

# Subset to specific counties
selected <- subset_by_geography(
  data = prob_data,
  geoid_list = c("06001", "06003", "06005")
)
```

`state_fips` takes one- or two-digit state codes. Identifiers read back as numbers (6001 for `"06001"`) are zero-padded before filtering, and a warning is given when no record matches.

**`validate_prepared_inputs()`**: Validates all prepared input files before analysis.

```r
validation <- validate_prepared_inputs(
  prob_file = "prob_data_output.csv",
  conc_file = "conc_lognormal.csv",
  health_file = "health_outcomes.txt"
)

if (validation$valid) {
  message("All files ready for analysis!")
}
```

Issues (which make `valid` `FALSE`) include missing files; a missing identifier, probability or `conc_meanlog` column; probability, `conc_meanlog`, `conc_sdlog` or `PWELL_private_pct` columns that are not numeric (such as text like `"<1"`); empty probability columns; probabilities outside 0-1; sdlog values that are not positive; `PWELL_private_pct` values outside 0-100; and identifiers present in only one of the exposure files. `perform_sensitivity_analysis()` needs the same units in both, so a unit without a measurement needs a concentration row with empty `conc_meanlog` and `conc_sdlog`, as `prepare_conc_data()` writes it. Warnings include rows with missing probabilities or sums other than 1, `PWELL_private_pct` values that all lie between 0 and 1 (fractions rather than percentages), meanlog values outside -5 to 10, health records without an identifier or with identifiers that are not 5 characters long, and problems reported while reading the health file, whose separator (tab, comma or other) is detected. The `fix_issues` argument is reserved for future use and has no effect; `TRUE` gives a warning.

## Broader Applicability

While geoExposeR was designed for arsenic exposure assessment, **the underlying statistical framework is fully adaptable to other environmental contaminants and exposures**. The package's methodology—combining probabilistic exposure estimates with health outcome data through multiple imputation—applies to any exposure assessment problem with similar data structures.

### Supported Applications

| Domain | Contaminants | Example Health Outcomes |
|--------|--------------|------------------------|
| **Groundwater** | Arsenic, Nitrate, Uranium, Manganese, PFAS | Birth outcomes, kidney function, neurological effects |
| **Air Quality** | PM2.5, Ozone, Wildfire smoke, NO₂ | Respiratory function, cardiovascular disease, mortality |
| **Soil/Dust** | Lead, Heavy metals | Blood lead levels, cognitive development |

### Adapting geoExposeR for Other Contaminants

The package parameters map naturally to **any two probability/concentration data sources**:

| Package Parameter | Arsenic Example | Nitrate Example | PM2.5 Example |
|-------------------|-----------------|-----------------|---------------|
| `model_prob_csv` | Machine learning predictions | Nitrate model predictions | Satellite/hybrid estimates |
| `conc_data_csv` | Public water monitoring data | PWS nitrate measurements | Ground monitor data |
| `conc_cutoffs` | `c(5, 10)` µg/L | `c(5, 10)` mg/L NO₃-N | `c(9, 12)` µg/m³ (annual mean) |
| Health outcome | Birth weight, SBP | Methemoglobin levels | FEV1 % predicted |

### Example: Adapting for Nitrate

```r
# Nitrate exposure analysis for infant methemoglobinemia
results <- perform_sensitivity_analysis(
  ndraws = 10,
  model_prob_csv = "nitrate_model_probabilities.csv",
  conc_data_csv = "nitrate_pws_measurements.csv",
  birth_data_txt = "infant_health_data.txt",
  
  # Nitrate-specific cutoffs (mg/L NO3-N)
  # <5 (safe), 5-10 (elevated), >=10 (exceeds MCL)
  conc_cutoffs = c(5, 10),
  
  # Auto-convert raw concentrations to lognormal parameters
  conc_raw_col = "nitrate_concentration",
  default_sdlog = 0.8,
  
  regression_formula = "~ as.factor(ExposureLevel) + infant_age + (1|county)",
  targets = c("methemoglobin_pct")
)
```

### Example: Adapting for Air Quality (PM2.5)

```r
# PM2.5 exposure analysis for respiratory function
results <- perform_sensitivity_analysis(
  ndraws = 10,
  # Satellite/model predictions as probability data
  model_prob_csv = "pm25_satellite_probabilities.csv",
  # Ground monitors as concentration data
  conc_data_csv = "pm25_ground_monitors.csv",
  birth_data_txt = "respiratory_health_data.txt",
  
  # PM2.5-specific cutoffs for annual means (µg/m³)
  # <9 (meets the 2024 EPA annual standard), 9-12 (meets the former 2012
  # annual standard of 12), >=12 (exceeds it). The 24-hour standard (35) is
  # for daily concentrations, not annual means.
  conc_cutoffs = c(9, 12),
  cat_label = c("<9", "9-12", "12+"),   # one label per category
  drop_cat_label_ref = "<9",
  
  conc_raw_col = "pm25_annual_mean",
  default_sdlog = 0.5,
  
  # Smoking status (3 levels) as a fixed effect; county random intercept
  regression_formula = "~ as.factor(ExposureLevel) + age + as.factor(smoking_status) + (1|county)",
  targets = c("FEV1_pct_predicted")
)
```

Adjust for a variable with only a few levels, such as smoking status, with a fixed effect: a random intercept over two or three groups is poorly estimated, and lme4 often reports a singular fit.

### Key Adaptation Steps

1. **Prepare probability data** as multinomial probabilities across concentration categories (`model_prob_csv`)
2. **Prepare concentration data** with raw measurements or lognormal parameters (`conc_data_csv`)
3. **Set appropriate cutoffs** via `conc_cutoffs` parameter based on health-relevant thresholds, with one `cat_label` per category. With `conc_cutoffs = NULL`, fixed arsenic cutoffs in µg/L are used (`c(5, 10)` for three categories), so give the cutoffs for any other contaminant or unit
4. **Adjust regression formula** for your health outcome and covariates
5. **Run the analysis** — the statistical methodology remains identical

See the `examples/` folder for complete working examples demonstrating nitrate, uranium, and PM2.5 analyses, including the [simulated cohort examples](#simulated-cohort-examples).

## Key Features

### Core Analysis
- ✅ **Automated workflow**: Single function handles entire analysis pipeline
- ✅ **Multiple imputation**: Accounts for uncertainty in exposure assignment
- ✅ **Flexible modeling**: Supports custom regression formulas and multiple outcomes
- ✅ **Fixed / random / mixed effects**: Selectable effects structure via `model_type`, in linear or non-linear (generalized) variants via `model_family` (`lm`/`glm`/`lmer`/`glmer`)
- ✅ **Categorical outcomes**: Binary outcomes via logistic regression and multi-level outcomes via multinomial regression (`model_family = "multinomial"`; `nnet::multinom` for fixed effects, `mclogit::mblogit` for random/mixed effects)
- ✅ **Robust statistics**: Implements Rubin's Rules for proper inference pooling
- ✅ **Missing data handling**: Optional MICE imputation of covariates (numeric, logical, or text); units without a measurement use the modeled probabilities alone
- ✅ **Early input checks**: The formula, category labels, columns, and value ranges are checked before any data are loaded, with messages that name the argument or column

### Data Ingestion & Preparation
- ✅ **GeoTIFF processing**: Extract probabilities from raster data (`prepare_prob_data()`)
- ✅ **Concentration data conversion**: Transform measurements to lognormal parameters (`prepare_conc_data()`)
- ✅ **Health data formatting**: Standardize health outcome data formats (`format_health_data()`)
- ✅ **Geographic subsetting**: Filter data by state, region, or custom area (`subset_by_geography()`)
- ✅ **Well data integration**: Merge private well population percentages (`add_well_percentages()`)
- ✅ **Input validation**: Comprehensive validation of prepared files (`validate_prepared_inputs()`)

### Data Integration
- ✅ **Multi-source integration**: Combines probability and concentration models with population weighting
- ✅ **Spatial aggregation**: Aggregate raster data by county or custom boundaries
- ✅ **Population weighting**: Weight exposures by private vs. public well usage

### Quality & Reproducibility
- ✅ **Extensive testing**: 100% line coverage with 1332 expectations in 415 automated tests
- ✅ **Reproducible results**: Seed control and comprehensive output saving
- ✅ **CI/CD pipeline**: Automated testing and coverage analysis on Linux (GitLab CI, rocker/geospatial container)
- ✅ **Documentation**: Complete pkgdown website with examples and vignettes

## Documentation

### Online Documentation
📖 **Complete documentation website**: https://envirohealth.code-pages.usgs.gov/geoExposeR/

The documentation website includes:
- **Function Reference**: Detailed documentation for the exported functions
- **Getting Started**: The package vignette, a step-by-step tutorial with the conceptual framework, data requirements, and a complete walkthrough
- **Changelog**: The release notes (`NEWS.md`)

### Local Documentation
```r
# View package help
help(package = "geoExposeR")

# View main function documentation
?perform_sensitivity_analysis

# Browse vignettes
browseVignettes("geoExposeR")
```

## Data Requirements

The package requires three input files:

1. **Modeled Probability Data** (`model_prob_csv`): CSV with concentration category probabilities and geographic/participant identifiers
2. **Measured Concentration Data** (`conc_data_csv`): CSV with lognormal distribution parameters, or raw concentrations (`conc_raw_col`), and the private-well percentage
3. **Health Outcome Data** (`birth_data_txt`): Delimited text file (`.txt` or `.csv`) with health outcomes and matching identifiers

**Flexible Identifier Support:** The package works with any identifier format—FIPS codes, census tract IDs, ZIP codes, or participant-specific IDs. The only requirement is that identifiers match between your datasets.

**Smart ID Formatting:** With `format_ids = TRUE` (the default), the identifiers of the probability and health files (`id_col` and `record_id_col`) are written as text one value at a time, and health records are matched to exposure units on that text:

| Identifier (as read from the file) | Example Input | Formatted Output | Behavior |
|---------|---------------|------------------|----------|
| Whole number from 1 to 99999 (e.g., county FIPS) | `1`, `6001` | `"00001"`, `"06001"` | Zero-padded to 5 digits |
| Other number (0, negative, above 99999, or fractional) | `0`, `6001400100` | `"0"`, `"6001400100"` | Written in full, without padding or scientific notation |
| Missing | `NA` | `NA` | Stays missing, so the record is reported as unmatched |
| Text (e.g., alphanumeric IDs) | `"PTD001"`, `"CA-01"` | `"PTD001"`, `"CA-01"` | Preserved unchanged |

Because each value is formatted on its own, a code such as 0 for an unknown county does not change how the other identifiers are written. A numeric code longer than 5 digits, such as a census tract, has already lost any leading zero when the file was read (`"06001400100"` is read as 6001400100), so it matches only if both files store it the same way (both as numbers or both as text). Set `format_ids = FALSE` to skip formatting and use identifiers as-is (converted to text).

### Detailed Input Data Specifications

#### Modeled Probability Data

The probability data contains multinomial probabilities for concentration categories (e.g., derived from machine learning models such as Lombard, 2021).

| Column Name | Description | Required |
|-------------|-------------|----------|
| `GEOID10` (or custom via `id_col`) | Geographic or participant identifier (FIPS, census tract, ZIP, participant ID, etc.) | Yes |
| `prob_C1` (or custom via `prob_cols`) | Probability of concentration < cutoff₁ (Category 1) | Yes* |
| `prob_C2` (or custom via `prob_cols`) | Probability of cutoff₁ ≤ concentration < cutoff₂ (Category 2) | Yes* |
| `prob_C3` (or custom via `prob_cols`) | Probability of concentration ≥ cutoff₂ (Category 3) | Yes* |
| `Wells_2010` (or custom via `pop_well_col`) | Population weight of each row, used only to average the rows of a unit that has several rows (for example, the grid cells of a county); it has no effect when each unit has one row. Values must not be negative; missing values are allowed | Yes (a column of 1s will do when each unit has one row) |

**\*Note on column names:** The `prob_C1`, `prob_C2`, `prob_C3` column names are package defaults. You can use **custom column names** by specifying them via the `prob_cols` parameter:

```r
# Using custom column names
results <- perform_sensitivity_analysis(
  prob_cols = c("prob_low", "prob_med", "prob_high"),  # Your column names
  # ... other parameters
)
```

`cat_label` needs one label per probability column, in the same order (the default is `c("<5", "5-10", "10+")`), and `drop_cat_label_ref` must be a single one of them: the reference category of the exposure contrasts.

**Category interpretation:**
- `prob_C1` (or first column): P(concentration < cutoff₁) — Low exposure
- `prob_C2` (or second column): P(cutoff₁ ≤ concentration < cutoff₂) — Moderate exposure
- `prob_C3` (or third column): P(concentration ≥ cutoff₂) — High exposure

Each value must be a probability between 0 and 1, and the probabilities should sum to 1 for each row; each unit's combined probabilities are rescaled to sum to 1 before the categories are drawn. A row with a missing probability is treated as missing as a whole (see [Missing Exposure Data](#missing-exposure-data)).

**Several rows per unit:** A unit may have several rows, for example one per grid cell. Their combined probabilities are averaged with `pop_well_col` as the weights, which must not be negative (missing values are allowed). Rows without valid probabilities are left out of the average. So are rows without modeled probabilities, such as NoData cells, when the unit has other rows with modeled probabilities; only a unit without any such row uses its measured probabilities alone. Rows whose weight is missing or zero are also left out, and if no row has a usable weight, the rows are averaged without weights. The concentration data must then repeat the unit's row once per probability row, in the same order, so a file with one row per unit, such as the output of `prepare_conc_data()`, fits only probability data with one row per unit.

#### Measured Concentration Data

The concentration data provides measured contaminant concentration parameters.

| Column Name | Description | Required |
|-------------|-------------|----------|
| `GEOID10` (or matching `id_col`) | Geographic or participant identifier matching the probability data | Yes |
| `conc_meanlog` (or custom via `conc_mean_col`) | Log-scale mean of concentration | Yes** |
| `conc_sdlog` (or custom via `conc_sd_col`) | Log-scale standard deviation (positive) | No (uses `default_sdlog` if missing) |
| `PWELL_private_pct` (or custom via `pwell_col`) | Percentage of population using private wells (0-100): the weight of the modeled probabilities, with the rest on the measured ones. Values outside 0-100 are rejected, so multiply a 0-1 fraction by 100 | Yes |

**\*\*Alternative:** If you have raw concentrations instead of lognormal parameters, specify the concentration column via `conc_raw_col` and geoExposeR will automatically convert using: `meanlog = log(max(concentration + 0.1, min_concentration))` (see Step 2.3 of the [Data Preparation Workflow](#data-preparation-workflow)). The raw column is used only when the file has no `conc_meanlog` column; an existing one takes precedence, with a message. It must hold numbers: replace non-detect codes such as `"<1"` or `"ND"` with numbers (for example 0 or half the detection limit) before the analysis, and leave missing values empty or `NA`.

#### Missing Exposure Data

Each row's modeled and measured probabilities are combined as `pwell / 100 × modeled + (1 − pwell / 100) × measured`, where `pwell` is the row's `pwell_col` value. A probability row with any missing value is treated as missing as a whole, and a row that cannot be combined uses the complete source alone:

| Modeled probabilities | Measured concentration | `pwell_col` | Probabilities used |
|-----------------------|------------------------|-------------|--------------------|
| Present | Present | Present | Weighted combination |
| Present | Missing (or a negative raw value) | Any | Modeled alone |
| Missing | Present | Any | Measured alone |
| Present | Present | Missing | Modeled alone, with a warning |
| Missing | Missing | Any | None: the unit gets no imputed exposure |

A measured concentration of 0 is a valid value, not a missing one. Health records whose identifier is absent from the exposure data, or whose unit has no probabilities, get no imputed exposure. A warning gives their number and up to five identifiers for each cause. With `apply_imputation_fallback = TRUE` (the default) they are given the most common category of each imputed dataset, and with `FALSE` they are dropped. The analysis stops if no health record can receive an imputed exposure.

**Complete-case analysis:** To analyse only the units (or participants) with a measured value, remove the other records from the health file and leave both exposure files and `seed` unchanged. Each unit's categories are drawn in the order of the probability file before the health records are merged, so the remaining records keep the draws they have in the full analysis. Removing units from both exposure files changes the draws of the units that follow them, and removing them from the concentration file alone is an error, since both files must describe the same units.

#### Health Outcome Data (birth_data_txt)

The health data file can use **any column names** as long as they are correctly referenced in the `regression_formula` and other parameters. Column names are **user-defined** and flexible. The file is delimited text (`.txt` or `.csv`; the separator is detected) with one record per row, and empty fields are read as missing values (`NA`).

| Parameter | Default Column Name | Description | Can Be Customized? |
|-----------|---------------------|-------------|-------------------|
| `record_id_col` | `"FIPS"` | Geographic/participant identifier matching exposure data | Yes |
| `targets` | `c("OEGEST", "BWT")` | Health outcome columns for regression | Yes |
| Covariates | (user-defined) | Any columns referenced in `regression_formula` | Yes |
| `rucc_col` | `NULL` (none) | Rural-Urban Continuum Code column. When given, a logical column `rural` (`RUCC > 3`, the nonmetro codes 4-9) is added for use in `regression_formula` | Yes (optional) |
| `columns_to_select` | `NULL` (all columns) | Columns to keep. `record_id_col` and `rucc_col` are always kept; include the targets and the variables of `regression_formula` | Yes (optional) |

**Example with custom column names:**
```r
# Your health data has columns: participant_id, county, birthweight_g, gest_weeks, mom_age, smoking
results <- perform_sensitivity_analysis(
  id_col = "participant_id",                  # ID column of both exposure files
  record_id_col = "participant_id",           # Your ID column
  targets = c("birthweight_g", "gest_weeks"), # Your outcome columns
  regression_formula = "~ as.factor(ExposureLevel) + mom_age + smoking + (1 | county)",
  # ... other parameters
)
```

Here each participant is an exposure unit with a single record, so a random intercept for `participant_id` cannot be estimated (lme4 stops with "number of levels of each grouping factor must be < number of observations"). Group by a unit with several participants, such as `county` from the health file, or use `model_type = "fixed"` without random-effects terms.

**Key points:**
- The `regression_formula` must reference actual column names in your health data
- The identifier column specified by `record_id_col` must have matching values in the exposure data
- All covariates in the formula must exist in the health data file
- The columns loaded from the file (all of them, or those named in `columns_to_select`) must not include one named like `exposure_level_col` (default `"ExposureLevel"`) or `.id`: the analysis creates both

### Input Validation

`perform_sensitivity_analysis()` checks its arguments and input files before any data are loaded, and stops with a message that names the argument or column. In particular:

- The three files exist and are `.csv` or `.txt` files, and they have the columns named by `id_col`, `prob_cols`, `pop_well_col`, `pwell_col`, `conc_mean_col` (or `conc_raw_col`), `record_id_col`, and `rucc_col`.
- `regression_formula` is required and one-sided (each target is used as the response). It contains the exposure written as `as.factor(<exposure_level_col>)`, not `factor()` or the bare column name, and keeps the intercept (no `- 1` or `+ 0`). Fixed-effects models must have no random-effects terms, random- and mixed-effects models at least one, and random-effects models intercepts only.
- `cat_label` has one label per column of `prob_cols`, in the same order, and `drop_cat_label_ref` is a single label from `cat_label`. `conc_cutoffs` holds positive, increasing values, one fewer than `prob_cols`.
- The numeric columns hold numbers: text such as `"<1"` or `"ND"` in `prob_cols`, `pop_well_col`, `pwell_col`, `conc_mean_col`, `conc_raw_col`, or `conc_sd_col` is an error that shows the values. Probabilities lie between 0 and 1, `pwell_col` values between 0 and 100, `pop_well_col` values are not negative, and `conc_sd_col` values are positive; missing values are allowed.
- Required arguments are not `NULL`; `ndraws`, `mice_m`, and `mice_maxit` are positive whole numbers; `seed` is a whole number in R's integer range; `default_sdlog` is positive; and `format_ids` and `apply_imputation_fallback` are `TRUE` or `FALSE`.

## Data Preparation Workflow

This section describes how to prepare input files for geoExposeR from raw data sources. This workflow is relevant for users who want to analyze environmental exposure for specific states, counties, aquifers, or custom geographic areas.

### Overview of Data Sources

| Data Type | Primary Source | Format | Description |
|-----------|---------------|--------|-------------|
| USGS Arsenic Probabilities | [USGS ScienceBase](https://doi.org/10.5066/P90RBJXS) | GeoTIFF | Predicted probabilities of arsenic exceeding thresholds in private wells |
| Domestic Well Locations | [USGS ScienceBase](https://doi.org/10.5066/P9FSLU3B) | Various | Domestic well locations and populations served for 2000 and 2010 |
| EPA Public Water Data | [Columbia University Drinking Water Dashboard](https://doi.org/10.1016/S2542-5196(22)00043-2) ([Ravalli and others, 2022](https://doi.org/10.1016/S2542-5196(22)00043-2))| Various | Arsenic concentrations in public water systems |
| Health Outcomes | CDC, State Health Departments, Research Data | CSV/TXT | Health outcomes linked to any matching identifier |
| Population Data | [U.S. Census Bureau](https://www.census.gov/) | Various | County-level population and water source statistics |

### Step 1: Preparing Modeled Probability Data (`model_prob_csv`)

This step converts modeled probability rasters (e.g., GeoTIFF predictions) into the CSV format required by geoExposeR. The `prepare_prob_data()` function automates this process.

#### 1.1 Obtain Modeled Probability Data

For arsenic, download probability GeoTIFFs from USGS ScienceBase:

> Lombard, M.A., 2021, Data used to model and map arsenic concentration exceedances in private wells throughout the conterminous United States for human health studies: U.S. Geological Survey data release, https://doi.org/10.5066/P90RBJXS.

For other contaminants, any model-predicted probability rasters can be used (see [Terminology](#terminology-two-input-data-types)).

#### 1.2 Extract and Convert Using `prepare_prob_data()`

The `prepare_prob_data()` function handles raster extraction, conversion from exceedance probabilities to multinomial probabilities, and output formatting:

```r
library(terra)
library(sf)

# Probability rasters (a named list of file paths) and geographic boundaries
prob_rasters <- list(
  gt5 = "path/to/prob_gt5.tif",    # P(concentration > 5)
  gt10 = "path/to/prob_gt10.tif"   # P(concentration > 10)
)
counties <- st_read("path/to/county_boundaries.shp")

# Extract and convert probabilities
prob_data <- prepare_prob_data(
  prob_rasters = prob_rasters,
  boundaries = counties,
  id_col = "GEOID",
  extraction_method = "mean",   # "mean" for polygon averages, "centroid" for point extraction
  cutoffs = c(5, 10),
  output_file = "prob_data_output.csv"
)
```

The function automatically:
- Matches each cutoff to the raster whose name contains it as a whole number (`gt5` for 5; `gt1` does not match 10)
- Extracts raster values for each geographic unit; the `"centroid"` method uses a point on the unit's surface when the centroid falls outside the unit (e.g., a concave or multipart county)
- Converts exceedance probabilities to multinomial categories (e.g., P(As<5), P(5≤As<10), P(As≥10))
- Normalizes probabilities to sum to 1.0
- Saves the formatted output CSV

The rasters must hold exceedance probabilities as fractions between 0 and 1; a raster stored as percentages is an error. A unit outside the rasters or on NoData cells gets `NA` for all three probabilities, with a warning that names it. Where the upper-cutoff raster exceeds the lower one, the unit's middle category is set to 0 and its probabilities are rescaled, with a warning. The `"mean"` method requires the `exactextractr` package.

See `run_geoExposeR_from_geotiff.R` in the `examples/` folder for a complete working example.

#### 1.3 Custom Geographic Subsets

Use `subset_by_geography()` to filter data to specific states, regions, or custom areas:

```r
# Filter to specific state (e.g., California)
ca_data <- subset_by_geography(data = prob_data, state_fips = "06")

# Filter to specific counties
selected <- subset_by_geography(
  data = prob_data,
  geoid_list = c("06001", "06003", "06005")
)
```

The state filter keeps identifiers whose first two digits match, so it suits county codes and longer GEOIDs stored as text; county codes read back as numbers are zero-padded to 5 digits first.

### Step 2: Preparing Measured Concentration Data (`conc_data_csv`)

This step processes measured concentration data (e.g., monitoring data from public water systems) into the format required by geoExposeR. The `prepare_conc_data()` function automates this process.

#### 2.1 Obtain Measured Concentration Data

For arsenic, download monitoring data from:
- [Columbia University Drinking Water Dashboard](https://msph.shinyapps.io/drinking-water-dashboard/) ([Ravalli and others, 2022](https://doi.org/10.1016/S2542-5196(22)00043-2))
- [EPA SDWIS Federal Reports](https://www.epa.gov/ground-water-and-drinking-water/safe-drinking-water-information-system-sdwis-federal-reporting)
- [EPA Envirofacts](https://enviro.epa.gov/)
- State environmental agency databases

For other contaminants, any measured concentration dataset can be used (see [Terminology](#terminology-two-input-data-types)).

#### 2.2 Process Using `prepare_conc_data()`

The `prepare_conc_data()` function handles aggregation, lognormal parameter estimation, and output formatting:

```r
# Option A: From raw individual measurements
conc_data <- prepare_conc_data(
  conc_data = raw_measurements,
  id_col = "county_fips",
  concentration_col = "arsenic_ug_L",
  population_col = "pop_served",
  input_type = "raw",                   # Calculates population-weighted lognormal params
  output_file = "conc_lognormal.csv"
)

# Option B: From pre-computed summary statistics
conc_data <- prepare_conc_data(
  conc_data = summary_stats,
  id_col = "county_fips",
  mean_col = "mean_concentration",
  sd_col = "sd_concentration",
  input_type = "summary",
  output_file = "conc_lognormal.csv"
)
```

For raw input, measured zeros (e.g., non-detects) count toward each unit's mean, missing concentrations are dropped, and negative values are dropped with a warning. With `population_col`, a measurement with a missing or negative population is left out of the weighted mean, with a warning, and a unit with no usable population is averaged without weights. Each unit's mean is floored at `min_concentration` (0.1 by default) before conversion, so a unit measured only as 0 is still converted.

Some further details:
- The populations are used as numbers of people (frequency weights), so give them in persons, not thousands or shares.
- A unit without a usable standard deviation (a single measurement, identical measurements, or a summary row without one) gets one of half its floored mean.
- A unit without a usable measurement keeps its row, with `NA` for `conc_meanlog` and `conc_sdlog`, so it uses the modeled probabilities alone: for summary input, a unit with a missing mean; for raw input, a unit whose concentrations are all missing or negative (with `n_systems` 0). The output therefore covers the same units as the input, as `conc_data_csv` must cover the same units as `model_prob_csv`.
- For raw input, each unit takes its first non-missing `private_well_pct_col` value, with a warning if a unit's values differ.
- `population_col` and `private_well_pct_col` must name existing columns, and the concentration, population, mean, SD, and private-well columns must be numeric: text such as `"<1"` is an error that shows the values.

See `run_geoExposeR_data_pipeline.R` in the `examples/` folder for a complete working example.

#### 2.3 Automatic Lognormal Conversion

Alternatively, you can skip manual preprocessing entirely. If your measured concentration data contains raw values, geoExposeR can automatically convert them to lognormal parameters at analysis time:

```r
# Specify the concentration column - no preprocessing needed
results <- perform_sensitivity_analysis(
  # ... other parameters ...
  conc_data_csv = "conc_raw_data.csv",  # Original file with concentrations
  conc_raw_col = "arsenic_ppb",        # Column with raw concentration values
  default_sdlog = 1.0                  # Default sdlog (optional, defaults to 1.0)
)
```

The package automatically calculates:
- `meanlog = log(max(concentration + 0.1, min_concentration))` for concentrations of 0 or more, so with the default `min_concentration = 0.1` a measured 0 gives `log(0.1)` (and a larger `min_concentration` floors lower medians); missing or negative concentrations are set to `NA` (negative values with a warning), and those units use the modeled probabilities alone
- `sdlog` = `default_sdlog` (or from `conc_sd_col` if that column exists)

`conc_raw_col` is used only when the file has no `conc_mean_col` column; if it has one, that column is used, with a message (a warning if the column is empty). The column must be numeric, so replace non-detect codes such as `"<1"` or `"ND"` with numbers first.

**This is not the conversion that `prepare_conc_data()` uses, so the two routes give different results for the same value.** `conc_raw_col` treats the measured value (plus 0.1) as the median of a lognormal distribution with `sdlog = default_sdlog`, while `prepare_conc_data()` treats it as the arithmetic mean, with a standard deviation of half the mean when none is available (`sdlog` 0.47). For a unit measured at 3 µg/L and cutoffs of 5 and 10 µg/L, P(concentration ≥ 5) is 0.32 with `conc_raw_col` and `default_sdlog = 1`, and 0.09 with `prepare_conc_data()`. With `default_sdlog = 1`, the implied mean is 1.65 times the median (5.1 µg/L here), which matters when the measured value is itself a mean, such as a population-weighted average. Choose the route, and `default_sdlog`, to match what your measurements represent, and consider a sensitivity analysis over `default_sdlog`.

### Step 3: Preparing Health Outcome Data

Health outcome data should include individual or aggregated health records with geographic identifiers.

#### 3.1 Common Data Sources

| Source | Description | Geographic Level |
|--------|-------------|------------------|
| CDC WONDER | Mortality and natality data | County |
| State Vital Records | Birth and death certificates | County/Tract |
| BRFSS | Behavioral risk factors | State/County |
| NHANES | National health survey | National (linkable) |
| Research Cohorts | Study-specific health data | Various |

#### 3.2 Format Requirements

```r
# Health data should have:
# 1. Geographic or participant identifier (must match exposure data)
# 2. Health outcome variable(s)
# 3. Relevant covariates

# Example with county FIPS codes:
health_data <- data.frame(
  FIPS = c("06001", "06003", ...),        # 5-digit county FIPS
  BWT = c(3200, 3150, ...),               # Birth weight (grams)
  OEGEST = c(39.2, 38.8, ...),            # Gestational age (weeks)
  MAGE = c(28, 32, ...),                  # Maternal age
  rural = c(0, 1, ...),                   # Urban/rural indicator
  # Additional covariates as needed
  smoking = c(0, 0, ...),
  education = c(3, 4, ...)
)

# Example with participant IDs (individual-level analysis):
individual_data <- data.frame(
  participant_id = c("P001", "P002", ...),  # Custom participant IDs
  county = c("06001", "06001", ...),        # A unit with several participants,
                                            # e.g. for (1 | county)
  BWT = c(3200, 3150, ...),
  age = c(28, 32, ...)
)
# Each participant's exposure is not read from the health file: put the
# modeled probabilities in model_prob_csv and the measured concentrations in
# conc_data_csv, both keyed by participant_id (id_col = "participant_id").

# Numeric FIPS codes need no padding here: with format_ids = TRUE (the
# default), the package zero-pads them when the file is read (6001 -> "06001")
write.table(health_data, "health_outcomes.txt", sep = "\t", row.names = FALSE)
```

### Step 4: Obtaining Population and Water Source Data

Private well usage percentages are critical for weighting probability vs. concentration data.

**Data Citation:**
> Johnson, T.D., and Belitz, K., 2019, Domestic well locations and populations served in the contiguous U.S.: datasets for decadal years 2000 and 2010: U.S. Geological Survey data release, https://doi.org/10.5066/P9FSLU3B.

#### 4.1 Census Data Sources

```r
library(tidycensus)

# Get American Community Survey data on water source
# Table B25040: House Heating Fuel (proxy) or custom tabulations
acs_data <- get_acs(
  geography = "county",
  variables = c(
    total_housing = "B25001_001"
    # Note: Direct well water data may require special tabulations
  ),
  year = 2020
)

# Alternative: Use estimates of private well usage
# Available from EPA, USGS, or state environmental agencies
```

#### 4.2 Integrating Population Weights

```r
# Combine population data with probability and concentration datasets
final_prob <- prob_data %>%
  left_join(population_data, by = "GEOID10") %>%
  mutate(Wells_2010 = total_pop * private_well_pct)

final_conc <- conc_data %>%
  left_join(population_data, by = "county_fips") %>%
  mutate(PWELL_private_pct = private_well_pct * 100)
```

`PWELL_private_pct` is the weight that matters for every unit: it must be a percentage (0-100), here computed from a 0-1 fraction. `Wells_2010` (`pop_well_col`) is required but only weights the rows of a unit that has several rows, so with one row per county it has no effect. `add_well_percentages()` performs the percentage merge, matching identifiers whatever their type (see [Data Ingestion Functions](#data-ingestion-functions)).

### Step 5: Quality Control Checklist

Before running geoExposeR, verify your prepared data:

- [ ] **Probability Data** (`model_prob_csv`):
  - [ ] Probability columns sum to approximately 1.0 for each row
  - [ ] Probabilities are between 0 and 1 (fractions, not percentages)
  - [ ] Geographic IDs match between all datasets
  - [ ] Population weights are non-negative

- [ ] **Concentration Data** (`conc_data_csv`):
  - [ ] Same units as the probability data, with each unit's row repeated once per probability row
  - [ ] `meanlog` values are reasonable (typically -2 to 4 for µg/L)
  - [ ] `sdlog` values are positive (typically 0.5 to 2.0)
  - [ ] Private well percentages are between 0 and 100
  - [ ] Numeric columns hold numbers only (no codes such as `"<1"` or `"ND"`)

- [ ] **Health Data**:
  - [ ] FIPS codes are properly formatted (5 digits)
  - [ ] Outcome variables have appropriate ranges
  - [ ] Missing values are coded consistently (NA or an empty field)
  - [ ] No column named `ExposureLevel` (or your `exposure_level_col`) or `.id`

### Example: Complete State-Level Workflow

Here's a complete example for preparing data for a single state:

```r
# === Complete workflow for California ===
library(terra)
library(sf)
library(dplyr)
library(tigris)          # counties()
library(exactextractr)   # exact_extract()

# 1. Load probability rasters
prob_rasters <- c(
  rast("as_prob_gt1.tif"),
  rast("as_prob_gt5.tif"),
  rast("as_prob_gt10.tif")
)

# 2. Get California county boundaries
ca_counties <- counties(state = "CA", cb = TRUE, year = 2020)

# 3. Extract probabilities and format for geoExposeR
prob_ca <- ca_counties %>%
  mutate(
    p_gt1 = exact_extract(prob_rasters[[1]], ., "mean"),
    p_gt5 = exact_extract(prob_rasters[[2]], ., "mean"),
    p_gt10 = exact_extract(prob_rasters[[3]], ., "mean"),
    prob_C1 = 1 - p_gt5,
    prob_C2 = p_gt5 - p_gt10,
    prob_C3 = p_gt10
  ) %>%
  st_drop_geometry() %>%
  select(GEOID10 = GEOID, prob_C1, prob_C2, prob_C3)

# 4. Add well population (example - replace with actual data). Required, but
#    with one row per county these weights have no effect
prob_ca$Wells_2010 <- runif(nrow(prob_ca), 1000, 50000)

# 5. Prepare concentration data (example structure)
conc_ca <- data.frame(
  GEOID10 = prob_ca$GEOID10,
  conc_meanlog = rnorm(nrow(prob_ca), 1, 0.5),
  conc_sdlog = rep(1.0, nrow(prob_ca)),
  PWELL_private_pct = runif(nrow(prob_ca), 5, 30)
)

# 6. Save prepared data
write.csv(prob_ca, "california_prob_data.csv", row.names = FALSE)
write.csv(conc_ca, "california_conc_data.csv", row.names = FALSE)

# 7. Run geoExposeR
library(geoExposeR)
results <- perform_sensitivity_analysis(
  ndraws = 10,
  model_prob_csv = "california_prob_data.csv",
  conc_data_csv = "california_conc_data.csv",
  birth_data_txt = "california_health_outcomes.txt",
  regression_formula = "~ as.factor(ExposureLevel) + covariates + (1|FIPS)",
  output_dir = "results/",
  targets = c("health_outcome")
)
```

### Additional Resources

- **USGS Water Resources**: https://www.usgs.gov/mission-areas/water-resources
- **EPA Drinking Water Data**: https://www.epa.gov/ground-water-and-drinking-water
- **Census Data API**: https://www.census.gov/data/developers.html
- **tidycensus R Package**: https://walker-data.com/tidycensus/
- **terra R Package**: https://rspatial.github.io/terra/
- **exactextractr R Package**: https://isciences.gitlab.io/exactextractr/

## Statistical Validation

Three kinds of evidence support the statistical results of geoExposeR:

1. **An independent re-implementation.** `tests/testthat/test-workflow.R` re-implements each step from the formulas in the documentation for a fixed-effects linear model (lognormal category probabilities, population weighting, seeded draws, one model per imputed dataset, and Rubin's rules checked with `mice::pool.scalar()`) and requires the package's pooled results to agree to within 1e-10. It also checks that the drawn categories follow their probabilities, and that known exposures (probabilities of 0 and 1) reproduce the complete-data fit with no between-imputation variance.
2. **A simulation study.** `scripts/simulation/` estimates bias, empirical and model-based standard errors, coverage, type I error and power, with Monte Carlo standard errors, for geoExposeR, an analysis that knows the true exposure, and a naive analysis of each unit's most probable category. It finds that the analysis of the true exposure is nearly valid (slightly liberal with 50 units), and that the estimates of geoExposeR converge to an attenuated limit, with conservative tests (type I error below 2%) of low power. The naive analysis is less attenuated and more powerful where it can be estimated, but often cannot estimate the effect of a category that is rarely the most probable one; geoExposeR had no power there either. The design follows the ADEMP structure of Morris and others (2019); the design and all results are in [scripts/simulation/README.md](scripts/simulation/README.md).
3. **The worked example.** `scripts/example_analyses/` repeats the example of the SoftwareX paper with 3 to 200 imputations and 50 seeds each, compares it with a naive analysis of each county's most probable category (which cannot estimate either effect there), and varies `default_sdlog`, `min_concentration` and the handling of measured zeros; see [scripts/example_analyses/README.md](scripts/example_analyses/README.md).

## Running Tests

The package includes comprehensive tests to ensure reliability and correctness. All tests use synthetic dummy data and run quickly for efficient development and CI/CD workflows.

**Run all tests:**
```bash
cd /path/to/geoExposeR
Rscript -e "devtools::test()"
```

**Run specific test file:**
```bash
Rscript -e "testthat::test_file('tests/testthat/test-geoExposeR.R')"
```

**Run tests during development (faster - no package rebuild):**
```bash
Rscript -e "devtools::load_all(); devtools::test()"
```

**Run tests with clean output (suppress MICE warnings):**
```bash
Rscript -e "suppressWarnings(devtools::test())"
```

**Check package integrity:**
```bash
Rscript -e "devtools::check()"
```

**Interactive testing in R/RStudio:**
```r
# Install coverage dependencies if needed
if (!require("DT")) install.packages("DT")
if (!require("htmltools")) install.packages("htmltools")

# Load package for development
devtools::load_all()

# Run all tests
devtools::test()

# Run specific test with detailed output
testthat::test_file("tests/testthat/test-geoExposeR.R", reporter = "progress")

# Check test coverage (requires covr, DT and htmltools)
covr::report(covr::package_coverage())
```

### Testing Configuration

Tests are configured for speed and reliability:
- **Fast execution**: Uses `ndraws = 2` for quick multiple imputation
- **Synthetic data**: All tests use generated dummy data, no external dependencies
- **Comprehensive coverage**: Tests data loading, imputation, regression, and output generation
- **Warning suppression**: Expected MICE convergence warnings are suppressed for clean output
- **Temporary files**: Most tests write to temporary directories that they remove afterwards; the main suite also leaves `tests/testthat/test_output/` and `tests/testthat/sensitivity_results/`, which are git-ignored

### Expected Test Output

A successful test run (`devtools::test()`) will show one line per test file, with the pooled results that one test prints:
```
✔ | F W  S  OK | Context
✔ |        183 | data-ingestion [1.1s]
✔ |         94 | data-loading
⠹ |          3 | Test perform_sensitivity_analysis with comprehensive coverage
--- Pooled Analysis Results ---
$BWT
  term      q.mi    se.mi statistic  conf.low conf.high   p.value       df m
1 5-10 14.226911 39.89432  0.356615 -73.70551  102.1593 0.7282042 10.87267 5
2  10+  7.044115 44.65395  0.157749 -89.66210  103.7503 0.8771363 12.69363 5
      ubar        b      riv       fmi
1 626.2086 804.4566 1.541576 0.6632673
2 874.6484 932.7723 1.279745 0.6172555

$OEGEST
  term        q.mi     se.mi  statistic   conf.low conf.high   p.value       df
1 5-10 -0.02734706 0.1429485 -0.1913071 -0.3221758 0.2674817 0.8498735 24.31543
2  10+ -0.02401736 0.1667565 -0.1440265 -0.3665847 0.3185500 0.8865765 26.32453
  m       ubar           b       riv       fmi
1 5 0.01214630 0.006906640 0.6823451 0.4491134
2 5 0.01696808 0.009033042 0.6388259 0.4314236

-----------------------------
[1] "Checking results for target: BWT"
[1] "Checking results for target: OEGEST"
✔ |        663 | Test perform_sensitivity_analysis with comprehensive coverage [6.6s]
✔ |        136 | imputation
✔ |         82 | regression [9.0s]
✔ |        129 | validation
✔ |         45 | workflow [1.1s]

══ Results ═════════════════════════════════════════════════════════════════════
Duration: 19.5 s

[ FAIL 0 | WARN 0 | SKIP 0 | PASS 1332 ]
```

### Continuous Integration

The package includes automated testing via GitLab CI/CD (`.gitlab-ci.yml`):
- **Unit tests**: `devtools::test()` in a Linux container (`rocker/geospatial:latest`, current R release)
- **Coverage**: `covr::package_coverage()` on `main`, with a coverage report artifact
- **Documentation**: `devtools::document()` to regenerate roxygen2 documentation
- **Website**: pkgdown site build and GitLab Pages deployment on `main`

[![Pipeline Status](https://code.usgs.gov/envirohealth/geoExposeR/badges/main/pipeline.svg)](https://code.usgs.gov/envirohealth/geoExposeR/-/pipelines)

### Code Coverage

The package maintains 100% line coverage across all source files:

| File | Coverage |
|------|----------|
| R/data-ingestion.R | 100.00% |
| R/data-loading.R | 100.00% |
| R/geoExposeR.R | 100.00% |
| R/imputation.R | 100.00% |
| R/regression.R | 100.00% |
| R/utils.R | 100.00% |
| **Overall** | **100.00%** |

**Generate coverage report locally:**
```r
# Install coverage dependencies if needed
if (!require("covr")) install.packages("covr")
if (!require("DT")) install.packages("DT")
if (!require("htmltools")) install.packages("htmltools")

# Generate coverage report
library(covr)
cov <- package_coverage()
print(cov)

# Generate HTML report
report(cov, file = "coverage_report.html")
```

### Troubleshooting Tests

**If tests fail with data.table errors:**
```bash
# Ensure data.table is properly loaded
Rscript -e "library(data.table); devtools::test()"
```

**If MICE warnings are excessive:**
```bash
# Run with warning suppression
Rscript -e "suppressWarnings(devtools::test())"
```

**If tests timeout:**
```bash
# Check system resources and reduce ndraws in test files if needed
# Default test configuration uses ndraws = 2 for speed

# For very slow systems, you can temporarily modify test parameters:
# Edit tests/testthat/test-geoExposeR.R and change ndraws = 2 to ndraws = 1

# Or run tests with extended timeout
Rscript -e "options(testthat.default_timeout = 600); devtools::test()"

# Run a single test file, e.g. tests/testthat/test-regression.R
Rscript -e "devtools::test(filter = 'regression')"
```

**Memory issues:**
```bash
# Clear R environment and restart
Rscript -e "rm(list=ls()); gc(); devtools::test()"

# Run tests with reduced memory usage
Rscript -e "options(testthat.progress.max_fails = 10); devtools::test()"
```

### Testing Best Practices

When developing or modifying the package:

1. **Run tests frequently** during development
2. **Add new tests** for new functionality
3. **Use small datasets** in tests for speed (ndraws = 2)
4. **Test edge cases** such as missing data or unusual parameter values
5. **Validate statistical correctness** of pooled results

## Contributing

We welcome contributions! Please see our [contribution guidelines](CONTRIBUTING.md) for details.

**Ways to contribute:**
- 🐛 Report bugs via [GitLab issues](https://code.usgs.gov/envirohealth/geoExposeR/-/issues)
- 💡 Suggest features or improvements
- 📖 Improve documentation
- 🧪 Add tests or examples
- 🔧 Submit merge requests

**Development setup:**
```bash
git clone https://code.usgs.gov/envirohealth/geoExposeR.git
cd geoExposeR
Rscript -e "devtools::load_all(); devtools::test()"
```

## Troubleshooting

### RStudio Installation Issues

Some users may encounter missing dependency errors when installing or using geoExposeR in RStudio, even after successful installation. This typically manifests as errors like:

```
Error in loadNamespace(i, c(lib.loc, .libPaths()), versionCheck = vI[[i]]) :
  there is no package called 'R6'
```

**Common missing packages:**
- R6
- digest  
- purrr
- vctrs
- glue

**Solution:**
Install these core dependencies manually before installing geoExposeR:

```r
# Install missing dependencies
install.packages(c("R6", "digest", "purrr", "vctrs", "glue"))

# Then install geoExposeR from USGS GitLab
pak::pak("git::https://code.usgs.gov/envirohealth/geoExposeR.git@1.2.0")
```

**Why this happens:**
This issue typically occurs when:
- RStudio's package installation doesn't properly resolve all transitive dependencies
- System-level R and RStudio R installations differ
- Package library paths are misconfigured
- Previous incomplete installations left corrupted package states

**Alternative solutions:**

1. **Restart R session and try again:**
   ```r
   # In RStudio: Session -> Restart R
   .rs.restartR()
   ```

2. **Update all packages first:**
   ```r
   update.packages(ask = FALSE)
   ```

3. **Install from a clean state:**
   ```r
   # Remove any partial installations
   remove.packages("geoExposeR")
   
   # Clear package cache
   .libPaths()  # Check library paths
   
   # Reinstall dependencies and package
   install.packages(c("pak", "R6", "digest", "purrr", "vctrs", "glue"))
   pak::pak("git::https://code.usgs.gov/envirohealth/geoExposeR.git@1.2.0")
   ```

4. **Check R version compatibility:**
   ```r
   # Ensure you're running R >= 4.4.0
   R.version.string
   ```

If issues persist, please [report them](https://code.usgs.gov/envirohealth/geoExposeR/-/issues) with your R version and sessionInfo().

## Acknowledgments

This work was supported by the National Heart, Lung, and Blood Institute (R21HL159574) and funding from the United States Geological Survey’s John Wesley Powell Center for Analysis and Synthesis.

## License

This project is in the public domain under the CC0 1.0 Universal license - see the [LICENSE.md](https://code.usgs.gov/envirohealth/geoExposeR/-/blob/main/LICENSE.md) file for details.

**Version:** 1.2.0 | **Status:** Under active development

## References

### Foundational Studies

Bulka, C.M., Bryan, M.S., Lombard, M.A., Bartell, S.M., Jones, D.K., Bradley, P.M., Vieira, V.M., Silverman, D.T., Focazio, M., Toccalino, P.L., Daniel, J., Backer, L.C., Ayotte, J.D., Gribble, M.O., and Argos, M., 2022, Arsenic in private well water and birth outcomes in the United States: Environment International, v. 163, article 107176, https://doi.org/10.1016/j.envint.2022.107176.

Lombard, M.A., Bryan, M.S., Jones, D.K., Bulka, C., Bradley, P.M., Backer, L.C., Focazio, M.J., Silverman, D.T., Toccalino, P., Argos, M., Gribble, M.O., and Ayotte, J.D., 2021, Machine learning models of arsenic in private wells throughout the conterminous United States as a tool for exposure assessment in human health studies: Environmental Science & Technology, v. 55, no. 8, p. 5012–5023, https://doi.org/10.1021/acs.est.0c05239.

Nigra, A. E., Bloomquist, T. R., Rajeev, T., Burjak, M., Casey, J. A., Goin, D. E., Herbstman, J. B., Ornelas Van Horne, Y., Wylie, B. J., Cerna-Turoff, I., Braun, J. M., McArthur, K. L., Karagas, M. R., Ames, J. L., Sherris, A. R., Bulka, C. M., Padula, A. M., Howe, C. G., Fry, R. C., … Consortium, E. C., 2025, Public Water Arsenic and Birth Outcomes in the Environmental Influences on Child Health Outcomes Cohort, JAMA Network Open, v. 8, no. 6, p. e2514084–e2514084. https://doi.org/10.1001/jamanetworkopen.2025.14084

Angley, M., Zhang, Y., Nigra, A. E., Lombard, M. A., Gribble, M. O., Lu, L., Unverzagt, F. W., McClure, L. A., Judd, S. E., Cushman, M., Brockman, J., and Kahe, K., 2026, Drinking water arsenic, urinary arsenic biomarkers, and cognitive impairment in the REGARDS Study, Environmental Research, 123768, https://doi.org/10.1016/j.envres.2026.123768.

### Statistical Methods

Rubin, D.B., 1987, Multiple imputation for nonresponse in surveys: New York, John Wiley & Sons, https://doi.org/10.1002/9780470316696.

Cole, S.R., Chu, H., and Greenland, S., 2006, Multiple-imputation for measurement-error correction: International Journal of Epidemiology, v. 35, no. 4, p. 1074–1081, https://doi.org/10.1093/ije/dyl097.

Meng, X.-L., 1994, Multiple-imputation inferences with uncongenial sources of input: Statistical Science, v. 9, no. 4, p. 538–558, https://doi.org/10.1214/ss/1177010269.

Moons, K.G.M., Donders, R.A.R.T., Stijnen, T., and Harrell, F.E., Jr., 2006, Using the outcome for imputation of missing predictor values was preferred: Journal of Clinical Epidemiology, v. 59, no. 10, p. 1092–1101, https://doi.org/10.1016/j.jclinepi.2006.01.009.

Morris, T.P., White, I.R., and Crowther, M.J., 2019, Using simulation studies to evaluate statistical methods: Statistics in Medicine, v. 38, no. 11, p. 2074–2102, https://doi.org/10.1002/sim.8086.

von Hippel, P.T., 2020, How many imputations do you need? A two-stage calculation using a quadratic rule: Sociological Methods & Research, v. 49, no. 3, p. 699–718, https://doi.org/10.1177/0049124117747303.

White, I.R., Royston, P., and Wood, A.M., 2011, Multiple imputation using chained equations—Issues and guidance for practice: Statistics in Medicine, v. 30, no. 4, p. 377–399, https://doi.org/10.1002/sim.4067.

van Buuren, S., and Groothuis-Oudshoorn, K., 2011, mice—Multivariate imputation by chained equations in R: Journal of Statistical Software, v. 45, no. 3, p. 1–67, https://doi.org/10.18637/jss.v045.i03.

Bates, D., Mächler, M., Bolker, B., and Walker, S., 2015, Fitting linear mixed-effects models using lme4: Journal of Statistical Software, v. 67, no. 1, p. 1–48, https://doi.org/10.18637/jss.v067.i01.

Venables, W.N., and Ripley, B.D., 2002, Modern applied statistics with S (4th ed.): New York, Springer, https://doi.org/10.1007/978-0-387-21706-2. [multinomial logistic regression via the `nnet` package]

Elff, M., 2025, mclogit—Multinomial logit models, with or without random effects or overdispersion: R package version 0.9.15, https://doi.org/10.32614/CRAN.package.mclogit.

### Data Sources

Lombard, M.A., 2021, Data used to model and map arsenic concentration exceedances in private wells throughout the conterminous United States for human health studies: U.S. Geological Survey data release, https://doi.org/10.5066/P90RBJXS.

Johnson, T.D., and Belitz, K., 2019, Domestic well locations and populations served in the contiguous U.S.—Datasets for decadal years 2000 and 2010: U.S. Geological Survey data release, https://doi.org/10.5066/P9FSLU3B.

DeSimone, L.A., McMahon, P.B., and Rosen, M.R., 2015, The quality of our Nation's waters—Water quality in principal aquifers of the United States, 1991–2010: U.S. Geological Survey Circular 1360, 151 p., https://pubs.usgs.gov/circ/1360/.

Ravalli, F., Yu, Y., Bostick, B. C., Chillrud, S. N., Schilling, K., Basu, A., Navas-Acien, A., and Nigra, A. E., 2022, Sociodemographic inequalities in uranium and other metals in community water systems across the USA, 2006-11: a cross-sectional study. The Lancet Planetary Health, 6(4), e320–e330, https://doi.org/10.1016/S2542-5196(22)00043-2

### R Packages and Resources

R Core Team, 2024, R: A language and environment for statistical computing: Vienna, Austria, R Foundation for Statistical Computing, https://www.R-project.org/.

Wickham, H., and Bryan, J., 2023, R packages (2nd ed.): Sebastopol, California, O'Reilly Media, https://r-pkgs.org/.

Barrett, T., Dowle, M., Srinivasan, A., Gorecki, J., Chirico, M., Hocking, T., Schwendinger, B., and Krylov, I., 2026, data.table—Extension of data.frame: R package version 1.18.4, https://doi.org/10.32614/CRAN.package.data.table.

Hijmans, R.J., 2026, terra—Spatial data analysis: R package version 1.8-93, https://doi.org/10.32614/CRAN.package.terra.

Pebesma, E., and Bivand, R., 2026, sf—Simple features for R: R package version 1.0-24, https://doi.org/10.32614/CRAN.package.sf.

Baston, D., 2025, exactextractr—Fast extraction from raster datasets using polygons: R package version 0.10.1, https://doi.org/10.32614/CRAN.package.exactextractr.