# geoExposeR 1.2.0

This release fixes problems found in a full review of the package and adds simulated cohort examples for four pollutants. Most fixes replace silent wrong results or late internal errors with correct handling or early checks that name the argument or column. It also analyzes the imputed datasets one at a time, so memory use grows much less with `ndraws`; propagates the uncertainty of covariate imputation; reports the variance components of the pooled estimates and suggests how many imputations an analysis needs; and adds an end-to-end validation of the workflow, a simulation study of its statistical properties, and the example data to the installed package. The inputs whose results change are listed under "Which Results Change" below.

## Imputation, Pooling and Memory

* **The imputed datasets are analyzed one at a time.** `perform_sensitivity_analysis()` built all `ndraws` imputed datasets, stacked them, and then fitted the models, so memory use grew with `ndraws` times the number of health records. It now draws every unit's exposure categories first, then builds one imputed dataset at a time, imputes its covariates, fits every target's model, and keeps only the exposure coefficients before it builds the next. Only the drawn categories (one integer per exposure unit and draw) and those coefficients accumulate, so memory use grows much less with `ndraws`: for 200,000 records in 2,000 units, the peak memory of a fixed-effects analysis rose from 1.2 GB with 10 imputed datasets to 3.3 GB with 50 in 1.1.0, and from 0.9 GB to 1.2 GB in 1.2.0 (`scripts/benchmark/`, not part of the package build). The pooled results are identical to those of the stacked analysis (a test checks this).
* **Covariate imputation now propagates its uncertainty.** mice was reseeded with `seed` in every exposure draw, so unless the exposure was among `mice_covs`, every draw got the same covariate values, and the covariates were effectively imputed once. The mice call of draw `j` is now seeded with `seed + j - 1`: draw 1 keeps the seed of 1.1.0 (and so its imputations, when the predictors and methods are the same), and each later draw gets its own, so Rubin's rules include the uncertainty of the covariate imputation.
* **`mice_covs` now defaults to the variables of the analysis model.** The default, `"pm"`, named a column that most health files lack, so the variables in `impute_vars` were not imputed (with a "No MICE covariates available" warning) unless `mice_covs` was given. With `mice_covs = NULL`, the new default, the predictors are the targets, the imputed exposure and the other variables of the fixed-effects part of `regression_formula`, without `record_id_col`, as standard practice recommends: an imputation model without the outcome biases the covariate's coefficient toward zero. A message lists them. An `impute_vars` name that is not a column of the health data still stops the analysis.
* **Imputed datasets without the reference category are now skipped.** A dataset in which no record the model uses has the reference category (`drop_cat_label_ref`) was pooled with a warning, although its exposure coefficients are contrasts with a different category. Such datasets are now skipped, with a warning that gives their number, like datasets with a single category; the analysis stops, with a message that gives both counts, only if no dataset can be fitted.
* **The pooled results report their variance components.** The returned tables and `<target>_pooled_results.csv` gain the columns `df` (degrees of freedom of the t reference distribution), `m` (number of imputed datasets pooled for the term), `ubar` and `b` (within- and between-imputation variances), `riv` (relative increase in variance due to the imputation) and `fmi` (fraction of missing information, by the formula of `mice::pool()` with the degrees of freedom in `df`). The shortfall warning for terms estimable in only some datasets now points to `m`, and it adds that a term estimable in only one dataset has no between-imputation variance, so its standard error and p-value treat the imputed exposure as known.
* **A message suggests the number of imputations.** Because every record's exposure is imputed, `fmi` is often large, and with few imputations the standard errors and p-values change with the seed: in the bundled example, the standard errors vary by about 40% between seeds with 3 imputations. When `fmi` calls for more, a message suggests an `ndraws` from von Hippel's (2020) two-stage quadratic rule, so that the standard errors vary by about 5% between seeds. The rule calls for `1 + (1/2)(F/0.05)^2` pooled datasets, where `F` is the upper 95% confidence limit of a term's `fmi`, computed from the number of datasets `m` pooled for that term; a term pooled over `m` of the `ndraws` datasets needs `ndraws / m` times as many imputed datasets, and the suggestion is the largest over the targets and terms. The message names the term that sets it.
* **Fixed-effects models warn when units have several records.** The records of an exposure unit share its imputed exposure, and a `model_type = "fixed"` model treats them as independent, which can understate the standard errors. A warning now gives the number of units with several records and suggests a random intercept for the units with `model_type = "mixed"`. The documentation of `model_type` explains when to use each model type.


## Measured Zero Concentrations

When lognormal parameters are calculated from raw concentrations (`conc_raw_col`), the meanlog is `log(concentration + 0.1)`, and the 0.1 offset keeps a measured 0 finite. Despite the offset, only positive concentrations were converted. A measured 0 was set to `NA`, like a missing value, so its unit silently received the modeled probabilities alone instead of a public-supply distribution concentrated in the lowest category.

### Bug Fixes
* **A measured concentration of 0 is now converted**, to `meanlog = log(0.1)`. With the default cutoffs (5, 10) and `default_sdlog = 1`, more than 99.99% of that unit's public-supply probability falls below the first cutoff. The unit's probabilities then combine the modeled and measured sources, weighted by `pwell_col`, like those of any other unit.
* **Negative concentrations now raise a warning** that gives their number. They are still treated as missing, so their units still use the modeled probabilities alone, and the warning now says so (1.1.0 gave at most R's generic "NaNs produced"): negative values usually mark missing-value codes or data errors.
* **New argument `min_concentration` floors the median of raw concentrations.** With `conc_raw_col`, the meanlog is now `log(max(concentration + 0.1, min_concentration))`. The default, 0.1, changes no value and gives a measured 0 a median of 0.1; a smaller floor changes nothing either. Set it, for example, to half the detection or reporting limit to give non-detects recorded as 0 that median, together with any value whose median (concentration + 0.1) is below the floor; a message gives the number of values raised. It must be a single positive number. `prepare_conc_data()` already had an argument of this name, which floors unit means.
* **`default_sdlog` is documented as an assumption.** Its default of 1 is a geometric standard deviation of e (about 2.7), so that a unit's middle 95% of concentrations spans about a 50-fold range around its measured value. The documentation now recommends supplying `conc_sd_col` when the variability is known and repeating the analysis with other values; `scripts/example_analyses/` does this for the bundled example.
* **`prepare_conc_data()` now keeps measured zeros.** For raw input it used only positive measurements, so a measured 0 was left out of its unit's mean and standard deviation, and a unit measured only as 0 was missing from the output. Merged onto the probability file, such a unit then received the modeled probabilities alone, as in the `conc_raw_col` case. Zeros now count toward each unit's mean. A unit whose mean is 0 gets the `min_concentration` floor (0.1 by default) and, if it has no usable standard deviation (always the case for a unit measured only as 0), a standard deviation of half that, so its lognormal parameters are finite and pass input validation. Negative values are still dropped, now with a warning.


## Imputed Datasets Without an Exposure Contrast

If every record a model uses falls in one exposure category in an imputed dataset, no exposure coefficient can be estimated there, and `regression_analysis()` stopped the whole analysis with "contrasts can be applied only to factors with 2 or more levels". It now skips such datasets, including one in which the model uses no record, with a warning that gives their number, and pools the exposure terms over the rest, as it already did for a category drawn for no record; it stops only if every dataset is affected. The case is rare with many units but likely when most units are almost certainly in one category. With the measured-zero fix, the bundled example (50 counties, 25 of them measured at 0) would otherwise stop for about one seed in six at 20 imputations (8 of 50 seeds). Datasets in which no record the model uses has the reference category are now skipped as well (see Imputation, Pooling and Memory); a dataset whose reference records all lack the outcome counts as one of them.

## Input Validation

* **Identifiers are formatted one value at a time (`format_ids = TRUE`).** A missing identifier now stays `NA`. It was written as "000NA", so health records with a missing `record_id_col` silently took the exposure of exposure rows with a missing `id_col`, instead of being reported as unmatched. One code outside 1-99999, such as 0 for an unknown county, no longer turns off the zero-padding of every other identifier in its file; that left the records of states 01-09 unmatched. Whole numbers above 99999 are no longer written in scientific notation ("1e+05").
* **`regression_formula` is checked before any data are loaded.** It is now required; the default `NULL` used to fail after the imputation. A string must be one-sided; `"BWT ~ ..."` used to fail after the imputation. The formula must keep the intercept: with `- 1` or `+ 0`, the pooled "exposure effects" were category means reported as contrasts, without a warning. The exposure must be written `as.factor(<exposure_level_col>)`, in strings and formula objects alike; `factor(ExposureLevel)`, a bare `ExposureLevel`, or a formula object without the exposure used to pass validation and return `NULL` results. Spaces inside the call, as in `as.factor( ExposureLevel )`, are now accepted.
* **`drop_cat_label_ref` must be a single label, and `cat_label` must have one label per column of `prob_cols`.** Either mistake used to pass validation and stop the analysis after the imputation with an R error ("'ref' must be of length one" or "incorrect number of probabilities"). The second case includes four probability columns used with the default three labels and automatic cutoffs.
* **The numeric columns of the exposure files are validated.** Text in `prob_cols`, `pop_well_col`, `pwell_col`, `conc_mean_col` or `conc_raw_col`, such as the non-detect codes "<1" or "ND", now stops the analysis with a message that names the column and shows the values. It used to crash with "non-numeric argument to binary operator". The `conc_sd_col` message now names its column and shows its values too. Probabilities outside 0-1, private-well percentages outside 0-100 (a 0-1 fraction must be multiplied by 100) and negative populations are rejected; they used to silently distort the combined probabilities. Missing values are allowed as before.
* **A health file with a column named `exposure_level_col` or `.id` is rejected** before any data are loaded. The analysis adds both columns. An existing one was duplicated, and the run failed after the imputation with "'relevel' only for (unordered) factors" or a duplicated-column error. Only the columns that will be loaded (`columns_to_select`, plus `record_id_col` and `rucc_col`) are checked, so `columns_to_select` can leave such a column out.
* **Required arguments cannot be `NULL`, and malformed values get messages that name the argument.** `NULL` for `ndraws`, `regression_formula`, `output_dir`, `targets`, `cat_label`, `drop_cat_label_ref`, `id_col`, `prob_cols`, `pop_well_col`, `record_id_col`, `exposure_level_col`, `conc_mean_col`, `conc_sd_col`, `pwell_col`, `seed`, `mice_m` or `mice_maxit` used to fail later with internal R messages; `targets = NULL` returned an empty list, and `seed = NULL` made every MICE call fail. Also rejected now: `NA` and infinite values of `ndraws`, `mice_m`, `mice_maxit`, `seed` and `default_sdlog`; a `seed` outside the integer range; and `NA` or non-logical values of `apply_imputation_fallback` and of `format_ids`, which was not validated before.
* **A comma-separated `.txt` health file passes validation.** Validation read `.txt` headers as tab-delimited while the loader detects the separator, so such a file was rejected with a misleading "columns are missing" message.
* **Each `conc_sd_col` warning is raised once.** The sdlog values were checked twice during validation, so every warning appeared twice.
* **The `perform_sensitivity_analysis()` documentation states what validation enforces.** That is a one-sided formula with `as.factor(<exposure_level_col>)` and an intercept, one label per probability column, a single reference label, and the value ranges. It also says that `rucc_col` adds `rural = RUCC > 3`, that `pop_well_col` only weights rows sharing an identifier, which fixed arsenic-scale schemes `conc_cutoffs = NULL` uses, which `mice_method` values are accepted, how `format_ids` formats identifiers, and that a target's result is `NULL` when no exposure term is estimated.
* **The `mice_m` and `seed` documentation describes the actual behavior.** Covariates are imputed once per exposure draw, from the first of the `mice_m` completed datasets, so values above 1 add run time but no imputations. The mice call of draw `j` is seeded with `seed + j - 1`, so each draw has its own covariate imputation (see Imputation, Pooling and Memory).

## Loading the Exposure and Health Files

* **A unit with missing modeled probabilities now uses its measured probabilities.** A probability row with any missing value is now treated as missing as a whole. A partly missing row used to stop the analysis with "NA in probability vector", and a wholly missing one discarded the unit's measured concentration, even for a unit served entirely by public supply. Such a unit now gets the measured probabilities alone, the mirror of the existing fallback for a missing measurement; a unit missing both is reported by the existing warning about units without a valid probability vector.
* **A missing private-well percentage now raises a warning.** A row with both modeled and measured probabilities but no `pwell_col` value still uses the modeled probabilities alone, as before; a warning now gives the number of such rows.
* **Reordered concentration rows are no longer lost to a column named `conc_ids` or `prob_ids`.** When the concentration file was in a different row order from the probability file, such a column replaced an internal variable in the reordering, every reordered row became `NA`, and every unit silently received the modeled probabilities alone.
* **Empty fields in the health file are now missing values.** A blank field in a text column was read as the empty string, so it was not treated as missing and became a category of its own in the regression (often its reference level, since it sorts first). Text columns written by `format_health_data()`, which writes `NA` as an empty field, were affected.
* **`columns_to_select` now always keeps `record_id_col` and `rucc_col`.** A selection without `record_id_col` stopped with "replacement has 0 rows", and one without `rucc_col` silently left out the `rural` column, so a formula using `rural` failed at model fitting.
* **Clearer errors when the two exposure files do not pair up.** When they have different numbers of rows, or repeat an identifier a different number of times, the error now names the identifiers whose row counts differ and says that a unit with several rows in the probability data (for example, grid cells) needs its concentration row repeated once per row, in the same order. Different repeat counts used to get the advice to sort both files, which cannot help. When an identifier has no row in one exposure file, the error says it is missing from that file and that a unit without a measurement needs a concentration row with empty measurement columns, so that it uses the modeled probabilities alone; the advice to repeat a concentration row once per grid cell is given only for identifiers present in both files with different row counts.
* **An unused `conc_raw_col` is now reported.** When the concentration file already has a `conc_mean_col` column, that column is used and `conc_raw_col` is ignored, as documented; a message now says so, and a warning does when the existing column is entirely empty, since then no unit has a measured concentration.
* **Automatic cutoffs stay distinct from 37 categories on.** With `conc_cutoffs = NULL`, the log-spaced cutoffs were rounded to one decimal place, which merged neighbours into zero-width categories from 37 categories on; extra decimal places are now used only where needed, so the cutoffs for up to 36 categories are unchanged.
* **The package no longer passes `nThread = parallel::detectCores()` to `fread()`.** Input validation and the exposure and health loaders stopped on platforms where the core count cannot be determined (`detectCores()` returns `NA`); they now use data.table's own thread setting.

## Exposure and Covariate Imputation

* **Text covariates are now imputed and used as MICE predictors.** `fread()` reads a text column such as smoking status ("Y"/"N") as character, and mice treats a character column as constant. Listed in `impute_vars`, it was left unimputed, without a warning, so the regression used complete cases; listed in `mice_covs`, it was dropped as a predictor. Text columns are now passed to mice as factors, imputed from observed values with the default `mice_method = "pmm"`, and written back as text.
* **Missing values that MICE leaves are now reported.** When mice drops the variable being imputed (for example, because all its observed values are the same) or the method cannot impute it (a numeric `mice_method` on a text variable), a warning now gives the number of values left missing, per variable and imputed dataset, with the reason mice logged. Before, they stayed missing without notice.
* **`mice_method` now applies only to the variable being imputed.** It was passed to mice for every incomplete column, so an incomplete predictor of another type could make mice fail (for example `"logreg"` for a binary variable whose predictor `BWT` has missing values), and the variable was then left unimputed with a "MICE failed" warning. Incomplete predictors are now imputed alongside it with mice's default method for their type.
* **Deterministic `mice_method` values now raise a warning.** With `"mean"` or `"norm.predict"`, every exposure draw gets the same covariate imputations unless its predictors differ, so the uncertainty of the covariate imputation is not propagated; a stochastic method such as `"pmm"`, the default, propagates it.
* **A NoData cell no longer changes its unit's probabilities.** In a unit with several probability rows (cells), a row without modeled probabilities made the unit's population-weighted probabilities missing. This held for measured units too, so their records received the fallback category or were dropped. For a unit with one cell modeled at 0.2/0.3/0.5 and one NoData cell of equal population, measured at 1 µg/L with 80% private wells, the 10+ probability is now 0.40. Such rows are now left out whatever their population, and the unit's probabilities come from its modeled rows. Only a unit without any modeled row uses the measured probabilities alone.
* **A probability row with some categories missing no longer stops the analysis.** It stopped `perform_sensitivity_analysis()` with "NA in probability vector" without naming the unit. A row is now used only when all its categories are finite and non-negative. A unit with no such row has no valid probability vector, and its records are reported with the other records that have no imputed exposure.
* **Negative population weights are rejected.** In a unit with several rows, a negative `pop_well_col` value (for example, a -9999 NoData code) silently turned the population-weighted mean into an unweighted one, shifted the weights, or stopped the run with "negative probability". Input validation now rejects negative `pop_well_col` values before any data are loaded (see Input Validation). As a safeguard, `impute_exposure()` also leaves rows with a missing, zero or negative weight out of the weighted mean, and a unit with no usable weight is still averaged without weights.
* **The warning about health records without an imputed exposure now names a few of them**: up to five `record_id_col` values absent from the exposure data, and up to five units without a valid probability vector.
* **The analysis now stops when no health record can receive an imputed exposure**, for example when tract identifiers are matched against county exposure units. The message gives the number of records for each cause and a few identifiers. Before, it warned that 100% of the records had none and continued: with `apply_imputation_fallback = TRUE` every record got the first label of `cat_label`, not a "most common" category, and with `FALSE` the imputed datasets were empty. Either way the run failed later with an unrelated message.
* **`apply_imputation_fallback = FALSE` no longer fails when the health data have a column named `j`, `imputed_datasets` or `exposure_level_col`.** data.table evaluated the row filter with the health columns in scope, so such a column replaced the internal variable and the run stopped with "recursive indexing failed" or "subscript out of bounds".
* **Each imputed dataset is now checked for the exposure column and for records.** When the health data already had a column named like `exposure_level_col`, merging split it into `.x` and `.y`. The check still reported success, and the run then failed at `relevel()`. It now stops and suggests renaming the column. It also stops on a dataset with no records.
* **Fewer spurious "No MICE covariates available" warnings.** A variable with no missing values in an imputed dataset is now skipped before its covariates are checked. A variable listed in its own `mice_covs` is no longer passed to mice twice; with no other covariate it now gets "No MICE covariates available" instead of "MICE failed ... No predictors were left".
* **The documentation of covariate imputation now states how it works.** Each exposure draw uses the first completed dataset of a mice run, so `mice_m` above 1 adds run time but no imputations, and the number of imputations is `ndraws`. Each draw has its own mice seed and, by default, the variables of the analysis model as predictors (see Imputation, Pooling and Memory). The fallback's tie rule (the category that comes first in `cat_label`) is documented as well.

## Regression and Pooling

* **Random- and mixed-effects multinomial models accept integer and logical outcomes.** `mclogit::mblogit()` stopped with "Response must be either a factor or a matrix of counts" for an outcome coded 1/2/3 or 0/1 (as `fread()` reads such codes) or `TRUE`/`FALSE`, although `nnet::multinom()` accepted it for fixed effects. Any non-factor multinomial outcome is now converted to a factor, so both engines give the same `y.level` categories.
* **Nested random effects such as `(1 | state/county)` now work in multinomial random- and mixed-effects models.** The term was expanded into a `county:state` grouping that `mclogit::mblogit()` rejects ("Invalid random formula"); it is now passed as written, and mblogit fits it natively. `(x || group)` terms are still split into independent terms.
* **Long random-effects terms no longer break multinomial random- and mixed-effects models.** A term that R prints over more than one line (from about 60 characters, e.g. several random slopes with descriptive names) was rebuilt into an invalid formula, and the fit stopped with "missing '|' operator".
* **Targets whose names are not syntactic R names now work.** A target such as `Birth Weight` or `2hr_glucose` (`fread()` keeps such column names) stopped with a parse error; the response is now quoted in the model formula.
* **A binomial target with more than two categories now stops with an error** that names the target and its categories. `glm()` and `glmer()` contrast the first category with all the others combined, so a 'yes'/'no'/'unknown' outcome silently counted 'unknown' as an event. Only the records the model uses count. Character targets of `"quasibinomial"` models are now converted to factors like `"binomial"` ones; they stopped with "y values must be 0 <= y <= 1".
* **`<target>_pooled_results.csv` now holds the returned table.** Its `term` column had the model's coefficient names (`as.factor(ExposureLevel)5-10`) while the returned data frame had the category labels (`5-10`); the file now has the labels too.
* **Clearer errors when nothing can be fitted.** If no health record is left (for example, every record was dropped for lack of an imputed exposure with `apply_imputation_fallback = FALSE`), the analysis stopped with "subscript out of bounds"; it now says there are no records and what to check. A missing exposure column is reported by name, and the warning for a target with no exposure coefficient, which said only "Check factor levels", now names the cause: since validation guarantees the `as.factor(<exposure_level_col>)` term, every exposure coefficient is aliased, typically with a unit-level term such as `as.factor(<record_id_col>)` or a covariate that is constant within units, because a unit's records share one imputed exposure.

## Data-Preparation Functions

* **`prepare_prob_data()` matches cutoffs to whole thresholds in raster names.** It matched by substring, so cutoffs `c(5, 15)` with rasters `gt5`/`gt15`, or `c(1, 10)` with `gt1`/`gt10`, could both resolve to one raster and silently give a wrong or zero middle category. A cutoff now matches a name that contains it as a whole number (`gt5` matches 5, not 15 or 1.5). A cutoff that matches several rasters, or two cutoffs that match the same one, is an error.
* **`prepare_prob_data()` rejects exceedance rasters outside 0-1.** Rasters stored as percentages were clipped and rescaled into plausible-looking but wrong probabilities. They now stop with an error that suggests dividing by 100. Values at most 1e-6 outside 0-1 (float32 rounding) are set to 0 or 1; larger deviations stop with the range printed to 10 significant digits.
* **`prepare_prob_data()` reports units without raster values and inconsistent rasters.** A unit outside the rasters or on NoData cells now gets `NA` for all three probabilities (a partly missing row was possible before), with a warning that names it. A unit whose upper-threshold exceedance probability exceeds the lower one gets a warning that its middle category was set to 0 and its probabilities rescaled.
* **The `"centroid"` extraction method reads each unit inside it.** A centroid that falls outside its unit (a concave or multipart county) read another unit's cells or NoData. Such units now use a point on their surface; units whose centroid lies inside them are unchanged.
* **`prepare_prob_data()` checks `prob_rasters` up front.** An unnamed list, or one with repeated names, is now an error saying that the names give the thresholds (it used to fail with "Need at least 2 probability rasters"). A `SpatRaster` element is an error asking for a file path (it used to fail with "invalid 'file' argument"). A missing cutoff is a clear error, and rasters named like internal columns (`cat1`, `cat2`) no longer corrupt the probabilities.
* **Population and private-well tables are matched whatever the identifier type.** `prepare_prob_data()` (`pop_data`) and `add_well_percentages()` compare identifiers as text, ignoring leading zeros. A table read back with integer IDs (6001) now matches "06001" instead of failing with "Incompatible join types" or matching nothing. Repeated identifiers in the lookup table are an error instead of duplicating rows, and the output keeps the input's row order (it was sorted by ID). A message gives the number of units matched, with a warning if none matched.
* **`add_well_percentages()` replaces an existing output column.** A target that already had `PWELL_private_pct` came back with `PWELL_private_pct.x` and `.y` columns and a message that 0% of records matched. The column is now replaced, with a message.
* **`prepare_conc_data()` uses its arguments, not input columns of the same name.** For summary input, a `min_concentration` or `default_sdlog` column replaced the argument, giving meanlog `-Inf` or discarding a measured mean as `NA`. A `PWELL_private_pct` column named as `private_well_pct_col` was dropped from the output.
* **A missing summary mean is no longer treated as a measurement of 0.1.** `prepare_conc_data()` gave such a unit `conc_meanlog = log(min_concentration)` and `conc_sdlog = default_sdlog`, which put nearly all its public-supply probability in the lowest category. Its row is now kept with `NA` for both, with a message, so it uses the modeled probabilities alone, as with `conc_raw_col`.
* **A misspelled `population_col` or `private_well_pct_col` is an error.** `prepare_conc_data()` used to average without weights, or leave out `PWELL_private_pct`, without notice.
* **Non-numeric concentration inputs are an error that shows the values.** Text such as "<1" or "ND" in a concentration, population, mean, SD or private-well column of `prepare_conc_data()` gave meaningless results. Numbers stored as text are converted.
* **A mean below `min_concentration` gets half the floor as its standard deviation.** The half-mean SD used the unfloored mean, so a single measurement of 0.001 got sdlog 0.005, and a summary mean of 0, or any mean below about 2e-9, got sdlog 0. All now get the floor (0.1) with SD 0.05 (sdlog 0.47). With cutoffs well above 0.1, category probabilities barely change.
* **Raw `prepare_conc_data()` keeps units without a usable concentration.** A unit whose concentrations were all missing or negative was left out of the output. The concentration file then lacked units of the probability file, and `perform_sensitivity_analysis()` stopped. Such a unit now keeps its row, with `NA` for `conc_meanlog` and `conc_sdlog`, `n_systems` 0 and its private-well percentage, and a message gives the number of such units. It uses the modeled probabilities alone, as summary input already did. Each unit's private-well value is now the first non-missing value of all its rows. The function still stops if no concentration at all is zero or positive.
* **`prepare_conc_data()` takes each unit's first non-missing private-well value**, with a warning when a unit's values differ; it took the first value even when that was missing. Raw output keeps units in order of first appearance (it was sorted by ID when `private_well_pct_col` was given). For raw input the value is taken from all of a unit's rows, including rows without a usable concentration, so an unmeasured unit keeps its value.
* **`format_health_data()` no longer corrupts identifiers.** It converted them with `as.integer()`: factors became their level codes (00001, 00002, ...), and alphanumeric IDs, census tracts beyond the integer range and missing IDs all became "000NA". Identifiers made only of digits are now zero-padded to `geoid_digits`, other identifiers are kept unchanged, and missing ones stay `NA` (and are counted in the missing-data summary). `outcome_cols` must name at least one column, and `geoid_digits` must be a positive whole number.
* **`subset_by_geography()` handles identifiers read back as numbers.** With `GEOID10` read by `fread()` as integers (6001), a state filter dropped states 01-09 and `geoid_list` matched nothing; identifiers are now compared as zero-padded text. `state_fips` takes one- or two-digit codes ("1" now means Alabama, not every state whose code starts with 1) and rejects anything else. A warning is given when no record matches.
* **`validate_prepared_inputs()` reports problems instead of failing on them or passing them.** These are now issues: a non-numeric probability, meanlog, sdlog or `PWELL_private_pct` column, a probability column with no values, probabilities above 1, and identifiers present in only one exposure file (which `perform_sensitivity_analysis()` cannot use; the message names a few and says that a unit without a measurement needs a concentration row with empty `conc_meanlog` and `conc_sdlog`). A text probability column used to stop it with "'x' must be numeric". These are now warnings: rows with missing probabilities, an empty meanlog, sdlog or `PWELL_private_pct` column (previously `valid = TRUE` with R warnings), `PWELL_private_pct` values that all lie between 0 and 1 (fractions), and health records without an identifier. Empty health fields are read as missing, as the analysis reads them. The separator of a `.txt` health file is detected, as in the analysis, and a warning raised while reading it becomes a validation warning.
* **`validate_prepared_inputs(fix_issues = TRUE)` warns that the argument has no effect.** It never changed anything, and it is now documented as reserved for future use.
* The data-ingestion help pages now list each function's output columns and row order, state that `exactextractr` is required for the `"mean"` method, and describe `conc_meanlog` as the mean of log concentration. They document `population_col` as numbers of people (frequency weights) and no longer claim that `format_health_data()` standardizes missing values.
* **`validate_prepared_inputs()` no longer flags valid FIPS codes.** It read the health file's identifiers as integers, so a code with a leading zero (e.g. 06001) lost the zero and was reported as "not 5 digits". It also no longer uses an unrelated `prob_dt` or `conc_dt` object from the global environment for the cross-file identifier check when one of the files is missing.
* **`prepare_conc_data()` handles population weights safely.** A measurement with a missing or negative population is left out of the weighted mean, with a warning, and a unit with no usable population (missing, zero or negative) is averaged without weights; before, a missing population made the weighted mean undefined, and the unit was given the `min_concentration` floor, so a unit measured at 8 µg/L landed in the lowest category. A unit with one weighted measurement, or identical ones, gets the documented half-mean standard deviation (rounding in the weighted variance could leave it with an invalid sdlog of 0). Integer concentration and population columns no longer overflow, and the columns are read safely whatever they are called.

## Simulated Cohort Examples

Four simulated participant-level cohorts in `examples/simulated/` show the package on data shaped like real cohort analyses, with known true effects:

* `run_simulated_arsenic.R`: drinking-water arsenic (a domestic-well model and public-supply measurements) and blood pressure: SBP and DBP (`lmer`), hypertension (`glmer`) and the ACC/AHA blood-pressure stage (`mblogit`); 5,613 participants in 1,100 units.
* `run_simulated_nitrate.R`: nitrate in tap water, with residential moves weighted by the days at each address through `pop_well_col`, and birth weight, preterm birth and gestational-age category; 5,572 births in 1,100 units.
* `run_simulated_uranium.R`: uranium in drinking water and kidney function: eGFR, chronic kidney disease and the KDIGO GFR category; 5,525 participants in 1,100 units.
* `run_simulated_pm25.R`: annual PM2.5 from a model surface and the nearest monitor, and lung function: FEV1 % predicted, asthma and FEV1 severity; 5,819 participants in 1,200 units.

Each dataset has a seeded generator (`generate_<pollutant>.R`, with shared helpers in `sim_helpers.R`), a data dictionary, and the public sources its values are calibrated to. The data include measured zeros, missing measurements and covariates with missing values. Each script compares the complete-case and default handling of missing measurements, imputes covariates with MICE, and prints the pooled estimates next to the true effects, next to estimates that use the true exposure, and next to the attenuated estimate those imply (`Lambda x oracle`, which accounts for the leakage between the two exposed categories, the covariates and, for `lmer`, the random intercept); with `ndraws = 5` each runs in under a minute. All values are simulated; none comes from a real cohort.

## Example Data in the Installed Package

* **The arsenic example data are installed with the package.** `prob_dom.csv`, `conc_dom.csv` and `Demographics_dom.txt` (simulated; 50 counties and 396 individuals) are now in `inst/extdata`, so `system.file("extdata", package = "geoExposeR")` finds them after `remotes::install_gitlab()`, `pak::pak()` or any other installation; before, they were only in the source repository. `perform_sensitivity_analysis()` has a runnable example that analyzes them in under a second, the vignette's walkthrough reads them, and `examples/run_geoExposeR_example.R` uses them when it is run outside the repository.

## Statistical Validation

* **An end-to-end test re-implements the workflow.** `tests/testthat/test-workflow.R` computes each step independently from the documented formulas for a fixed-effects linear model (the lognormal category probabilities, the population weighting, seeded draws in file order, one model per imputed dataset, and Rubin's rules checked with `mice::pool.scalar()`) and requires the pooled results to agree to within 1e-10. It also checks that the drawn categories follow their probabilities over 5,000 draws, that known exposures reproduce the complete-data fit with no between-imputation variance, that the one-at-a-time and stacked analyses give identical results, and that text and coded categorical outcomes give the same results.
* **A simulation study evaluates the method.** `scripts/simulation/` (not part of the package build) estimates bias, empirical and model-based standard errors, coverage, type I error and power, with Monte Carlo standard errors, for geoExposeR, an analysis with the true exposure, and an analysis of each unit's most probable category, over the accuracy of the exposure model, the distribution of the categories, the number of units and the effect size, with sub-studies of the model type, a misspecified `sdlog` and spatially correlated prediction errors. The pooled estimates converge to a limit attenuated toward the null, the more so the less accurate the exposure model, and the tests are conservative but have little power: the type I error was below 2% in every scenario, and the power was below 5% in 52 of the 72 comparisons with an effect. `scripts/simulation/README.md` reports the design and the results.
* **The worked example is analyzed further.** `scripts/example_analyses/` repeats the example of the SoftwareX paper with 3 to 200 imputations and 50 seeds each, compares it with an analysis of each county's most probable category (which cannot estimate either effect there), and varies `default_sdlog`, `min_concentration` and the handling of measured zeros.

## Which Results Change

Results differ from 1.1.0 only for inputs with these features; other data give the same output. Inputs that 1.1.0 accepted but 1.2.0 rejects are listed under Input Validation and Regression and Pooling.

* Measured zeros, through `conc_raw_col` or `prepare_conc_data()` (including a summary mean of 0), and `prepare_conc_data()` means below `min_concentration` or negative summary means without a usable standard deviation.
* A missing summary mean in `prepare_conc_data()`, which is now missing rather than a measurement of 0.1.
* Population-weighted `prepare_conc_data()` with missing, zero or negative populations, with one measurement or identical measurements in a unit, or with integer columns large enough to overflow.
* Missing or partly missing modeled probabilities, and units with several rows that include NoData cells or rows with missing or zero weights.
* Missing identifiers, or identifier columns that mix codes inside and outside 1-99999, with `format_ids = TRUE`.
* Blank text fields in the health file, and text covariates listed in `impute_vars` or `mice_covs`.
* Fixed-effects multinomial models with a category present only in records the model cannot use.
* A reordered concentration file with a column named `conc_ids` or `prob_ids`.
* 37 or more automatically generated categories.
* `prepare_prob_data()` cutoffs whose digits occur in other raster names, units whose centroid lies outside them (`method = "centroid"`), and units outside the rasters.
* `add_well_percentages()`, `prepare_prob_data()` and `subset_by_geography()` with identifiers read back as numbers.
* `format_health_data()` with factor, text or missing identifiers.
* The row order of the output of `add_well_percentages()`, `prepare_prob_data(pop_data = )` and raw `prepare_conc_data(private_well_pct_col = )`, which now follows the input. Units are drawn in probability-file order, so a probability file regenerated with 1.2.0 also changes the draws.
* `prepare_conc_data()` units whose first private-well value is missing, and raw input with units whose concentrations are all missing or negative.

* Analyses with `impute_vars`: every exposure draw after the first gets its own covariate imputation, and without `mice_covs` the variables are now imputed from the variables of the analysis model (1.1.0 imputed nothing with the default `"pm"` unless the health data had such a column).
* Imputed datasets in which no record the model uses has the reference category, which are now skipped.
* Analyses with `impute_vars` whose predictors have missing values, unless `mice_method` is mice's default method for the predictors' type.

The returned tables and `<target>_pooled_results.csv` gain the columns `df`, `m`, `ubar`, `b`, `riv` and `fmi`, after `p.value`, and the `term` column of the file now holds the category labels, as the returned table does. A `model_type = "fixed"` analysis of units with several records now gives a warning. Analyses that 1.1.0 stopped with an error either complete now (for example, those with an imputed dataset in which every record falls in one exposure category) or stop with a message that names the problem, most of them before any data are loaded.

## Documentation

* **The README's code examples work with the current code.** The Quick Start formulas now write the exposure as `as.factor(ExposureLevel)` and pass `rucc_col`, which creates the `rural` column they use; the old formula failed validation. The participant-level example no longer uses `(1 | participant_id)`, which lme4 cannot fit with one record per participant, and the `prepare_prob_data()` walkthrough passes file paths instead of `terra` rasters. The PM2.5 adaptation example uses the annual standards as cutoffs (`c(9, 12)`) with matching labels, and the state-level walkthrough loads `tigris` and `exactextractr`.
* **The README documents the 1.2.0 behaviour.** New sections describe the input checks run before any data are loaded, how missing exposure data are handled (and how to run a complete-case analysis without changing the draws), and how covariates are imputed: once per exposure draw, with a seed of its own, so `mice_m` adds no imputations. The README also explains that `pop_well_col` only weights several rows that share an identifier, that `rucc_col` adds `rural = RUCC > 3`, how `format_ids` formats each identifier (missing ones stay `NA`), which level of a character outcome is the reference, and which warnings the regression step can give.
* **The README explains that `conc_raw_col` and `prepare_conc_data()` convert the same value differently.** `conc_raw_col` treats the measured value as the median of a lognormal distribution with `sdlog = default_sdlog`, and `prepare_conc_data()` treats it as the mean: for a unit measured at 3 µg/L, P(concentration ≥ 5) is 0.32 and 0.09.
* **The README lists the simulated cohort examples** (`examples/run_simulated_*.R`, described in `examples/simulated/README.md`) and corrects its descriptions of the existing examples: the data-pipeline script does not use `prepare_prob_data()`, and `Health_nitrate.txt` has 51 records, one of them without exposure data.
* **The vignette describes the inputs the way the code reads them.** The health data are a file path passed as `birth_data_txt`. The text called them an R data.frame, and the walkthrough passed `birth_data =`, which worked only through partial argument matching. `extraction_method = "weighted"`, which `prepare_prob_data()` rejects, is gone. The vignette now states what input validation enforces and explains `pop_well_col`, `rucc_col`, `format_ids`, `conc_raw_col` and measured zeros. It also says where the example data are: the arsenic example is installed with the package, and the other examples are in the source repository.
* **The vignette's `format_health_data()` and participant-ID examples are corrected.** The function was said to use smart identifier formatting through `format_ids` and to preserve alphanumeric IDs. Identifiers made only of digits are zero-padded to `geoid_digits`, other identifiers are kept, and missing ones stay `NA`. The custom-column example used `(1 | participant_id)`, which lme4 cannot fit with one record per participant; it now uses a random intercept for an area. The covariate-imputation note now says how covariates are imputed: only the first `mice()` completion of each draw is used, and each draw has its own seed.
* **The vignette has new material on interpreting results.** It adds a comparison of the two concentration conversions (for a unit measured at 3 µg/L, P(≥ 5 µg/L) is 0.09 with `prepare_conc_data()` and 0.32 with `conc_raw_col`), a table of the warnings to watch for and what to do, the reference outcome of text outcomes, and a section on the simulated cohort examples. Lists and citations that rendered as run-on paragraphs now render correctly.
* **`examples/input_data/README.md` documents how the examples use each column.** In these files `pub_water_pop` has no effect as `pop_well_col`, and the private-well weight is read from the concentration file. The README also documents the 14 missing and 25 zero arsenic measurements, and the record in `Health_nitrate.txt` (`id` 1051) that is deliberately absent from the exposure files, with the warning it triggers. It explains why the nitrate, uranium and PM2.5 examples fit fixed-effects models, and points to `examples/simulated/`. It also notes that `prepare_conc_data()`, used by `run_geoExposeR_from_geotiff.R`, keeps the 14 unmeasured arsenic counties as rows with `NA` parameters.
* **The README and vignette explain how to choose the model and the number of imputations.** A new README section, "Choosing the Model and the Number of Imputations", gives the model type for health records nested in exposure units and for one record per unit, explains `fmi` and the suggested `ndraws`, and states what the pooled effects mean: associations with the imputed exposure, attenuated toward the null relative to effects of the true exposure. A new "Statistical Validation" section summarizes the end-to-end test, the simulation study and the analyses of the worked example. The vignette has a new "How many imputations?" section.
* **The vignette explains how to prepare a concentration file for units without a measurement.** Such a unit keeps its row in the concentration file, with empty `conc_meanlog` and `conc_sdlog`, and uses the modeled probabilities alone; `prepare_conc_data()` now writes these rows for raw as well as summary input, and `validate_prepared_inputs()` reports identifiers found in only one exposure file as an issue, because the analysis needs the same units in both files. The table of warnings now explains "conc_sd_col contains NA values", which these rows give.
* **The vignette describes the latest loading rules.** A row without modeled probabilities (such as a NoData cell) is left out of its unit's average when the unit's other rows have modeled probabilities, and only a unit with no such row uses the measured probabilities alone. A health-file column named `ExposureLevel` (or `exposure_level_col`) or `.id` is rejected only when it is loaded, so `columns_to_select` can leave it out.
* **The `apply_imputation_fallback` documentation states the tie rule**: a tie goes to the category that comes first in `cat_label`. It replaces a case that 1.2.0 cannot reach.
* **The data-preparation examples no longer print false claims.** `run_geoExposeR_data_pipeline.R` checked for `meanlog` and `sdlog` columns and printed `FALSE`, although `prepare_conc_data()` returns `conc_meanlog` and `conc_sdlog`. It also wrote the private-well percentage as a 0-1 fraction and replaced every missing measurement with 1 µg/L. It now writes percentages and leaves missing measurements missing, so those counties use the modeled probabilities alone, as the package does by default. `run_geoExposeR_from_geotiff.R` reported that all inputs were valid right after a validation warning; it now lists the warnings. Its header now explains why its estimates differ from those of `run_geoExposeR_example.R`: `prepare_conc_data()` and `conc_raw_col` convert the same measurement differently.
* **The logistic and multinomial examples no longer present degenerate fits as results.** With the bundled 50-county data, each imputed dataset has only 1 to 4 counties in each non-reference exposure category. These models therefore show (quasi-)complete separation, with standard errors from tens to millions. `run_geoExposeR_model_variants.R` and `run_geoExposeR_fixed_multi_target.R` now say that these estimates cannot be interpreted, flag each one whose `se.mi` exceeds 5, and point to the simulated cohort examples. Their text outcomes are now labeled so that the normal category sorts first and is the reference level (`"0_normal"`/`"1_high"`, `"0_normal"`/`"1_elevated"`/`"2_stage2"`). With `"high"`/`"normal"`, the logistic model gave the log-odds of `"normal"`, with the opposite sign to the 0/1 coding of the same outcome.
* **The random effects in the examples can now be estimated.** The mixed-effects variants of `run_geoExposeR_model_variants.R` used `age_decade` both as a fixed effect and as the random-intercept grouping, so the linear variant repeated the fixed-effects estimates; they now add a random intercept by county, `(1 | id)`. The nitrate, uranium and PM2.5 health files hold one record per county, but their examples fitted random intercepts over two or three groups; with `(1 | sex)`, the fit was singular in every imputed dataset. They now fit fixed-effects models with those variables as covariates.
* **The main example runs the pilot of the two-stage procedure.** `run_geoExposeR_example.R` ran 5 imputations and recommended 20 to 100 for publication. It now runs 20, as a pilot, and explains how to run the analysis again with the `ndraws` that the message suggests (142 for its data and seed).
* **The PM2.5 example uses annual standards as cutoffs for annual means.** It used the 24-hour standard, 35 µg/m³, which applies to daily concentrations; it now uses the 2024 and 2012 annual standards, `c(9, 12)`. The nitrate example now explains the warning for its health record without exposure data (id 1051). Stale comments in the example scripts were corrected: for example, the nitrate and uranium concentration files hold raw concentrations, not lognormal parameters.

## Quality

* Regression tests for the fixes in this release are in five new test files (`test-validation.R`, `test-data-loading.R`, `test-imputation.R`, `test-regression.R` and `test-data-ingestion.R`), which also cover branches the suite did not reach, and a sixth, `test-workflow.R`, validates the workflow end to end (see Statistical Validation). The package keeps **100% line coverage** with 1332 expectations in 415 tests in seven test files, up from 608 expectations in 228 tests in 1.1.0, and `R CMD check --no-manual` reports no errors, warnings or notes.
* The test suite no longer writes result files into `tests/testthat/`, and `.Rbuildignore` excludes `tests/testthat/test_output`, `tests/testthat/sensitivity_results` and `vignettes/analysis_results`, so building from a working tree where the tests or the vignette code have run no longer packs stray CSVs.

# geoExposeR 1.1.0

## Exposure Input Alignment

The modeled probability data (`model_prob_csv`) and the measured concentration data (`conc_data_csv`) are combined element-wise by row position, so row *i* of one file must describe the same unit as row *i* of the other. Previously the only check was that the two files had the same number of rows; if they were sorted differently, or covered different units with a coincidentally equal row count, every unit silently received another unit's concentration and private-well weight, and the analysis completed without any error or warning.

### Bug Fixes
* **Row alignment of the two exposure files is now verified** using `id_col`, which is present in both files but was previously read only from the probability data. `validate_data_alignment()` now:
  * returns the concentration data **reordered to match** the probability data when both contain the same identifiers in a different row order, emitting a `message()` describing the correction;
  * raises an **error** when the two files cover different sets of identifiers, naming the identifiers unique to each;
  * raises an **error** when the identifiers match but at least one file repeats them in a different order, since the rows cannot then be paired unambiguously.
* `id_col` was already a required column of both exposure files in 1.0.0, so no additional input is needed.

Files that are already correctly aligned are unaffected: the output is unchanged, and no message or warning is emitted.

## Flexible Regression Model Types

This release adds flexible regression model options to `perform_sensitivity_analysis()`, so users can choose among fixed-effects, random-effects, and mixed-effects models in both linear and non-linear (generalized) variants.

### New Features
* **`model_type` argument**: Select the effects structure of the regression model:
  * `"fixed"` - fixed effects only, no random effects (fitted with `stats::lm()` / `stats::glm()`).
  * `"random"` - random-intercept-only models (fitted with `lme4::lmer()` / `lme4::glmer()`).
  * `"mixed"` (default) - fixed plus random effects (fitted with `lme4::lmer()` / `lme4::glmer()`). This preserves the previous default behavior, so existing code is unaffected.
* **`model_family` argument**: Select the response distribution for non-linear (generalized) models. Accepts `NULL` (default, a linear/Gaussian model), a family name such as `"binomial"` or `"poisson"`, a `stats::family()` object, or a family-generating function. When set, generalized models are fitted (`stats::glm()` for fixed effects, otherwise `lme4::glmer()`).
* **Engine selection** is automatic from the `model_type` × `model_family` combination; exposure-term coefficients are pooled across imputed datasets with Rubin's Rules regardless of the engine used.
* **Categorical outcomes**: For logistic (`model_family = "binomial"`) models, a two-level *character* target column (e.g. `"high"`/`"normal"`, as read from a text file) is automatically coerced to a factor, so categorical outcomes can be modeled alongside 0/1 indicators without manual preprocessing. Multiple targets of the same type can be analysed in a single call.
* **Multi-level categorical outcomes**: New `model_family = "multinomial"` fits a multinomial logistic regression for outcomes with three or more categories. Fixed-effects models use `nnet::multinom()`; random- and mixed-effects models use `mclogit::mblogit()`, where the inline `(1 | group)` random terms in `regression_formula` are translated to the engine's random-effects specification automatically. Pooled results gain a `y.level` column identifying the outcome category. Adds `nnet` and `mclogit` to package dependencies.

### Pooling and Diagnostics
* **Rubin's degrees of freedom for every model type.** Pooled intervals and p-values use a *t* distribution with Rubin's (1987) degrees of freedom, capped at the model's residual degrees of freedom. Multinomial fits have no residual degrees of freedom, so they use Rubin's value uncapped rather than the standard normal distribution, and their intervals are not too narrow when `ndraws` is small.
* **New warning for health records without an exposure.** `impute_exposure()` warns with the number and share of health records whose identifier is absent from the exposure data or whose unit has no valid probability vector, and says whether they were assigned the most common category (`apply_imputation_fallback = TRUE`) or dropped. Previously only a message was printed when the fallback applied.
* **New warning for partially estimable exposure terms.** When a category is drawn for no record in some imputed datasets, its coefficient is pooled over the remaining datasets. `pool_estimates_by_term()` warns which terms (and outcome levels) are affected for each target and in how many datasets they were estimated. Fixed-effects multinomial fits (`nnet::multinom`) now drop unused factor levels like the other engines, so such a category is omitted and reported instead of being pooled as a zero estimate with a zero or undefined standard error.
* **New warning for an absent reference category.** If the reference exposure category (`drop_cat_label_ref`) was drawn for no record in some imputed datasets, the models there use a different baseline, so their coefficients are different contrasts. `regression_analysis()` warns with the number of affected datasets.
* Random-effects terms for `mclogit::mblogit()` are split with `reformulas::nobars()` / `reformulas::findbars()`; the `lme4` versions are deprecated in `lme4` 2.x and emit a deprecation warning.
* The message reporting the concentration cutoffs now separates them with commas (`Using user-provided cutoffs: 5, 10`); previously the values ran together (`510`).

### Validation
* `regression_formula` is now validated against `model_type`: fixed-effects models reject random-effects terms, random- and mixed-effects models require at least one random-effects term, and random-effects models require intercept-only random terms.
* `model_type` and `model_family` are validated up front with clear error messages.

### Documentation and Examples
* New example script `examples/run_geoExposeR_model_variants.R` demonstrating all nine `model_type` × `model_family` combinations: fixed, random, and mixed effects with linear, generalized (logistic, Poisson), and multinomial models.
* New example script `examples/run_geoExposeR_fixed_multi_target.R` demonstrating fixed-effects models over multiple targets at once, including categorical (character and 0/1) outcomes.
* New "Regression Model Options" section in the README.
* **Corrected random-effects interpretation in the examples.** The example health data (`examples/input_data/Demographics_dom.txt`) is now individual-level with multiple participants nested within each county (~400 records across 50 counties), generated reproducibly by the new `examples/input_data/generate_demographics.R`. The main example and vignette now use a geographic random intercept `(1 | id)` instead of `(1 | age_decade)`; documentation clarifies that grouping on `age_decade` is a *contextual* random intercept (no random slope) over only a handful of levels, and that a fixed effect (`+ as.factor(age_decade)`) is preferred for simply adjusting for age.
* The graphical abstract from the SoftwareX paper is shown at the top of the README and the pkgdown home page (`man/figures/graphical_abstract.png`).
* The README's Statement of Need no longer credits the foundational studies with combining USGS predictions and EPA public-water data: they propagated the uncertainty in the private-well predictions alone, and geoExposeR adds the combination.
* Removed the outdated README note that the installation commands would work only after the repository was approved.

### Quality
* Maintains **100% line coverage** (608 expectations in 228 tests, up from 476 expectations in 179 tests), with new tests for the model-fitting and validation code.
* Pooled estimates, standard errors, and degrees of freedom are tested against `mice::pool.scalar()`.

### Dependencies
* Removed `Amelia` and `rms` from Imports. Neither package was called (Rubin's Rules pooling is implemented in the package itself), so installing geoExposeR no longer pulls them in. `nnet` and `mclogit` are added for the new model types, and `reformulas` (already a dependency of `lme4` 2.x) for random-effects formula handling.

# geoExposeR 1.0.0

## First Stable Release

This is the first stable release of geoExposeR, a feature-complete R package for modeling health effects of environmental exposures. Originally designed for drinking water contaminants but broadly applicable to other environmental exposures.

### Highlights
* **100% test coverage** with 476 expectations in 179 tests
* **12 required dependencies** for robust functionality
* **7 exported functions** for data ingestion, analysis, and validation
* **Complete documentation** including vignettes and pkgdown site
* **CC0 1.0 Universal license** for unrestricted use

### New Features

#### Core Functionality
* **Main Function**: `perform_sensitivity_analysis()` - Complete workflow for exposure analysis (e.g., arsenic in drinking water)
* **Data Integration**: Combines modeled probability data with measured concentration data
* **Multiple Imputation**: Implements probabilistic exposure assignment across multiple datasets
* **Statistical Analysis**: Mixed-effects regression with proper pooling using Rubin's Rules
* **MICE Integration**: Optional multiple imputation for missing covariates

#### Data Loading and Processing
* **Probability Data Support**: Load and process modeled probability data from GeoTIFF rasters or tabular sources
* **Concentration Data Integration**: Convert measured concentration data to lognormal-derived multinomial probabilities
* **Weighted Combination**: Population-weighted integration of probability and concentration models
* **Flexible Identifier Support**: Works with any geographic or participant-level identifier (FIPS codes, census tracts, ZIP codes, or custom IDs)
* **Smart ID Formatting**: Automatic detection of identifier type—applies zero-padding for numeric FIPS codes (1-5 digits) while preserving alphanumeric identifiers unchanged. Controlled via `format_ids` parameter (enabled by default)
* **Birth Data Processing**: Specialized handling of health outcome datasets
* **Input Validation**: `validate_prepared_inputs()` for comprehensive pre-analysis data checks

#### Spatial Data Support
* **Well-percentage join**: Merge private-well population percentages into probability or concentration tables by identifier using `add_well_percentages()`
* **Geographic Subsetting**: `subset_by_geography()` for filtering data by spatial boundaries
* **Coordinate Handling**: CRS transformation and centroid computation via sf and terra

#### Multiple Imputation Framework
* **Exposure Imputation**: Geographic-level probabilistic assignment based on combined models
* **Covariate Imputation**: MICE-based imputation for missing demographic and health variables
* **Validation Tools**: Comprehensive checks for imputation quality and convergence
* **Flexible Configuration**: Customizable imputation parameters and methods

#### Statistical Analysis
* **Mixed-Effects Models**: Support for complex nested data structures
* **Custom Formulas**: Flexible regression formula specification
* **Multiple Outcomes**: Simultaneous analysis of multiple health endpoints
* **Rubin's Rules**: Proper pooling of estimates across imputed datasets
* **Confidence Intervals**: Accurate uncertainty quantification

### Package Infrastructure

#### Testing and Quality Assurance
* **Comprehensive Test Suite**: 100% code coverage with automated testing
* **Synthetic Data Testing**: All tests use generated dummy data for reproducibility
* **GitLab CI/CD**: Automated testing and coverage analysis in a Linux container (rocker/geospatial, current R release)
* **Performance Optimization**: Fast execution with `ndraws = 2` for development testing

#### Documentation and Usability
* **Extensive Documentation**: Complete roxygen2 documentation for all functions
* **Package Website**: Automated pkgdown site generation and deployment
* **Vignettes**: Step-by-step tutorials with working examples
* **README**: Comprehensive installation and usage instructions

#### Development Tools
* **Modular Code Organization**: Separate files for data ingestion, data loading, imputation, regression, and utilities
* **Internal Function Architecture**: Well-organized internal functions with clear responsibilities
* **Contribution Guidelines**: Detailed CONTRIBUTING.md with development setup instructions
* **Code Style**: Follows tidyverse style guidelines with consistent formatting

### Dependencies

#### Required Packages
* **Amelia**: Multiple imputation using bootstrapped EM algorithm
* **broom.mixed**: Tidy statistical output formatting
* **data.table**: High-performance data manipulation
* **dplyr**: Data transformation and summarization
* **exactextractr**: Fast raster value extraction for spatial analysis
* **Hmisc**: Weighted statistical functions
* **lme4**: Mixed-effects modeling
* **mice**: Multiple imputation by chained equations
* **rlang**: Tidy evaluation framework
* **rms**: Regression modeling strategies
* **sf**: Simple features for spatial vector data
* **terra**: Raster and spatial data processing

#### System Requirements
* **R** (>= 4.4.0): Minimum R version for compatibility
* **Pandoc**: Required for vignette building and documentation

### Performance and Scalability

#### Optimization Features
* **Vectorized Operations**: Efficient matrix operations for probability calculations
* **Memory Management**: Optimized data structures for large datasets
* **Parallel Processing**: Multi-core support for data loading operations
* **Caching**: Efficient dependency caching in CI/CD workflows

#### Practical Considerations
* **Geographic-Level Analysis**: Designed for exposure assessment at any geographic scale (counties, census tracts, ZIP codes, or custom regions)
* **Flexible Sample Sizes**: Supports datasets from small studies to large epidemiological cohorts
* **Configurable Parameters**: Adjustable imputation counts and convergence criteria
* **Output Management**: Comprehensive result saving and structured output formats

### Academic Integration

#### Methodological Foundation
* **Published Methods**: Implements approaches from Bulka et al. (2022) and Lombard et al. (2021)
* **Statistical Rigor**: Follows best practices for uncertainty quantification in exposure assessment
* **Reproducible Research**: Seed control and comprehensive output logging
* **Validation**: Extensive testing against known statistical properties

#### Research Applications
* **Birth Outcomes**: Specialized support for pregnancy and birth outcome studies
* **Environmental Epidemiology**: Designed for environmental health research workflows
* **Risk Assessment**: Tools for population-level exposure estimation
* **Policy Research**: Support for regulatory and public health decision-making

### Known Limitations

* **Geographic Scope**: Designed for US-based studies but supports any identifier format for international applications
* **Data Format Requirements**: Specific column naming conventions required for input data
* **Memory Usage**: Large datasets may require substantial memory for multiple imputation
* **Convergence**: MICE convergence warnings expected for complex imputation models

### Future Directions

* **International Support**: Expansion to non-US geographic coding systems
* **Additional Applications**: Expanding worked examples for other contaminants and exposure pathways
* **Advanced Modeling**: Integration of spatial autocorrelation and temporal trends
* **Visualization Tools**: Enhanced plotting and diagnostic visualization capabilities

---

## Development Team

Dr. Sayantan Majumdar (DRI), Dr. Scott M. Bartell (UC Irvine), Dr. Melissa A. Lombard (USGS), Dr. Ryan G. Smith (Colorado State University), Dr. Matthew O. Gribble (UCSF)

## Funding

This work was supported by the National Heart, Lung, and Blood Institute (R21HL159574) and funding from the United States Geological Survey’s John Wesley Powell Center for Analysis and Synthesis.

## Citation

Software release:

Majumdar, S., Bartell, S. M., Lombard, M. A., Smith, R. G., and Gribble, M. O., 2026, geoExposeR: An R package for modeling health effects of environmental exposures: U.S. Geological Survey software release, https://doi.org/10.5066/P1JGUKMD

Accompanying paper (in review at SoftwareX):

Majumdar, S., Bartell, S. M., Lombard, M. A., Smith, R. G., and Gribble, M. O., 2026, geoExposeR: An R package for modeling health effects of environmental exposures, SoftwareX (in review).