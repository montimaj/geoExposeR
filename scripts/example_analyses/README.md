# Analyses of the Worked Example

These analyses use the worked example of the SoftwareX paper (Section 3): simulated systolic blood pressure (SBP) for 396 individuals in 50 counties, three-category arsenic probabilities for private wells, and public-water arsenic measurements, of which 25 are 0 and 14 are missing. The data are simulated (see `examples/input_data/README.md`) and are installed with the package in `system.file("extdata", package = "geoExposeR")`. The model is a linear mixed model with a county random intercept, `~ as.factor(ExposureLevel) + (1 | id)`, exactly as in the paper.

`run_example_analyses.R` runs everything (a few minutes on three cores) and writes `results/`:

- `stability_raw.csv`: the pooled results of each run of the stability analysis (7 values of `ndraws` × 50 seeds).
- `stability_summary.csv`: their summary by `ndraws` and term.
- `comparison.csv`: the analysis with the suggested number of imputations, the sensitivity analyses and the naive analysis.
- `example_analyses.rds`: all of the above, the combined category probabilities of the counties, and the package version (1.2.0).

Run it from the repository root with geoExposeR 1.2.0 installed:

```sh
Rscript scripts/example_analyses/run_example_analyses.R 3
```

The argument is the number of cores.

## 1. How Many Imputations?

Every record's exposure is imputed, so the fraction of missing information (`fmi`) of the exposure effects is large: about 0.55 here. The pooled results then depend on the seed unless `ndraws` is large. The table gives the spread of the pooled results over 50 seeds (1 to 50) for each `ndraws`. "CV of SE" is the coefficient of variation of the pooled standard error across seeds. "CV predicted" is the value that von Hippel's (2020) quadratic rule implies, `fmi / sqrt(2 (m - 1))`. "Runs with a suggestion" counts the runs that ended with a message suggesting a larger `ndraws`, and "Median suggestion" is the median of the suggested numbers. A run's suggestion is one number, the largest over the two terms, so it is the same for both rows.

| ndraws | Term (µg/L) | Mean estimate (mmHg) | SD of estimate | Mean SE | SD of SE | CV of SE, % | CV predicted, % | Mean fmi | p-value range | Runs with p < 0.05 | Runs with a suggestion | Median suggestion |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 5–10 | −1.47 | 3.32 | 6.22 | 2.29 | 36.8 | 32.4 | 0.58 | 0.01–0.99 | 1 of 50 | 50 | 188 |
| 3 | ≥10 | −0.83 | 2.92 | 7.19 | 2.89 | 40.2 | 31.7 | 0.58 | 0.09–0.99 | 0 of 50 | 50 | 188 |
| 5 | 5–10 | −0.89 | 1.87 | 5.92 | 1.47 | 24.8 | 22.5 | 0.58 | 0.41–0.99 | 0 of 50 | 50 | 174.5 |
| 5 | ≥10 | −0.77 | 2.23 | 6.35 | 1.62 | 25.5 | 21.9 | 0.57 | 0.25–1.00 | 0 of 50 | 50 | 174.5 |
| 10 | 5–10 | −0.72 | 1.66 | 6.27 | 1.12 | 17.8 | 14.9 | 0.60 | 0.37–1.00 | 0 of 50 | 50 | 159.5 |
| 10 | ≥10 | −0.85 | 1.50 | 6.41 | 1.19 | 18.6 | 14.9 | 0.57 | 0.37–0.99 | 0 of 50 | 50 | 159.5 |
| 20 | 5–10 | −1.22 | 1.12 | 6.08 | 0.65 | 10.8 | 9.8 | 0.57 | 0.57–1.00 | 0 of 50 | 50 | 123.5 |
| 20 | ≥10 | −1.00 | 1.17 | 6.11 | 0.91 | 15.0 | 9.2 | 0.52 | 0.53–1.00 | 0 of 50 | 50 | 123.5 |
| 50 | 5–10 | −0.85 | 0.68 | 6.17 | 0.50 | 8.2 | 6.1 | 0.58 | 0.69–1.00 | 0 of 50 | 50 | 110.5 |
| 50 | ≥10 | −1.01 | 0.67 | 6.06 | 0.42 | 6.8 | 5.9 | 0.53 | 0.68–1.00 | 0 of 50 | 50 | 110.5 |
| 100 | 5–10 | −0.84 | 0.45 | 6.01 | 0.33 | 5.5 | 4.2 | 0.56 | 0.73–0.99 | 0 of 50 | 14 | 104.5 |
| 100 | ≥10 | −0.96 | 0.41 | 6.14 | 0.32 | 5.2 | 4.2 | 0.54 | 0.76–0.98 | 0 of 50 | 14 | 104.5 |
| 200 | 5–10 | −0.87 | 0.35 | 6.03 | 0.20 | 3.3 | 3.0 | 0.56 | 0.80–0.99 | 0 of 50 | 0 | – |
| 200 | ≥10 | −1.09 | 0.36 | 6.15 | 0.25 | 4.0 | 2.9 | 0.54 | 0.70–0.96 | 0 of 50 | 0 | – |

With 3 imputations, a term was estimable in only one of the three datasets in 4 runs (5–10 µg/L) and 1 run (≥10 µg/L) of the 50. Those runs have no `fmi`, so they are left out of "CV predicted" and "Mean fmi".

With the 3 imputations of the original submission, the pooled standard error varied by about 40% between seeds, the estimate for 5–10 µg/L ranged from −9.1 to 6.3 mmHg across seeds (standard deviation 3.3 mmHg), and one seed in 50 gave p = 0.01 for 5–10 µg/L, although no seed gave p < 0.05 with 5 or more imputations. In that run, the 5–10 µg/L category was drawn in only one of the three datasets, so its result had no between-imputation variance and treated the imputed exposure as known (the shortfall warning now says so). The variation fell roughly as `1 / sqrt(ndraws - 1)`, as the quadratic rule predicts, and was about 5% at 100 imputations. The rule's prediction is somewhat lower than the observed variation at every `ndraws` (4.2% against 5.2–5.5% with 100 imputations), and `fmi` is itself estimated imprecisely in a pilot, which is why the suggestion uses the upper confidence limit of `fmi` (von Hippel, 2020). Every run with fewer than 100 imputations, 14 of 50 runs with 100, and none with 200 ended with a suggestion. From a 20-imputation pilot, the suggestion ranged from 92 to 202 (median 123.5). The suggestion allows for the datasets that could not be pooled (`m` below `ndraws`): a term pooled over `m` of the `ndraws` datasets needs `ndraws / m` times the number of pooled datasets that the rule calls for.

For each term, `m` is the number of imputed datasets pooled. It was below `ndraws`, for example 78 to 96 with 100 imputations. These example counties are almost certainly below 5 µg/L (mean combined probabilities 0.92, 0.044 and 0.036), so in some imputed datasets no record falls in 5–10 or ≥10 µg/L. The package then pools that term over the other datasets. It skips a dataset only when every record falls in one category, or none in the reference category, and it warns in both cases.

## 2. The Two-Stage Procedure

The paper's call (seed 12345) with `ndraws = 20` as the pilot gave −1.75 mmHg (SE 6.29; `fmi` 0.67) for 5–10 µg/L and −1.74 mmHg (SE 5.35; `fmi` 0.46) for ≥10 µg/L. For 5–10 µg/L, the quadratic rule calls for 127 pooled datasets; that term was pooled over 18 of the 20 datasets, so the message suggested 127 × 20 / 18, rounded up: `ndraws = 142`. The second stage, with 142 imputations, gave the results in the first two rows of the table below. It pooled each term over 120 of the 142 datasets, and its `fmi` (0.50 and 0.57) called for no more imputations.

## 3. Naive Analysis and Sensitivity Analyses

All rows use seed 12345. Except for the naive analysis, they use the 142 imputations of the second stage.

| Analysis | Term (µg/L) | Estimate (mmHg) | SE | 95% CI | p | m | fmi |
|---|---|---|---|---|---|---|---|
| geoExposeR defaults (`default_sdlog = 1`, `min_concentration = 0.1`) | 5–10 | −0.87 | 5.48 | −11.6 to 9.9 | 0.87 | 120 | 0.50 |
|  | ≥10 | −0.86 | 6.27 | −13.2 to 11.5 | 0.89 | 120 | 0.57 |
| `default_sdlog = 0.5` | 5–10 | −0.84 | 6.78 | −14.2 to 12.5 | 0.90 | 110 | 0.57 |
|  | ≥10 | −0.84 | 6.51 | −13.6 to 12.0 | 0.90 | 109 | 0.56 |
| `default_sdlog = 1.5` | 5–10 | −0.85 | 5.90 | −12.4 to 10.8 | 0.89 | 128 | 0.51 |
|  | ≥10 | −1.15 | 5.33 | −11.6 to 9.3 | 0.83 | 136 | 0.51 |
| `min_concentration = 0.5` (half of a 1 µg/L reporting limit) | 5–10 | −0.70 | 5.36 | −11.2 to 9.8 | 0.90 | 124 | 0.50 |
|  | ≥10 | −0.80 | 6.25 | −13.1 to 11.5 | 0.90 | 121 | 0.56 |
| Measured zeros treated as missing (the behaviour of 1.1.0) | 5–10 | −0.64 | 4.71 | −9.9 to 8.6 | 0.89 | 139 | 0.50 |
|  | ≥10 | −0.23 | 5.12 | −10.3 to 9.8 | 0.96 | 139 | 0.54 |
| Naive: each county's most probable category | 5–10 | not estimable | | | | | |
|  | ≥10 | not estimable | | | | | |

- **The naive analysis.** The naive analysis assigns each county its most probable category from the same combined probabilities, and fits the same model once. It cannot estimate any exposure effect here, because all 50 counties are most probably below 5 µg/L: their largest category probability ranges from 0.56 to 1.00, with a median of 0.95. Every individual would be assigned to the reference category, so no contrast exists. Imputation keeps the counties' probabilities of 5–10 and ≥10 µg/L, small as they are, in the analysis.
- **`default_sdlog` and `min_concentration`.** Changing `default_sdlog` to 0.5 or 1.5, or giving the 25 measured zeros a median of 0.5 µg/L instead of 0.1, changed the estimates by at most 0.29 mmHg. That is less than a tenth of their standard errors, and within the variation between seeds at this `ndraws` (SD about 0.4 mmHg with 100 imputations; Section 1). With the default cutoffs, a median of 0.1 or 0.5 µg/L puts almost all of a measured zero's probability below 5 µg/L, whatever the sdlog.
- **Measured zeros treated as missing (1.1.0).** In 1.1.0, a measured 0 was treated like a missing measurement, so the 25 counties measured at 0 used the modeled private-well probabilities for their whole population, instead of combining them with a public-supply distribution concentrated below 5 µg/L. Those counties then had larger probabilities of the higher categories. The analysis therefore had more information on them (smaller standard errors), but it did not reflect their measurements.

## Reference

von Hippel, P.T., 2020, How many imputations do you need? A two-stage calculation using a quadratic rule: Sociological Methods & Research, v. 49, no. 3, p. 699–718, https://doi.org/10.1177/0049124117747303.
