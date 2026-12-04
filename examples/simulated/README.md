# Simulated cohort examples

> **SIMULATED DATA.** Every data file under `examples/simulated/` is synthetic,
> written by the generator script in the same folder. No row describes a real
> person, address, well, water system, monitor or geographic unit, and no
> number comes from a real cohort analysis. Unit codes (`U0001`, ...) are not
> FIPS codes. Each dataset README labels every generating number
> **[calibrated: public source]** or **[design: reason]**. Effect sizes are
> illustrative.

These datasets show geoExposeR on participant-level cohort data with a
**known truth**. Each one copies the structure of a participant-level cohort
analysis: one exposure row per participant keyed by a character ID (one row
per address in the nitrate example, so a mother who moved during pregnancy
has two rows with the same ID); modeled category probabilities; a measured
value that is sometimes missing (and, for water, sometimes exactly 0); an
area-level weight copied to every participant in the area; participants
nested in 1,100 to 1,200 synthetic units for random intercepts; continuous,
binary and multi-level outcomes; and covariates with missing values. Because
the truth is known, each example script prints geoExposeR's pooled estimates
next to the true effects and explains the difference.

## Datasets

| Folder | Exposure (modeled / measured) | Outcomes (engines) | Participants / units | Data size | Run script | Run time, ndraws = 5 |
|---|---|---|---|---|---|---|
| [`arsenic_bp/`](arsenic_bp/README.md) | Arsenic in drinking water (ug/L): domestic-well model / public-supply compliance mean | SBP, DBP (lmer); hypertension 0/1 (glmer); bp_stage, 4 levels (mblogit) | 5,613 / 1,100 | 0.96 MiB | `examples/run_simulated_arsenic.R` | 35-37 s |
| [`nitrate_birth/`](nitrate_birth/README.md) | Nitrate in tap water (mg/L as N): domestic-well model / public-supply mean; movers with two addresses | BWT (lmer); preterm 0/1 (glmer); ga_category, 3 levels (mblogit) | 5,572 births (6,434 address rows) / 1,100 | 0.96 MiB | `examples/run_simulated_nitrate.R` | 38-41 s |
| [`uranium_kidney/`](uranium_kidney/README.md) | Uranium in drinking water (ug/L): domestic-well model / public-supply mean (many exact zeros) | eGFR (lmer); ckd 0/1 (glmer); gfr_category, 3 levels (mblogit) | 5,525 / 1,100 | 0.92 MiB | `examples/run_simulated_uranium.R` | 20-21 s |
| [`pm25_lung/`](pm25_lung/README.md) | PM2.5 annual mean (ug/m3): model surface / nearest monitor (missing for 2 in 3); synthetic weight | FEV1_pctpred (lmer); asthma 0/1 (glmer); fev1_severity, 3 levels (mblogit) | 5,819 / 1,200 | 0.83 MiB | `examples/run_simulated_pm25.R` | 41-46 s |

## Running the examples

From the package root (the scripts load the package with
`devtools::load_all()`, like the other examples):

    Rscript examples/run_simulated_arsenic.R

Each run script reads the committed data files, writes only to
`examples/output_simulated_<p>/` (git-ignored through `examples/output*`), and
gives every perform_sensitivity_analysis() call its own subfolder. To rebuild a
dataset (byte-identical for the same seed):

    Rscript examples/simulated/arsenic_bp/generate_arsenic.R

`examples/` is in `.Rbuildignore`, so none of this reaches the package
tarball.

## What to expect: attenuation

geoExposeR draws each participant's exposure category from the combined
probabilities P (modeled probabilities weighted by the area's share on the
modeled source, measured-value probabilities by the rest). Given P the draw is
independent of the true category, so for one category indicator in a linear
model the pooled coefficient is about lambda_k x (the effect of the true
category), where

    lambda_k = Cov(1{true category = k}, P_k) / [mean(P_k) (1 - mean(P_k))].

lambda looks at one category at a time. With two exposed categories, each
drawn category also picks up part of the other category's effect (leakage),
and the covariates and lmer's random intercept change the result too: when P
is nearly constant within a unit, as in all four examples, the random
intercept attenuates further. `attenuation_matrix()` in `sim_helpers.R`
gives the matrix Lambda (rows: drawn category, columns: true category) whose
product with the true effects is the expected pooled estimate of a linear
model, and `analysis_attenuation()` builds it for one analysis: its rows, its
covariates and, for lmer, its random intercept. For log odds ratios (glmer,
mblogit) the same formula with the covariates only is a rough guide.

Every script fits the same model once on the true category (the **oracle**),
computes lambda and Lambda from the probabilities the package itself forms,
and prints the generating effect, the implied population effect, the oracle,
lambda (the diagonal of Lambda), Lambda x oracle and the pooled estimate side
by side. Lambda x oracle scales the sample's oracle, so a pooled estimate
also scatters around it, by the Monte Carlo error of the draws and by chance
correlation in the sample between P and the outcome residuals; both are
smaller than the pooled standard error.

Over 12 simulated cohorts per dataset (seeds 1-12, 40 draws; 16 combinations
of dataset, sdlog and exposed category), the mean pooled estimate differed
from the mean Lambda x oracle by 13% on average (at most 43%, for arsenic
5-10), and from the mean lambda x oracle by 27% (at most 50%); lambda x oracle
was 24-50% too close to 0 for the middle category of every dataset. For
arsenic SBP at the default sdlog, the pooled estimates averaged 0.33 (5-10)
and 0.94 mmHg (10+), against 0.47 and 1.01 for Lambda x oracle and 0.21 and
0.86 for lambda x oracle, while the oracle averaged 2.3 and 3.9 mmHg. For
10+, lambda x oracle lands close only because the leakage (away from 0) and
the random intercept's extra attenuation (toward 0) roughly cancel. Each
dataset README has the details.

With area-level source shares and a domestic-well model as weak as the
published ones, lambda is small (about 0.1-0.25 at the default sdlog for the
water datasets). geoExposeR widens the intervals for exposure uncertainty, but
it does not remove the attenuation, so an interval that includes 0 in these
examples is not evidence that the exposure has no effect. The simulation is a
best case: the package's mixing model is exactly the generating model. Real
source shares are measured with error and service areas do not match units, so
real data attenuate more.

lambda by dataset (one category at a time; the `lambda_*` columns of
`<p>_truth_effects.csv`):

| Dataset | Categories | sdlog 1.0, all | sdlog 1.0, complete case | Calibrated sdlog, all | Calibrated sdlog, complete case |
|---|---|---|---|---|---|
| arsenic_bp | 5-10 / 10+ | 0.08 / 0.24 | 0.09 / 0.23 | 0.18 / 0.35 (sdlog 0.4) | 0.21 / 0.37 (sdlog 0.4) |
| nitrate_birth | 5-10 / 10+ | 0.10 / 0.15 | 0.11 / 0.16 | 0.35 / 0.34 (sdlog 0.3) | 0.38 / 0.40 (sdlog 0.3) |
| uranium_kidney | 10-30 / 30+ | 0.16 / 0.22 | 0.17 / 0.19 | 0.26 / 0.29 (sdlog 0.4) | 0.29 / 0.29 (sdlog 0.4) |
| pm25_lung | 9-12 / 12+ | 0.27 / 0.40 | 0.20 / 0.27 | 0.30 / 0.52 (sdlog 0.15) | 0.28 / 0.51 (sdlog 0.15) |

(Values for the committed samples; lambda varies by about +/- 0.05 between
seeds.)

## Calibration summary

The main public targets each generator reproduces; each dataset README has the
full realized-vs-target table, which the generator also prints.

| Dataset | Quantity | Realized | Target | Source |
|---|---|---|---|---|
| arsenic_bp | 10 ug/L model, domestic wells: sensitivity / specificity | 0.33 / 0.98 | 0.339 / 0.982 | Lombard et al. 2021 |
| arsenic_bp | Mean SBP 45-59 / 60+; on BP medication | 123.0 / 136.4 mmHg; 21% / 50% | 123 / 136 mmHg; 20.0% / 49.3% | Wright et al. 2011 (NHSR 35) |
| arsenic_bp | Hypertension 45-59 / 60+ | 59% / 79% | 54.5% / 74.5% (40-59 / 60+) | Ostchega et al. 2020 (NCHS Data Brief 364) |
| arsenic_bp | Age 45-54 / 55-64 / 65-74 / 75+; obesity | 29 / 30 / 24 / 16%; 42.6% | 29 / 31 / 24 / 16%; 42.4% | US Census 2020; Hales et al. 2020 |
| arsenic_bp | Reporting limit for measured arsenic | 0.5 ug/L | 0.5 ug/L | Nigra et al. 2020 |
| nitrate_birth | Singleton preterm; early / late preterm; low birth weight | 8.66%; 2.14% / 6.51%; 7.15% (large n) | 8.67%; 2.16% / 6.51%; 7.01% | Osterman et al. 2024 (NVSR 73(2), Table B) |
| nitrate_birth | Medicaid; smoking in pregnancy; parity 0 / 1 / 2+ | 41.5%; 3.7%; 38.7 / 31.7 / 29.6% (large n) | 41.3%; 3.7%; 38.5 / 31.8 / 29.7% | Osterman et al. 2024 (NVSR 73(2)) |
| nitrate_birth | Prepregnancy obesity; mothers who moved during pregnancy | 29.2%; 15.5% | 29.0%; 9-32% (15% chosen) | Driscoll and Gregory 2020 (NCHS Data Brief 392); Bell and Belanger 2012 |
| nitrate_birth | Reporting limit for measured nitrate | 0.4 mg/L as N | 0.4 mg/L as N | California DLR (State Water Board GAMA fact sheet) |
| uranium_kidney | Public-supply uranium: mean of measured values / systems above 30 ug/L / samples below 1 ug/L | 4.22 ug/L / 1.8% / 35.6% (4.31 / 2.0% / 37.2% at large n) | 4.37 ug/L / 2.1% / 36.9% | Ravalli et al. 2022 |
| uranium_kidney | CKD (eGFR < 60 or UACR >= 30 mg/g) 45-64 / 65+ | 12.2% / 35.5% (13.0% / 34.2% at large n) | 13% / 34% | CDC, Chronic Kidney Disease in the United States, 2023 |
| uranium_kidney | Total diabetes 45-64 / 65+; hypertension 45-59 / 60+ | 19.2 / 29.7%; 53.2 / 73.6% | 18.9 / 29.2%; 54.5 / 74.5% (40-59 / 60+) | CDC National Diabetes Statistics Report; Ostchega et al. 2020 (NCHS Data Brief 364) |
| uranium_kidney | Detection limit; samples per measured value | 1 ug/L; 4 quarterly | 1 ug/L; 4 quarterly (initial monitoring) | 40 CFR 141.25(c) and 141.26 |
| pm25_lung | Current asthma, men / women (adults) | 6.4% / 10.7% (large n) | 6.4% / 10.7% | CDC, NHIS 2024 |
| pm25_lung | Current smoking 40-44 / 45-64 / 65-79; obesity 40-59 / 60-79 | 12.4 / 15.0 / 8.7%; 44.3 / 44.1% (large n) | 12.5 / 15.1 / 8.7%; 44.8 / 42.8% | NHIS 2022 (American Lung Association tables); Hales et al. 2020 |
| pm25_lung | Category cut-offs (annual means) | 9 / 12 ug/m3 | annual NAAQS 9.0 (2024) / 12.0 (2012) | US EPA 2024 fact sheet |

## Sizes and run times

Measured with R 4.4.0, lme4 2.0.1 and mclogit 0.9.15 on a 12-core Apple
Silicon laptop (the model fits run single-threaded).

| Dataset | Data files | Generator | Run script (ndraws = 5) |
|---|---|---|---|
| arsenic_bp | 5 files, 1,006,905 bytes (0.96 MiB) | 12 s (under 0.1 s for the data; the rest is the 500,000-participant population check) | 35-37 s: lmer calls about 1 s each, glmer 11 s, mblogit 13 s, oracle fits 4 s |
| nitrate_birth | 6 files, 1,007,602 bytes (0.96 MiB) | 12 s (under 0.2 s for the data; the rest is the 500,000-birth population check) | 38-41 s: lmer calls about 1 s each, glmer 18-20 s, mblogit 9 s, oracle fits 5 s |
| uranium_kidney | 5 files, 961,735 bytes (0.92 MiB) | 8 s (about 0.2 s for the data; the rest is the 500,000-participant population check) | 20-21 s: lmer calls under 1 s each, glmer 2.6-2.8 s, mblogit 9 s, oracle fits 2.1 s |
| pm25_lung | 5 files, 872,455 bytes (0.83 MiB) | 7 s (about 0.1 s for the data; the rest is the 500,000-participant population check) | 41-46 s: lmer calls under 1 s each, glmer 19-21 s, mblogit 10 s, oracle fits 6.5-7 s |

## Layout and conventions

```
examples/simulated/
  README.md              this overview
  sim_helpers.R          shared helpers (documented at the top of the file)
  <dataset>/
    generate_<p>.R       seeded generator: base R + data.table
    <p>_model_prob.csv   model_prob_csv
    <p>_measured_conc.csv  conc_data_csv (same IDs, same row order)
    <p>_health.txt       birth_data_txt (tab-delimited, NA written as NA)
    <p>_truth.csv        true exposure, latent outcomes; never passed to the package
    <p>_truth_effects.csv  generating and implied effects, lambda
    README.md            data dictionary, parameters, sources, true effects
examples/run_simulated_<p>.R   example script; writes only to examples/output_simulated_<p>/
```

- **IDs.** `participant_id` is text: a dataset prefix plus 6 digits
  (`AS000001`, `NB000001`, `UR000001`, `PM000001`). geoExposeR leaves such IDs
  unchanged; purely numeric IDs up to 99999 would be zero-padded as if they
  were FIPS codes. `unit_id` is synthetic (`U0001`, `T0001`, `K0001`, `Z0001`)
  and appears only in the health file, for `(1 | unit_id)`.
- **Generator API.** `generate_<p>(n_units, mean_per_unit, seed = 20261122,
  out_dir = NULL, ...knobs)` returns the data frames, prints a calibration
  report (realized vs target, with the source of each target) and writes the
  files when `out_dir` is given. Run as a script, it writes into its own
  folder. A fixed seed gives byte-identical files.
- **`<p>_truth_effects.csv` columns:** `outcome`, `y_level` (multi-level
  outcomes only), `term` (a `cat_label` value), `scale`,
  `generating_effect`, `population_oracle`, `lambda_cc_sdlog1`,
  `lambda_cc_sdlog<calibrated>`, `lambda_all_sdlog1`,
  `lambda_all_sdlog<calibrated>`, `note`. `truth_table()` reads `term`,
  `y_level`, `generating_effect` and `population_oracle`.
- **Sizes.** Each dataset's files total about 1 MB or less, and its run script
  finishes in about 2 minutes or less with ndraws = 5.
- **Formulas** use `as.factor(ExposureLevel)`, one reference label
  (`drop_cat_label_ref`), `cat_label` with one label per probability column,
  and `(1 | unit_id)`. Binary outcomes are 0/1 integers. Multi-level outcomes
  are text with numeric prefixes (`0_normal`, `1_elevated`, ...): the package
  turns text outcomes into factors with alphabetical levels and has no
  argument to choose the reference, so the prefixes keep the intended
  reference first.
- **Confounding** runs through one unit-level variable in the health file
  (`rucc` via `rucc_col`, or `ag_high`, or `urban`). Any adjustment set that
  includes it is unbiased for the oracle, so the slower glmer and mblogit calls
  can use a smaller formula that keeps it.
- **Covariates with missing values** are numeric or integer codes entered
  with `as.factor()`; text covariates are complete. Missingness is MAR on
  complete variables.
- **Every number is labelled** [calibrated: source] or [design: reason] in the
  dataset README.

## Package behaviour the examples rely on

- **Missing measured values.** A participant without a measured value keeps
  the modeled probabilities alone (the package default). A measured 0 is a
  valid value (meanlog = log(0.1)).
- **Complete case.** Filter only the health file and keep the exposure files
  and seed. The package draws every participant's categories in
  probability-file order before merging with the health data, so the complete
  case and the full run share each overlapping participant's draws.
- **sdlog.** `default_sdlog = 1.0` is wide for compliance means; each dataset
  README states the sdlog its measured data imply, and each script compares
  the two.
- **MICE.** geoExposeR seeds the mice() call of exposure draw j with
  `seed + j - 1`, so each draw gets its own covariate imputations. By default
  (`mice_covs = NULL`), the predictors are the variables of the analysis
  model, including the outcome and `ExposureLevel`; the scripts list theirs
  explicitly. Only the first completed dataset of each mice() call is used, so
  `mice_m = 1` is enough.
- **mclogit 0.9.x** warns "Inner iterations did not coverge" on PQL steps even
  when the fit converges (20-30 times per mixed multinomial call at
  ndraws = 5). `run_call()` muffles and counts only this message.
- **Output folders.** The parent of `output_dir` must exist, and
  `<target>_pooled_results.csv` is overwritten, so each call gets its own
  folder under one root that the script creates first.
- **pop_well_col** is required but only matters when an ID has several rows
  (the nitrate movers); such rows must be in the same order in both exposure
  files.

## sim_helpers.R

Shared, stable helpers; the header of `sim_helpers.R` documents each function
and its arguments. Sourcing the file only defines functions.

- Simulation (base R + data.table): `sim_set_seed()`, `sim_ids()`,
  `sim_cluster_sizes()`, `sim_unit_share()`, `sim_rucc()`, `sim_age()`,
  `sim_race()`, `sim_latent_exposure()` (the latent truth: modeled source with
  Berkson model error, residence detail and unexplained variation, or measured
  source), `category_probs()`, `categorize()`, `sim_measured()` (sample means
  with non-detects as 0), `sim_missing_logit()`, `sim_mar_missing()`,
  `combine_probabilities()` and `aggregate_by_id()` (the package's combination
  and per-ID weighting, for generators), `attenuation_lambda()` (one category
  at a time), `attenuation_matrix()` (the leakage matrix Lambda, optionally
  with covariates and a random intercept), `calib()`, `calibration_report()`,
  `write_sim_files()`, `summarize_clusters()`.
- Analysis (needs geoExposeR loaded): `exposure_probabilities()` (the
  package's own combined probabilities, per participant), `n_used()`,
  `fit_oracle()`, `analysis_attenuation()` (Lambda for one analysis: its rows,
  covariates and, with an lmer oracle, its random intercept), `run_call()`,
  `print_call()`, `truth_table()`, `print_truth_table()`.

## Adding a dataset (checklist)

1. `examples/simulated/<dataset>/generate_<p>.R`: source `../sim_helpers.R`
   (see `generate_arsenic.R` for the locator), define `generate_<p>()`, label
   every parameter, print a calibration report, and write the files with
   `write_sim_files()` when run as a script.
2. `examples/simulated/<dataset>/README.md`: simulated-data notice, file
   table, data dictionary, generating parameters with labels, calibration
   table, true effects, lambda, sizes and run time, sources.
3. `examples/run_simulated_<p>.R`: follow `run_simulated_arsenic.R` (package
   default vs complete case, lmer, glmer, mblogit, MICE, oracle, Lambda from
   `analysis_attenuation()` and truth tables).
4. Add the dataset to this README's tables (datasets, attenuation,
   calibration summary, sizes and run times).
