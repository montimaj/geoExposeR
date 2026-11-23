# Simulated arsenic and blood-pressure cohort (`arsenic_bp`)

> **SIMULATED DATA.** Every file in this folder is synthetic and was written by
> `generate_arsenic.R`. No row describes a real person, address, well, water
> system or geographic unit, and no number comes from a real cohort. Unit codes
> (`U0001`, ...) are not FIPS codes. Each generating number below is labelled
> **[calibrated: source]** (taken from a public source) or **[design: reason]**
> (a choice made for the example). The effect sizes are illustrative.

The dataset reproduces the *structure* of a participant-level cohort analysis
of drinking-water arsenic and blood pressure (BP):

- one exposure row per participant, keyed by a character participant ID;
- modeled domestic-well arsenic category probabilities (USGS-style
  random-forest-classification categories <5, 5-10 and 10+ ug/L);
- a measured public-supply arsenic value that is sometimes missing and
  sometimes exactly 0 (every compliance sample below the reporting limit);
- the area's percentage of the population on domestic wells as the weight,
  copied to every participant in the area;
- adults aged 45+ nested in 1,100 synthetic geographic units, with continuous,
  binary and 4-level BP outcomes and covariates that are sometimes missing.

Because the data are simulated, the true exposure and the true effects are
known. `examples/run_simulated_arsenic.R` uses them to show how far
geoExposeR's pooled estimates are attenuated, and why.

## Files

| File | Passed to geoExposeR as | Rows | Size (bytes) |
|---|---|---|---|
| `arsenic_model_prob.csv` | `model_prob_csv` | 5,613 (one per participant) | 175,456 |
| `arsenic_measured_conc.csv` | `conc_data_csv` (same IDs, same order) | 5,613 | 104,943 |
| `arsenic_health.txt` | `birth_data_txt` (tab-delimited, `NA` = missing) | 5,613 | 333,847 |
| `arsenic_truth.csv` | never; scoring only | 5,613 | 390,668 |
| `arsenic_truth_effects.csv` | never; scoring only | 16 | 1,991 |
| `generate_arsenic.R` | the generator (base R + data.table) | | |

Total data: 1,006,905 bytes (0.96 MiB). All five data files are simulated.

## Data dictionary

### `arsenic_model_prob.csv` (simulated)

| Column | Type | Description |
|---|---|---|
| `participant_id` | text | `AS000001` ... (dataset prefix + 6 digits; not zero-padded by the package) |
| `p_lt5`, `p_5to10`, `p_ge10` | number | Modeled probability that the participant's domestic well is <5, 5-10, 10+ ug/L; 4 decimals, each row sums to exactly 1 |
| `row_weight` | integer | Always 1. Required as `pop_well_col`; unused, because each ID has one row |

### `arsenic_measured_conc.csv` (simulated)

| Column | Type | Description |
|---|---|---|
| `participant_id` | text | Same IDs in the same order as the probability file |
| `pws_arsenic_ugL` | number | Measured public-supply arsenic of the participant's unit (ug/L, 2 decimals). `NA` = no measurement (20% of participants); `0` = every compliance sample below 0.5 ug/L (13% of those measured). Use as `conc_raw_col` |
| `pct_domestic_well` | integer 0-100 | Percentage of the unit's population on domestic wells; the same value for everyone in the unit. Use as `pwell_col` |
| `pct_domestic_selfreport` | integer 0-100 | Optional participant-level alternative: 100 (own well) or 0 (public supply) from the participant's true source, 5% misreported; 10% unknown and set to `pct_domestic_well` |

### `arsenic_health.txt` (simulated; tab-delimited)

| Column | Type | Description |
|---|---|---|
| `participant_id` | text | Matches the exposure files (`record_id_col`) |
| `unit_id` | text | Synthetic geographic unit (`U0001`-`U1100`) for `(1 \| unit_id)` |
| `rucc` | integer 1-9 | Rural-Urban Continuum-style code; `rucc_col = "rucc"` makes `rural = rucc > 3`, the only confounder |
| `SBP`, `DBP` | integer | Measured systolic / diastolic BP (mmHg), lowered by medication when treated |
| `hypertension` | 0/1 | SBP >= 130 or DBP >= 80 or on BP medication (ACC/AHA 2017) |
| `bp_stage` | text | `0_normal` (<120 and <80), `1_elevated` (120-129 and <80), `2_stage1` (130-139 or 80-89), `3_stage2` (>=140 or >=90), from measured BP. The numeric prefixes keep `0_normal` as the reference when the package turns the text into a factor (levels sort alphabetically) |
| `bp_med` | 0/1 | On BP medication. A mediator of the exposure effect: do not adjust for it |
| `age` | integer | 45-95 |
| `female` | 0/1 | |
| `race` | text | White, Black, Hispanic, Other; complete |
| `educ` | integer 1-4 | Education level; complete |
| `income_cat` | integer 1-3 | Income category; 8.5% missing (MAR) |
| `smoking` | integer 0/1/2 | Never / former / current; 1.1% missing (MCAR) |
| `bmi` | number | kg/m2; 2.9% missing (MAR) |

### `arsenic_truth.csv` (simulated; never passed to the package)

| Column | Description |
|---|---|
| `participant_id`, `unit_id` | As above |
| `source` | The participant's true water source: `domestic` or `public` |
| `arsenic_true_ugL` | True tap-water arsenic (ug/L, 4 significant digits) |
| `cat_true` | True category, `cut(arsenic_true_ugL, c(-Inf, 5, 10, Inf), right = FALSE)`, the package's convention |
| `SBP_untreated`, `DBP_untreated` | BP before any medication effect (mmHg, 1 decimal) |
| `bmi_true`, `income_true`, `smoking_true` | Covariates before missing values were introduced |
| `p_u` | Unit's true domestic-well share (= `pct_domestic_well` / 100) |
| `unit_model_logmean` | The model's predicted domestic-well log-mean for the unit (m_u) |
| `unit_pws_true_ugL` | True geometric-mean arsenic of the unit's public supply, exp(c_u) |

### `arsenic_truth_effects.csv` (simulated; never passed to the package)

One row per outcome, outcome level and exposure term: `outcome`, `y_level`
(bp_stage only), `term`, `scale`, `generating_effect`, `population_oracle`,
`lambda_cc_sdlog1`, `lambda_cc_sdlog04`, `lambda_all_sdlog1`,
`lambda_all_sdlog04` and `note` (see the two sections below).

## How the data were generated

`generate_arsenic()` follows the water template shared by the simulated
datasets (`../sim_helpers.R`). Default seed 20261122.

1. **Units and weights.** 1,100 units [design: files near 1 MB, more than
   1,000 clusters]. Domestic-well share p_u ~ Beta(0.8, 1.5); 8% of units set to
   0 (fully public) and 2% to 1 (no public supply); rounded to whole
   percentages, so `pct_domestic_well` = 100 p_u is exactly the probability
   that a participant uses a domestic well. Participant mean 33% [design: a
   rural-enriched cohort; about 13% of the US population is self-supplied,
   Dieter et al. 2018]. `rucc` is drawn from 1-3 when p_u < 10%, 2-6 when
   10-34% and 5-9 when >= 35% [design].
2. **Participants.** 1 + NegBin(mean 4, size 1.2) per unit: 5,613
   participants, 17% of units with one participant, median 4, maximum 47
   [design].
3. **Latent truth.** Each participant's source is Bernoulli(p_u).
   - Domestic well: log C = m_u + nu_u + xi_i + eta_i, with the model's
     predicted unit log-mean m_u ~ N(log 1.5, 1.2), Berkson model error
     nu_u ~ N(0, 0.5), residence detail the model sees xi_i ~ N(0, 0.2) and
     well-to-well variation eta_i ~ N(0, 0.9). The mean and SD of m_u and the
     SDs of nu_u and eta_i were tuned (xi_i kept at its design value) so that
     the model reproduces the published test performance of the 10 ug/L model
     **[calibrated: Lombard et al. 2021]**; the first design values (log 2.0,
     1.0, 0.6 and 1.0) gave a sensitivity of only about 0.25. The domestic
     users' 10+ share,
     about 11.8%, is about 1.7 times the national 6.8% [design: a cohort drawn
     from higher-arsenic regions; DeSimone 2009].
   - Public supply: log C = c_u + eps_i, c_u ~ N(log 1.5, 1.2),
     eps_i ~ N(0, 0.35) [design: an enriched regional distribution].
4. **Modeled probabilities.** The category probabilities of
   lognormal(m_u + xi_i, sqrt(0.5^2 + 0.9^2) = 1.03) at 5 and 10 ug/L, rounded
   to 4 decimals with rows summing to 1. They are calibrated for domestic-well
   users, so the package's mixture of model and measured probabilities is
   correct in expectation; what remains is genuine uncertainty.
5. **Measured values.** The mean of 3 compliance samples exp(c_u + N(0, 0.3));
   a sample below 0.5 ug/L counts as 0 **[calibrated: 0.5 ug/L reporting limit
   used by Nigra et al. 2020]**. Missing for the whole unit with
   P = plogis(-2.9 + 3.5 p_u), and always when p_u = 1 [design]. These data
   imply a lognormal sdlog of about 0.4 for public-supply users, against the
   package default of 1.0.
6. **Covariates.** Age **[calibrated: US Census 2020 shares 29 / 31 / 24 / 16%
   for 45-54 / 55-64 / 65-74 / 75+]**, uniform within the 10-year groups and an
   exponential tail (mean 6 years, capped at 95) above 75 [design]. Female 53%,
   race 70 / 12 / 12 / 6% with unit-varying composition, education 1-4
   (10 / 27 / 28 / 35%, shifted down in rural units), income 1-3 [design].
   Smoking 52 / 34 / 14% never / former / current **[current share calibrated:
   about 3 in 20 adults aged 45-64 smoke, CDC NHIS 2022]**. BMI ~ N(28.8 + 0.8
   (rural - mean), 6.3), which gives 42% obesity **[calibrated: 42.4%, Hales et
   al. 2020]**.
7. **Outcomes** (Untreated BP; constants in `arsenic_bp_defaults()`).
   - SBP0 = 122.5 + 0.55 (age - 50) + 0.40 (age - 60)+ + 4.5 Black +
     0.6 (BMI - 28) + 2 rural - 1.0 (educ - 2.5) - 2 female 1{age < 60} + b_u +
     effect + e, with b_u ~ N(0, 4) and SD(e) = 14 + 0.14 (age - 45).
   - DBP0 = 76 - 0.20 (age - 50) - 0.20 (age - 60)+ + 2 Black + 0.3 (BMI - 28)
     + 1 rural + b'_u + effect + e', with b'_u ~ N(0, 2), SD(e') = 9 and
     corr(e, e') = 0.6.
   - Medication: bp_med ~ Bernoulli(plogis(-0.8 + 0.06 (SBP0 - 135) + 0.04
     (age - 60) + 0.4 Black)). The intercepts and age slopes were tuned to
     **[calibrated: Wright et al. 2011, NHSR 35: mean SBP 123 / 136 and DBP
     75 / 68 mmHg, treated hypertension 20.0% / 49.3% at ages 40-59 / 60+]**.
     The 4.5 mmHg for Black participants reflects the same report's 129 vs 122
     (40-59) and 141 vs 135 (60+) mmHg.
   - Measured BP = untreated - 9.1 / 5.5 mmHg when treated **[calibrated:
     standard-dose reduction, Law et al. 2003]**.
   - hypertension and bp_stage follow from measured BP and medication
     **[calibrated definitions: Whelton et al. 2018 (ACC/AHA 2017)]**.
8. **Covariate missingness.** bmi with logit -3.4 + 0.03 (age - 65); income_cat
   with logit -2.3 + 0.03 (age - 65) - 0.25 (educ - 2.5); smoking 1.5% at
   random [design]. Age and education are complete, so this is MAR.

**Confounding** runs only through `rural`: rural units have more domestic-well
users (and so a different exposure distribution), and rural adds 2 mmHg to SBP
and 1 mmHg to DBP. Any adjustment set that includes `rural` estimates the
exposure effect without bias when the exposure is known. The other covariates
add precision and give the MICE example something to impute.

## True effects

Generating effects are step functions of the TRUE category (reference <5),
applied to untreated BP: **SBP +2.0 (5-10) and +4.0 (10+) mmHg; DBP +1.0 and
+2.0 mmHg** [design: illustrative; the direction follows the meta-analytic
highest-vs-lowest hypertension OR of 1.27 (1.09-1.47), Abhyankar et al. 2012,
and the size was rounded up so that the oracle is about 2-4 standard errors
from 0 at this n].

`population_oracle` is the implied effect on the analysed outcome: one
fixed-effects fit (lm, glm or nnet::multinom) with the true category on about
500,000 simulated participants (seed 20261123), with the adjustment sets of the
example script. Treatment dilutes the effect on measured BP, and hypertension
and bp_stage are derived from BP, so their log odds ratios exist only as this
value. Standard errors are about 0.08 mmHg (SBP), 0.05 mmHg (DBP), 0.012
(hypertension log odds ratios) and 0.02 (bp_stage log odds ratios).

| Outcome | Term | Generating | Population (implied) |
|---|---|---|---|
| SBP_untreated | 5-10 / 10+ | 2.0 / 4.0 | 1.95 / 3.89 |
| SBP (measured) | 5-10 / 10+ | 2.0 / 4.0, on untreated SBP | 1.77 / 3.56 |
| DBP_untreated | 5-10 / 10+ | 1.0 / 2.0 | 1.03 / 1.95 |
| DBP (measured) | 5-10 / 10+ | 1.0 / 2.0, on untreated DBP | 0.92 / 1.75 |
| hypertension | 5-10 / 10+ | derived | log OR 0.175 / 0.344 (OR 1.19 / 1.41) |
| bp_stage 1_elevated vs 0_normal | 5-10 / 10+ | derived | log OR 0.108 / 0.253 |
| bp_stage 2_stage1 vs 0_normal | 5-10 / 10+ | derived | log OR 0.168 / 0.346 |
| bp_stage 3_stage2 vs 0_normal | 5-10 / 10+ | derived | log OR 0.280 / 0.567 |

The example fits glmer and mblogit with unit random intercepts, which estimate
conditional odds ratios. These are slightly (a few percent) further from 0 than
the marginal glm and multinom values above.

## Calibration: realized vs target

The generator prints this table every time it runs (seed 20261122):

| Quantity | Realized | Target | Label |
|---|---|---|---|
| Model at 10 ug/L, domestic users: sensitivity / specificity / accuracy (P(10+) > 0.5) | 0.332 / 0.978 / 0.903 | 0.339 / 0.982 / 0.912 | calibrated: Lombard et al. 2021 test set. Expected at large n: 0.340 / 0.978 / 0.903; accuracy is lower because 11.8% of domestic users here exceed 10 ug/L vs about 11% in that test set |
| Domestic users' true shares <5 / 5-10 / 10+ | 0.772 / 0.111 / 0.117 | 0.774 / 0.107 / 0.118 (large n) | design (DeSimone 2009: 6.8% above 10 nationally) |
| All participants' true shares | 0.812 / 0.106 / 0.082 | 0.814 / 0.104 / 0.082 (large n) | design |
| pct_domestic_well, participant mean | 33.5% | about 33% | design (Dieter et al. 2018: about 13% nationally) |
| Measured value missing (participants) | 19.9% | about 20% | design |
| Measured value exactly 0 (of measured) | 13.1% | about 13% | 0.5 ug/L limit calibrated (Nigra et al. 2020); share by design |
| Implied measured-data sdlog | 0.41 | about 0.4 | design |
| Age 45-54 / 55-64 / 65-74 / 75+ | 0.29 / 0.30 / 0.24 / 0.16 | 0.29 / 0.31 / 0.24 / 0.16 | calibrated: Census 2020 |
| Obesity (BMI >= 30) | 0.426 | 0.424 | calibrated: Hales et al. 2020 |
| Smoking never / former / current | 0.52 / 0.35 / 0.14 | 0.52 / 0.34 / 0.14 | current: calibrated, CDC NHIS 2022 |
| Missing bmi / income_cat / smoking / any | 0.029 / 0.085 / 0.011 / 0.120 | 0.03 / 0.085 / 0.015 / 0.13 | design |
| Mean SBP, 45-59 / 60+ | 123.0 / 136.4 | 123 / 136 | calibrated: Wright et al. 2011 (40-59 / 60+) |
| SBP 5th-95th percentile, 45-59 / 60+ | 98-148 / 108-167 | 100-152 / 105-177 | calibrated: Wright et al. 2011 |
| Mean DBP, 45-59 / 60+ | 75.6 / 68.5 | 75 / 68 | calibrated: Wright et al. 2011 |
| On BP medication, 45-59 / 60+ | 0.209 / 0.497 | 0.200 / 0.493 | calibrated: Wright et al. 2011 |
| Hypertension, 45-59 / 60+ | 0.593 / 0.788 | 0.545 / 0.745 | calibrated: Ostchega et al. 2020 (ages 40-59 / 60+) |
| bp_stage normal / elevated / stage 1 / stage 2 | 0.25 / 0.17 / 0.27 / 0.31 | about 0.27 / 0.18 / 0.28 / 0.27 | design |

Hypertension runs 4-5 points above the 2017-2018 prevalence: the BP means
come from the 2001-2008 report, and the younger band here starts at 45, not 40.
The SBP distribution is somewhat narrower than NHANES at 60+.

## Attenuation factor lambda

geoExposeR draws each participant's category from the combined probabilities
P. Given P the draw is independent of the true category, so for one category
indicator in a linear model the pooled coefficient is about lambda_k x (true
effect), with

    lambda_k = Cov(1{true category = k}, P_k) / [mean(P_k) (1 - mean(P_k))].

`attenuation_lambda()` in `../sim_helpers.R` computes it from the
probabilities the package itself forms (`exposure_probabilities()`); for log
odds ratios it is an approximation.

| Probabilities | 5-10 | 10+ | 10+ expected at large n |
|---|---|---|---|
| sdlog 1.0 (package default), all participants | 0.081 | 0.237 | 0.220 |
| sdlog 1.0, complete case (measured value present) | 0.086 | 0.226 | 0.227 |
| sdlog 0.4 (matches the measured data), all participants | 0.183 | 0.350 | 0.326 |
| sdlog 0.4, complete case | 0.213 | 0.368 | 0.370 |
| sdlog 1.0, complete case, `pct_domestic_selfreport` | 0.109 | 0.289 | 0.291 |

Lambda varies by about +/- 0.05 between seeds. It is small for two reasons:
the domestic-well model is about as weak as the published one (it flags only
about a third of the wells above 10 ug/L), and the weight is an area share, not
each participant's own source. It rises with a calibrated sdlog, among
participants with a measured value, and with participant-level source
information.

**Leakage between categories.** lambda_k treats each category on its own.
With two exposed categories a drawn category also picks up part of the other
category's effect: participants who are truly 5-10 often have a raised
P(10+), and the reverse. For the non-reference categories the matrix

    Lambda = [diag(pbar) - pbar pbar']^-1 Cov(P, 1{true category}),

with pbar the mean of P, gives the expected coefficients of a linear model
without covariates as Lambda %*% (true effects); its off-diagonal entries are
the leakage. In the committed sample (complete case, sdlog 1.0) the 10+
coefficient picks up 0.14 of the 5-10 effect, and the 5-10 coefficient 0.07
of the 10+ effect. The random intercept works the other way. The combined
probabilities are nearly constant within a unit (its participants share the
measured value, the area weight and most of the model's prediction), so the
differences between their draws carry almost no exposure information, and
lmer, which leans on within-unit differences more than OLS does, attenuates
further. `attenuation_matrix()` in `../sim_helpers.R` computes Lambda, with or
without covariates and a random intercept; `analysis_attenuation()` builds it
for one analysis, and the example script prints that Lambda x oracle.

**Pooled estimates vs lambda x oracle and Lambda x oracle.** Over 12
simulated cohorts (seeds 1-12 with the default settings; SBP, complete case,
full covariate set; Lambda with the covariates and the random intercept, as
the example script computes it):

| | 5-10 | 10+ |
|---|---|---|
| Participants in the category (complete case), mean | 465 | 349 |
| Oracle (true category): mean (SD; mean SE) | 2.27 (0.66; 0.86) | 3.93 (1.07; 1.00) |
| Oracle 95% intervals excluding 0 | 10 of 12 | 11 of 12 |
| lambda, sdlog 1.0 / 0.4: mean (range) | 0.094 (0.08-0.10) / 0.218 (0.18-0.23) | 0.217 (0.16-0.24) / 0.351 (0.28-0.38) |
| sdlog 1.0: lambda x oracle / Lambda x oracle | 0.21 / 0.47 | 0.86 / 1.01 |
| sdlog 1.0: exact expectation over draws | 0.36 | 0.88 |
| sdlog 1.0: geoExposeR, 5 / 40 draws | 0.32 / 0.33 | 0.86 / 0.94 |
| sdlog 1.0: SD of (estimate - Lambda x oracle), 5 / 40 draws | 0.41 / 0.18 | 0.33 / 0.30 |
| sdlog 0.4: lambda x oracle / Lambda x oracle | 0.49 / 0.81 | 1.38 / 1.53 |
| sdlog 0.4: exact expectation over draws | 0.70 | 1.32 |
| sdlog 0.4: geoExposeR, 5 / 40 draws | 0.54 / 0.65 | 1.37 / 1.35 |
| Pooled 95% intervals including 0 (both sdlogs, 5 and 40 draws) | 12 of 12 | 12 of 12 |

The pooled 5-10 estimate runs 30-55% further from 0 than lambda x oracle
(0.33 vs 0.21 mmHg at sdlog 1.0 and 0.65 vs 0.49 at sdlog 0.4, 40 draws),
because it picks up part of the larger 10+ effect. For 10+ the pooled
estimate happens to sit near lambda x oracle, because the leakage of the 5-10
effect into the 10+ coefficient (away from 0) and the random intercept's
extra attenuation (toward 0) roughly cancel: with the leakage alone (Lambda
without covariates or random intercept), the expectation would be 1.25 mmHg
at sdlog 1.0. Lambda x oracle with the covariates and the random intercept
accounts for both, but in these 12 cohorts it ran 0.08-0.18 mmHg further from
0 than the pooled means. That gap comes from the oracles: the exact
expectation of the pooled coefficient over draws, E[D'MD]^-1 E[D]'My (D the
drawn indicators, M the projection that removes the covariates after the same
random-intercept weighting, y the outcome), uses each cohort's outcome
instead of its oracle, and it stayed within 0.06 mmHg of the pooled 40-draw
means.

All pooled 95% intervals included 0, although the oracle averaged
3.9 mmHg for 10+. geoExposeR widens the intervals for exposure uncertainty,
but it does not remove the attenuation, so an interval that includes 0 here is
not evidence of no effect. The simulation is also a best case: the package's
mixing model is exactly the generating model here. Real source shares are
measured with error and service areas do not match units, so real data will
attenuate more.

## Using the data with geoExposeR

`examples/run_simulated_arsenic.R` runs the full example (35-37 s here). The
arguments shared by its calls are:

```r
perform_sensitivity_analysis(
  ndraws = 5,
  model_prob_csv = "examples/simulated/arsenic_bp/arsenic_model_prob.csv",
  conc_data_csv = "examples/simulated/arsenic_bp/arsenic_measured_conc.csv",
  birth_data_txt = "<health file>",   # all participants or the complete case
  regression_formula = paste(
    "~ as.factor(ExposureLevel) + age + female + as.factor(race) +",
    "as.factor(educ) + as.factor(income_cat) + as.factor(smoking) + bmi +",
    "rural + (1 | unit_id)"),
  output_dir = "examples/output_simulated_arsenic/<call>",  # one per call
  targets = c("SBP", "DBP"),
  id_col = "participant_id", record_id_col = "participant_id",
  prob_cols = c("p_lt5", "p_5to10", "p_ge10"), pop_well_col = "row_weight",
  conc_raw_col = "pws_arsenic_ugL", pwell_col = "pct_domestic_well",
  conc_cutoffs = c(5, 10), cat_label = c("<5", "5-10", "10+"),
  drop_cat_label_ref = "<5", rucc_col = "rucc", model_type = "mixed",
  default_sdlog = 1.0, seed = 12345, impute_vars = NULL, mice_covs = NULL
)
```

Points to note:

- **Complete case vs the package default.** Without a measured value a
  participant keeps the modeled probabilities alone (the package default).
  For a complete-case analysis, filter only the health file to participants
  with a non-missing `pws_arsenic_ugL` and keep the exposure files and seed:
  the package draws every participant's categories in probability-file order
  before merging, so both runs share each overlapping participant's draws.
- **Binary outcome:** `targets = "hypertension"`, `model_family = "binomial"`
  (0/1 integer). **Multi-category outcome:** `targets = "bp_stage"`,
  `model_family = "multinomial"` (text, made a factor; fitted with
  mclogit::mblogit). mclogit 0.9.x warns "Inner iterations did not coverge" on
  PQL steps even when the fit converges; `run_call()` counts and hides only
  that message.
- **Covariate imputation:** `impute_vars = c("bmi", "income_cat", "smoking")`,
  `mice_covs = c("age", "female", "educ", "rucc", "SBP", "ExposureLevel")`,
  `mice_m = 1`, `mice_method = "pmm"`. The imputed covariates are numeric or
  integer codes; text covariates have no missing values here. geoExposeR
  passes the same `seed` to the mice() call of every exposure draw, so when
  the data given to mice are identical in every draw, every draw gets the same
  imputed values and the covariate-imputation uncertainty is lost. Listing
  `ExposureLevel` (which differs between draws) and the outcome in
  `mice_covs` avoids this. Only the first completed dataset of each mice()
  call is used, so `mice_m = 1` is enough.
- **Do not adjust for `bp_med`**: it lies on the path from exposure to BP.
- `output_dir`: the parent folder must exist, and `<target>_pooled_results.csv`
  is overwritten, so give every call its own folder.

## Regenerating the files

From the package root:

    Rscript examples/simulated/arsenic_bp/generate_arsenic.R

This rewrites the five data files byte for byte (same seed, R >= 3.6 sampling;
`sim_set_seed()` fixes the RNG kinds) and prints the calibration report, the
lambda table and the implied population effects. It takes about 12 s, almost
all of it the 500,000-participant population check; the data alone take under
0.1 s. From R, `generate_arsenic()` returns the tables without writing
anything; its arguments expose the knobs (model error, well-to-well SD, xi SD,
measured-data sampling SD and reporting limit, missingness intercept and slope,
effect sizes, unit count, seed). `population_n_units = 0` skips the population
check.

## Sources

Checked against the publication for this README: Lombard et al. 2021; Wright
et al. 2011 (Tables 1, 2, 5 and 8); Ostchega et al. 2020; US Census 2020 age
counts. The others are as summarized in the design notes for these examples.

- US EPA (2001). Arsenic and Clarifications to Compliance and New Source
  Contaminants Monitoring; final rule. 66 FR 6976. Maximum contaminant level
  10 ug/L.
- Lombard MA et al. (2021). Machine learning models of arsenic in private wells
  throughout the conterminous United States as a tool for exposure assessment
  in human health studies. Environ Sci Technol 55(8):5012-5023.
  doi:10.1021/acs.est.0c05239. Categories <=5, >5-<=10, >10 ug/L; test-set
  performance of the 10 ug/L boosted regression tree model: accuracy 91.2%,
  sensitivity 33.9%, specificity 98.2%.
- DeSimone LA (2009). Quality of water from domestic wells in principal aquifers
  of the United States, 1991-2004. USGS Scientific Investigations Report
  2008-5227. Arsenic above 10 ug/L in 6.8% of domestic wells.
- Ayotte JD et al. (2017). Estimating the high-arsenic domestic-well population
  in the conterminous United States. Environ Sci Technol 51(21):12443-12454.
- Dieter CA et al. (2018). Estimated use of water in the United States in 2015.
  USGS Circular 1441 (and Fact Sheet 2018-3035). About 42.5 million people
  (13%) self-supplied.
- Nigra AE et al. (2020). Inequalities in public water arsenic concentrations
  in counties and community water systems across the United States, 2006-2011.
  Environ Health Perspect 128(12):127001. Limit of detection 0.5 ug/L.
- USDA Economic Research Service. Rural-Urban Continuum Codes (codes 1-3
  metropolitan).
- US Census Bureau. 2020 Census: ages 45-54 40.9 million, 55-64 43.4 million,
  65-74 33.1 million, 75+ 22.7 million.
- Wright JD, Hughes JP, Ostchega Y, Yoon SS, Nwankwo T (2011). Mean systolic and
  diastolic blood pressure in adults aged 18 and over in the United States,
  2001-2008. National Health Statistics Reports no. 35. NCHS.
- Ostchega Y, Fryar CD, Nwankwo T, Nguyen DT (2020). Hypertension prevalence
  among adults aged 18 and over: United States, 2017-2018. NCHS Data Brief
  no. 364. 54.5% at 40-59, 74.5% at 60+.
- Whelton PK et al. (2018). 2017 ACC/AHA guideline for the prevention,
  detection, evaluation, and management of high blood pressure in adults.
  Hypertension 71(6):e13-e115.
- Law MR, Wald NJ, Morris JK, Jordan RE (2003). Value of low dose combination
  treatment with blood pressure lowering drugs: analysis of 354 randomised
  trials. BMJ 326:1427. Standard-dose reduction 9.1 / 5.5 mmHg.
- Hales CM, Carroll MD, Fryar CD, Ogden CL (2020). Prevalence of obesity and
  severe obesity among adults: United States, 2017-2018. NCHS Data Brief
  no. 360. Obesity 42.4%.
- CDC. Current cigarette smoking among adults in the United States (NHIS 2022):
  about 3 in 20 adults aged 45-64.
- Abhyankar LN, Jones MR, Guallar E, Navas-Acien A (2012). Arsenic exposure and
  hypertension: a systematic review. Environ Health Perspect 120(4):494-500.
  Highest vs lowest exposure OR 1.27 (1.09-1.47).
