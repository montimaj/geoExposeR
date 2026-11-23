# Simulated uranium and kidney-function cohort (`uranium_kidney`)

> **SIMULATED DATA.** Every file in this folder is synthetic and was written by
> `generate_uranium.R`. No row describes a real person, address, well, water
> system or geographic unit, and no number comes from a real cohort. Unit codes
> (`K0001`, ...) are not FIPS codes. Each generating number below is labelled
> **[calibrated: source]** (taken from a public source) or **[design: reason]**
> (a choice made for the example). The effect sizes are illustrative.

The dataset reproduces the *structure* of a participant-level cohort analysis
of drinking-water uranium and kidney function:

- one exposure row per participant, keyed by a character participant ID;
- modeled domestic-well uranium category probabilities (<10, 10-30 and
  30+ ug/L; 30 ug/L is the EPA maximum contaminant level);
- a measured public-supply uranium value that is sometimes missing and often
  exactly 0 (all four quarterly samples below the 1 ug/L detection limit).
  This is the simulated dataset with the most measured zeros;
- the area's percentage of the population on domestic wells as the weight,
  copied to every participant in the area;
- adults aged 45+ in a rural western region with uranium-bearing aquifers,
  nested in 1,100 synthetic geographic units, with continuous, binary and
  3-level kidney outcomes and covariates that are sometimes missing.

Because the data are simulated, the true exposure and the true effects are
known. `examples/run_simulated_uranium.R` uses them to show how far
geoExposeR's pooled estimates are attenuated, and why.

## Files

| File | Passed to geoExposeR as | Rows | Size (bytes) |
|---|---|---|---|
| `uranium_model_prob.csv` | `model_prob_csv` | 5,525 (one per participant) | 167,845 |
| `uranium_measured_conc.csv` | `conc_data_csv` (same IDs, same order) | 5,525 | 87,279 |
| `uranium_health.txt` | `birth_data_txt` (tab-delimited, `NA` = missing) | 5,525 | 287,031 |
| `uranium_truth.csv` | never; scoring only | 5,525 | 418,218 |
| `uranium_truth_effects.csv` | never; scoring only | 10 | 1,362 |
| `generate_uranium.R` | the generator (base R + data.table) | | |

Total data: 961,735 bytes (0.92 MiB). All five data files are simulated.

## Data dictionary

### `uranium_model_prob.csv` (simulated)

| Column | Type | Description |
|---|---|---|
| `participant_id` | text | `UR000001` ... (dataset prefix + 6 digits; not zero-padded by the package) |
| `p_lt10`, `p_10to30`, `p_ge30` | number | Modeled probability that the participant's domestic well is <10, 10-30, 30+ ug/L; 4 decimals, each row sums to exactly 1. Very small values are written in scientific notation (`7e-04`), which the package reads as numbers |
| `row_weight` | integer | Always 1. Required as `pop_well_col`; unused, because each ID has one row |

### `uranium_measured_conc.csv` (simulated)

| Column | Type | Description |
|---|---|---|
| `participant_id` | text | Same IDs in the same order as the probability file |
| `pws_uranium_ugL` | number | Measured public-supply uranium of the participant's unit (ug/L, 2 decimals): the mean of four quarterly samples, a sample below 1 ug/L counted as 0. `NA` = no measurement (18% of participants); `0` = every sample below 1 ug/L (28% of those measured). No negative values. Use as `conc_raw_col` |
| `pct_domestic_well` | integer 0-100 | Percentage of the unit's population on domestic wells; the same value for everyone in the unit. Use as `pwell_col` |

### `uranium_health.txt` (simulated; tab-delimited)

| Column | Type | Description |
|---|---|---|
| `participant_id` | text | Matches the exposure files (`record_id_col`) |
| `unit_id` | text | Synthetic geographic unit (`K0001`-`K1100`) for `(1 \| unit_id)` |
| `rucc` | integer 1-9 | Rural-Urban Continuum-style code; `rucc_col = "rucc"` makes `rural = rucc > 3`, the only confounder |
| `eGFR` | integer | Estimated glomerular filtration rate (mL/min/1.73 m2) on the CKD-EPI 2021 (race-free) scale; 5-150 |
| `ckd` | 0/1 | Chronic kidney disease: eGFR < 60 or urine albumin-to-creatinine ratio (UACR) >= 30 mg/g (KDIGO 2012). UACR itself is only in the truth file |
| `gfr_category` | text | `0_G1` (eGFR >= 90), `1_G2` (60-89), `2_G3plus` (< 60): the KDIGO 2012 GFR categories with G3a-G5 merged. The numeric prefixes keep `0_G1` as the reference when the package turns the text into a factor (levels sort alphabetically) |
| `age` | integer | 45-95 |
| `female` | 0/1 | |
| `race` | text | White, Black, Hispanic, Other; complete |
| `diabetes` | 0/1 | Diagnosed or undiagnosed diabetes; complete |
| `hypertension` | 0/1 | Complete |
| `bmi` | number | kg/m2; 3.0% missing (MAR) |
| `smoking` | integer 0/1/2 | Never / former / current; 1.5% missing (MCAR) |
| `income_cat` | integer 1-3 | Income category; 8.7% missing (MAR) |

### `uranium_truth.csv` (simulated; never passed to the package)

| Column | Description |
|---|---|
| `participant_id`, `unit_id` | As above |
| `source` | The participant's true water source: `domestic` or `public` |
| `uranium_true_ugL` | True tap-water uranium (ug/L, 4 significant digits) |
| `cat_true` | True category, `cut(uranium_true_ugL, c(-Inf, 10, 30, Inf), right = FALSE)`, the package's convention |
| `eGFR_noexp` | eGFR the participant would have without the uranium effect (the same draw before the exposure shift; truncated to 5-150, 1 decimal) |
| `log_uacr`, `uacr` | Latent urine albumin-to-creatinine ratio: natural log (3 decimals) and mg/g (3 significant digits). `ckd` uses `uacr` |
| `bmi_true`, `income_true`, `smoking_true` | Covariates before missing values were introduced |
| `p_u` | Unit's true domestic-well share (= `pct_domestic_well` / 100) |
| `unit_model_logmean` | The model's predicted domestic-well log-mean for the unit (m_u) |
| `unit_pws_true_ugL` | True geometric-mean uranium of the unit's public supply, exp(c_u) |

### `uranium_truth_effects.csv` (simulated; never passed to the package)

One row per outcome, outcome level and exposure term: `outcome`, `y_level`
(gfr_category only), `term`, `scale`, `generating_effect`,
`population_oracle`, `lambda_cc_sdlog1`, `lambda_cc_sdlog04`,
`lambda_all_sdlog1`, `lambda_all_sdlog04` and `note` (see the sections on
true effects and lambda below). `log_uacr` rows describe the latent UACR,
which is not in the health file.

## How the data were generated

`generate_uranium()` follows the water template shared by the simulated
datasets (`../sim_helpers.R`). Default seed 20261122.

1. **Units and weights.** 1,100 units [design: files near 1 MB, more than
   1,000 clusters]. Domestic-well share p_u ~ Beta(0.9, 1.4); 6% of units set
   to 0 (fully public) and 2% to 1 (no public supply); rounded to whole
   percentages, so `pct_domestic_well` = 100 p_u is exactly the probability
   that a participant uses a domestic well. Participant mean 37% (38% expected)
   [design: a rural western cohort; about 13% of the US population is
   self-supplied, Dieter et al. 2018]. `rucc` is drawn from 1-3 when p_u < 10%,
   2-6 when 10-34% and 5-9 when >= 35% [design].
2. **Participants.** 1 + NegBin(mean 4, size 1.2) per unit: 5,525
   participants, 17% of units with one participant, median 4, maximum 47
   [design].
3. **Latent truth.** Each participant's source is Bernoulli(p_u).
   - Domestic well: log C = m_u + nu_u + xi_i + eta_i, with the model's
     predicted unit log-mean m_u ~ N(log 4, 1.2), Berkson model error
     nu_u ~ N(0, 0.4), residence detail the model sees xi_i ~ N(0, 0.15) and
     well-to-well variation eta_i ~ N(0, 0.7) [design: no published benchmark
     of a national domestic-well uranium model was used]. With these values the
     model flags about 4 in 10 of the wells above 30 ug/L (specificity 0.98).
     Domestic users' expected true shares are 73.6 / 18.1 / 8.3% (<10 / 10-30 /
     30+) [design: a cohort drawn from uranium-bearing aquifers].
   - Public supply: log C = c_u + eps_i, c_u ~ N(log 1.6, 1.4),
     eps_i ~ N(0, 0.3). The mean and SD of c_u were tuned (from the design
     value log 1.5) so that the measured values reproduce three national
     figures **[calibrated: Ravalli et al. 2022: mean community-water-system
     uranium 4.37 ug/L, 2.1% of systems above 30 ug/L, 63.1% of records
     detectable]**.
4. **Modeled probabilities.** The category probabilities of
   lognormal(m_u + xi_i, sqrt(0.4^2 + 0.7^2) = 0.81) at 10 and 30 ug/L, rounded
   to 4 decimals with rows summing to 1. They are calibrated for domestic-well
   users, so the package's mixture of model and measured probabilities is
   correct in expectation; what remains is genuine uncertainty.
5. **Measured values.** The mean of 4 quarterly samples exp(c_u + N(0, 0.3))
   **[calibrated: initial monitoring is four consecutive quarterly samples,
   and compliance is judged on their running annual average, 40 CFR 141.26]**;
   a sample below 1 ug/L counts as 0 **[calibrated: the EPA detection limit for
   uranium, 1 ug/L, 40 CFR 141.25(c)]**. Missing for the whole unit with
   P = plogis(-3.2 + 3.5 p_u), and always when p_u = 1 [design]. A unit whose
   four samples are all below 1 ug/L has an exact 0: 28% of measured
   participants. These data imply a lognormal sdlog of about 0.4 for
   public-supply users, against the package default of 1.0.
6. **Covariates.** Age **[calibrated: US Census 2020 shares 29 / 31 / 24 / 16%
   for 45-54 / 55-64 / 65-74 / 75+]**, uniform within the 10-year groups and an
   exponential tail (mean 6 years, capped at 95) above 75 [design]. Female 53%;
   race 70 / 3 / 20 / 7% White / Black / Hispanic / Other with unit-varying
   composition [design: a rural western population]; income 1-3 =
   round(2 + N(0, 0.8) - 0.3 rural), limited to 1-3 [design]. Smoking
   52 / 34 / 14% never / former / current **[current share calibrated: about 3
   in 20 adults aged 45-64 smoke, CDC NHIS 2022]**. BMI ~ N(28.8 + 0.8
   (rural - mean), 6.3), which gives 42-43% obesity **[calibrated: 42.4%, Hales
   et al. 2020]**.
   - Diabetes: logit P = -1.21 + 0.031 (age - 65) + 0.07 (BMI - 28.8).
     Hypertension: logit P = 0.59 + 0.051 (age - 60) + 0.05 (BMI - 28.8). The
     BMI slopes are a design choice; the intercepts and age slopes were tuned
     on 600,000 simulated participants to **[calibrated: total diabetes 18.9%
     at 45-64 and 29.2% at 65+, CDC National Diabetes Statistics Report
     (NHANES 2017-March 2020); hypertension 54.5% at 40-59 and 74.5% at 60+,
     Ostchega et al. 2020]**.
7. **Outcomes** (constants in `uranium_kidney_defaults()`).
   - eGFR (mL/min/1.73 m2, CKD-EPI 2021 scale) = 103.3 - 0.85 (age - 45)
     - 5 diabetes - 3 hypertension + 1.5 female - 1.5 rural + b_u + effect + e,
     with b_u ~ N(0, 3) and e ~ N(0, 14); truncated to 5-150 and rounded to
     whole units [design, except the intercept, below].
   - Latent log UACR (mg/g) = 1.73 + 0.015 (age - 60) + 0.9 diabetes
     + 0.4 hypertension + b'_u + effect + e', with b'_u ~ N(0, 0.15) and
     e' ~ N(0, 1.0) [design, except the intercept]. The median UACR without
     diabetes or hypertension is about 5.6 mg/g.
   - ckd = eGFR < 60 or UACR >= 30 mg/g **[calibrated definition: KDIGO
     2012]**. The eGFR and UACR intercepts (103.3 and 1.73; the design values
     were 101 and log 9) were tuned together so that CKD prevalence matches
     **[calibrated: 13% at 45-64 and 34% at 65+, CDC, Chronic Kidney Disease
     in the United States, 2023 (NHANES August 2021-August 2023, CKD-EPI
     without race)]**. The split between low eGFR and albuminuria is a design
     result: eGFR < 60 in 1.9% / 17.4% and UACR >= 30 in 11.5% / 21.8% at
     45-64 / 65+ (expected at large n).
   - gfr_category from eGFR **[calibrated categories: KDIGO 2012 G1 >= 90,
     G2 60-89, G3a-G5 < 60]**.
8. **Covariate missingness.** bmi with logit -3.4 + 0.03 (age - 65);
   income_cat with logit -2.3 + 0.03 (age - 65); smoking 1.5% at random
   [design]. Age is complete, so this is MAR.

**Confounding** runs only through `rural`: rural units have more domestic-well
users (and so a different exposure distribution), and rural lowers eGFR by
1.5 mL/min/1.73 m2. Any adjustment set that includes `rural` estimates the
exposure effect without bias when the exposure is known. Diabetes and
hypertension lower eGFR and raise UACR but are unrelated to uranium here, so
adjusting for them only adds precision. (In real data, consider whether they
could lie on the path from exposure to kidney function.) BMI acts only through
diabetes and hypertension, and smoking and income_cat have no effect on the
kidney outcomes [design: they give the MICE example something to impute].

## True effects

Generating effects are step functions of the TRUE category (reference <10):
**eGFR -2 (10-30) and -4 (30+) mL/min/1.73 m2; log UACR +0.10 and +0.20
(UACR about 10.5% and 22% higher)** [design: illustrative. Human studies of
uranium in drinking water report mainly proximal-tubule effects: urinary
glucose and beta-2-microglobulin (Zamora et al. 1998) and calcium fractional
excretion (Kurttio et al. 2002), without effects on creatinine-based markers;
an effect on GFR is not established. The sizes were chosen so that the 30+
oracle is about 3 standard errors from 0 at this n (the 10-30 oracle about
2.5)].

`population_oracle` is the implied effect on the analysed outcome: one
fixed-effects fit (lm, glm or nnet::multinom) with the true category on about
500,000 simulated participants (seed 20261123), with the adjustment sets of the
example script (the full set for eGFR and log UACR, the reduced set for ckd
and gfr_category). ckd and gfr_category are derived from eGFR and UACR, so
their log odds ratios exist only as this value.

| Outcome | Term | Generating | Population (implied) | SE |
|---|---|---|---|---|
| eGFR | 10-30 / 30+ | -2.0 / -4.0 | -1.97 / -4.02 | 0.06 / 0.10 |
| log UACR (latent; truth file) | 10-30 / 30+ | 0.10 / 0.20 | 0.098 / 0.198 | 0.004 / 0.007 |
| ckd | 10-30 / 30+ | derived | log OR 0.228 / 0.437 (OR 1.26 / 1.55) | 0.011 / 0.017 |
| gfr_category 1_G2 vs 0_G1 | 10-30 / 30+ | derived | log OR 0.217 / 0.429 | 0.010 / 0.017 |
| gfr_category 2_G3plus vs 0_G1 | 10-30 / 30+ | derived | log OR 0.454 / 0.891 | 0.019 / 0.028 |

The example fits glmer and mblogit with unit random intercepts, which estimate
conditional odds ratios. These are slightly further from 0 than the marginal
glm and multinom values above.

## Calibration: realized vs target

The generator prints this table every time it runs (seed 20261122). "Expected"
values come from runs of 500,000-1,000,000 simulated participants.

| Quantity | Realized | Target | Label |
|---|---|---|---|
| Measured value, mean over units (non-detects as 0) | 4.22 ug/L | 4.37 ug/L (expected here 4.3) | calibrated: Ravalli et al. 2022 |
| Measured value above 30 ug/L (share of units) | 0.018 | 0.021 (expected here 0.020) | calibrated: Ravalli et al. 2022 |
| Quarterly samples below 1 ug/L | 0.356 | 0.369 (63.1% detectable; expected here 0.372) | calibrated: Ravalli et al. 2022; 1 ug/L detection limit, 40 CFR 141.25(c) |
| Measured value missing (participants) | 0.184 | about 0.18 | design |
| Measured value exactly 0 (of measured) | 0.277 | about 0.29 (expected) | design: follows from the public supply and the 1 ug/L limit |
| Implied measured-data sdlog | 0.39 | about 0.4 | design |
| Model at 30 ug/L, domestic users: sensitivity / specificity / accuracy (P(30+) > 0.5) | 0.409 / 0.981 / 0.925 | 0.405 / 0.984 / 0.936 (expected) | design: no published benchmark used |
| Domestic users' true shares <10 / 10-30 / 30+ | 0.721 / 0.182 / 0.097 | 0.736 / 0.181 / 0.083 (expected) | design |
| All participants' true shares | 0.826 / 0.126 / 0.048 | 0.837 / 0.119 / 0.044 (expected) | design |
| pct_domestic_well, participant mean | 36.7% | about 38% | design (Dieter et al. 2018: about 13% nationally) |
| Age 45-54 / 55-64 / 65-74 / 75+ | 0.29 / 0.32 / 0.24 / 0.16 | 0.29 / 0.31 / 0.24 / 0.16 | calibrated: Census 2020 |
| Obesity (BMI >= 30) | 0.431 | 0.424 | calibrated: Hales et al. 2020 |
| Smoking never / former / current | 0.52 / 0.34 / 0.14 | 0.52 / 0.34 / 0.14 | current: calibrated, CDC NHIS 2022 |
| Missing bmi / income_cat / smoking / any | 0.030 / 0.087 / 0.015 / 0.127 | 0.03 / 0.09 / 0.015 / 0.13 | design |
| Diabetes, 45-64 / 65+ | 0.192 / 0.297 | 0.189 / 0.292 | calibrated: CDC National Diabetes Statistics Report |
| Hypertension, 45-59 / 60+ | 0.532 / 0.736 | 0.545 / 0.745 | calibrated: Ostchega et al. 2020 (ages 40-59 / 60+) |
| CKD, 45-64 / 65+ | 0.122 / 0.355 | 0.13 / 0.34 | calibrated: CDC 2023 |
| Mean eGFR, 45-64 / 65+ | 91.8 / 74.2 | 91.8 / 74.4 (expected) | design |
| eGFR < 60, 45-64 / 65+ | 0.017 / 0.183 | 0.019 / 0.174 (expected) | design |
| UACR >= 30 mg/g, 45-64 / 65+ | 0.108 / 0.223 | 0.115 / 0.218 (expected) | design |
| gfr_category G1 / G2 / G3+ | 0.407 / 0.511 / 0.082 | 0.402 / 0.517 / 0.081 (expected) | design; KDIGO 2012 categories |

At large n (1,000,000 participants) the generator reproduces the calibrated
shares to within 0.005 (CKD 13.0% / 34.2%; diabetes 18.8% / 29.2%;
hypertension 54.6% / 74.5%; samples below 1 ug/L 37.2%; systems above 30 ug/L
2.0%), and the measured mean is 4.31 ug/L against 4.37. A lognormal spread of
system means cannot match all three public-supply figures exactly; the tuned
values balance them. The committed sample differs by sampling error.

## Measured zeros

1,246 of the 4,506 participants with a measured value (27.7%) have a measured
0: all four quarterly samples were below the 1 ug/L detection limit.
geoExposeR 1.2.0 converts a 0 to meanlog = log(0 + 0.1), so the measured
source puts essentially all its probability below 10 ug/L, and the
participant's probabilities combine the modeled and measured sources like
anyone else's. geoExposeR 1.1.0 treated a measured 0 as missing, so these
participants fell back on the modeled domestic-well probabilities alone. For
example, `UR000210` (66% of the unit on domestic wells, measured 0 ug/L) has
combined probabilities 0.368 / 0.209 / 0.423 at sdlog 0.4, but 0.042 / 0.316 /
0.642 when the 0 is discarded. Discarding the zeros lowers lambda (complete
case, sdlog 0.4) from 0.294 / 0.285 to 0.230 / 0.225 in the committed sample,
and from 0.270 / 0.305 to 0.207 / 0.242 at large n. Call C of the example
script reproduces the 1.1.0 behaviour with a copy of the concentration file in
which every 0 is `NA`.

## Attenuation factor lambda, and leakage between categories

geoExposeR draws each participant's category from the combined probabilities
P. Given P the draw is independent of the true category, so for one category
indicator in a linear model the pooled coefficient is about lambda_k x (true
effect), with

    lambda_k = Cov(1{true category = k}, P_k) / [mean(P_k) (1 - mean(P_k))].

`attenuation_lambda()` in `../sim_helpers.R` computes it from the
probabilities the package itself forms (`exposure_probabilities()`); for log
odds ratios it is an approximation.

| Probabilities | 10-30 | 30+ | 10-30 / 30+ expected at large n |
|---|---|---|---|
| sdlog 1.0 (package default), all participants | 0.159 | 0.216 | 0.151 / 0.216 |
| sdlog 1.0, complete case (measured value present) | 0.166 | 0.188 | 0.155 / 0.206 |
| sdlog 0.4 (matches the measured data), all participants | 0.257 | 0.293 | 0.238 / 0.288 |
| sdlog 0.4, complete case | 0.294 | 0.285 | 0.270 / 0.305 |
| sdlog 1.0, complete case, zeros as missing (1.1.0) | 0.126 | 0.163 | 0.118 / 0.177 |
| sdlog 0.4, complete case, zeros as missing (1.1.0) | 0.230 | 0.225 | 0.207 / 0.242 |

Lambda varies by about +/- 0.06 between seeds. It is small because the
domestic-well model is weak (it flags about 4 in 10 of the wells above
30 ug/L) and the weight is an area share, not each participant's own source.
It rises with a calibrated sdlog and falls when measured zeros are discarded.

**Leakage between categories.** lambda_k treats each category on its own.
With two non-reference categories a drawn category also picks up part of the
other category's effect: participants who are truly 10-30 often have a raised
P(30+) (domestic-well users in high-uranium units), so the drawn 30+ indicator
is partly a 10-30 indicator. For the non-reference categories the matrix

    Lambda = [diag(pbar) - pbar pbar']^-1 Cov(P, 1{true category}),

with pbar the mean of P, gives the expected coefficients as Lambda %*% (true
effects). Its diagonal is close to lambda_k; the off-diagonal entry
Lambda["30+", "10-30"] is the share of the 10-30 effect that the 30+
coefficient picks up: 0.19 here (complete case, sdlog 0.4; 0.24 at sdlog 1.0)
and 0.06 in the other direction. Because the effects are monotone, the leakage
moves both pooled estimates further from 0 than lambda x effect: with the true
effects -2 / -4, Lambda %*% effects is -0.81 / -1.64 at large n, against
lambda x effect of -0.54 / -1.22. `attenuation_matrix()` in
`../sim_helpers.R` computes Lambda. The example script uses
`analysis_attenuation()`, which builds Lambda for each analysis with its
covariates and, for lmer, its random intercept. The random intercept works
against the leakage: the combined probabilities are nearly constant within a
unit, so the differences between its participants' draws carry almost no
exposure information, and lmer attenuates a little more than OLS. The truth
tables print that Lambda x oracle, and a further table puts it next to
lambda x oracle and the no-covariate Lambda x oracle.

**Pooled estimates vs lambda x oracle and Lambda x oracle.** Over 12
simulated cohorts (seeds 1-12 with the default settings; eGFR, complete case,
full covariate set; "with covariates" is Lambda with the covariates and the
random intercept, as the example script computes it):

| | 10-30 | 30+ |
|---|---|---|
| Participants in the category (complete case), mean | 513 | 182 |
| Oracle (true category): mean (SD; mean SE) | -1.84 (1.16; 0.75) | -4.11 (1.23; 1.21) |
| Oracle 95% intervals excluding 0 | 6 of 12 | 12 of 12 |
| lambda, sdlog 0.4 / 1.0: mean (range) | 0.282 (0.25-0.32) / 0.162 (0.15-0.18) | 0.305 (0.24-0.37) / 0.204 (0.15-0.26) |
| sdlog 0.4: lambda x oracle | -0.52 | -1.24 |
| sdlog 0.4: Lambda x oracle, no covariates / with covariates | -0.78 / -0.69 | -1.64 / -1.44 |
| sdlog 0.4: exact expectation over draws | -0.81 | -1.54 |
| sdlog 0.4: geoExposeR, 5 draws / 40 draws | -0.87 / -0.83 | -1.64 / -1.63 |
| sdlog 0.4: SD of (estimate - Lambda x oracle with covariates), 5 / 40 draws | 0.29 / 0.27 | 0.60 / 0.34 |
| sdlog 1.0: Lambda x oracle, no covariates / with covariates; geoExposeR, 40 draws | -0.55 / -0.48; -0.58 | -1.29 / -1.12; -1.28 |
| sdlog 0.4, zeros as missing: the same | -0.64 / -0.57; -0.73 | -1.27 / -1.14; -1.36 |
| sdlog 0.4, all participants: the same | -0.78 / -0.68; -0.77 | -1.61 / -1.41; -1.45 |
| Pooled 95% intervals including 0 (sdlog 0.4, 40 draws) | 12 of 12 | 11 of 12 |

In these 12 cohorts the no-covariate Lambda x oracle happens to land closer
to the pooled means in 7 of the 8 comparisons, while Lambda x oracle with the
covariates and the random intercept, the script's value, is 0.03-0.22 closer
to 0 than them (in the arsenic example it runs further from 0). Both scale
each cohort's oracle, so both carry its sampling error. A larger check on 40
simulated cohorts
(seeds 1-40; complete case, sdlog 0.4, 40 draws) also computed the exact
expectation of the pooled coefficient over draws, E[D'MD]^-1 E[D]'My (D the
drawn indicators, M the projection that removes the covariates, y the
outcome), which uses each cohort's outcome instead of its oracle:

| 40 cohorts, sdlog 0.4 | 10-30 | 30+ |
|---|---|---|
| geoExposeR, 40 draws | -0.66 | -1.47 |
| Exact expectation, with lmer's random-intercept weighting (GLS) / without it (OLS) | -0.67 / -0.76 | -1.37 / -1.54 |
| Lambda x oracle, with covariates / no covariates | -0.63 / -0.72 | -1.32 / -1.52 |
| lambda x oracle | -0.47 | -1.15 |

lmer follows the GLS expectation for 10-30; for 30+ it lands between the GLS
and OLS expectations (the standard error of each difference from the pooled
mean is 0.02-0.03). Per cohort, Lambda x oracle with covariates differed from
the GLS expectation with an SD of 0.31 (10-30) and 0.48 (30+): it inherits
the oracle's sampling error, and the pooled estimate has its own.
lambda x oracle, which leaves out the leakage, was 0.19 and 0.31 too close
to 0. In the arsenic example (see that README) the leakage and the random
intercept's extra attenuation roughly cancel for 10+: over 12 cohorts (40
draws) the pooled SBP 10+ estimate (0.94 mmHg) sits below the no-covariate
Lambda x oracle (1.25) and near lambda x oracle (0.86).

The oracle averaged -4.1 for 30+ and every oracle interval excluded 0, yet 11
of the 12 pooled intervals included 0. geoExposeR widens the intervals for
exposure uncertainty, but it does not remove the attenuation, so an interval
that includes 0 here is not evidence of no effect. The simulation is also a
best case: the package's mixing model is exactly the generating model here.
Real source shares are measured with error and service areas do not match
units, so real data will attenuate more.

In the committed sample the oracle for 30+ is -2.57 [-4.92, -0.22], a draw
about 1.2 standard errors short of the true -4 (the 12-cohort range of the
oracle is -7.1 to -2.4).

## Using the data with geoExposeR

`examples/run_simulated_uranium.R` runs the full example (about 20 s here).
The arguments shared by its calls are:

```r
perform_sensitivity_analysis(
  ndraws = 5,
  model_prob_csv = "examples/simulated/uranium_kidney/uranium_model_prob.csv",
  conc_data_csv = "examples/simulated/uranium_kidney/uranium_measured_conc.csv",
  birth_data_txt = "<health file>",   # all participants or the complete case
  regression_formula = paste(
    "~ as.factor(ExposureLevel) + age + female + as.factor(race) + diabetes +",
    "hypertension + bmi + as.factor(smoking) + as.factor(income_cat) + rural +",
    "(1 | unit_id)"),
  output_dir = "examples/output_simulated_uranium/<call>",  # one per call
  targets = "eGFR",
  id_col = "participant_id", record_id_col = "participant_id",
  prob_cols = c("p_lt10", "p_10to30", "p_ge30"), pop_well_col = "row_weight",
  conc_raw_col = "pws_uranium_ugL", pwell_col = "pct_domestic_well",
  conc_cutoffs = c(10, 30), cat_label = c("<10", "10-30", "30+"),
  drop_cat_label_ref = "<10", rucc_col = "rucc", model_type = "mixed",
  default_sdlog = 0.4, seed = 12345, impute_vars = NULL, mice_covs = NULL
)
```

Points to note:

- **Measured zeros are data.** Keep them as 0: a 0 here means every quarterly
  sample was below the detection limit. Do not recode them to `NA` (that is
  what 1.1.0 effectively did; call C shows the cost).
- **Complete case vs the package default.** Without a measured value a
  participant keeps the modeled probabilities alone (the package default).
  For a complete-case analysis, filter only the health file to participants
  with a non-missing `pws_uranium_ugL` (a 0 counts as measured) and keep the
  exposure files and seed: the package draws every participant's categories in
  probability-file order before merging, so both runs share each overlapping
  participant's draws.
- **sdlog.** The measured values are means of four samples and imply an sdlog
  of about 0.4. The package default of 1.0 spreads a public system measured
  at 8 ug/L over the upper categories (about a 10% chance of 30+), which lowers
  lambda (call G).
- **Binary outcome:** `targets = "ckd"`, `model_family = "binomial"` (0/1
  integer). **Multi-category outcome:** `targets = "gfr_category"`,
  `model_family = "multinomial"` (text, made a factor; fitted with
  mclogit::mblogit). mclogit 0.9.x warns "Inner iterations did not coverge" on
  PQL steps even when the fit converges; `run_call()` counts and hides only
  that message. The example fits both with a smaller formula
  (`~ as.factor(ExposureLevel) + age + female + diabetes + rural +
  (1 | unit_id)`) that keeps the confounder.
- **Covariate imputation:** `impute_vars = c("bmi", "smoking", "income_cat")`,
  `mice_covs = c("age", "female", "diabetes", "eGFR", "ExposureLevel")`,
  `mice_m = 1`, `mice_method = "pmm"`. The imputed covariates are numeric or
  integer codes; text covariates have no missing values here. geoExposeR
  passes the same `seed` to the mice() call of every exposure draw, so when
  the data given to mice are identical in every draw, every draw gets the same
  imputed values and the covariate-imputation uncertainty is lost. Listing
  `ExposureLevel` (which differs between draws) and the outcome in
  `mice_covs` avoids this. Only the first completed dataset of each mice()
  call is used, so `mice_m = 1` is enough.
- `output_dir`: the parent folder must exist, and `<target>_pooled_results.csv`
  is overwritten, so give every call its own folder.

## Regenerating the files

From the package root:

    Rscript examples/simulated/uranium_kidney/generate_uranium.R

This rewrites the five data files byte for byte (same seed, R >= 3.6 sampling;
`sim_set_seed()` fixes the RNG kinds) and prints the calibration report, the
lambda table and the implied population effects. It takes about 8 s, almost
all of it the 500,000-participant population check; the data alone take about
0.2 s. From R, `generate_uranium()` returns the tables without writing
anything; its arguments expose the knobs (model error, well-to-well SD, xi SD,
public-supply distribution, number of samples, sampling SD and detection
limit, missingness intercept and slope, effect sizes, unit count, seed), and
`kidney = list(...)` overrides the outcome constants. `population_n_units = 0`
skips the population check.

## Sources

Checked against the publication or official page for this README: Ravalli et
al. 2022 (abstract); CDC, Chronic Kidney Disease in the United States (page
updated March 2026); the CDC National Diabetes Statistics Report table of total
diabetes by age; Ostchega et al. 2020; 40 CFR 141.25(c) and 141.26; Kurttio et
al. 2002 and Zamora et al. 1998 (abstracts and reviews). The others are as
summarized in the design notes for these examples and in the arsenic README.

- US EPA (2000). National Primary Drinking Water Regulations; Radionuclides;
  final rule. 65 FR 76708. Uranium maximum contaminant level 30 ug/L.
- 40 CFR 141.25(c), Table B: detection limit for uranium 1 ug/L (added by the
  2004 corrections rule, 69 FR 38850). 40 CFR 141.26: initial monitoring by
  four consecutive quarterly samples; compliance on the running annual
  average.
- Ravalli F, et al. (2022). Sociodemographic inequalities in uranium and other
  metals in community water systems across the USA, 2006-11: a cross-sectional
  study. Lancet Planet Health 6(4):e320-e330.
  doi:10.1016/S2542-5196(22)00043-2. 14,503 community water systems with
  uranium records (2000-2011): nationwide mean 4.37 ug/L, 2.1% above the MCL,
  63.1% of records detectable.
- DeSimone LA (2009). Quality of water from domestic wells in principal aquifers
  of the United States, 1991-2004. USGS Scientific Investigations Report
  2008-5227. Uranium is among the naturally occurring contaminants found above
  human-health benchmarks in domestic wells.
- Dieter CA et al. (2018). Estimated use of water in the United States in 2015.
  USGS Circular 1441. About 13% of the population self-supplied.
- USDA Economic Research Service. Rural-Urban Continuum Codes (codes 1-3
  metropolitan).
- US Census Bureau. 2020 Census: ages 45-54 40.9 million, 55-64 43.4 million,
  65-74 33.1 million, 75+ 22.7 million.
- Centers for Disease Control and Prevention. Chronic Kidney Disease in the
  United States, 2023 (NHANES August 2021-August 2023; CKD-EPI equation
  without race; stages 1-4): CKD in 14% of adults; 6% / 13% / 34% at ages
  18-44 / 45-64 / 65+.
- Inker LA et al. (2021). New creatinine- and cystatin C-based equations to
  estimate GFR without race. N Engl J Med 385:1737-1749 (CKD-EPI 2021).
- Kidney Disease: Improving Global Outcomes (KDIGO) CKD Work Group (2013).
  KDIGO 2012 clinical practice guideline for the evaluation and management of
  chronic kidney disease. Kidney Int Suppl 3(1):1-150. GFR categories G1-G5;
  albuminuria category A2 from 30 mg/g.
- Centers for Disease Control and Prevention. National Diabetes Statistics
  Report (NHANES 2017-March 2020): total (diagnosed and undiagnosed) diabetes
  18.9% at 45-64 and 29.2% at 65+.
- Ostchega Y, Fryar CD, Nwankwo T, Nguyen DT (2020). Hypertension prevalence
  among adults aged 18 and over: United States, 2017-2018. NCHS Data Brief
  no. 364. 54.5% at 40-59, 74.5% at 60+.
- Hales CM, Carroll MD, Fryar CD, Ogden CL (2020). Prevalence of obesity and
  severe obesity among adults: United States, 2017-2018. NCHS Data Brief
  no. 360. Obesity 42.4%.
- CDC. Current cigarette smoking among adults in the United States (NHIS 2022):
  about 3 in 20 adults aged 45-64.
- Zamora ML et al. (1998). Chronic ingestion of uranium in drinking water: a
  study of kidney bioeffects in humans. Toxicol Sci 43(1):68-77.
- Kurttio P et al. (2002). Renal effects of uranium in drinking water. Environ
  Health Perspect 110(4):337-342. Uranium in drinking water was associated
  with calcium fractional excretion, a proximal-tubule marker, but not with
  phosphate or glucose excretion.
