# Simulated nitrate and birth-outcome cohort (`nitrate_birth`)

> **SIMULATED DATA.** Every file in this folder is synthetic and was written by
> `generate_nitrate.R`. No row describes a real person, birth, address, well,
> water system or geographic unit, and no number comes from a real cohort.
> Unit codes (`T0001`, ...) are not census tract or FIPS codes. Each
> generating number below is labelled **[calibrated: source]** (taken from a
> public source) or **[design: reason]** (a choice made for the example). The
> effect sizes are illustrative.

The dataset reproduces the *structure* of a participant-level birth-cohort
analysis of tap-water nitrate with residential histories:

- one exposure row per **address**: a mother who moved during pregnancy has
  two rows with the same participant ID, adjacent and in the same order in
  both exposure files, and `days_at_address` gives the days she lived at each;
- modeled domestic-well nitrate category probabilities (<5, 5-10 and 10+ mg/L
  as N), the same for every address in a unit (a tract-level model value);
- a measured public-supply nitrate value (the mean of quarterly compliance
  samples) that is sometimes missing and occasionally exactly 0;
- the unit's percentage of the population on domestic wells as the weight, on
  every address row;
- singleton births nested in 1,100 synthetic tract-like units by the address
  at delivery, with birth weight (continuous), preterm birth (0/1) and a
  3-level gestational-age category, and covariates that are sometimes missing.

Most births here are on a public supply with a measured value, unlike the
arsenic example, where many participants rely on the domestic-well model.
Because the data are simulated, the true exposure and the true effects are
known. `examples/run_simulated_nitrate.R` uses them to show how far
geoExposeR's pooled estimates are attenuated, and why.

## Files

| File | Passed to geoExposeR as | Rows | Size (bytes) |
|---|---|---|---|
| `nitrate_model_prob.csv` | `model_prob_csv` | 6,434 (one per address; 862 births have two) | 216,316 |
| `nitrate_measured_conc.csv` | `conc_data_csv` (same rows, same order) | 6,434 | 103,142 |
| `nitrate_health.txt` | `birth_data_txt` (tab-delimited, `NA` = missing) | 5,572 (one per birth) | 314,539 |
| `nitrate_truth.csv` | never; scoring only | 5,572 | 151,526 |
| `nitrate_truth_rows.csv` | never; scoring only | 6,434 | 220,540 |
| `nitrate_truth_effects.csv` | never; scoring only | 10 | 1,539 |
| `generate_nitrate.R` | the generator (base R + data.table) | | |

Total data: 1,007,602 bytes (0.96 MiB). All six data files are simulated.

## Data dictionary

### `nitrate_model_prob.csv` (simulated)

| Column | Type | Description |
|---|---|---|
| `participant_id` | text | `NB000001` ... (dataset prefix + 6 digits; not zero-padded by the package). A mover's two rows are adjacent, first address first |
| `p_lt5`, `p_5to10`, `p_ge10` | number | Modeled probability that a domestic well at the address is <5, 5-10, 10+ mg/L as N; 4 decimals, each row sums to exactly 1; the same for every address in a unit |
| `days_at_address` | integer | Days of a nominal 280-day pregnancy spent at the address: 280 without a move; for a mover, the day of the move (40-240) at the first address and the rest at the second. Use as `pop_well_col` |

### `nitrate_measured_conc.csv` (simulated)

| Column | Type | Description |
|---|---|---|
| `participant_id` | text | Same IDs in the same row order as the probability file. The package pairs the files row by row and refuses to reorder repeated IDs, so the order matters |
| `pws_nitrate_mgL_N` | number | Measured public-supply nitrate of the address's unit (mg/L as N, 2 decimals): the mean of 4 quarterly samples. `NA` = no measurement (7.1% of rows; 8.2% of births lack one at some address); `0` = every quarterly sample below the 0.4 mg/L reporting limit (2.6% of measured rows). Use as `conc_raw_col` |
| `pct_domestic_well` | integer 0-100 | Percentage of the unit's population on domestic wells; the same value for every address in the unit. Use as `pwell_col` |

### `nitrate_health.txt` (simulated; tab-delimited)

| Column | Type | Description |
|---|---|---|
| `participant_id` | text | Matches the exposure files (`record_id_col`); one row per birth |
| `unit_id` | text | Synthetic tract-like unit of the address at delivery (`T0001`-`T1100`) for `(1 \| unit_id)` |
| `BWT` | integer | Birth weight (g) |
| `preterm` | 0/1 | Born before 37 completed weeks (`ga_category` is not `0_term`) |
| `ga_category` | text | `0_term` (37 weeks or more), `1_late_preterm` (34-36), `2_early_preterm` (under 34). The numeric prefixes keep `0_term` as the reference when the package turns the text into a factor (levels sort alphabetically) |
| `mage` | integer | Maternal age, 15-45 |
| `race` | text | White, Black, Hispanic, Other; complete |
| `educ` | integer 1-4 | Maternal education level; 1.9% missing (MAR) |
| `parity` | integer 0/1/2 | Previous live births (2 = two or more) |
| `smoke` | 0/1 | Smoked during pregnancy |
| `medicaid` | 0/1 | Medicaid paid for the delivery |
| `bmi` | number | Prepregnancy BMI (kg/m2); 3.9% missing (MAR) |
| `infant_female` | 0/1 | |
| `ag_high` | 0/1 | The delivery unit is agricultural (intensity above 0.5); the only confounder |

### `nitrate_truth.csv` (simulated; never passed to the package)

| Column | Description |
|---|---|
| `participant_id` | As above |
| `mover` | 1 if the mother moved once during pregnancy (two address rows) |
| `nitrate_twa_true` | True pregnancy-average tap-water nitrate (mg/L as N, 4 significant digits): the days-weighted mean of the true values at her addresses |
| `cat_true` | True category, `cut(nitrate_twa_true, c(-Inf, 5, 10, Inf), right = FALSE)`, the package's convention |
| `bmi_true`, `educ_true` | Covariates before missing values were introduced |

### `nitrate_truth_rows.csv` (simulated; never passed to the package)

One row per address, in the order of the exposure files.

| Column | Description |
|---|---|
| `participant_id` | As above |
| `address` | 1 = first (or only) address, 2 = address after the move |
| `unit_id` | Unit of the address. A mover's first address is in a unit other than the delivery unit, so this is the only file that names it |
| `days` | Days at the address (as `days_at_address`) |
| `source` | The mother's true water source at the address: `domestic` or `public` |
| `nitrate_true_mgL_N` | True tap-water nitrate at the address (mg/L as N, 4 significant digits) |

### `nitrate_truth_effects.csv` (simulated; never passed to the package)

One row per outcome, outcome level and exposure term: `outcome`, `y_level`
(ga_category only), `term`, `scale`, `generating_effect`,
`population_oracle`, `lambda_cc_sdlog1`, `lambda_cc_sdlog03`,
`lambda_all_sdlog1`, `lambda_all_sdlog03` and `note` (see the two sections
below). `BWT_direct` is a check of the generator, not an analysis in the
example.

## How the data were generated

`generate_nitrate()` follows the water template shared by the simulated
datasets (`../sim_helpers.R`). Default seed 20261122.

1. **Units and weights.** 1,100 units [design: files near 1 MB, more than
   1,000 clusters]. Agricultural intensity a_u ~ Beta(2, 3), and `ag_high` =
   a_u > 0.5 (31% of births) [design]. Domestic-well share p_u ~ Beta(0.4,
   2.6); 25% of units set to 0 (fully public) and 2% to 1 (no public supply);
   rounded to whole percentages, so 39% of units are at 0 and
   `pct_domestic_well` = 100 p_u is exactly the probability that a mother uses
   a domestic well at an address in the unit. Address-row mean 10.6% (11.7%
   at large n) [design: a measured-dominant setting, like the California
   tap-water studies that used public-system data; about 13% of the US
   population is self-supplied, Dieter et al. 2018].
2. **Births and moves.** 1 + NegBin(mean 4, size 1.2) births per unit, counted
   by the address at delivery: 5,572 births, 17.5% of units with one birth,
   median 4, maximum 29 [design]. 15.5% of mothers (15.0% at large n) moved
   once during pregnancy **[calibrated range: 9-32% of women move during
   pregnancy, Bell and Belanger 2012; 15% by design]**, from a random unit
   other than the delivery unit, on a day drawn uniformly from 40-240 of a
   nominal 280-day pregnancy [design: mobility is highest in the second
   trimester, Bell and Belanger 2012]. The 280-day window is the same for
   every birth, so the true exposure does not depend on the outcome
   [design].
3. **Latent truth at each address.** At each address the mother's source is
   Bernoulli(p_u) of that address's unit.
   - Domestic well: log C = m_u + nu_u + eta, with the model's predicted unit
     log-mean m_u = log(1.2) + 2.2 a_u + N(0, 0.6), Berkson model error
     nu_u ~ N(0, 0.5) and well-to-well variation eta ~ N(0, 0.8) [design: no
     public category-level benchmark of a domestic-well nitrate model was
     used; on the log scale the model explains R2 = 0.38 of domestic-well
     nitrate at large n (0.40 in the committed sample), against a hold-out R2
     of 0.49 reported for the USGS 1-km model, Ransom et al. 2022]. 15% of
     domestic-well addresses are at 10 mg/L or more [design: an agricultural
     region; nationally, nitrate and four other contaminants each exceeded a
     health benchmark in about 5-7% of domestic wells, nitrate more often in
     agricultural areas, DeSimone 2009].
   - Public supply: log C = c_u + eps, c_u = log(0.9) + 2.0 a_u + N(0, 0.8),
     eps ~ N(0, 0.25) [design: within-system variation chosen so that the
     measured data imply an sdlog of about 0.3].
   - The true exposure is the days-weighted average over the mother's
     addresses (TWA), and its category drives the outcomes. Committed sample:
     82.6 / 12.4 / 5.0% of births in <5 / 5-10 / 10+ (81.8 / 12.8 / 5.4% at
     large n).
4. **Modeled probabilities.** The category probabilities of
   lognormal(m_u, sqrt(0.5^2 + 0.8^2) = 0.94) at 5 and 10 mg/L, rounded to 4
   decimals with rows summing to 1, on every address row of the unit
   [design: a tract-level value, styled on the USGS 1-km predictions at
   domestic-well depth, Ransom et al. 2022]. They are calibrated for
   domestic-well users, so the package's mixture of model and measured
   probabilities is correct in expectation at each address.
5. **Measured values.** The mean of 4 quarterly compliance samples
   exp(c_u + N(0, 0.25)); a sample below 0.4 mg/L counts as 0
   **[calibrated: California's detection limit for purposes of reporting
   (DLR) for nitrate, 0.4 mg/L as N, State Water Board GAMA fact sheet]**, so
   2% of measured rows (large n) are exactly 0 [design: nitrate is usually
   detected]. 15% of measured systems average 5 mg/L or more and 3.5% average
   10 or more (16% and 4% at large n) [design: an agricultural region;
   nationally 1,647 of 39,466 community systems, 4.2%, averaged 5 mg/L or
   more in 2010-2014, Schaider et al. 2019]. Missing for the whole unit with
   P = plogis(-3.0 + 3 p_u), and always when p_u = 1 [design]. These data
   imply a lognormal sdlog of about 0.3 (0.28 here, 0.29 at large n) for
   public-supply users, against the package default of 1.0.
6. **Covariates** (at the delivery unit). Maternal age N(29.5, 5.8), rounded,
   15-45 [design; the mean age at first birth was 27.4 years in 2022, Osterman
   et al. 2024]. Race White / Black / Hispanic / Other about 47 / 8 / 35 / 10%
   with unit-varying composition [design: an agricultural region with a large
   Hispanic population]. Education 1-4 (12 / 26 / 27 / 35%) from a latent
   score that rises with age and is lower in agricultural units [design].
   Parity 0 / 1 / 2+ **[calibrated: 38.5 / 31.8 / 29.7%, live-birth order in
   2022, Osterman et al. 2024, Table 3]**. Smoking during pregnancy
   **[calibrated: 3.7% in 2022, Osterman et al. 2024]**. Medicaid with logit
   -0.32 + 0.6 ag_high - 0.8 (educ - 2.5) - 0.04 (mage - 29.5), 41.5% at
   large n **[calibrated: 41.3% of births in 2022, Osterman et al. 2024]**.
   Prepregnancy BMI lognormal (median 26.3, log-SD 0.235): mean 27.1 and
   29.3% obese **[calibrated: 29.0% prepregnancy obesity in 2019, Driscoll and
   Gregory 2020]**. Infant female 48.8% [design: about 105 boys per 100
   girls].
7. **Outcomes** (constants in `nitrate_birth_defaults()`).
   - Gestational-age category: a multinomial logit against term, with unit
     random intercepts (SD 0.25 each) [design]:
     - eta_late = -2.87 + log OR_late + 0.35 smoke + 0.2 medicaid +
       0.02 (mage - 29.5) + 0.35 Black + 0.15 ag_high + b_u
     - eta_early = -4.22 + log OR_early + 0.5 smoke + 0.3 medicaid +
       0.03 (mage - 29.5) + 0.75 Black + 0.2 ag_high + b'_u

     The intercepts were tuned on about 500,000 simulated births to
     **[calibrated: singleton births in 2022, 2.16% early preterm (under 34
     weeks) and 8.67% preterm, so 6.51% late preterm, Osterman et al. 2024,
     Table B]**; realized 2.14% and 6.51% at large n. The Black coefficients
     follow the direction and rough size of **[Osterman et al. 2024, Table
     13: early / late preterm 4.89 / 9.70% for Black vs 2.28 / 7.16% for White
     mothers]**; the others are design values.
   - `preterm` = 1 when the category is not `0_term`.
   - BWT = 3460 - 700 late - 1700 early + effect - 180 smoke +
     9 (BMI - 27.5) - 110 infant_female + 60 parous - 40 medicaid -
     150 Black - 50 ag_high + b_u + e, with b_u ~ N(0, 60) and e ~ N(0, 450),
     at least 400 g [design: mean about 3,300 g and SD about 550 g, roughly US
     singletons]. Low birth weight 7.15% at large n **[calibrated: 7.01% of
     singleton births in 2022, Osterman et al. 2024, Table B]**.
8. **Covariate missingness.** educ with logit logit(0.02) - 0.06 (mage -
   29.5), bmi with logit logit(0.04) - 0.04 (mage - 29.5) [design]. Maternal
   age is complete, so this is MAR.

**Confounding** runs only through `ag_high`: agricultural units have more
nitrate in both sources, and `ag_high` lowers birth weight by 50 g and raises
both preterm logits (directly and through Medicaid and education, which depend
on it). Any adjustment set that includes `ag_high` estimates the exposure
effect without bias when the exposure is known. Mobility is unrelated to the
covariates, and a mover's first address is a random unit, so moves add
exposure variation but no confounding.

## True effects

Generating effects are step functions of the TRUE category of the
pregnancy-average concentration (reference <5):

- **Birth weight, direct effect given the gestational-age category: -50 g
  (5-10) and -100 g (10+)** [design: illustrative; the Danish estimate is
  -9.71 g (95% CI -14.60 to -4.81) at 25 mg/L nitrate, 5.6 mg/L as N, vs 0
  (Coffman et al. 2021). Scaled linearly to the category contrasts (the true
  pregnancy averages are 2.0, 6.8 and 17.9 mg/L on average in <5, 5-10 and
  10+), these effects are about 6 and 4 times that estimate; they were
  rounded up so that the oracle is about 3-4 standard errors from 0 at this
  n].
- **Early preterm (under 34 weeks) odds ratios 1.5 and 2.5** [rounded from
  Sherris et al. 2021: spontaneous preterm birth at 20-31 weeks, OR 1.47
  (1.29-1.67) at 5 to <10 mg/L and 2.52 (1.49-4.26) at 10 mg/L or more].
  **Late preterm (34-36 weeks) odds ratios 1.10 and 1.15** [rounded up from
  the same study's 32-36 week estimate at 5 to <10 mg/L, 1.08 (1.02-1.15);
  its 10+ estimate was near the null].

`population_oracle` is the implied effect on the analysed outcome: one
fixed-effects fit (lm, glm or nnet::multinom) with the true category on
498,519 simulated births (seed 20261123), with the adjustment sets of the
example script (the full set for BWT, the reduced set for preterm and
ga_category). The birth-weight total effect adds the effect of earlier
delivery to the direct effect; preterm is derived from the gestational-age
category, so its log odds ratios exist only as this value. Standard errors are
about 2-3.5 g (BWT), 0.015-0.02 (preterm log odds ratios) and 0.017-0.032
(ga_category log odds ratios); `BWT_direct` recovers the generating -50 /
-100 g within 1.5 standard errors.

| Outcome | Term | Generating | Population (implied) |
|---|---|---|---|
| BWT_direct (adjusted for ga_category) | 5-10 / 10+ | -50 / -100 g | -53.0 / -103.4 g |
| BWT (total) | 5-10 / 10+ | -50 / -100 g, direct | -73.2 / -151.6 g |
| preterm | 5-10 / 10+ | derived | log OR 0.184 / 0.357 (OR 1.20 / 1.43) |
| ga_category 1_late_preterm vs 0_term | 5-10 / 10+ | log OR 0.095 / 0.140 | log OR 0.104 / 0.146 |
| ga_category 2_early_preterm vs 0_term | 5-10 / 10+ | log OR 0.405 / 0.916 | log OR 0.409 / 0.833 |

The ga_category generating values are conditional on the unit random effect
and on race (not in the reduced formula); the marginal population values for
early preterm at 10+ are therefore smaller. The example fits glmer and
mblogit with unit random intercepts, which estimate conditional odds ratios,
somewhat further from 0 than the marginal values above.

## Calibration: realized vs target

The generator prints this table every time it runs (seed 20261122, 5,572
births); the large-n column is from 498,594 births with the same settings.

| Quantity | Realized | Large n | Target | Label |
|---|---|---|---|---|
| Mothers who moved during pregnancy | 0.155 | 0.150 | 0.15 | calibrated range 9-32% (Bell and Belanger 2012); 15% by design |
| Parity 0 / 1 / 2+ | 0.377 / 0.321 / 0.302 | 0.387 / 0.317 / 0.296 | 0.385 / 0.318 / 0.297 | calibrated: Osterman et al. 2024, Table 3 |
| Smoked during pregnancy | 0.035 | 0.037 | 0.037 | calibrated: Osterman et al. 2024 |
| Medicaid paid for the delivery | 0.401 | 0.415 | 0.413 | calibrated: Osterman et al. 2024 |
| Prepregnancy obesity (BMI >= 30) | 0.292 | 0.293 | 0.290 | calibrated: Driscoll and Gregory 2020 |
| Preterm (under 37 weeks) | 0.0829 | 0.0866 | 0.0867 | calibrated: singletons, Osterman et al. 2024, Table B |
| Early / late preterm | 0.0244 / 0.0585 | 0.0214 / 0.0651 | 0.0216 / 0.0651 | calibrated: singletons, Osterman et al. 2024, Table B |
| Low birth weight (under 2,500 g) | 0.0734 | 0.0715 | 0.0701 | calibrated: singletons, Osterman et al. 2024, Table B |
| Birth weight mean / SD | 3,296 / 564 g | 3,294 / 553 g | about 3,300 / 550 g | design |
| Birth weight, term / late / early preterm | 3,381 / 2,668 / 1,598 g | 3,377 / 2,666 / 1,653 g | about 3,380 / 2,670 / 1,650 g | design |
| Measured value exactly 0 (of measured rows) | 0.026 | 0.020 | about 0.02 | 0.4 mg/L limit calibrated (California DLR); share by design |
| Measured systems averaging >= 5 / >= 10 mg/L | 0.152 / 0.035 | 0.163 / 0.041 | about 0.15 / 0.04 | design (Schaider et al. 2019: 4.2% >= 5 nationally) |
| Domestic-well addresses >= 10 mg/L | 0.149 | 0.154 | | design (DeSimone 2009: about 5-7% of US domestic wells) |
| Measured value missing: address rows / births with a gap | 0.071 / 0.082 | 0.088 / 0.099 | about 0.09 | design |
| Implied measured-data sdlog | 0.28 | 0.29 | about 0.3 | design |
| pct_domestic_well, address-row mean | 10.6% | 11.7% | about 11% | design (Dieter et al. 2018: about 13% nationally) |
| True category <5 / 5-10 / 10+ (births) | 0.826 / 0.124 / 0.050 | 0.818 / 0.128 / 0.054 | | design |
| Maternal age mean / SD | 29.6 / 5.7 | 29.5 / 5.8 | 29.5 / 5.8 | design |
| Race White / Black / Hispanic / Other | 0.47 / 0.09 / 0.34 / 0.10 | 0.48 / 0.08 / 0.34 / 0.10 | 0.47 / 0.08 / 0.35 / 0.10 | design |
| Missing educ / bmi / either | 0.019 / 0.039 / 0.057 | 0.021 / 0.041 / 0.061 | 0.02 / 0.04 / 0.06 | design |

The preterm shares of the committed sample differ from the targets by about
1-2 binomial standard errors; at large n they match.

## Attenuation factor lambda

geoExposeR draws each birth's category from the combined probabilities P:
each address row mixes the modeled and measured probabilities with the
`pct_domestic_well` weight, and a mover's rows are then averaged with the
`days_at_address` weights. Given P the draw is independent of the true
category, so for one category indicator in a linear model the pooled
coefficient is about lambda_k x (true effect), with

    lambda_k = Cov(1{true category = k}, P_k) / [mean(P_k) (1 - mean(P_k))].

`attenuation_lambda()` in `../sim_helpers.R` computes it from the
probabilities the package itself forms (`exposure_probabilities()`).

| Probabilities | 5-10 | 10+ | Large n, 5-10 / 10+ |
|---|---|---|---|
| sdlog 1.0 (package default), all births | 0.103 | 0.145 | 0.092 / 0.152 |
| sdlog 1.0, complete case (measured at every address) | 0.107 | 0.157 | 0.099 / 0.160 |
| sdlog 0.3 (matches the measured data), all births | 0.347 | 0.336 | 0.319 / 0.356 |
| sdlog 0.3, complete case | 0.378 | 0.396 | 0.354 / 0.418 |
| sdlog 0.3, all births, delivery address only (moves ignored) | 0.342 | 0.330 | 0.313 / 0.350 |

With 89% of addresses on a public supply, most of them measured, the sdlog
given to measured values is the main lever. At the default of 1.0, a system
measured at 2 mg/L still gets about a 6% chance of 10+, although its true
spread is small, so the combined probabilities put 12% of the mass on 10+
against a true share of 5%. The weak domestic-well model and the area-level
weight keep lambda well below 1 even at sdlog 0.3.

### Residential moves

| sdlog 0.3, movers only (862 here) | 5-10 | 10+ | Large n, 5-10 / 10+ |
|---|---|---|---|
| Both addresses, weighted by days (`pop_well_col = "days_at_address"`) | 0.210 | 0.193 | 0.204 / 0.205 |
| Both addresses, weighted equally (a constant `pop_well_col`) | 0.162 | 0.141 | 0.165 / 0.166 |
| Delivery address only (one row per birth) | 0.182 | 0.167 | 0.167 / 0.167 |

Using both addresses with days weights keeps about a fifth more of the
exposure signal among movers than the delivery address alone; equal weights
lose that gain. Because 85% of mothers did not move, the whole-cohort lambda
changes little (0.356 vs 0.350 at large n).

Lambda is lower among movers than among other mothers, partly for a reason
worth knowing. geoExposeR averages the probability *vectors* of a mother's
addresses, which describes a mixture over where she spent her days; the truth
here is the category of her *average* concentration. When her addresses
straddle a cutoff the two differ. Example from the committed data
(`NB004891`): 70 days at an address measured at 19.4 mg/L and 210 days at one
measured at 2.8 mg/L give averaged probabilities 0.727 / 0.027 / 0.247 for
<5 / 5-10 / 10+, while her true pregnancy average, 6.3 mg/L, is in 5-10. If the
question is about the average concentration, a single row per mother with
probabilities for her average exposure would describe it better; this
dataset keeps one row per address, as residential histories are usually
recorded.

### Pooled estimates vs lambda x oracle and Lambda x oracle

Over 12 simulated cohorts (seeds 1-12, default settings; BWT, all births, full
covariate set, `seed = 12345` for geoExposeR):

| | 5-10 | 10+ |
|---|---|---|
| True category share, mean (range) | 0.122 (0.114-0.138) | 0.053 (0.045-0.066) |
| Oracle (true category), mean (SD; mean SE) | -69.6 g (29.7; 23.9) | -165.4 g (25.9; 35.4) |
| Oracle 95% interval excludes 0 | 9 of 12 | 12 of 12 |
| lambda, sdlog 0.3 / 1.0: mean (range) | 0.314 (0.28-0.34) / 0.089 (0.08-0.10) | 0.364 (0.31-0.41) / 0.154 (0.13-0.19) |
| lambda x oracle, sdlog 0.3 / 1.0 | -21.8 / -6.2 | -59.9 / -25.4 |
| Regression-calibration matrix x oracle (covariates, no random intercept), sdlog 0.3 / 1.0 | -32.8 / -14.4 | -73.5 / -36.3 |
| Lambda x oracle with the covariates and the random intercept (the script's value), sdlog 0.3 / 1.0 | -31.7 / -13.6 | -70.7 / -34.2 |
| Exact expectation over draws, sdlog 0.3 / 1.0 | -31.1 / -13.6 | -71.6 / -33.4 |
| geoExposeR, sdlog 0.3: 5 / 40 draws | -29.2 / -30.2 | -75.6 / -70.5 |
| geoExposeR, sdlog 1.0: 5 / 40 draws | -12.5 / -12.6 | -35.2 / -33.7 |
| SD of (geoExposeR - lambda x oracle), sdlog 0.3: 5 / 40 draws | 16.0 / 10.2 | 20.5 / 16.2 |
| SD of (geoExposeR - Lambda x oracle), sdlog 0.3: 5 / 40 draws | 16.5 / 10.7 | 16.4 / 13.4 |
| Pooled 95% interval excludes 0: sdlog 0.3 (5 / 40 draws); sdlog 1.0 (40 draws) | 1 / 1 of 12; 0 of 12 | 5 / 4 of 12; 0 of 12 |

The pooled estimates run consistently further from 0 than lambda x oracle
(by 18% and 39% for 10+ and 5-10 at the calibrated sdlog, 40 draws). lambda
treats each exposure category on its own. With two exposed categories and a
larger effect at 10+, a birth drawn into 5-10 is often truly 10+, so the
drawn 5-10 indicator also picks up part of the 10+ effect, and the covariates
(`ag_high` in particular) change the shared variation. The full
regression-calibration matrix, Var(D)^-1 Cov(D, X) for the drawn (D) and true
(X) indicators after removing the covariates, predicts the 40-draw averages
within about 3 g. Adding lmer's random-intercept weighting
(`analysis_attenuation()` in `../sim_helpers.R`, the Lambda x oracle the
example script prints) brings it within about 1.5 g, and the exact
expectation of the pooled coefficient over draws, E[D'MD]^-1 E[D]'My (M the
projection that removes the covariates after the same weighting, y the
outcome), which uses each cohort's outcome instead of its oracle, within
about 1 g. Either way the pooled estimates are a fraction of the oracle:
about 0.43 of it at the calibrated sdlog and 0.20 at the default (10+).
geoExposeR widens the intervals for exposure uncertainty, but it does not
remove the attenuation. With the calibrated sdlog, 4-5 of the 12 pooled 10+
intervals excluded 0, against none at the default sdlog (40 draws). The
simulation is also a best case: the package's mixing model is exactly the
generating model at each address. Real source shares are measured with error
and service areas do not match units, so real data will attenuate more.

**The committed sample.** Its 10+ oracle, -85.7 g (95% CI -154.9 to -16.5),
is low compared with these 12 cohorts (mean -165 g, SD 26) and with the
population value (-151.6 g): sampling error in which births happen to fall in
the true 10+ category. Its 5-10 oracle, -70.0 g, is typical. The pooled
estimates still sit within their standard errors of Lambda x oracle for this
sample (see the run script's output in the next section).

## Using the data with geoExposeR

`examples/run_simulated_nitrate.R` runs the full example (38-41 s here). The
arguments shared by its calls are:

```r
perform_sensitivity_analysis(
  ndraws = 5,
  model_prob_csv = "examples/simulated/nitrate_birth/nitrate_model_prob.csv",
  conc_data_csv = "examples/simulated/nitrate_birth/nitrate_measured_conc.csv",
  birth_data_txt = "<health file>",   # all births or the complete case
  regression_formula = paste(
    "~ as.factor(ExposureLevel) + mage + as.factor(race) + as.factor(educ) +",
    "as.factor(parity) + smoke + medicaid + bmi + infant_female + ag_high +",
    "(1 | unit_id)"),
  output_dir = "examples/output_simulated_nitrate/<call>",  # one per call
  targets = "BWT",
  id_col = "participant_id", record_id_col = "participant_id",
  prob_cols = c("p_lt5", "p_5to10", "p_ge10"),
  pop_well_col = "days_at_address",   # weights a mover's address rows
  conc_raw_col = "pws_nitrate_mgL_N", pwell_col = "pct_domestic_well",
  conc_cutoffs = c(5, 10), cat_label = c("<5", "5-10", "10+"),
  drop_cat_label_ref = "<5", model_type = "mixed",
  default_sdlog = 0.3, seed = 12345, impute_vars = NULL, mice_covs = NULL
)
```

Results of the committed run (ndraws = 5; lambda is the diagonal of each
analysis's Lambda, and Lambda x oracle its expected estimate, with the
covariates and, for BWT, the random intercept; for the log odds ratios of D
and E it is only a rough guide):

| Call | Term | Oracle [95% CI] | lambda | Lambda x oracle | geoExposeR [95% CI] |
|---|---|---|---|---|---|
| A: BWT, all births, sdlog 0.3 | 5-10 | -70.0 [-116.5, -23.4] | 0.34 | -29.9 | -24.8 [-90.7, 41.0] |
| A | 10+ | -85.7 [-154.9, -16.5] | 0.33 | -45.2 | -33.7 [-104.9, 37.5] |
| B: as A, sdlog 1.0 | 5-10 / 10+ | as A | 0.11 / 0.14 | -11.7 / -25.1 | -13.5 / -31.9 |
| C: complete case, sdlog 0.3 | 5-10 / 10+ | -58.0 / -94.2 | 0.37 / 0.39 | -29.0 / -52.2 | -26.9 / -31.4 |
| D: preterm, glmer (log OR) | 5-10 / 10+ | 0.33 / 0.18 | 0.35 / 0.34 | 0.13 / 0.14 | 0.09 / 0.15 |
| E: ga_category 2_early_preterm, mblogit (log OR) | 5-10 / 10+ | 0.58 / 0.51 | 0.35 / 0.34 | 0.24 / 0.32 | 0.30 / 0.50 |
| F: BWT with MICE (bmi, educ) | 5-10 / 10+ | -67.1 / -89.3 | 0.34 / 0.32 | -29.3 / -45.3 | -28.1 / -37.0 |

The pooled estimates sit within their standard errors of Lambda x oracle;
the largest gaps, C's 10+ BWT estimate (-31.4 against -52.2 g) and E's 10+
early-preterm log odds ratio (0.50 against 0.32), are about 0.6 standard
errors. Every pooled interval includes 0, including those for the preterm and
gestational-age outcomes, whose oracles are themselves imprecise at this n.
B's 10+ estimate lands near A's in this run by chance: over the 12 cohorts
above it averaged half of A's. F analyses all 5,572 births, against 5,253 in A
(complete covariates) and 4,828 in C.

Points to note:

- **Residential moves.** `pop_well_col = "days_at_address"` makes geoExposeR
  average each mother's address rows, weighted by days, before it draws her
  category (one draw per mother, shared by her health record). The two rows
  must be adjacent and in the same order in both exposure files: the package
  pairs the files row by row and refuses to reorder repeated IDs. The health
  file has one row per birth. See "Residential moves" above for what the
  average describes.
- **Package default vs complete case.** An address without a measured value
  uses the modeled probabilities alone (the package default; call A). For a
  complete-case analysis, filter only the health file to births with a
  measured value at every address and keep the exposure files and seed (call
  C): the package draws every participant's category in probability-file
  order before merging, so both runs share each overlapping birth's draws.
  Here the complete case raises lambda a little and drops 8% of births.
- **sdlog.** `default_sdlog = 0.3` matches the spread of the simulated
  compliance data; the package default of 1.0 more than halves lambda (call
  B).
- **Binary outcome:** `targets = "preterm"`, `model_family = "binomial"` (0/1
  integer). **Multi-category outcome:** `targets = "ga_category"`,
  `model_family = "multinomial"` (text, made a factor; fitted with
  mclogit::mblogit). mclogit 0.9.x warns "Inner iterations did not coverge" on
  PQL steps even when the fit converges; `run_call()` counts and hides only
  that message (25 in call E). These calls use the reduced formula
  `~ as.factor(ExposureLevel) + mage + smoke + medicaid + ag_high +
  (1 | unit_id)`, which keeps the confounder.
- **Covariate imputation:** `impute_vars = c("bmi", "educ")`,
  `mice_covs = c("mage", "parity", "medicaid", "BWT", "ExposureLevel")`,
  `mice_m = 1`, `mice_method = "pmm"`. The imputed covariates are numeric or
  integer codes; text covariates have no missing values here. geoExposeR
  passes the same `seed` to the mice() call of every exposure draw, so when
  the data given to mice are identical in every draw, every draw gets the same
  imputed values and the covariate-imputation uncertainty is lost. Listing
  `ExposureLevel` (which differs between draws) and the outcome in `mice_covs`
  avoids this. Only the first completed dataset of each mice() call is used,
  so `mice_m = 1` is enough.
- **Do not adjust for `ga_category` or `preterm` when estimating the effect on
  BWT**: they lie on the path from exposure to birth weight. The truth-effects
  row `BWT_direct` shows what adjusting for the gestational-age category
  estimates instead.
- `output_dir`: the parent folder must exist, and
  `<target>_pooled_results.csv` is overwritten, so give every call its own
  folder.

## Regenerating the files

From the package root:

    Rscript examples/simulated/nitrate_birth/generate_nitrate.R

This rewrites the six data files byte for byte (same seed, R >= 3.6 sampling;
`sim_set_seed()` fixes the RNG kinds; checked from the package root and from
this folder) and prints the calibration report, the lambda table and the
implied population effects. It takes about 12 s, almost all of it the
500,000-birth population check; the data alone take under 0.2 s. From R,
`generate_nitrate()` returns the tables without writing anything; its
arguments expose the knobs (agricultural gradient, domestic share, model error,
well-to-well SD, address-level model detail `sd_xi`, public-supply spread,
measured-data sampling SD and reporting limit, missingness intercept and
slope, mover share and move window, effect sizes, unit count, seed).
`population_n_units = 0` skips the population check.

## Sources

Checked against the publication for this README: Osterman et al. 2024 (the
abstract, the gestational-age and birthweight text, and Tables B, 3 and 13);
Sherris et al. 2021 (abstract odds ratios); Coffman et al. 2021 (abstract);
Schaider et al. 2019 (abstract); Bell and Belanger 2012 (abstract); Ransom et
al. 2022 (abstract and summary); Driscoll and Gregory 2020; DeSimone 2009
(abstract); the California DLR (State Water Board fact sheet). Dieter et al.
2018 is as summarized in the design notes for these examples.

- US EPA. National Primary Drinking Water Regulations: nitrate maximum
  contaminant level 10 mg/L as N.
- Sherris AR, Baiocchi M, Fendorf S, Luby SP, Yang W, Shaw GM (2021). Nitrate
  in drinking water during pregnancy and spontaneous preterm birth: a
  retrospective within-mother analysis in California. Environ Health
  Perspect 129(5). doi:10.1289/EHP8205. 1,443,318 sibling births, 2000-2011;
  spontaneous preterm birth at 20-31 weeks OR 1.47 (1.29-1.67) at 5 to
  <10 mg/L and 2.52 (1.49-4.26) at 10 mg/L or more vs <5; at 32-36 weeks
  1.08 (1.02-1.15) at 5 to <10 mg/L.
- Coffman VR, et al. (2021). Prenatal exposure to nitrate from drinking water
  and markers of fetal growth restriction: a population-based study of nearly
  one million Danish-born children. Environ Health Perspect 129(2).
  doi:10.1289/EHP7331. Term birth weight -9.71 g (-14.60 to -4.81) at 25 mg/L
  nitrate vs 0.
- Osterman MJK, Hamilton BE, Martin JA, Driscoll AK, Valenzuela CP (2024).
  Births: Final data for 2022. National Vital Statistics Reports 73(2). NCHS.
  3,667,758 births; preterm 10.38% and low birth weight 8.60% (all births);
  singletons: early preterm 2.16%, preterm 8.67%, low birth weight 7.01%
  (Table B); Medicaid paid for 41.3% of births; 3.7% smoked during pregnancy;
  mean age at first birth 27.4 years; live-birth order (Table 3); early / late
  preterm by race and Hispanic origin (Table 13).
- Driscoll AK, Gregory ECW (2020). Increases in prepregnancy obesity: United
  States, 2016-2019. NCHS Data Brief no. 392. Prepregnancy obesity 29.0% in
  2019.
- Bell ML, Belanger K (2012). Review of research on residential mobility
  during pregnancy: consequences for assessment of prenatal environmental
  exposures. J Expo Sci Environ Epidemiol 22:429-438. 9-32% of women move
  during pregnancy, most often in the second trimester.
- Schaider LA, Swetschinski L, Campbell C, Rudel RA (2019). Environmental
  justice and drinking water quality: are there socioeconomic disparities in
  nitrate levels in U.S. drinking water? Environ Health 18:3.
  doi:10.1186/s12940-018-0442-6. 39,466 community water systems, 2010-2014;
  1,647 averaged 5 mg/L as N or more, serving 5.6 million people.
- Ransom KM, Nolan BT, Stackelberg PE, Belitz K, Fram MS (2022). Machine
  learning predictions of nitrate in groundwater used for drinking supply in
  the conterminous United States. Sci Total Environ.
  doi:10.1016/j.scitotenv.2021.151065. Extreme gradient boosting at 1 km for
  domestic- and public-supply depths; hold-out R2 0.49; about 1% of the area
  above 10 mg/L, where about 1.4 million people rely on groundwater.
- DeSimone LA (2009). Quality of water from domestic wells in principal
  aquifers of the United States, 1991-2004. USGS Scientific Investigations
  Report 2008-5227. Nitrate, arsenic, manganese, strontium and gross alpha
  radioactivity each exceeded a health benchmark in about 5-7% of wells;
  nitrate exceeded the MCL more often in agricultural areas.
- Dieter CA, et al. (2018). Estimated use of water in the United States in
  2015. USGS Circular 1441. About 13% of the population self-supplied.
- California State Water Resources Control Board, GAMA program. Groundwater
  information sheet: nitrate. Detection limit for purposes of reporting
  (DLR) 0.4 mg/L as N.
