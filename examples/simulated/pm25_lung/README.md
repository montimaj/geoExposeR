# Simulated PM2.5 and lung-function cohort (`pm25_lung`)

> **SIMULATED DATA.** Every file in this folder is synthetic and was written by
> `generate_pm25.R`. No row describes a real person, address, monitor or
> geographic unit, and no number comes from a real cohort. Unit codes
> (`Z0001`, ...) are not ZIP codes or ZCTAs. Each generating number below is
> labelled **[calibrated: source]** (taken from a public source) or
> **[design: reason]** (a choice made for the example). The effect sizes are
> illustrative. **The weight `pct_model_represented` is SYNTHETIC**: no
> published quantity corresponds to it (see step 6 below).

The dataset reproduces the *structure* of a participant-level cohort analysis
of long-term air pollution and lung function:

- one exposure row per participant, keyed by a character participant ID;
- modeled category probabilities of the annual PM2.5 mean (<9, 9-12 and
  12+ ug/m3) from a model surface averaged over each unit, so everyone in a
  unit shares one probability row;
- the annual mean at the nearest regulatory monitor, missing for the two
  thirds of participants with no monitor within about 25 km;
- a synthetic unit-level weight on the modeled probabilities (the package's
  `pwell_col`), copied to every participant in the unit;
- adults aged 40-79 nested in 1,200 synthetic ZCTA-like units, with a
  continuous, a binary and a 3-level lung outcome and covariates that are
  sometimes missing.

The cut-offs are the **annual** National Ambient Air Quality Standards:
9.0 ug/m3 (2024) and 12.0 ug/m3 (2012). The 24-hour standard (35 ug/m3)
applies to daily means; as a cut-off for annual means it would leave the top
category almost empty.

Because the data are simulated, the true exposure and the true effects are
known. `examples/run_simulated_pm25.R` uses them to show how far
geoExposeR's pooled estimates are attenuated, and why.

## Files

| File | Passed to geoExposeR as | Rows | Size (bytes) |
|---|---|---|---|
| `pm25_model_prob.csv` | `model_prob_csv` | 5,819 (one per participant) | 175,624 |
| `pm25_measured_conc.csv` | `conc_data_csv` (same IDs, same order) | 5,819 | 93,464 |
| `pm25_health.txt` | `birth_data_txt` (tab-delimited, `NA` = missing) | 5,819 | 310,580 |
| `pm25_truth.csv` | never; scoring only | 5,819 | 291,494 |
| `pm25_truth_effects.csv` | never; scoring only | 8 | 1,293 |
| `generate_pm25.R` | the generator (base R + data.table) | | |

Total data: 872,455 bytes (0.83 MiB). All five data files are simulated.

## Data dictionary

### `pm25_model_prob.csv` (simulated)

| Column | Type | Description |
|---|---|---|
| `participant_id` | text | `PM000001` ... (dataset prefix + 6 digits; not zero-padded by the package) |
| `p_lt9`, `p_9to12`, `p_ge12` | number | Modeled probability that the annual PM2.5 mean of the participant's unit is <9, 9-12, 12+ ug/m3; 4 decimals, each row sums to exactly 1, the same row for everyone in a unit |
| `row_weight` | integer | Always 1. Required as `pop_well_col`; unused, because each ID has one row |

### `pm25_measured_conc.csv` (simulated)

| Column | Type | Description |
|---|---|---|
| `participant_id` | text | Same IDs in the same order as the probability file |
| `monitor_pm25_ugm3` | number | Annual mean at the nearest regulatory monitor (ug/m3, 1 decimal); the same value for everyone in the unit. `NA` = no monitor within about 25 km (67.8% of participants). Never 0 or negative. Use as `conc_raw_col` |
| `pct_model_represented` | integer 23-100 | **SYNTHETIC** weight on the modeled probabilities: 100 without a monitor, else 20 + 3 x the distance to the monitor in km. Use as `pwell_col` |

### `pm25_health.txt` (simulated; tab-delimited)

| Column | Type | Description |
|---|---|---|
| `participant_id` | text | Matches the exposure files (`record_id_col`) |
| `unit_id` | text | Synthetic unit (`Z0001`-`Z1200`) for `(1 \| unit_id)` |
| `urban` | 0/1 | Urban unit; the only confounder. Enter it in formulas directly (no `rucc_col`) |
| `FEV1_pctpred` | number | FEV1 as a percentage of the predicted value (1 decimal) |
| `asthma` | 0/1 | Current asthma |
| `fev1_severity` | text | `0_normal` (FEV1 >= 80% predicted), `1_mild` (70 to <80), `2_moderate_plus` (<70), from `FEV1_pctpred`. The numeric prefixes keep `0_normal` as the reference when the package turns the text into a factor (levels sort alphabetically) |
| `age` | integer | 40-79 |
| `female` | 0/1 | |
| `race` | text | White, Black, Hispanic, Other; complete |
| `smoking` | integer 0/1/2 | Never / former / current; complete |
| `bmi` | number | kg/m2; 2.2% missing (MAR) |
| `income_cat` | integer 1-3 | Income category; 10.0% missing (MAR) |

### `pm25_truth.csv` (simulated; never passed to the package)

| Column | Description |
|---|---|
| `participant_id`, `unit_id` | As above |
| `pm25_true_ugm3` | True annual PM2.5 mean at the residence (ug/m3, 4 significant digits) |
| `cat_true` | True category, `cut(pm25_true_ugm3, c(-Inf, 9, 12, Inf), right = FALSE)`, the package's convention |
| `unit_true_logmean` | The unit's true log annual mean (m_u + nu_u) |
| `unit_model_logmean` | The model's predicted log annual mean for the unit (m_u) |
| `has_monitor` | 1 if the unit has a monitor within about 25 km |
| `distance_km` | Distance to that monitor (whole km); `NA` without a monitor |
| `bmi_true`, `income_true` | Covariates before missing values were introduced |

### `pm25_truth_effects.csv` (simulated; never passed to the package)

One row per outcome, outcome level and exposure term: `outcome`, `y_level`
(fev1_severity only), `term`, `scale`, `generating_effect`,
`population_oracle`, `lambda_cc_sdlog1`, `lambda_cc_sdlog015`,
`lambda_all_sdlog1`, `lambda_all_sdlog015` and `note` (see the two sections
below; "cc" is the complete case, the participants with a monitor value).

## How the data were generated

`generate_pm25()` follows the air template of the simulated datasets
(`../sim_helpers.R`: `sim_latent_exposure()` with every participant on the
modeled source). Default seed 20261122.

1. **Units.** 1,200 units [design: files near 1 MB, more than 1,000
   clusters], 60% of them urban [design].
2. **Participants.** 1 + NegBin(mean 4, size 1.2) per unit: 5,819
   participants, 16.5% of units with one participant, median 4, maximum 26
   [design].
3. **Latent truth.**
   - The model's predicted log annual mean of unit u is
     m_u = log(7.6) + 0.18 urban + N(0, 0.25) [design].
   - The unit's true log annual mean is m_u + nu_u, with Berkson model error
     nu_u ~ N(0, 0.12) [design]. The model then explains 83% of the variance
     of the true unit annual mean (82.5% at large n), a little below the
     cross-validated R2 of 0.89 for annual means at monitoring sites reported
     for a 1-km ensemble model (Di et al. 2019); a model can do worse away
     from the monitors it is validated against.
   - Each residence differs from its unit's true mean by eta_i ~ N(0, 0.08)
     on the log scale, which neither source sees [design].
   - Participant mean 8.96 ug/m3, median 8.54 (8.87 and 8.49 at large n)
     [design: a cohort in somewhat more polluted areas than the US as a
     whole; the 2023 US population-weighted annual mean was 8.2 ug/m3, AQLI
     2025 US fact sheet]. True shares <9 / 9-12 / 12+: 0.562 / 0.304 / 0.134
     (0.576 / 0.298 / 0.126 at large n). The true category means are 7.0,
     10.3 and 14.1 ug/m3.
4. **Modeled probabilities.** The category probabilities of
   lognormal(m_u, sqrt(0.12^2 + 0.08^2) = 0.144) at 9 and 12 ug/m3, rounded
   to 4 decimals with rows summing to 1. There is one row per unit, copied to
   every participant in it (no residence detail, `sd_xi = 0`) [design: model
   output averaged over each unit]. With Berkson error these probabilities
   are calibrated: the package's probabilities are right on average, and what
   remains is genuine uncertainty. The most likely category is the true one
   for 76.5% of participants.
5. **Monitor values.**
   - A unit has a regulatory monitor within about 25 km with probability
     0.45 (urban) or 0.12 (rural) [design: sparse monitoring. For scale,
     NRDC's 2023 analysis of EPA data lists 2,514 of 3,108 counties (81%)
     without a PM2.5 monitor, home to about 116 of 326 million people
     (36%); this cohort is more rural than the US population]. The distance
     is uniform on 1-25 km [design].
   - The monitor's annual mean is exp(true unit log mean + N(0,
     0.04 + 0.006 x distance_km)), 1 decimal [design: a farther monitor
     represents the unit less well; root-mean-square error 0.13 on the log
     scale]. The design notes for these examples used a constant 0.10; making
     the error grow with distance gives the synthetic weight below a reason
     and leaves lambda unchanged.
   - 67.8% of participants have no monitor value. Monitored participants are
     85% urban, the others 52%. Against a monitored participant's true value,
     log(monitor + 0.1) has an SD of 0.15: the sdlog these data imply,
     against the package default of 1.0.
6. **The weight (SYNTHETIC).** `pct_model_represented` stands for the share
   of the unit's population better represented by the model surface than by
   the monitor: 100 without a monitor, otherwise min(100, 20 + 3 x
   distance_km), i.e. 23-95 (mean 62 among monitored participants) [design:
   no published quantity corresponds to it]. geoExposeR uses it exactly as it
   uses the percentage on private wells for drinking water: the weight given
   to the modeled probabilities, with the rest given to the measured value.
7. **Covariates.**
   - Age uniform on 40-79 [design; NHANES 2007-2012 offered spirometry at
     ages 6-79]. Female 52%, race 70 / 12 / 12 / 6% White / Black / Hispanic /
     Other with unit-varying composition [design]. No race effect is built
     into any outcome [design].
   - Current smoking 12.5% at 40-44, 15.1% at 45-64 and 8.7% at 65-79
     **[calibrated: NHIS 2022 current cigarette smoking at ages 25-44 / 45-64 /
     65+, American Lung Association tables]**; former smoking 20 / 27 / 40% in
     the same bands [design]. Overall 57 / 31 / 12% never / former / current.
   - BMI ~ N(29.0, 6.5), at least 16, so 44% are obese **[calibrated: 44.8%
     at 40-59 and 42.8% at 60+, Hales et al. 2020]**.
   - Income category 1-3 (31 / 40 / 29%), lower among current smokers
     [design].
8. **Outcomes** (constants in `pm25_lung_defaults()`).
   - FEV1_pctpred = 97 + effect - 9 current smoker - 3 former smoker
     - 0.25 (BMI - 30)+ + 1.2 (income - 2) - 1 urban + b_u + e, with
     b_u ~ N(0, 2.5) and e ~ N(0, 13) [design: illustrative. 100% is the
     predicted value of a healthy never-smoker of the same sex, age, height
     and ethnic group (GLI-2012, Quanjer et al. 2012). Realized mean 93.2,
     SD 13.7; never-smokers average 95.1 with a 5th percentile of 73].
   - asthma ~ Bernoulli(plogis(-3.05 + log OR_k + 0.57 female + 0.03
     (BMI - 25)+ + 0.3 current smoker + a_u)), a_u ~ N(0, 0.3). The intercept
     and sex term were tuned on about 2.4 million simulated participants to
     **[calibrated: current asthma in 6.4% of men and 10.7% of women aged 18+,
     8.6% overall, CDC, NHIS 2024]**; the other terms are design. Realized
     here 6.5% / 11.4% / 9.0% (6.4 / 10.7 / 8.6% at large n).
   - fev1_severity follows from FEV1_pctpred: >= 80, 70 to <80, <70
     [design: illustrative bands. 70% is the boundary between "mild" (>70)
     and "moderate" (60-69) in the ATS/ERS severity table (Pellegrino et al.
     2005, Table 6); 80% is the traditional fixed limit of normal, which that
     statement advises replacing with the 5th-percentile lower limit of
     normal. Grading severity also presumes an abnormality has been found].
     Realized 83.3 / 12.2 / 4.5%.
   - The outcomes are generated independently of each other given exposure
     and covariates [design simplification; in real data asthma and low FEV1
     go together].
9. **Covariate missingness.** bmi with logit -3.9 + 0.02 (age - 60) (2.2%);
   income_cat with logit -2.2 + 0.02 (age - 60) (10.0%) [design]. Age is
   complete, so this is MAR. 11.9% miss at least one of the two.

**Confounding** runs only through `urban`: urban units have higher PM2.5
(+0.18 on the log scale, about 20%), and urban lowers FEV1 by 1 point for other
reasons. Asthma has no urban term, so `urban` confounds only FEV1 and its
band. Any adjustment set that includes `urban` estimates the exposure effect
without bias when the exposure is known. The other covariates add precision
and give the MICE example something to impute.

## True effects

Generating effects are step functions of the TRUE category (reference <9):
**FEV1 -1.5 (9-12) and -3.0 (12+) percentage points of predicted; asthma odds
ratio 1.2 (9-12) and 1.6 (12+)** [design: illustrative, with the direction of
published associations and larger sizes so that the oracle stands out from
its sampling error at this n].

- FEV1: about twice the Framingham association (Rice et al. 2015: 13.5 mL
  lower FEV1 per 2 ug/m3, 95% CI 26.6 to 0.3 mL lower, among 6,339
  participants without current smokers) applied to the 3.2 and 7.0 ug/m3
  differences between the true category means here, taking a predicted FEV1
  of about 2.8 L: about 0.8 and 1.7 points.
- Asthma: the meta-analytic odds ratio for incident childhood asthma is 1.03
  (1.01-1.05) per ug/m3 (Khreis et al. 2017), 1.10 and 1.23 over the same
  differences; the log odds ratios here are about 2 times larger. The design
  notes for these examples proposed 1.4 for 12+. At this n that put the
  oracle only 2.6 standard errors from 0 on average (12 seeds), below the 3-5
  the notes ask for, so it was rounded up to 1.6 (on average 3.5 standard
  errors, range 1.3-5.0).

`population_oracle` is the implied effect on the analysed outcome: one
fixed-effects fit (lm, glm or nnet::multinom) with the true category on about
500,000 simulated participants (seed 20261123), with the adjustment sets of the
example script (full for FEV1, reduced for asthma and fev1_severity). The
asthma log odds ratio is conditional on the unit effect and BMI in the
generator, and marginal over them in this fit. fev1_severity is derived from
FEV1, so its log odds ratios exist only as this value. Standard errors are
about 0.04 / 0.06 (FEV1), 0.012 / 0.015 (asthma) and 0.01-0.02 (fev1_severity).

| Outcome | Term | Generating | Population (implied) |
|---|---|---|---|
| FEV1_pctpred | 9-12 / 12+ | -1.5 / -3.0 | -1.56 / -3.04 |
| asthma | 9-12 / 12+ | log OR 0.182 / 0.470 (OR 1.2 / 1.6) | log OR 0.196 / 0.455 (OR 1.22 / 1.58) |
| fev1_severity 1_mild vs 0_normal | 9-12 / 12+ | derived | log OR 0.181 / 0.337 |
| fev1_severity 2_moderate_plus vs 0_normal | 9-12 / 12+ | derived | log OR 0.285 / 0.554 |

The example fits glmer and mblogit with unit random intercepts, which estimate
conditional odds ratios, slightly further from 0 than the marginal values above.

## Calibration: realized vs target

The generator prints this table every time it runs (seed 20261122):

| Quantity | Realized | Target | Label |
|---|---|---|---|
| Model R2 for the unit annual mean | 0.833 | 0.825 at large n | design; below the 0.89 cross-validated annual R2 at monitors (Di et al. 2019) |
| True PM2.5, participant mean / median (ug/m3) | 8.96 / 8.54 | 8.87 / 8.49 at large n | design; the 2023 US population-weighted mean was 8.2 (AQLI 2025) |
| True shares <9 / 9-12 / 12+ | 0.562 / 0.304 / 0.134 | 0.576 / 0.298 / 0.126 (large n) | design |
| Monitor value missing (participants) | 67.8% | about 68% | design; 81% of US counties (36% of the population) have no PM2.5 monitor (NRDC 2023) |
| Urban share, monitored / unmonitored | 0.85 / 0.52 | | design |
| Implied measured-data sdlog | 0.15 | about 0.15 | design |
| Current smoking 40-44 / 45-64 / 65-79 | 0.096 / 0.155 / 0.086 | 0.125 / 0.151 / 0.087 | calibrated: NHIS 2022 (American Lung Association tables); 0.124 / 0.150 / 0.087 at large n |
| Obesity (BMI >= 30), 40-59 / 60-79 | 0.440 / 0.430 | 0.448 / 0.428 | calibrated: Hales et al. 2020 |
| Current asthma, men / women / all | 0.065 / 0.114 / 0.090 | 0.064 / 0.107 / 0.086 | calibrated: CDC, NHIS 2024; 0.064 / 0.107 / 0.086 at large n |
| FEV1 % predicted, mean / SD | 93.2 / 13.7 | about 93 / 13.6 | design |
| fev1_severity normal / mild / moderate+ | 0.833 / 0.122 / 0.045 | about 0.83 / 0.12 / 0.05 | design |
| Missing bmi / income_cat / either | 0.022 / 0.100 / 0.119 | 0.02 / 0.10 / 0.12 | design |
| Age mean; female | 59.2; 0.51 | 59.5; 0.52 | design |

The 40-44 smoking band holds only about 700 participants, hence its sampling
error; the large-n check matches all three bands.

## Attenuation factor lambda

geoExposeR draws each participant's category from the combined probabilities
P. Given P the draw is independent of the true category, so for one category
indicator in a linear model the pooled coefficient is about lambda_k x (true
effect), with

    lambda_k = Cov(1{true category = k}, P_k) / [mean(P_k) (1 - mean(P_k))].

`attenuation_lambda()` in `../sim_helpers.R` computes it from the
probabilities the package itself forms (`exposure_probabilities()`); for log
odds ratios it is an approximation.

| Probabilities | 9-12 | 12+ | 9-12 / 12+ at large n |
|---|---|---|---|
| Model alone (no monitor data) | 0.301 | 0.518 | 0.297 / 0.493 |
| sdlog 0.15 (matches the monitor data), all participants | 0.303 | 0.516 | 0.302 / 0.495 |
| sdlog 0.15, complete case (monitored participants) | 0.282 | 0.514 | 0.293 / 0.499 |
| sdlog 0.5, all participants | 0.275 | 0.444 | 0.273 / 0.418 |
| sdlog 1.0 (package default), all participants | 0.275 | 0.404 | 0.272 / 0.378 |
| sdlog 1.0, complete case | 0.197 | 0.273 | 0.202 / 0.255 |

The model is informative, so lambda is much larger than for the arsenic
example. Three things keep it well below 1: the model's unit-level error, the
residence-level variation that neither source sees, and the narrow 9-12 band.

**The monitor adds little.** Among monitored participants lambda for 12+ is
0.52 with the model alone, 0.47 with the monitor alone (sdlog 0.15) and 0.51
with the package's weighted average. geoExposeR averages the two sources'
probabilities rather than combining their evidence. For drinking water that
matches how exposure arises (a participant drinks from one source or the
other). Here both sources estimate the same concentration with similar
accuracy, so averaging them does not sharpen the probabilities. A wide sdlog
blurs the monitor's information and lowers lambda, most of all in the
complete case.

**Leakage between categories.** lambda looks at one category at a time. When
a draw misses the true category it usually lands in the neighbouring one, so
the coefficient of a drawn category also picks up part of its neighbour's
effect. For a linear model without covariates the expected coefficients are
M x (true effects), where M (rows: drawn category, columns: true category)
is, for sdlog 0.15 and all participants:

|  | true 9-12 | true 12+ |
|---|---|---|
| drawn 9-12 | 0.338 | 0.148 |
| drawn 12+ | 0.184 | 0.567 |

The diagonal is close to lambda. Because the 12+ effect is twice the 9-12
effect, the 9-12 estimate absorbs part of the 12+ effect and ends up further
from 0 than lambda x oracle. The random intercept pulls both estimates back
toward 0: everyone in a unit shares one probability row, so the differences
between their draws carry no exposure information. `attenuation_matrix()` in
`../sim_helpers.R` computes M; the example script uses
`analysis_attenuation()`, which builds it for each analysis with its
covariates and, for lmer, its random intercept, and prints that
Lambda x oracle. On the committed sample (call A's settings, 60 draws,
`seed = 12345`), the pooled lmer estimate was -0.97 (9-12) and -1.84 (12+),
against lambda x oracle -0.48 / -1.42 and M x oracle -0.94 / -1.85; the same
draws fitted with lm (no random intercept) gave -1.09 / -2.16. Lambda x
oracle with the covariates and the random intercept is -0.79 / -1.58 on this
sample, further from the pooled estimates than M x oracle, because it
inherits the oracle's sampling error. The exact expectation over draws for
this sample, E[D'QD]^-1 E[D]'Qy (D the drawn indicators, Q the projection
that removes the covariates, y the outcome), uses the outcome instead of the
oracle: -0.97 / -1.84 with the random-intercept weighting and -1.08 / -2.15
without it, matching the lmer and lm fits.

**Pooled estimates over 12 simulated cohorts** (seeds 1-12 with the default
settings; FEV1_pctpred, all participants, sdlog 0.15, full covariate set):

| | 9-12 | 12+ |
|---|---|---|
| Oracle (true category): mean (SD; mean SE) | -1.31 (0.54; 0.44) | -2.91 (0.66; 0.62) |
| lambda: mean (range) | 0.30 (0.27-0.32) | 0.49 (0.43-0.58) |
| lambda x oracle, mean | -0.39 | -1.42 |
| M x oracle, mean | -0.87 | -1.85 |
| Lambda x oracle with the covariates and the random intercept (the script's value), mean | -0.76 | -1.63 |
| Exact expectation over draws, mean | -0.70 | -1.51 |
| geoExposeR, 5 draws: mean (mean SE) | -0.72 (0.56) | -1.51 (0.77) |
| geoExposeR, 40 draws: mean (mean SE) | -0.68 (0.56) | -1.51 (0.74) |
| SD of (5-draw estimate - lambda x oracle / Lambda x oracle) | 0.24 / 0.19 | 0.27 / 0.25 |
| Estimate more than 1.96 SE from 0, 5 / 40 draws | 2 / 0 of 12 | 6 / 7 of 12 |
| Complete case (B), 5 draws: mean (mean SE); more than 1.96 SE from 0 | -0.96 (0.97); 0 of 12 | -1.88 (1.21); 2 of 12 |

So for 12+ the pooled mean happens to sit near lambda x oracle (-1.51 vs
-1.42), while the 9-12 estimate runs well beyond it (-0.68 vs -0.39, 40
draws). Lambda x oracle with the covariates and the random intercept is
within about 0.1 of both pooled means, and the exact expectation over draws,
which uses each cohort's outcome instead of its oracle, matches them.
geoExposeR widens the intervals for exposure uncertainty, but it does not
remove the attenuation: the oracle was on average 4.7 standard errors from 0
for 12+, the pooled estimate about 2. Restricting to the monitored third (the
complete case) loses more precision than it could gain. The simulation is also a best case: the model
error is Berkson, the probabilities are calibrated and nothing about the
monitors is systematically biased.

## Using the data with geoExposeR

`examples/run_simulated_pm25.R` runs the full example (41-46 s here). The
arguments shared by its calls are:

```r
perform_sensitivity_analysis(
  ndraws = 5,
  model_prob_csv = "examples/simulated/pm25_lung/pm25_model_prob.csv",
  conc_data_csv = "examples/simulated/pm25_lung/pm25_measured_conc.csv",
  birth_data_txt = "examples/simulated/pm25_lung/pm25_health.txt",
  regression_formula = paste(
    "~ as.factor(ExposureLevel) + age + female + as.factor(race) +",
    "as.factor(smoking) + bmi + as.factor(income_cat) + urban +",
    "(1 | unit_id)"),
  output_dir = "examples/output_simulated_pm25/<call>",  # one per call
  targets = "FEV1_pctpred",
  id_col = "participant_id", record_id_col = "participant_id",
  prob_cols = c("p_lt9", "p_9to12", "p_ge12"), pop_well_col = "row_weight",
  conc_raw_col = "monitor_pm25_ugm3", pwell_col = "pct_model_represented",
  conc_cutoffs = c(9, 12), cat_label = c("<9", "9-12", "12+"),
  drop_cat_label_ref = "<9", model_type = "mixed",
  default_sdlog = 0.15, seed = 12345, impute_vars = NULL, mice_covs = NULL
)
```

Points to note:

- **Package default vs complete case.** Without a monitor value a participant
  keeps the modeled probabilities alone (the package default). That is the
  primary analysis here: two thirds of the cohort has no monitor, and the
  monitored third is mostly urban. For a complete-case analysis, filter only
  the health file to participants with a non-missing `monitor_pm25_ugm3` and
  keep the exposure files and seed: the package draws every participant's
  categories in probability-file order before merging, so both runs share
  each overlapping participant's draws. (In the arsenic example most
  participants have a measured value, and the complete case is the primary
  analysis.)
- **sdlog.** The package turns a measured value c into lognormal(log(c + 0.1),
  `default_sdlog`) probabilities. Annual means at a monitor are precise, so
  set `default_sdlog` to their spread (about 0.15 here). With the package
  default of 1.0, a monitor reading of 8 ug/m3 gets a 35% chance of 12+.
- **The weight is synthetic.** With real data, choose and justify the weight
  given to the model where a monitor exists; 100 where there is none.
- **Binary outcome:** `targets = "asthma"`, `model_family = "binomial"` (0/1
  integer). **Multi-category outcome:** `targets = "fev1_severity"`,
  `model_family = "multinomial"` (text, made a factor; fitted with
  mclogit::mblogit). mclogit 0.9.x warns "Inner iterations did not coverge" on
  PQL steps even when the fit converges; `run_call()` counts and hides only
  that message. The example fits both with the smaller formula
  `~ as.factor(ExposureLevel) + age + female + as.factor(smoking) + urban +
  (1 | unit_id)`, which keeps the confounder and saves run time.
- **Covariate imputation:** `impute_vars = c("bmi", "income_cat")`,
  `mice_covs = c("age", "female", "smoking", "FEV1_pctpred",
  "ExposureLevel")`, `mice_m = 1`, `mice_method = "pmm"`. The imputed
  covariates are numeric or integer codes. geoExposeR passes the same `seed`
  to the mice() call of every exposure draw, so when the data given to mice
  are identical in every draw, every draw gets the same imputed values and
  the covariate-imputation uncertainty is lost. Listing `ExposureLevel`
  (which differs between draws) and the outcome in `mice_covs` avoids this.
  Only the first completed dataset of each mice() call is used, so
  `mice_m = 1` is enough.
- `urban` is already a 0/1 column, so no `rucc_col` is needed.
- `output_dir`: the parent folder must exist, and `<target>_pooled_results.csv`
  is overwritten, so give every call its own folder.

## Regenerating the files

From the package root:

    Rscript examples/simulated/pm25_lung/generate_pm25.R

This rewrites the five data files byte for byte (same seed, R >= 3.6 sampling;
`sim_set_seed()` fixes the RNG kinds) and prints the calibration report, the
lambda table and the implied population effects. It takes about 7 s, almost
all of it the 500,000-participant population check; the data alone take about
0.1 s. From R, `generate_pm25()` returns the tables without writing anything;
its arguments expose the knobs (model error, residence variation, monitor
coverage and error, the synthetic weight, effect sizes, unit count, seed).
`population_n_units = 0` skips the population check.

## Sources

Checked against the publication or web page for this README: US EPA 2024
fact sheet; AQLI 2025 US fact sheet; Di et al. 2019 (abstract); NRDC 2023;
Pellegrino et al. 2005 (Table 6); CDC asthma data (NHIS 2024); American Lung
Association smoking tables (NHIS 2022); Hales et al. 2020; Rice et al. 2015
(abstract); Khreis et al. 2017 (abstract); NHANES spirometry documentation.
Quanjer et al. 2012 is cited for the definition of percent predicted only.

- US EPA (2024). Final rule to strengthen the National Ambient Air Quality
  Standards for particulate matter: fact sheet (February 7, 2024). The
  primary annual PM2.5 standard is revised from 12.0 to 9.0 ug/m3; the
  24-hour standard is retained at 35 ug/m3.
- Energy Policy Institute at the University of Chicago (2025). Air Quality
  Life Index: United States fact sheet. Population-weighted annual PM2.5
  8.2 ug/m3 in 2023; 308 of 3,137 counties above 9 ug/m3.
- Di Q et al. (2019). An ensemble-based model of PM2.5 concentration across
  the contiguous United States with high spatiotemporal resolution. Environ
  Int 130:104909. doi:10.1016/j.envint.2019.104909. 1-km model;
  cross-validated R2 0.86 (daily) and 0.89 (annual).
- Limaye V (2023). Local air quality monitoring lagging across U.S., NRDC
  finds. Natural Resources Defense Council, January 6, 2023. Table of modeled
  2018 county PM2.5: 2,514 of 3,108 counties, with about 116 of 326 million
  people (2019), lack a PM2.5 monitor.
- Quanjer PH et al. (2012). Multi-ethnic reference values for spirometry for
  the 3-95-yr age range: the global lung function 2012 equations. Eur Respir
  J 40(6):1324-1343.
- Pellegrino R et al. (2005). Interpretative strategies for lung function
  tests. Eur Respir J 26(5):948-968. Table 6: FEV1 % predicted >70 mild,
  60-69 moderate, 50-59 moderately severe, 35-49 severe, <35 very severe;
  the lower limit of normal is the 5th percentile.
- CDC. Most recent national asthma data (NHIS 2024): current asthma in 8.6%
  of adults aged 18+; 6.4% of men and 10.7% of women.
- American Lung Association. Adult cigarette smoking rates by sex, race and
  age (analysis of NHIS 1965-2022): in 2022, 12.5% at 25-44, 15.1% at 45-64,
  8.7% at 65+.
- Hales CM, Carroll MD, Fryar CD, Ogden CL (2020). Prevalence of obesity and
  severe obesity among adults: United States, 2017-2018. NCHS Data Brief
  no. 360. Obesity 44.8% at 40-59, 42.8% at 60+.
- Rice MB et al. (2015). Long-term exposure to traffic emissions and fine
  particulate matter and lung function decline in the Framingham Heart Study.
  Am J Respir Crit Care Med 191(6):656-664. 13.5 mL lower FEV1 (95% CI 26.6
  to 0.3) per 2 ug/m3 of PM2.5; 6,339 participants, current smokers
  excluded.
- Khreis H et al. (2017). Exposure to traffic-related air pollution and risk
  of development of childhood asthma: a systematic review and meta-analysis.
  Environ Int 100:1-31. PM2.5: OR 1.03 (1.01-1.05) per 1 ug/m3.
- CDC, NCHS. NHANES 2007-2008 and 2011-2012 spirometry documentation:
  participants aged 6-79 were eligible.
