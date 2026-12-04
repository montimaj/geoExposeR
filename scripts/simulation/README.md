# Simulation Study of geoExposeR

This directory holds a simulation study of the statistical properties of `perform_sensitivity_analysis()`. It is planned and reported with the ADEMP structure (aims, data-generating mechanisms, estimands, methods, performance measures) of Morris, White and Crowther (2019). It is summarized in Section 3.2 of the SoftwareX paper. The study was run with geoExposeR 1.2.0, with 1,000 replicates per scenario. The scripts are not part of the package build.

| File | Contents |
|---|---|
| `sim_functions.R` | Scenarios, data generation, methods, estimands and performance measures |
| `run_simulation.R` | Runs the scenarios and saves each one's replicates to `results/raw/<scenario>.rds` |
| `summarize_simulation.R` | Computes the performance measures (`results/performance.csv`) and the tables below (`results/tables.md`) |

To reproduce the study, run these commands from the repository root, with geoExposeR 1.2.0 installed:

```sh
Rscript scripts/simulation/run_simulation.R 1000 8 main,model,sdlog,spatial
Rscript scripts/simulation/summarize_simulation.R
```

- **Arguments of `run_simulation.R`.** They are the number of replicates, the number of cores, and the sub-studies to run.
- **Seeds and resuming.** Every replicate has its own seed: `100000 × scenario number + replicate`. Results therefore do not depend on the number of cores, and a scenario already saved is skipped, so an interrupted run can be resumed.
- **Two processes.** A fourth argument, `reverse`, runs the scenarios from last to first. A second process can then work through the list from the other end.
- **Run time.** The full study took about 80 minutes on an Apple M2 Max laptop, with two processes on 8 and 3 of its 12 cores. With 8 cores alone, allow about two hours.

## Aims

The study evaluates the population-weighted multiple imputation of exposure categories that geoExposeR implements. It estimates:

- the bias of the pooled exposure effects, relative to the true effects and to the method's own large-sample limit;
- the accuracy of the pooled standard errors;
- the coverage of the 95% confidence intervals;
- the type I error and the power of the tests of the exposure effects.

Two comparators bracket geoExposeR:

- **The oracle.** An analysis of the true exposure categories, which is not possible in practice.
- **The modal analysis.** A naive analysis of each unit's most probable category.

Sub-studies show how the results depend on:

- the model type, when several health records share a unit's exposure;
- a misspecified lognormal standard deviation (`sdlog`);
- spatially correlated errors of the exposure model.

## Data-Generating Mechanisms

Each replicate simulates one study with *G* exposure units (for example, counties).

- **Exposure.** Each unit has a true log-concentration *L*<sub>g</sub> ~ N(*μ*, 1.2²). The exposure model predicts it as *x*<sub>g</sub>, so that *L*<sub>g</sub> = *x*<sub>g</sub> + *s*·*ε*<sub>g</sub>, with *x*<sub>g</sub> ~ N(*μ*, 1.2² − *s*²) and *ε*<sub>g</sub> ~ N(0, 1).
- **Accuracy.** The prediction-error standard deviation *s* is 0.4, 0.8 or 1.1, for high, moderate and low accuracy. The correlations between predicted and true log-concentration are then 0.94, 0.75 and 0.40.
- **Categories.** The true category of a unit is that of exp(*L*<sub>g</sub>) with the cutoffs 5 and 10 (<5, 5–10, ≥10). With *μ* = 0.4, the distribution of the categories is skewed, like private-well arsenic: 84%, 10% and 6% of units. With *μ* = log 5, it is balanced: 50%, 22% and 28%.
- **Health records.** Each unit has 1 + Poisson(4) health records, five on average. A record's outcome is *y* = *β*<sub>5–10</sub>·1[5–10] + *β*<sub>≥10</sub>·1[≥10] + 0.3*z* + *u*<sub>g</sub> + *e*, where *z* ~ N(0, 1) is a covariate, *u*<sub>g</sub> ~ N(0, ICC) is a unit effect, and *e* ~ N(0, 1 − ICC), with an intraclass correlation (ICC) of 0.1. The effects are in residual-standard-deviation units: none (0, 0), small (0.1, 0.2) or moderate (0.25, 0.5).
- **Main study.** *G* = 50, 200 or 1,000 units × 3 accuracies × 2 category distributions × 3 effect sizes: 54 scenarios.
- **Model choice.** *G* = 200, moderate accuracy, balanced categories. ICC of 0, 0.1 or 0.3 × on average 2, 5 or 20 records per unit (1 + Poisson(1, 4 or 19)) × no or moderate effects: 18 scenarios. Each is analyzed with a fixed-effects and a mixed-effects model.
- **Misspecified `sdlog`.** *G* = 200, moderate accuracy (true *s* = 0.8), both category distributions. The analysis assumes `sdlog` = 0.4, 0.6, 0.8, 1.0 or 1.2, with no or moderate effects: 20 scenarios.
- **Spatially correlated errors.** *G* = 200, moderate accuracy, balanced categories, with the units divided among 20 regions. A share *φ* = 0, 0.3, 0.6 or 0.9 of the prediction-error variance is shared by the units of a region: *ε*<sub>g</sub> = √*φ*·*η*<sub>region</sub> + √(1 − *φ*)·*δ*<sub>g</sub>. No or moderate effects: 8 scenarios.

## Estimands

The estimand is the effect *β*<sub>k</sub> of category *k* (5–10 or ≥10) relative to <5 µg/L.

**The large-sample limit of geoExposeR.** Its pooled estimate converges to a different quantity, because the categories are imputed from the probabilities alone, without the outcome. Let *D* be the indicators of the true 5–10 and ≥10 categories and *p*(*x*) the imputation probabilities of a unit with prediction *x*. An imputed category *D*\* is drawn from *p*(*x*) independently of *D* given *x*. The regression of the outcome on *D*\* then converges to Λ*β*, with

Λ = Var(*D*\*)<sup>−1</sup> Cov(*D*\*, *D*) = (diag(*π*) − *ππ*′)<sup>−1</sup> Cov(*p*(*x*), *D*),

where *π* is the mean of *p*(*x*). For one binary exposure, Λ is the scalar *λ* = Var(*p*)/(*π*(1 − *π*)), between 0 and 1, which is the share of the variance of the imputed exposure that the probabilities explain. The estimates are therefore attenuated toward the null, the more so the less the probabilities separate the categories.

**Why the tests are conservative.** For one binary exposure and no effect, the within-imputation variance of Rubin's rules is about *σ*²/(*nπ*(1 − *π*)). The between-imputation variance is about (1 − *λ*) times that. The variance of the pooled estimate across studies is only about *λ* times it. Rubin's total variance therefore overstates the variance of the estimate by a factor of about (2 − *λ*)/*λ*. This is an instance of an imputation model that is uncongenial to the analysis model (Meng, 1994): it omits the outcome.

**The limit of the modal analysis.** It converges to Var(*M*)<sup>−1</sup> Cov(*M*, *D*)*β*, where *M* holds the indicators of the most probable category.

`method_limits()` computes both limits by Monte Carlo integration, with 2 million units per scenario.

## Methods

All three methods fit, with `perform_sensitivity_analysis()`, a linear mixed model with a random intercept for the unit, `~ as.factor(ExposureLevel) + z + (1 | id)`. The model-choice sub-study also fits the fixed-effects model `~ as.factor(ExposureLevel) + z`.

- **geoExposeR** imputes the categories 20 times (`ndraws = 20`, the pilot size of the two-stage procedure). Its probabilities come from Eq. (1) of the paper, computed by the package from each unit's lognormal parameters: `conc_meanlog` = *x*<sub>g</sub> and `conc_sdlog` = *s*, or the assumed value in the `sdlog` sub-study. The private-well share is 0, so the measured probabilities are used alone.
- **The oracle** gives each unit its true category (probabilities of 0 and 1, `ndraws = 1`).
- **The modal analysis** gives each unit the most probable category of the same probabilities (`ndraws = 1`). It cannot estimate an effect when no unit's most probable category is that category; such replicates are counted as not estimable.

## Performance Measures

For each method, model and exposure term, the following measures are reported, each with its Monte Carlo standard error (Morris and others, 2019, Table 6):

- **Bias.** The mean estimate minus *β*, and the mean estimate compared with the method's limit.
- **Standard errors.** The empirical standard error (the standard deviation of the estimates), the model-based standard error (the root mean of the squared pooled standard errors), and the relative error of the model-based standard error.
- **Coverage.** The coverage of *β* and of the method's limit by the 95% confidence intervals.
- **Rejection rate.** The share of p < 0.05: the type I error without an effect, and the power with one.
- **Other.** The mean `fmi`, and the share of replicates in which a dataset was skipped or a term was pooled over fewer datasets.

With 1,000 replicates, the Monte Carlo standard error of a coverage of 95% is 0.7 percentage points, and that of a type I error of 5% is 0.7 points.

## Results

All 100 scenarios ran 1,000 replicates each, and no model fit failed. The tables at the end of this file are `results/tables.md`; `results/performance.csv` has every performance measure with its Monte Carlo standard error.

- **geoExposeR** gave an estimate in at least 999 of the 1,000 replicates of every scenario.
- **The oracle** could not estimate the effect of a category in a replicate without a unit truly in that category (up to 64 of 1,000 replicates for ≥10 µg/L with 50 units and skewed categories).
- **The modal analysis** could not estimate the effect of a category when no unit's most probable category was that category. The tables give the share of replicates in which it could.

### Main Study

- **The oracle analysis behaved as expected.** Its mean estimates were within 2.4 Monte Carlo standard errors of the true effects (beyond 2 in 3 of 108 comparisons, as expected by chance), its type I error was 3.7–7.0%, and its confidence intervals covered the true effect in 93.0–97.7% of replicates. This checks the data generation and the analysis model. With 50 units, its type I error was slightly high (5.7% on average, against 5.2% with 200 units and 4.8% with 1,000). This is consistent with the degrees of freedom of lme4 models, which count records (about 250 here) although the exposure varies between only 50 units: a t statistic with 46 degrees of freedom exceeds the critical value for 246 in 5.5% of samples.
- **geoExposeR estimates Λ*β*, not *β*.** Its mean estimates were within 0.024 of the limit Λ*β* in every scenario: within 3.0 Monte Carlo standard errors, with 2 of 108 comparisons beyond 2.58, as expected by chance. Λ*β* was 70–78% of the true effect with high accuracy, 35–44% with moderate accuracy, and 7–13% with low accuracy.
- **Its standard errors are too large, and its tests conservative.** Rubin's rules overstated the empirical standard error by 23–117% with high accuracy, 80–248% with moderate accuracy, and 241–431% with low accuracy. The type I error was 0.0–1.6%, below the nominal 5% in every scenario, and the confidence intervals covered Λ*β* in 97.8–100% of replicates. The mean fraction of missing information was 0.19–0.51.
- **Coverage of the true effect falls as the number of units grows.** The intervals are centered on Λ*β* and narrow as the number of units grows, so they exclude *β* more often. With 50 units, they covered *β* in 82.6–100% of replicates; with 1,000 units, in as few as 0% (32.7–100% with high accuracy).
- **Power.** The modal analysis could be estimated in at least 100 replicates in 55 of the 72 comparisons with an effect (scenario and term). There, geoExposeR had less power in 51 comparisons, the same power (100%) in 3, and more power in 1 (5–10 µg/L, 1,000 units, balanced categories, moderate accuracy: 20.1% against 8.9%). In the other 17 comparisons, geoExposeR's power was 0% too: for 5–10 µg/L with low accuracy, it detected no effect in any scenario, even with 1,000 units and a moderate effect, where the oracle's power was 99.8–100%. Over all 72 comparisons, geoExposeR's power was below 5% in 52, and 0.0–0.1% with low accuracy. For example, with 200 units, balanced categories and a moderate effect, the power for ≥10 µg/L was 98.9%, 37.5% and 0.0% with high, moderate and low accuracy. The modal analysis had 99.6%, 84.8% and 28.2%, and the oracle 100%.
- **The modal analysis.** It could not estimate the effect of 5–10 µg/L with low accuracy in any replicate, because that category was never the most probable one. With moderate accuracy, it could in 5–71% of replicates with skewed categories and in 19–99% with balanced ones. Where it could be estimated in at least 100 replicates, its type I error was 2.3–8.6%. Its estimates were attenuated too, to 26–95% of the true effect, and its intervals, which treat the most probable category as known, covered the true effect in as few as 0% of replicates.
- **Datasets skipped or left out of pooling.** A dataset was skipped in at most 0.7% of replicates. With 50 units and skewed categories, a term was pooled over fewer than the 20 datasets in up to 69.7% of replicates (over 18.8 datasets on average for ≥10 µg/L). In these scenarios, the coverage of Λ*β* was still at least 99.2%, and the type I error at most 0.8%.

### Sub-Studies

- **Model choice.** A fixed-effects model ignores the clustering of records within units.
    - *Oracle.* With 20 records per unit and an ICC of 0.3, the fixed model understated the standard errors by up to 63% and raised the type I error to 47.1%. The mixed model kept the type I error at 3.3–6.3% in every scenario.
    - *geoExposeR.* The type I error stayed at or below 1.7% with either model, because the standard errors are conservative. The fixed model used up much of that margin, though: with 20 records per unit and an ICC of 0.3, it cut the overstatement of the standard error of the ≥10 µg/L effect from 88% (mixed) to 28%. This sub-study used moderate accuracy. With high accuracy, the standard errors are less inflated (by 23–30% for ≥10 µg/L with balanced categories in the main study), so this margin may not cover the clustering, and a fixed model could make geoExposeR's tests anti-conservative.
    - *No clustering.* With an ICC of 0 and no effect, the two models gave the same results. With an effect, misclassification itself makes the records of a unit share part of their residual, so the mixed model gave larger standard errors even with an ICC of 0: for ≥10 µg/L with 20 records per unit, 0.064 against 0.055, with an empirical standard error of 0.032.

  A random intercept for the unit (`model_type = "mixed"`, the default, or `"random"`) is therefore the right choice when units have several records.
- **Misspecified `sdlog`.** The true prediction-error standard deviation was 0.8.
    - *Smaller assumed values.* An assumed `sdlog` of 0.4 or 0.6 gives sharper probabilities. For ≥10 µg/L with balanced categories, the estimates were less attenuated: 57% and 50% of the true effect, against 44% with the correct value. The power was higher: 74.9% and 60.7%, against 38.9%.
    - *Larger assumed values.* An assumed `sdlog` of 1.0 or 1.2 attenuated the estimates further, to 37% and 32%, and lowered the power to 16.5% and 6.2%.
    - *Validity.* In every case, the estimates matched the limit computed with the assumed `sdlog`. The type I error was at most 1.2%, and the intervals covered that limit in at least 98.8% of replicates.

  A misspecified `sdlog` therefore changes the attenuation and the power, but the tests remain conservative.
- **Spatially correlated prediction errors.** Sharing 30%, 60% or 90% of the prediction-error variance within 20 regions changed no performance measure beyond Monte Carlo error. For ≥10 µg/L with a moderate effect, the mean estimate was 0.217–0.220 (Λ*β* = 0.218), its empirical standard error 0.062–0.066, and the power 35.0–37.7%. The type I error was at most 0.1%, and the coverage of Λ*β* at least 99.9%.
    - *Why.* Without an effect, the outcome does not depend on the true categories, so correlated prediction errors cannot change the type I error. With an effect, they correlate within regions only the part of the residual that comes from misclassification, which was small here compared with the other residual variation.
    - *Limits.* Here the predictions and the outcome did not vary by region, and geoExposeR's standard errors were 80–235% too large, which could hide a small increase in variance. Correlated errors may matter more with fewer, larger regions, with spatially clustered predictions, with larger effects, or with a more accurate exposure model. geoExposeR still treats the units' categories as independent.

### What the Results Mean

- **geoExposeR tests associations conservatively.** Its p-values and confidence intervals allow for the exposure uncertainty that the probabilities express, and more: without an effect, its type I error was below 2% in every scenario. A significant association therefore holds up once that uncertainty is allowed for. A non-significant one may reflect a lack of power: geoExposeR's power was below 5% in 52 of the 72 comparisons with an effect, and 0.0–0.1% with low accuracy.
- **A category's contrast can carry another category's effect.** Λ is not diagonal: misclassification between 5–10 and ≥10 µg/L puts part of the ≥10 µg/L effect into the 5–10 µg/L contrast (for example, 18% of it with moderate accuracy and balanced categories). A significant contrast therefore shows an association with the exposure, but not by itself that its own category has an effect. The simulation tested only the null hypothesis of no effect in any category.
- **Its effect estimates are attenuated.** The pooled effects are associations with the imputed exposure. They are attenuated relative to the effects of the true exposure, by a factor that depends on how well the probabilities separate the categories, which the package does not estimate. Estimating the effect of the true exposure requires a measurement-error correction. If the probabilities are correct, Λ depends only on them, so a correction such as regression calibration, which regresses the outcome on the probabilities, could estimate it (Carroll and others, 2006); validation data are needed to check the probabilities.
- **Compared with the modal analysis.** Where it could be estimated, the naive analysis of the most probable category was less attenuated and more powerful, with a type I error near 5%. But it cannot estimate the effect of a category that is rarely the most probable one. In the worked example of the SoftwareX paper, for instance, every county is most probably below 5 µg/L. Its intervals also treat the exposure as known.
- **Model choice.** Use a random intercept for the unit when units have several health records.

## Tables

These are the tables of `results/tables.md`.

- **Accuracy.** The accuracy of the exposure model: high, moderate and low are correlations of 0.94, 0.75 and 0.40 between the predicted and the true log-concentration.
- **Estimable.** The share of replicates with an estimate.
- **SE rel. error.** The relative error of the model-based standard error, compared with the empirical standard error.
- **Λβ.** The large-sample limit of geoExposeR's estimate.

Table 3 of the SoftwareX paper shows the scenarios with 200 units, for ≥10 µg/L.

### Main study: no effect

| Units | Distribution | Accuracy | Term | Type I error, % (estimable, %): Oracle | geoExposeR | Modal | geoExposeR SE rel. error, % | geoExposeR mean fmi |
|---|---|---|---|---|---|---|---|---|
| 50 | skewed | high | 5-10 | 6.7 (99) | 0.0 (100) | 4.4 (99) | 116.9 | 0.39 |
| 50 | skewed | high | 10+ | 5.2 (95) | 0.8 (100) | 4.5 (92) | 57.8 | 0.28 |
| 50 | skewed | moderate | 5-10 | 5.8 (100) | 0.0 (100) | 10.9 (6) | 242.8 | 0.47 |
| 50 | skewed | moderate | 10+ | 4.3 (94) | 0.0 (100) | 4.9 (86) | 161.3 | 0.43 |
| 50 | skewed | low | 5-10 | 7.0 (100) | 0.0 (100) | – (0) | 398.1 | 0.50 |
| 50 | skewed | low | 10+ | 6.5 (96) | 0.0 (100) | 6.2 (3) | 358.3 | 0.49 |
| 50 | balanced | high | 5-10 | 6.7 (100) | 0.0 (100) | 5.7 (100) | 108.2 | 0.39 |
| 50 | balanced | high | 10+ | 4.5 (100) | 1.3 (100) | 5.0 (100) | 27.9 | 0.20 |
| 50 | balanced | moderate | 5-10 | 5.3 (100) | 0.0 (100) | 2.3 (22) | 226.1 | 0.48 |
| 50 | balanced | moderate | 10+ | 6.8 (100) | 0.2 (100) | 6.4 (100) | 85.5 | 0.38 |
| 50 | balanced | low | 5-10 | 5.5 (100) | 0.0 (100) | – (0) | 417.0 | 0.50 |
| 50 | balanced | low | 10+ | 4.5 (100) | 0.0 (100) | 6.3 (100) | 248.8 | 0.48 |
| 200 | skewed | high | 5-10 | 5.4 (100) | 0.2 (100) | 6.7 (100) | 94.3 | 0.39 |
| 200 | skewed | high | 10+ | 5.1 (100) | 0.3 (100) | 5.8 (100) | 45.9 | 0.28 |
| 200 | skewed | moderate | 5-10 | 6.0 (100) | 0.0 (100) | 8.6 (21) | 216.4 | 0.47 |
| 200 | skewed | moderate | 10+ | 4.5 (100) | 0.0 (100) | 5.1 (100) | 139.6 | 0.43 |
| 200 | skewed | low | 5-10 | 4.6 (100) | 0.0 (100) | – (0) | 394.2 | 0.50 |
| 200 | skewed | low | 10+ | 5.5 (100) | 0.0 (100) | 5.6 (11) | 359.8 | 0.50 |
| 200 | balanced | high | 5-10 | 5.9 (100) | 0.1 (100) | 6.3 (100) | 95.9 | 0.39 |
| 200 | balanced | high | 10+ | 5.0 (100) | 1.0 (100) | 5.1 (100) | 27.5 | 0.19 |
| 200 | balanced | moderate | 5-10 | 4.8 (100) | 0.0 (100) | 3.6 (62) | 228.7 | 0.48 |
| 200 | balanced | moderate | 10+ | 5.1 (100) | 0.0 (100) | 5.2 (100) | 84.8 | 0.38 |
| 200 | balanced | low | 5-10 | 4.4 (100) | 0.0 (100) | – (0) | 431.3 | 0.50 |
| 200 | balanced | low | 10+ | 6.0 (100) | 0.0 (100) | 4.0 (100) | 257.0 | 0.48 |
| 1000 | skewed | high | 5-10 | 4.8 (100) | 0.0 (100) | 5.3 (100) | 90.9 | 0.38 |
| 1000 | skewed | high | 10+ | 4.9 (100) | 0.3 (100) | 3.8 (100) | 48.5 | 0.27 |
| 1000 | skewed | moderate | 5-10 | 4.4 (100) | 0.0 (100) | 5.7 (67) | 222.5 | 0.47 |
| 1000 | skewed | moderate | 10+ | 5.6 (100) | 0.0 (100) | 4.7 (100) | 145.3 | 0.44 |
| 1000 | skewed | low | 5-10 | 4.3 (100) | 0.0 (100) | – (0) | 395.7 | 0.51 |
| 1000 | skewed | low | 10+ | 3.7 (100) | 0.0 (100) | 5.2 (42) | 347.4 | 0.50 |
| 1000 | balanced | high | 5-10 | 4.5 (100) | 0.0 (100) | 3.8 (100) | 101.3 | 0.39 |
| 1000 | balanced | high | 10+ | 5.2 (100) | 1.6 (100) | 5.1 (100) | 23.3 | 0.19 |
| 1000 | balanced | moderate | 5-10 | 5.6 (100) | 0.0 (100) | 5.5 (99) | 225.8 | 0.47 |
| 1000 | balanced | moderate | 10+ | 6.1 (100) | 0.0 (100) | 5.6 (100) | 84.6 | 0.37 |
| 1000 | balanced | low | 5-10 | 4.2 (100) | 0.0 (100) | – (0) | 397.4 | 0.50 |
| 1000 | balanced | low | 10+ | 4.7 (100) | 0.0 (100) | 4.6 (100) | 258.3 | 0.48 |

### Main study: small effects (0.1 and 0.2)

| Units | Distribution | Accuracy | Term | Effect | Mean estimate: Oracle | geoExposeR | Modal | geoExposeR limit (Λβ) | Coverage of effect, %: Oracle | geoExposeR | Modal | geoExposeR coverage of Λβ, % | Power, %: Oracle | geoExposeR | Modal | geoExposeR mean fmi |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 50 | skewed | high | 5-10 | 0.10 | 0.106 | 0.063 | 0.095 | 0.070 | 95.0 | 100.0 | 93.7 | 100.0 | 7.3 | 0.0 | 6.2 | 0.39 |
| 50 | skewed | high | 10+ | 0.20 | 0.178 | 0.125 | 0.143 | 0.149 | 93.1 | 98.8 | 93.2 | 99.2 | 9.2 | 1.4 | 6.8 | 0.27 |
| 50 | skewed | moderate | 5-10 | 0.10 | 0.102 | 0.039 | 0.111 | 0.036 | 95.6 | 100.0 | 95.9 | 100.0 | 6.7 | 0.0 | 4.1 | 0.47 |
| 50 | skewed | moderate | 10+ | 0.20 | 0.216 | 0.078 | 0.129 | 0.070 | 95.1 | 100.0 | 94.7 | 100.0 | 11.1 | 0.0 | 6.8 | 0.43 |
| 50 | skewed | low | 5-10 | 0.10 | 0.104 | 0.013 | – | 0.009 | 93.9 | 100.0 | – | 100.0 | 7.3 | 0.0 | – | 0.50 |
| 50 | skewed | low | 10+ | 0.20 | 0.221 | 0.021 | 0.319 | 0.015 | 94.7 | 100.0 | 97.1 | 100.0 | 11.0 | 0.0 | 5.7 | 0.49 |
| 50 | balanced | high | 5-10 | 0.10 | 0.098 | 0.080 | 0.091 | 0.077 | 93.9 | 100.0 | 94.5 | 100.0 | 9.2 | 0.0 | 7.4 | 0.39 |
| 50 | balanced | high | 10+ | 0.20 | 0.196 | 0.158 | 0.173 | 0.157 | 94.3 | 97.6 | 93.1 | 97.8 | 19.6 | 6.9 | 14.4 | 0.20 |
| 50 | balanced | moderate | 5-10 | 0.10 | 0.099 | 0.040 | 0.052 | 0.044 | 94.4 | 100.0 | 95.2 | 100.0 | 8.8 | 0.0 | 3.7 | 0.47 |
| 50 | balanced | moderate | 10+ | 0.20 | 0.197 | 0.080 | 0.092 | 0.087 | 93.9 | 99.1 | 89.4 | 100.0 | 20.8 | 0.0 | 9.0 | 0.38 |
| 50 | balanced | low | 5-10 | 0.10 | 0.100 | 0.013 | – | 0.013 | 94.8 | 100.0 | – | 100.0 | 8.0 | 0.0 | – | 0.51 |
| 50 | balanced | low | 10+ | 0.20 | 0.199 | 0.023 | 0.052 | 0.024 | 94.3 | 100.0 | 85.9 | 100.0 | 20.3 | 0.0 | 6.0 | 0.48 |
| 200 | skewed | high | 5-10 | 0.10 | 0.105 | 0.075 | 0.093 | 0.070 | 95.3 | 99.9 | 94.2 | 100.0 | 14.7 | 0.6 | 11.6 | 0.39 |
| 200 | skewed | high | 10+ | 0.20 | 0.207 | 0.151 | 0.174 | 0.149 | 94.1 | 99.4 | 94.6 | 99.6 | 24.1 | 5.1 | 17.3 | 0.29 |
| 200 | skewed | moderate | 5-10 | 0.10 | 0.097 | 0.033 | 0.053 | 0.036 | 95.2 | 100.0 | 95.0 | 100.0 | 12.2 | 0.0 | 5.0 | 0.48 |
| 200 | skewed | moderate | 10+ | 0.20 | 0.201 | 0.068 | 0.103 | 0.070 | 96.5 | 100.0 | 92.0 | 100.0 | 22.1 | 0.0 | 8.6 | 0.43 |
| 200 | skewed | low | 5-10 | 0.10 | 0.100 | 0.008 | – | 0.009 | 95.4 | 100.0 | – | 100.0 | 12.0 | 0.0 | – | 0.50 |
| 200 | skewed | low | 10+ | 0.20 | 0.211 | 0.013 | -0.007 | 0.015 | 94.9 | 100.0 | 92.7 | 100.0 | 24.6 | 0.0 | 5.2 | 0.50 |
| 200 | balanced | high | 5-10 | 0.10 | 0.099 | 0.077 | 0.086 | 0.077 | 94.9 | 99.9 | 94.0 | 99.9 | 17.5 | 0.3 | 14.2 | 0.40 |
| 200 | balanced | high | 10+ | 0.20 | 0.199 | 0.155 | 0.170 | 0.157 | 95.1 | 98.1 | 94.1 | 98.9 | 60.9 | 31.0 | 45.7 | 0.19 |
| 200 | balanced | moderate | 5-10 | 0.10 | 0.104 | 0.045 | 0.075 | 0.044 | 94.0 | 100.0 | 94.4 | 100.0 | 18.5 | 0.0 | 5.7 | 0.47 |
| 200 | balanced | moderate | 10+ | 0.20 | 0.198 | 0.086 | 0.099 | 0.087 | 94.3 | 96.2 | 75.8 | 100.0 | 58.9 | 0.8 | 22.0 | 0.38 |
| 200 | balanced | low | 5-10 | 0.10 | 0.098 | 0.012 | – | 0.013 | 95.0 | 100.0 | – | 100.0 | 17.8 | 0.0 | – | 0.50 |
| 200 | balanced | low | 10+ | 0.20 | 0.203 | 0.024 | 0.051 | 0.024 | 93.8 | 96.2 | 62.1 | 100.0 | 61.1 | 0.0 | 9.7 | 0.48 |
| 1000 | skewed | high | 5-10 | 0.10 | 0.101 | 0.070 | 0.091 | 0.070 | 94.8 | 99.9 | 94.5 | 100.0 | 42.6 | 2.9 | 31.5 | 0.39 |
| 1000 | skewed | high | 10+ | 0.20 | 0.202 | 0.152 | 0.173 | 0.149 | 95.2 | 97.8 | 93.9 | 99.5 | 79.3 | 37.7 | 58.0 | 0.28 |
| 1000 | skewed | moderate | 5-10 | 0.10 | 0.102 | 0.036 | 0.081 | 0.036 | 95.4 | 100.0 | 94.6 | 100.0 | 42.1 | 0.0 | 5.5 | 0.48 |
| 1000 | skewed | moderate | 10+ | 0.20 | 0.201 | 0.070 | 0.115 | 0.070 | 95.4 | 94.3 | 83.8 | 100.0 | 75.1 | 0.2 | 25.8 | 0.44 |
| 1000 | skewed | low | 5-10 | 0.10 | 0.100 | 0.009 | – | 0.009 | 95.2 | 99.9 | – | 100.0 | 40.9 | 0.0 | – | 0.50 |
| 1000 | skewed | low | 10+ | 0.20 | 0.201 | 0.015 | 0.109 | 0.015 | 96.3 | 79.5 | 94.1 | 100.0 | 76.2 | 0.0 | 6.2 | 0.49 |
| 1000 | balanced | high | 5-10 | 0.10 | 0.102 | 0.079 | 0.088 | 0.077 | 94.7 | 100.0 | 93.6 | 100.0 | 62.2 | 13.3 | 51.5 | 0.39 |
| 1000 | balanced | high | 10+ | 0.20 | 0.199 | 0.156 | 0.171 | 0.157 | 95.5 | 89.5 | 89.1 | 98.9 | 99.9 | 97.4 | 99.2 | 0.19 |
| 1000 | balanced | moderate | 5-10 | 0.10 | 0.100 | 0.044 | 0.048 | 0.044 | 94.5 | 100.0 | 93.5 | 100.0 | 63.2 | 0.0 | 6.9 | 0.48 |
| 1000 | balanced | moderate | 10+ | 0.20 | 0.201 | 0.088 | 0.104 | 0.087 | 94.3 | 37.7 | 25.8 | 99.8 | 100.0 | 32.8 | 80.9 | 0.37 |
| 1000 | balanced | low | 5-10 | 0.10 | 0.100 | 0.012 | – | 0.013 | 93.8 | 98.8 | – | 100.0 | 61.8 | 0.0 | – | 0.50 |
| 1000 | balanced | low | 10+ | 0.20 | 0.199 | 0.023 | 0.051 | 0.024 | 95.6 | 0.1 | 5.1 | 100.0 | 99.7 | 0.0 | 24.2 | 0.48 |

### Main study: moderate effects (0.25 and 0.5)

| Units | Distribution | Accuracy | Term | Effect | Mean estimate: Oracle | geoExposeR | Modal | geoExposeR limit (Λβ) | Coverage of effect, %: Oracle | geoExposeR | Modal | geoExposeR coverage of Λβ, % | Power, %: Oracle | geoExposeR | Modal | geoExposeR mean fmi |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 50 | skewed | high | 5-10 | 0.25 | 0.241 | 0.177 | 0.233 | 0.175 | 94.9 | 100.0 | 93.6 | 99.9 | 16.5 | 0.3 | 13.6 | 0.41 |
| 50 | skewed | high | 10+ | 0.50 | 0.493 | 0.377 | 0.441 | 0.373 | 93.7 | 99.0 | 93.9 | 99.6 | 33.0 | 7.5 | 22.7 | 0.28 |
| 50 | skewed | moderate | 5-10 | 0.25 | 0.246 | 0.088 | 0.316 | 0.091 | 94.7 | 100.0 | 98.4 | 100.0 | 17.0 | 0.0 | 9.4 | 0.49 |
| 50 | skewed | moderate | 10+ | 0.50 | 0.499 | 0.177 | 0.292 | 0.176 | 94.4 | 99.9 | 88.9 | 100.0 | 33.4 | 0.0 | 14.1 | 0.45 |
| 50 | skewed | low | 5-10 | 0.25 | 0.251 | 0.023 | – | 0.023 | 94.7 | 100.0 | – | 100.0 | 17.7 | 0.0 | – | 0.50 |
| 50 | skewed | low | 10+ | 0.50 | 0.521 | 0.039 | 0.125 | 0.037 | 95.8 | 100.0 | 85.7 | 100.0 | 34.4 | 0.0 | 9.5 | 0.50 |
| 50 | balanced | high | 5-10 | 0.25 | 0.257 | 0.202 | 0.234 | 0.194 | 94.2 | 100.0 | 94.2 | 100.0 | 25.7 | 1.0 | 22.3 | 0.41 |
| 50 | balanced | high | 10+ | 0.50 | 0.495 | 0.387 | 0.423 | 0.392 | 94.4 | 96.3 | 92.6 | 98.9 | 76.2 | 43.0 | 60.7 | 0.20 |
| 50 | balanced | moderate | 5-10 | 0.25 | 0.247 | 0.108 | 0.124 | 0.111 | 96.0 | 100.0 | 94.4 | 100.0 | 23.6 | 0.0 | 4.2 | 0.48 |
| 50 | balanced | moderate | 10+ | 0.50 | 0.495 | 0.212 | 0.254 | 0.218 | 95.4 | 92.5 | 69.2 | 100.0 | 77.3 | 1.9 | 32.0 | 0.38 |
| 50 | balanced | low | 5-10 | 0.25 | 0.262 | 0.032 | – | 0.031 | 94.7 | 100.0 | – | 100.0 | 27.3 | 0.0 | – | 0.51 |
| 50 | balanced | low | 10+ | 0.50 | 0.494 | 0.062 | 0.139 | 0.059 | 95.1 | 82.6 | 53.7 | 100.0 | 77.0 | 0.0 | 11.7 | 0.48 |
| 200 | skewed | high | 5-10 | 0.25 | 0.248 | 0.168 | 0.217 | 0.175 | 93.5 | 99.7 | 92.5 | 100.0 | 48.9 | 3.0 | 37.0 | 0.41 |
| 200 | skewed | high | 10+ | 0.50 | 0.493 | 0.369 | 0.427 | 0.373 | 95.2 | 97.1 | 93.6 | 99.6 | 81.8 | 42.1 | 64.1 | 0.30 |
| 200 | skewed | moderate | 5-10 | 0.25 | 0.250 | 0.090 | 0.196 | 0.091 | 93.7 | 99.8 | 91.2 | 100.0 | 49.1 | 0.0 | 9.7 | 0.48 |
| 200 | skewed | moderate | 10+ | 0.50 | 0.495 | 0.173 | 0.275 | 0.176 | 94.9 | 89.8 | 79.2 | 100.0 | 81.2 | 0.6 | 30.2 | 0.45 |
| 200 | skewed | low | 5-10 | 0.25 | 0.248 | 0.020 | – | 0.023 | 94.8 | 99.6 | – | 100.0 | 47.8 | 0.0 | – | 0.51 |
| 200 | skewed | low | 10+ | 0.50 | 0.497 | 0.036 | 0.275 | 0.037 | 95.3 | 66.9 | 92.0 | 100.0 | 82.4 | 0.0 | 12.5 | 0.50 |
| 200 | balanced | high | 5-10 | 0.25 | 0.246 | 0.194 | 0.217 | 0.194 | 94.5 | 99.8 | 93.8 | 100.0 | 71.5 | 17.2 | 58.0 | 0.40 |
| 200 | balanced | high | 10+ | 0.50 | 0.502 | 0.395 | 0.431 | 0.392 | 95.0 | 89.1 | 89.4 | 98.3 | 100.0 | 98.9 | 99.6 | 0.20 |
| 200 | balanced | moderate | 5-10 | 0.25 | 0.253 | 0.110 | 0.138 | 0.111 | 96.1 | 99.9 | 93.0 | 100.0 | 73.2 | 0.0 | 7.5 | 0.48 |
| 200 | balanced | moderate | 10+ | 0.50 | 0.500 | 0.219 | 0.258 | 0.218 | 95.0 | 28.6 | 19.0 | 100.0 | 100.0 | 37.5 | 84.8 | 0.38 |
| 200 | balanced | low | 5-10 | 0.25 | 0.249 | 0.030 | – | 0.031 | 94.7 | 97.2 | – | 100.0 | 72.1 | 0.0 | – | 0.50 |
| 200 | balanced | low | 10+ | 0.50 | 0.503 | 0.060 | 0.133 | 0.059 | 95.3 | 0.0 | 3.7 | 100.0 | 100.0 | 0.0 | 28.2 | 0.48 |
| 1000 | skewed | high | 5-10 | 0.25 | 0.251 | 0.175 | 0.222 | 0.175 | 95.0 | 96.7 | 91.7 | 100.0 | 99.5 | 72.6 | 94.6 | 0.41 |
| 1000 | skewed | high | 10+ | 0.50 | 0.500 | 0.374 | 0.431 | 0.373 | 95.7 | 79.1 | 86.1 | 99.7 | 100.0 | 100.0 | 100.0 | 0.30 |
| 1000 | skewed | moderate | 5-10 | 0.25 | 0.252 | 0.092 | 0.220 | 0.091 | 95.4 | 54.1 | 95.1 | 100.0 | 99.1 | 1.0 | 8.0 | 0.48 |
| 1000 | skewed | moderate | 10+ | 0.50 | 0.504 | 0.176 | 0.286 | 0.176 | 94.9 | 1.0 | 33.9 | 100.0 | 100.0 | 26.2 | 89.9 | 0.45 |
| 1000 | skewed | low | 5-10 | 0.25 | 0.252 | 0.023 | – | 0.023 | 97.7 | 0.4 | – | 100.0 | 99.8 | 0.0 | – | 0.50 |
| 1000 | skewed | low | 10+ | 0.50 | 0.498 | 0.037 | 0.153 | 0.037 | 94.7 | 0.0 | 89.1 | 100.0 | 100.0 | 0.0 | 7.8 | 0.50 |
| 1000 | balanced | high | 5-10 | 0.25 | 0.251 | 0.194 | 0.219 | 0.194 | 95.8 | 97.0 | 89.5 | 100.0 | 100.0 | 99.5 | 99.7 | 0.40 |
| 1000 | balanced | high | 10+ | 0.50 | 0.500 | 0.392 | 0.429 | 0.392 | 95.5 | 32.7 | 58.1 | 99.1 | 100.0 | 100.0 | 100.0 | 0.20 |
| 1000 | balanced | moderate | 5-10 | 0.25 | 0.250 | 0.110 | 0.135 | 0.111 | 93.8 | 29.0 | 93.3 | 100.0 | 100.0 | 20.1 | 8.9 | 0.48 |
| 1000 | balanced | moderate | 10+ | 0.50 | 0.499 | 0.217 | 0.256 | 0.218 | 94.2 | 0.0 | 0.0 | 99.8 | 100.0 | 100.0 | 100.0 | 0.38 |
| 1000 | balanced | low | 5-10 | 0.25 | 0.250 | 0.032 | – | 0.031 | 94.9 | 0.0 | – | 100.0 | 100.0 | 0.0 | – | 0.51 |
| 1000 | balanced | low | 10+ | 0.50 | 0.500 | 0.060 | 0.134 | 0.059 | 94.9 | 0.0 | 0.0 | 100.0 | 100.0 | 0.1 | 87.3 | 0.48 |

### Model choice (G = 200, moderate accuracy, balanced; averaged over the two exposure terms)

| Effect | ICC | Records per unit (mean) | Method | Rejection, %: fixed | mixed | Coverage of limit, %: fixed | mixed | SE rel. error, %: fixed | mixed |
|---|---|---|---|---|---|---|---|---|---|
| null | 0 | 2 | Oracle | 5.4 | 5.3 | 94.6 | 94.7 | -1.4 | 0.1 |
| null | 0 | 2 | geoExposeR | 0.1 | 0.1 | 99.9 | 99.9 | 159.7 | 161.5 |
| null | 0 | 5 | Oracle | 5.8 | 5.5 | 94.2 | 94.5 | -0.8 | 1.1 |
| null | 0 | 5 | geoExposeR | 0.0 | 0.0 | 100.0 | 100.0 | 153.5 | 156.2 |
| null | 0 | 20 | Oracle | 3.7 | 3.5 | 96.3 | 96.5 | 3.9 | 5.8 |
| null | 0 | 20 | geoExposeR | 0.0 | 0.0 | 100.0 | 100.0 | 152.1 | 154.7 |
| null | 0.1 | 2 | Oracle | 6.9 | 5.3 | 93.1 | 94.8 | -6.8 | -0.8 |
| null | 0.1 | 2 | geoExposeR | 0.1 | 0.0 | 100.0 | 100.0 | 142.9 | 150.8 |
| null | 0.1 | 5 | Oracle | 10.5 | 4.4 | 89.5 | 95.6 | -17.2 | 0.3 |
| null | 0.1 | 5 | geoExposeR | 0.1 | 0.0 | 100.0 | 100.0 | 135.7 | 161.2 |
| null | 0.1 | 20 | Oracle | 25.3 | 5.4 | 74.7 | 94.6 | -42.4 | -0.2 |
| null | 0.1 | 20 | geoExposeR | 0.2 | 0.0 | 99.8 | 100.0 | 104.5 | 159.1 |
| null | 0.3 | 2 | Oracle | 10.2 | 4.9 | 89.8 | 95.1 | -16.2 | 1.0 |
| null | 0.3 | 2 | geoExposeR | 0.1 | 0.1 | 100.0 | 100.0 | 139.0 | 163.5 |
| null | 0.3 | 5 | Oracle | 20.7 | 4.7 | 79.3 | 95.3 | -35.1 | 2.3 |
| null | 0.3 | 5 | geoExposeR | 0.1 | 0.0 | 99.8 | 100.0 | 114.1 | 163.2 |
| null | 0.3 | 20 | Oracle | 47.0 | 5.3 | 53.0 | 94.8 | -62.8 | -1.6 |
| null | 0.3 | 20 | geoExposeR | 0.9 | 0.1 | 99.2 | 100.0 | 91.1 | 165.4 |
| moderate | 0 | 2 | Oracle | 73.9 | 73.5 | 95.7 | 96.2 | 1.5 | 3.0 |
| moderate | 0 | 2 | geoExposeR | 7.4 | 6.9 | 100.0 | 100.0 | 163.9 | 168.3 |
| moderate | 0 | 5 | Oracle | 92.8 | 92.5 | 95.2 | 95.7 | -0.3 | 1.6 |
| moderate | 0 | 5 | geoExposeR | 31.8 | 28.6 | 100.0 | 100.0 | 150.3 | 161.5 |
| moderate | 0 | 20 | Oracle | 100.0 | 100.0 | 95.1 | 95.6 | 1.3 | 3.3 |
| moderate | 0 | 20 | geoExposeR | 58.6 | 53.1 | 99.8 | 100.0 | 130.5 | 162.3 |
| moderate | 0.1 | 2 | Oracle | 74.4 | 71.5 | 93.3 | 95.0 | -6.2 | 0.6 |
| moderate | 0.1 | 2 | geoExposeR | 7.9 | 5.9 | 100.0 | 100.0 | 140.6 | 151.9 |
| moderate | 0.1 | 5 | Oracle | 91.1 | 85.2 | 90.3 | 94.3 | -18.6 | -1.2 |
| moderate | 0.1 | 5 | geoExposeR | 25.3 | 17.3 | 100.0 | 100.0 | 133.8 | 163.6 |
| moderate | 0.1 | 20 | Oracle | 99.7 | 96.9 | 74.6 | 95.0 | -42.1 | 0.6 |
| moderate | 0.1 | 20 | geoExposeR | 49.6 | 38.7 | 99.8 | 100.0 | 109.8 | 169.9 |
| moderate | 0.3 | 2 | Oracle | 72.8 | 66.6 | 89.8 | 94.5 | -17.3 | -0.5 |
| moderate | 0.3 | 2 | geoExposeR | 6.5 | 4.0 | 100.0 | 100.0 | 128.5 | 154.1 |
| moderate | 0.3 | 5 | Oracle | 88.2 | 75.2 | 79.7 | 94.4 | -35.4 | -0.2 |
| moderate | 0.3 | 5 | geoExposeR | 19.1 | 8.5 | 100.0 | 100.0 | 106.8 | 154.3 |
| moderate | 0.3 | 20 | Oracle | 97.1 | 82.5 | 53.3 | 94.7 | -62.4 | -0.2 |
| moderate | 0.3 | 20 | geoExposeR | 35.0 | 14.0 | 99.0 | 100.0 | 83.7 | 153.9 |

### Misspecified sdlog (true 0.8; G = 200, moderate accuracy)

| Distribution | Assumed sdlog | Term | Type I error, %: geoExposeR | Modal | Mean estimate: geoExposeR | Modal | Effect | Coverage, %: geoExposeR | Modal | Power, %: geoExposeR | Modal |
|---|---|---|---|---|---|---|---|---|---|---|---|
| skewed | 0.4 | 5-10 | 0.0 | 4.7 | 0.152 | 0.199 | 0.25 | 99.8 | 92.2 | 1.0 | 26.7 |
| skewed | 0.4 | 10+ | 0.1 | 4.6 | 0.273 | 0.327 | 0.50 | 98.3 | 90.2 | 2.8 | 21.1 |
| skewed | 0.6 | 5-10 | 0.0 | 4.2 | 0.116 | 0.194 | 0.25 | 99.9 | 92.8 | 0.0 | 16.6 |
| skewed | 0.6 | 10+ | 0.0 | 4.1 | 0.228 | 0.330 | 0.50 | 96.8 | 88.9 | 1.1 | 25.7 |
| skewed | 0.8 | 5-10 | 0.0 | 5.4 | 0.093 | 0.162 | 0.25 | 100.0 | 90.7 | 0.0 | 8.4 |
| skewed | 0.8 | 10+ | 0.0 | 5.8 | 0.179 | 0.287 | 0.50 | 90.1 | 78.6 | 0.8 | 32.6 |
| skewed | 1.0 | 5-10 | 0.0 | – | 0.074 | – | 0.25 | 99.8 | – | 0.0 | – |
| skewed | 1.0 | 10+ | 0.0 | 6.2 | 0.138 | 0.278 | 0.50 | 70.3 | 78.0 | 0.1 | 29.9 |
| skewed | 1.2 | 5-10 | 0.0 | – | 0.056 | – | 0.25 | 99.9 | – | 0.0 | – |
| skewed | 1.2 | 10+ | 0.0 | 5.6 | 0.109 | 0.283 | 0.50 | 36.1 | 78.3 | 0.0 | 31.7 |
| balanced | 0.4 | 5-10 | 0.1 | 6.1 | 0.145 | 0.167 | 0.25 | 98.3 | 84.7 | 5.1 | 41.0 |
| balanced | 0.4 | 10+ | 1.2 | 4.6 | 0.284 | 0.321 | 0.50 | 54.2 | 56.8 | 74.9 | 88.0 |
| balanced | 0.6 | 5-10 | 0.0 | 5.1 | 0.128 | 0.154 | 0.25 | 99.8 | 86.6 | 0.2 | 29.0 |
| balanced | 0.6 | 10+ | 0.3 | 4.7 | 0.252 | 0.301 | 0.50 | 43.6 | 44.4 | 60.7 | 88.8 |
| balanced | 0.8 | 5-10 | 0.0 | 3.6 | 0.111 | 0.138 | 0.25 | 99.7 | 92.4 | 0.0 | 8.6 |
| balanced | 0.8 | 10+ | 0.0 | 5.2 | 0.219 | 0.258 | 0.50 | 27.6 | 19.7 | 38.9 | 85.1 |
| balanced | 1.0 | 5-10 | 0.0 | – | 0.094 | – | 0.25 | 100.0 | – | 0.0 | – |
| balanced | 1.0 | 10+ | 0.0 | 5.6 | 0.186 | 0.255 | 0.50 | 13.1 | 18.2 | 16.5 | 84.8 |
| balanced | 1.2 | 5-10 | 0.0 | – | 0.082 | – | 0.25 | 100.0 | – | 0.0 | – |
| balanced | 1.2 | 10+ | 0.0 | 4.4 | 0.162 | 0.251 | 0.50 | 4.7 | 16.9 | 6.2 | 83.3 |

### Spatially correlated prediction errors (G = 200, 20 regions)

| phi | Term | Type I error, %: Oracle | geoExposeR | Modal | geoExposeR (moderate effect): mean estimate | empirical SE | SE rel. error, % | coverage of effect, % | coverage of Λβ, % |
|---|---|---|---|---|---|---|---|---|---|
| 0.0 | 5-10 | 5.5 | 0.0 | 4.5 | 0.110 | 0.045 | 222.9 | 99.9 | 100.0 |
| 0.0 | 10+ | 4.4 | 0.1 | 5.9 | 0.220 | 0.066 | 85.6 | 27.9 | 100.0 |
| 0.3 | 5-10 | 4.7 | 0.0 | 6.4 | 0.110 | 0.044 | 232.0 | 99.8 | 100.0 |
| 0.3 | 10+ | 6.5 | 0.0 | 4.6 | 0.218 | 0.062 | 95.3 | 25.8 | 100.0 |
| 0.6 | 5-10 | 6.2 | 0.0 | 5.2 | 0.108 | 0.043 | 234.7 | 99.5 | 100.0 |
| 0.6 | 10+ | 5.0 | 0.0 | 5.1 | 0.217 | 0.064 | 89.4 | 25.4 | 99.9 |
| 0.9 | 5-10 | 5.7 | 0.0 | 4.7 | 0.111 | 0.045 | 223.2 | 99.9 | 100.0 |
| 0.9 | 10+ | 5.2 | 0.0 | 4.0 | 0.219 | 0.065 | 88.7 | 28.6 | 100.0 |
