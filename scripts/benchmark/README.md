# Memory Benchmark

geoExposeR 1.1.0 built all `ndraws` imputed datasets, stacked them, and then fitted the models, so its memory use grew with `ndraws` times the number of health records. Version 1.2.0 builds, imputes and fits one imputed dataset at a time, and keeps only the drawn categories (one integer per exposure unit and draw) and the exposure coefficients (see `NEWS.md`). This benchmark measures the peak memory of both versions on the same simulated data.

- `make_data.R` simulates 2,000 exposure units with random probabilities of three exposure categories and lognormal concentration parameters, and 200,000 health records (about 100 per unit) with a normal outcome `y` and covariate `x`. The values are random numbers, not a model of any cohort.
- `run.R` analyzes them with `perform_sensitivity_analysis()`: a fixed-effects linear model of `y` on the exposure category and `x`, seed 1, and the given `ndraws`. It prints the version, the run time of the analysis, and the pooled estimates and standard errors.

Peak memory is the maximum resident set size of the R process, as `/usr/bin/time` reports it. Each version ran three times with each `ndraws`.

## Results

Medians of three runs, with R 4.4.0 on macOS (Apple M2 Max, 64 GB of memory):

| `ndraws` | Peak memory, 1.1.0 | Peak memory, 1.2.0 | Analysis time, 1.1.0 | Analysis time, 1.2.0 |
|---|---|---|---|---|
| 10 | 1.23 GB | 0.86 GB | 2.2 s | 1.7 s |
| 50 | 3.25 GB | 1.20 GB | 6.2 s | 5.7 s |

The two versions gave identical pooled estimates and standard errors in every run. Between runs, the peak memory of 1.1.0 varied by up to 0.10 GB, and that of 1.2.0 by up to 0.36 GB (1.14–1.49 GB with 50 imputed datasets), because it depends on when R's garbage collector runs. GB is 10^9 bytes.

## Running It

Install each version into its own library. From a clone of the repository:

```sh
git archive --format=tar.gz --prefix=geoExposeR/ 1.1.0 > geoExposeR_1.1.0.tar.gz
mkdir -p ~/lib_110 ~/lib_120
R CMD INSTALL -l ~/lib_110 geoExposeR_1.1.0.tar.gz
R CMD INSTALL -l ~/lib_120 .
```

Then, in an empty directory, with `BENCH` set to the path of this folder:

```sh
Rscript "$BENCH/make_data.R"
for rep in 1 2 3; do
  for lib in ~/lib_110 ~/lib_120; do
    for nd in 10 50; do
      /usr/bin/time -l Rscript "$BENCH/run.R" "$lib" "$nd"
    done
  done
done
```

On macOS, `/usr/bin/time -l` reports the maximum resident set size in bytes. On Linux, use `/usr/bin/time -v`, which reports it in kilobytes.
