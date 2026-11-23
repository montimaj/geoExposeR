# =============================================================================
# sim_helpers.R -- shared helpers for the SIMULATED cohort example datasets
# =============================================================================
#
# SIMULATED DATA ONLY. Everything these helpers produce is synthetic: no row
# describes a real person, address, well, water system or monitor. Every number
# that shapes the simulation is either calibrated to a public source or a
# stated design choice; each dataset README lists which is which.
#
# Used by
#   examples/simulated/<dataset>/generate_<p>.R   (part A only)
#   examples/run_simulated_<p>.R                  (parts A and B)
# Source it from the package root:
#   source(file.path("examples", "simulated", "sim_helpers.R"))
# Sourcing only defines functions and one constant (MCLOGIT_INNER_PATTERN). It
# attaches no package, sets no seed and writes no file.
#
# Requirements
#   Part A (generators): base R (stats, utils) and data.table.
#   Part B (example scripts): additionally geoExposeR (loaded with
#     devtools::load_all() or library()), lme4, mclogit and reformulas. The
#     package already imports all of them.
#
# -----------------------------------------------------------------------------
# CONVENTIONS SHARED BY ALL FOUR DATASETS
# -----------------------------------------------------------------------------
# * Participant IDs are character: a dataset prefix plus 6 digits (AS000001).
#   geoExposeR leaves them unchanged. Purely numeric IDs <= 99999 would be
#   zero-padded as if they were county FIPS codes.
# * Unit IDs are synthetic (U0001, T0001, K0001, Z0001), never real FIPS codes.
#   They appear only in the health file, for the (1 | unit_id) random intercept.
# * Exposure categories are left-closed: [0, c1), [c1, c2), [c2, Inf), the same
#   convention as the package's plnorm() differences.
# * A "modeled" source is the one the probability model describes (domestic
#   wells, or the PM2.5 model surface). A "measured" source is the one with a
#   measured value (public supply, or the nearest monitor). pwell_col is the
#   percentage weight given to the modeled probabilities.
# * Generators: generate_<p>(n_units, mean_per_unit, seed, out_dir, ...knobs)
#   return a list with at least prob, conc, health, truth, truth_effects and
#   calibration, and print a calibration report. A fixed seed gives identical
#   files (R >= 3.6 sampling; sim_set_seed() fixes the RNG kinds).
#
# -----------------------------------------------------------------------------
# FUNCTION INDEX
# -----------------------------------------------------------------------------
# Part A: simulation building blocks (base R + data.table)
#   sim_set_seed(seed)
#       Set the RNG kinds (Mersenne-Twister, Inversion, Rejection) and the seed.
#       Returns a function that restores the caller's previous RNG state; use
#       `restore <- sim_set_seed(seed); on.exit(restore(), add = TRUE)`.
#   sim_ids(prefix, n, digits = 6)
#       "AS000001", "AS000002", ... (character IDs).
#   sim_cluster_sizes(n_units, mean_per_unit, size = 1.2)
#       Participants per unit: 1 + NegBin(mu = mean_per_unit - 1, size). At a
#       mean of 5, about 17% of units are singletons.
#   sim_unit_share(n_units, shape1, shape2, p_zero = 0, p_one = 0, digits = 2)
#       Share of a unit's population on the modeled source: Beta(shape1,
#       shape2), then a fraction p_zero set to 0 and p_one set to 1, rounded to
#       `digits` (2 gives whole percentages, so 100 * share is the pwell_col
#       value and the same number draws each participant's source).
#   sim_rucc(pct, breaks = c(10, 35), codes = list(1:3, 2:6, 5:9))
#       Rural-Urban Continuum Code per unit, drawn uniformly from the codes of
#       the band that `pct` falls in (pct < 10, 10-34, >= 35 by default). The
#       package turns it into rural = rucc > 3 via rucc_col.
#   sim_age(n, breaks = c(45, 55, 65, 75), shares = c(.29, .31, .24, .16),
#           top_mean = 6, max_age = 95)
#       Integer ages: uniform within the closed groups, exponential (mean
#       top_mean years) in the open top group, capped at max_age. The default
#       shares are the US Census 2020 counts for ages 45-54 / 55-64 / 65-74 /
#       75+ (40.9 / 43.4 / 33.1 / 22.7 million); the tail is a design choice.
#   sim_race(u, n_units, mean_black = .12, mean_hispanic = .12, other = .06,
#            size = 4, labels = c("White", "Black", "Hispanic", "Other"))
#       Text race/ethnicity whose composition varies by unit (Beta shares with
#       the given means and shape1 + shape2 = size). Not related to exposure.
#   sim_latent_exposure(u, p_u, model_logmean_u, sd_model_error, sd_xi,
#                       sd_within, measured_logmean_u = NULL,
#                       sd_measured_within = 0)
#       The latent truth. Participant i in unit u[i] uses the modeled source
#       with probability p_u[u[i]] (source = 1), else the measured source
#       (source = 0).
#         modeled:  log C = m_u + nu_u + xi_i + eta_i
#                   nu_u ~ N(0, sd_model_error)  unit model error (Berkson)
#                   xi_i ~ N(0, sd_xi)           residence detail the model sees
#                   eta_i ~ N(0, sd_within)      variation the model cannot see
#         measured: log C = c_u + eps_i, eps_i ~ N(0, sd_measured_within)
#       Returns list(nu_u, true_logmean_u = m_u + nu_u, source, xi,
#       model_mean = m_u + xi, model_sd = sqrt(sd_model_error^2 + sd_within^2),
#       conc). With measured_logmean_u = NULL every p_u must be 1 (PM2.5).
#       RNG order: nu (units), source, xi, eta, eps (participants).
#   category_probs(mu, sigma, cutoffs, digits = 4)
#       Category probabilities of lognormal(mu, sigma) at `cutoffs` (one row
#       per element of mu), rounded to `digits` decimals by largest remainder
#       so that every row sums to exactly 1. With mu = model_mean and
#       sigma = model_sd they are calibrated for modeled-source users.
#   categorize(conc, cutoffs, labels)
#       True category: cut(conc, c(-Inf, cutoffs, Inf), right = FALSE).
#   sim_measured(unit_logmean, n_samples = 3, sd_sample = 0.3, lod = 0,
#                digits = 2)
#       Measured unit value = mean of n_samples samples exp(unit_logmean +
#       N(0, sd_sample)); a sample below `lod` is recorded as 0, so a unit whose
#       samples are all non-detects has an exact 0. Returns list(value
#       (rounded), samples (non-detects as 0), nondetect (logical matrix)).
#   sim_missing_logit(lp, force = NULL)
#       Logical missingness with P = plogis(lp); `force` (logical) marks rows
#       that are always missing (e.g. units with no measured source).
#   sim_mar_missing(x, lp)
#       x with values set to NA with probability plogis(lp) (MAR when lp
#       depends on fully observed variables; a constant lp gives MCAR).
#   combine_probabilities(model_prob, conc, pwell, cutoffs, sdlog = 1,
#                         offset = 0.1)
#       Row-level combined probabilities exactly as geoExposeR forms them from
#       conc_raw_col: meanlog = log(conc + offset); a missing or negative value
#       uses the modeled row alone; weights pwell / 100 and 1 - pwell / 100.
#   aggregate_by_id(P, ids, weights = NULL)
#       Per-participant probabilities from row-level ones, as the package's
#       imputation step does: the weighted mean of a repeated ID's rows
#       (weights = pop_well_col; NA weights count as 0; all-zero or all-NA
#       weights give the unweighted mean), normalized to sum to 1. Rows are
#       named by ID, in order of first appearance.
#   attenuation_lambda(P, cat_true, cat_label, ref = cat_label[1])
#       lambda_k = Cov(1{X = k}, P_k) / [mean(P_k) (1 - mean(P_k))] for each
#       non-reference category k: the factor by which a single exposure draw
#       from P shrinks a step effect of the true category (exact for one
#       indicator in a linear model without covariates). It looks at one
#       category at a time, so with two or more non-reference categories it
#       leaves out the leakage between them; attenuation_matrix() gives the
#       expected estimates.
#   attenuation_matrix(P, cat_true, cat_label, ref = cat_label[1],
#                      covariates = NULL, unit = NULL, tau2 = 0, sigma2 = 1)
#       Lambda (rows: drawn category, columns: true category; non-reference
#       categories only) such that the expected coefficients of the drawn
#       indicators are Lambda %*% (the true effects) in a linear model:
#       E[D'MD]^-1 E[D]'MX, with D the drawn and X the true indicators and M
#       the projection that removes the intercept and `covariates` (a numeric
#       matrix without the intercept column). The off-diagonal entries are the
#       leakage: the share of one category's effect that the other category's
#       coefficient picks up. With `unit`, `tau2` and `sigma2` (the variances
#       of a random intercept and of the residual) every column is first
#       quasi-demeaned within its unit, as lmer's GLS fit does; when P is
#       nearly constant within units this attenuates more than OLS. Without
#       covariates or unit, Lambda = [diag(pbar) - pbar pbar']^-1
#       Cov(P, 1{true category}), pbar the mean of P; with one non-reference
#       category it equals attenuation_lambda(). A large-sample approximation
#       (ratio of expectations; the projection's effect on the draw noise is
#       left out).
#   calib(quantity, realized, target = NA, source = "", digits = 3)
#   calibration_report(rows, title = NULL)
#       Build and print a "realized vs target [source]" table; `rows` is a list
#       of calib() rows. Returns the table invisibly.
#   write_sim_files(files, out_dir)
#       Write a named list of data frames: *.csv as comma-separated, *.txt as
#       tab-separated (the package reads .txt health files with sep = "\t"),
#       missing values as NA, text unquoted unless a value needs quotes.
#       Returns the file sizes in bytes.
#   summarize_clusters(unit_id)
#       Units, singleton share and cluster-size quantiles.
#
# Part B: analysis helpers for the example scripts (need geoExposeR loaded)
#   MCLOGIT_INNER_PATTERN
#       Regular expression for mclogit's "Inner iterations did not coverge"
#       warning, the only warning run_call() and fit_oracle() muffle.
#   exposure_probabilities(model_prob_csv, conc_data_csv, id_col, prob_cols,
#                          pop_well_col, conc_raw_col, pwell_col, conc_cutoffs,
#                          default_sdlog = 1, cat_label = NULL)
#       Per-participant combined probabilities, computed by the package's own
#       internal loader (geoExposeR:::load_and_process_exposure_data) so they
#       match what the imputation samples from, then aggregate_by_id(). Falls
#       back to combine_probabilities() if that internal changes; the result's
#       "method" attribute says which ran.
#   n_used(data, formula, target = NULL)
#       Complete cases on the formula's variables that exist in `data` (the
#       rows a model fit uses). Add derived columns such as rural first.
#   fit_oracle(data, true_col, formula, target, cat_label, ref = cat_label[1],
#              model_family = NULL, model_type = "mixed",
#              exposure_level_col = "ExposureLevel")
#       Fit the same engine and formula as the package once, with the TRUE
#       category in place of the imputed exposure (lmer, glmer or mblogit for
#       mixed models; lm, glm or nnet::multinom for fixed). Returns term,
#       (y.level), estimate, std.error, conf.low, conf.high (Wald 95%), n and
#       the number of muffled mclogit warnings. An lmer fit also carries
#       attr(, "varcomp"): its variance components named by group
#       (c(unit_id = ..., Residual = ...)).
#   analysis_attenuation(P, data, true_col, formula, target, cat_label,
#                        oracle = NULL, ref = cat_label[1],
#                        id_col = "participant_id",
#                        exposure_level_col = "ExposureLevel")
#       attenuation_matrix() for one analysis: the rows the model uses
#       (complete cases on the formula's variables), its fixed-effect
#       covariates and, when `oracle` is an lmer fit_oracle() result, its
#       random intercept, weighted with the oracle's variance components.
#       `P` has one row per participant, named by its `id_col` value (as
#       exposure_probabilities() returns it). For glmer and mblogit oracles
#       (log odds ratios) only the covariates are removed: the linear formula
#       is then an approximation that leaves out the random intercept and the
#       link function.
#   run_call(label, args, output_root, quiet = TRUE)
#       Run perform_sensitivity_analysis(args) with output_dir =
#       file.path(output_root, label) (the root is created first, because the
#       package needs the parent of output_dir to exist). Records elapsed
#       seconds, keeps other warnings, and muffles and counts only mclogit's
#       "Inner iterations did not coverge" warning (upstream, harmless when the
#       fit converges). quiet = TRUE hides the package's progress messages and
#       mclogit's blank lines. Returns a "sim_call" list; errors are caught and
#       stored in $error.
#   print_call(call, exponentiate = FALSE, digits = 3)
#       One-line summary plus the pooled table(s) of a run_call() result.
#   truth_table(pooled, oracle, lambda, truth = NULL, analysis = "",
#               outcome = "")
#       One row per exposure term (and outcome level): generating effect,
#       population value, oracle estimate and CI, lambda, the expected
#       estimate (Lambda x oracle), the pooled geoExposeR estimate and CI, and
#       q.mi / oracle. `pooled` is one target's data frame from
#       perform_sensitivity_analysis(), `oracle` a fit_oracle() result,
#       `lambda` an attenuation_matrix() or analysis_attenuation() result
#       (then lambda is its diagonal and expected = Lambda %*% oracle within
#       each outcome level) or a vector named by category label (no leakage:
#       expected = lambda x oracle), and `truth` the rows of
#       <p>_truth_effects.csv for that outcome (columns term, y_level,
#       generating_effect, population_oracle; a missing column gives blanks).
#       Read that file as a data.frame, not a data.table, before subsetting it
#       by outcome.
#   print_truth_table(x, digits = 2)
#       Print a truth_table() (or several, rbind-ed) with aligned columns, one
#       line per row; the expected estimate is headed "Lambda x oracle".
#       q.mi / oracle is left blank when the oracle's interval includes 0.
# =============================================================================


# -----------------------------------------------------------------------------
# Part A: simulation building blocks
# -----------------------------------------------------------------------------

sim_set_seed <- function(seed) {
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = globalenv())
  old_kind <- RNGkind()
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)
  function() {
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = globalenv())
    } else {
      suppressWarnings(RNGkind(old_kind[1], old_kind[2], old_kind[3]))
      if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
        rm(".Random.seed", envir = globalenv())
      }
    }
    invisible(NULL)
  }
}

sim_ids <- function(prefix, n, digits = 6) {
  sprintf(paste0("%s%0", digits, "d"), prefix, seq_len(n))
}

sim_cluster_sizes <- function(n_units, mean_per_unit, size = 1.2) {
  stopifnot(mean_per_unit >= 1)
  1L + as.integer(stats::rnbinom(n_units, mu = mean_per_unit - 1, size = size))
}

sim_unit_share <- function(n_units, shape1, shape2, p_zero = 0, p_one = 0,
                           digits = 2) {
  share <- stats::rbeta(n_units, shape1, shape2)
  share[stats::runif(n_units) < p_zero] <- 0
  share[stats::runif(n_units) < p_one] <- 1
  round(share, digits)
}

sim_rucc <- function(pct, breaks = c(10, 35), codes = list(1:3, 2:6, 5:9)) {
  stopifnot(length(codes) == length(breaks) + 1)
  band <- findInterval(pct, breaks) + 1L
  out <- integer(length(pct))
  for (b in seq_along(codes)) {
    idx <- which(band == b)
    pick <- sample.int(length(codes[[b]]), length(idx), replace = TRUE)
    out[idx] <- as.integer(codes[[b]][pick])
  }
  out
}

sim_age <- function(n, breaks = c(45, 55, 65, 75),
                    shares = c(0.29, 0.31, 0.24, 0.16),
                    top_mean = 6, max_age = 95) {
  stopifnot(length(shares) == length(breaks), abs(sum(shares) - 1) < 1e-8)
  k <- length(breaks)
  grp <- sample.int(k, n, replace = TRUE, prob = shares)
  age <- numeric(n)
  closed <- grp < k
  width <- diff(breaks)[grp[closed]]
  age[closed] <- breaks[grp[closed]] + floor(stats::runif(sum(closed)) * width)
  age[!closed] <- breaks[k] + floor(stats::rexp(sum(!closed), 1 / top_mean))
  as.integer(pmin(age, max_age))
}

sim_race <- function(u, n_units, mean_black = 0.12, mean_hispanic = 0.12,
                     other = 0.06, size = 4,
                     labels = c("White", "Black", "Hispanic", "Other")) {
  pb <- stats::rbeta(n_units, mean_black * size, (1 - mean_black) * size)
  ph <- stats::rbeta(n_units, mean_hispanic * size,
                     (1 - mean_hispanic) * size)
  # Keep each unit's shares feasible (Black + Hispanic + Other <= 1)
  over <- pb + ph > 1 - other
  scale <- ifelse(over, (1 - other) / (pb + ph), 1)
  pb <- pb * scale
  ph <- ph * scale
  r <- stats::runif(length(u))
  ifelse(r < pb[u], labels[2],
         ifelse(r < pb[u] + ph[u], labels[3],
                ifelse(r < pb[u] + ph[u] + other, labels[4], labels[1])))
}

sim_latent_exposure <- function(u, p_u, model_logmean_u, sd_model_error, sd_xi,
                                sd_within, measured_logmean_u = NULL,
                                sd_measured_within = 0) {
  n_units <- length(model_logmean_u)
  stopifnot(length(p_u) == n_units, all(u >= 1 & u <= n_units))
  n <- length(u)
  nu_u <- stats::rnorm(n_units, 0, sd_model_error)
  source <- as.integer(stats::rbinom(n, 1, p_u[u]))
  xi <- stats::rnorm(n, 0, sd_xi)
  eta <- stats::rnorm(n, 0, sd_within)
  log_conc <- model_logmean_u[u] + nu_u[u] + xi + eta
  if (is.null(measured_logmean_u)) {
    if (any(source == 0L)) {
      stop("measured_logmean_u is required when some p_u are below 1")
    }
  } else {
    stopifnot(length(measured_logmean_u) == n_units)
    eps <- stats::rnorm(n, 0, sd_measured_within)
    measured <- source == 0L
    log_conc[measured] <- measured_logmean_u[u[measured]] + eps[measured]
  }
  list(
    nu_u = nu_u,
    true_logmean_u = model_logmean_u + nu_u,
    source = source,
    xi = xi,
    model_mean = model_logmean_u[u] + xi,
    model_sd = sqrt(sd_model_error^2 + sd_within^2),
    conc = exp(log_conc)
  )
}

# Round each row of a probability matrix to `digits` decimals so that the row
# still sums to exactly 1 (largest-remainder method). Internal.
round_rows_to_one <- function(P, digits = 4) {
  scale <- 10^digits
  X <- P / rowSums(P) * scale
  base <- floor(X)
  short <- as.integer(round(scale - rowSums(base)))
  rem <- X - base
  # Each pass gives one more unit to the largest remaining remainder of every
  # row that is still short (at most ncol - 1 passes)
  for (s in seq_len(max(0L, short))) {
    rows <- which(short >= s)
    j <- max.col(rem[rows, , drop = FALSE], ties.method = "first")
    idx <- cbind(rows, j)
    base[idx] <- base[idx] + 1
    rem[idx] <- -Inf
  }
  base / scale
}

category_probs <- function(mu, sigma, cutoffs, digits = 4) {
  stopifnot(length(cutoffs) >= 1, all(diff(cutoffs) > 0), all(cutoffs > 0))
  k <- length(cutoffs) + 1
  cdf <- matrix(1, nrow = length(mu), ncol = k)
  for (j in seq_along(cutoffs)) {
    cdf[, j] <- stats::pnorm((log(cutoffs[j]) - mu) / sigma)
  }
  P <- cdf - cbind(0, cdf[, -k, drop = FALSE])
  P[P < 0] <- 0
  round_rows_to_one(P, digits)
}

categorize <- function(conc, cutoffs, labels) {
  stopifnot(length(labels) == length(cutoffs) + 1)
  cut(conc, c(-Inf, cutoffs, Inf), right = FALSE, labels = labels)
}

sim_measured <- function(unit_logmean, n_samples = 3, sd_sample = 0.3,
                         lod = 0, digits = 2) {
  n_units <- length(unit_logmean)
  samples <- matrix(
    exp(unit_logmean + stats::rnorm(n_units * n_samples, 0, sd_sample)),
    nrow = n_units, ncol = n_samples
  )
  nondetect <- samples < lod
  samples[nondetect] <- 0
  list(
    value = round(rowMeans(samples), digits),
    samples = samples,
    nondetect = nondetect
  )
}

sim_missing_logit <- function(lp, force = NULL) {
  miss <- stats::runif(length(lp)) < stats::plogis(lp)
  if (!is.null(force)) {
    miss <- miss | force
  }
  miss
}

sim_mar_missing <- function(x, lp) {
  lp <- rep_len(lp, length(x))
  x[sim_missing_logit(lp)] <- NA
  x
}

combine_probabilities <- function(model_prob, conc, pwell, cutoffs, sdlog = 1,
                                  offset = 0.1) {
  model_prob <- as.matrix(model_prob)
  k <- ncol(model_prob)
  stopifnot(k == length(cutoffs) + 1, length(conc) == nrow(model_prob))
  meanlog <- rep(NA_real_, length(conc))
  usable <- !is.na(conc) & conc >= 0
  meanlog[usable] <- log(conc[usable] + offset)
  cdf <- matrix(1, nrow = length(conc), ncol = k)
  for (j in seq_along(cutoffs)) {
    cdf[, j] <- stats::plnorm(cutoffs[j], meanlog, sdlog)
  }
  pc <- cdf - cbind(0, cdf[, -k, drop = FALSE])
  pc <- pc / rowSums(pc)
  w <- pwell / 100
  P <- model_prob * w + pc * (1 - w)
  fallback <- !stats::complete.cases(P)
  P[fallback, ] <- model_prob[fallback, ]
  P[P < 0] <- 0
  colnames(P) <- colnames(model_prob)
  P
}

aggregate_by_id <- function(P, ids, weights = NULL) {
  P <- as.matrix(P)
  ids <- as.character(ids)
  uid <- unique(ids)
  if (!anyDuplicated(ids) || is.null(weights)) {
    if (anyDuplicated(ids)) {
      out <- rowsum(P, ids, reorder = FALSE) /
        as.vector(table(factor(ids, levels = uid)))
    } else {
      out <- P
      rownames(out) <- ids
    }
  } else {
    w <- weights
    w_sum <- tapply(w, factor(ids, levels = uid), sum, na.rm = TRUE)
    use_w <- !is.na(w_sum) & w_sum > 0
    w0 <- ifelse(is.na(w), 0, w)
    weighted <- rowsum(P * w0, ids, reorder = FALSE) / as.vector(w_sum)
    unweighted <- rowsum(P, ids, reorder = FALSE) /
      as.vector(table(factor(ids, levels = uid)))
    out <- weighted
    out[!use_w, ] <- unweighted[!use_w, , drop = FALSE]
  }
  out <- out[uid, , drop = FALSE]
  out / rowSums(out)
}

attenuation_lambda <- function(P, cat_true, cat_label, ref = cat_label[1]) {
  P <- as.matrix(P)
  stopifnot(ncol(P) == length(cat_label), nrow(P) == length(cat_true))
  P <- P / rowSums(P)
  k_true <- match(as.character(cat_true), cat_label)
  if (anyNA(k_true)) stop("cat_true has values not in cat_label")
  ks <- which(cat_label != ref)
  out <- vapply(ks, function(k) {
    x <- as.numeric(k_true == k)
    pk <- P[, k]
    m <- mean(pk)
    mean((x - mean(x)) * (pk - m)) / (m * (1 - m))
  }, numeric(1))
  names(out) <- cat_label[ks]
  out
}

attenuation_matrix <- function(P, cat_true, cat_label, ref = cat_label[1],
                               covariates = NULL, unit = NULL, tau2 = 0,
                               sigma2 = 1) {
  P <- as.matrix(P)
  stopifnot(ncol(P) == length(cat_label), nrow(P) == length(cat_true))
  P <- P / rowSums(P)
  k_true <- match(as.character(cat_true), cat_label)
  if (anyNA(k_true)) stop("cat_true has values not in cat_label")
  ks <- which(cat_label != ref)
  n <- nrow(P)
  Pk <- P[, ks, drop = FALSE]
  X <- 1 * outer(k_true, ks, `==`)       # true indicators
  W <- matrix(1, n, 1)                   # intercept and covariates
  if (!is.null(covariates)) W <- cbind(W, as.matrix(covariates))
  stopifnot(nrow(W) == n)
  # A random intercept makes lmer a GLS fit: OLS after every column has lost
  # theta_u times its unit mean, theta_u = 1 - sqrt(sigma2 / (sigma2 +
  # n_u tau2)). The draws are independent given P, so the variance of a
  # unit's quasi-demeaned draws is (1 - gamma_u / n_u) times their raw
  # variance, gamma_u = n_u tau2 / (sigma2 + n_u tau2).
  w_draw <- rep(1, n)
  Pq <- Pk
  if (!is.null(unit) && tau2 > 0) {
    stopifnot(length(unit) == n, sigma2 > 0)
    n_u <- stats::ave(rep(1, n), unit, FUN = sum)
    gam <- n_u * tau2 / (sigma2 + n_u * tau2)
    theta <- 1 - sqrt(1 - gam)
    quasi_demean <- function(A) A - theta * apply(A, 2, stats::ave, unit)
    Pq <- quasi_demean(Pk)
    X <- quasi_demean(X)
    W <- quasi_demean(W)
    w_draw <- 1 - gam / n_u
  }
  qw <- qr(W)
  Pt <- qr.resid(qw, Pq)
  Xt <- qr.resid(qw, X)
  # E[D'MD] = the draws' variance given P plus the part of E[D] = P that M
  # leaves; E[D'MX] = P'MX
  draw_var <- diag(colSums(w_draw * Pk), length(ks)) -
    crossprod(sqrt(w_draw) * Pk)
  L <- solve(draw_var + crossprod(Pt), crossprod(Pt, Xt))
  dimnames(L) <- list(drawn = cat_label[ks], true = cat_label[ks])
  L
}

# Format numbers for calibration and summary tables. Internal.
fmt_num <- function(x, digits = 3) {
  if (is.character(x)) return(paste(x, collapse = " / "))
  if (length(x) == 0 || all(is.na(x))) return("")
  paste(formatC(x, digits = digits, format = "f"), collapse = " / ")
}

calib <- function(quantity, realized, target = NA, source = "", digits = 3) {
  data.frame(
    quantity = quantity,
    realized = fmt_num(realized, digits),
    target = fmt_num(target, digits),
    source = source,
    stringsAsFactors = FALSE
  )
}

calibration_report <- function(rows, title = NULL) {
  tab <- do.call(rbind, rows)
  if (!is.null(title)) cat("\n", title, "\n", sep = "")
  w <- vapply(tab, function(x) max(nchar(c(x, "quantity"))), integer(1))
  w["source"] <- 0L
  header <- c("quantity", "realized", "target", "source")
  line <- function(v) {
    paste0("  ", formatC(v[1], width = -w[1]), "  ",
           formatC(v[2], width = -w[2]), "  ",
           formatC(v[3], width = -w[3]), "  ", v[4])
  }
  cat(line(header), "\n", sep = "")
  for (i in seq_len(nrow(tab))) cat(line(unlist(tab[i, ])), "\n", sep = "")
  invisible(tab)
}

write_sim_files <- function(files, out_dir) {
  stopifnot(is.list(files), !is.null(names(files)))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  sizes <- vapply(names(files), function(f) {
    path <- file.path(out_dir, f)
    sep <- if (grepl("\\.txt$", f)) {
      "\t"
    } else if (grepl("\\.csv$", f)) {
      ","
    } else {
      stop("write_sim_files() writes .csv and .txt files only: ", f)
    }
    # fwrite quotes every text field when na = "NA". Quotes are only needed
    # when a text value contains the separator, a quote or a line break, or
    # is the string "NA", so leave them out otherwise (smaller files).
    special <- paste0("[", sep, "\"\r\n]")
    needs_quotes <- any(vapply(files[[f]], function(x) {
      (is.character(x) || is.factor(x)) &&
        any(grepl(special, x) | x %in% "NA", na.rm = TRUE)
    }, logical(1)))
    data.table::fwrite(files[[f]], path, sep = sep, na = "NA",
                       quote = if (needs_quotes) "auto" else FALSE)
    file.size(path)
  }, numeric(1))
  invisible(sizes)
}

summarize_clusters <- function(unit_id) {
  sz <- as.integer(table(unit_id))
  c(
    units = length(sz),
    singleton_share = mean(sz == 1),
    median = stats::median(sz),
    p90 = unname(stats::quantile(sz, 0.9)),
    max = max(sz)
  )
}


# -----------------------------------------------------------------------------
# Part B: analysis helpers for the example scripts
# -----------------------------------------------------------------------------

# mclogit 0.9.x warns "Inner iterations did not coverge" (sic) on PQL steps
# even when the fit converges. Only this message is muffled and counted.
MCLOGIT_INNER_PATTERN <- "Inner iterations did not co(n)?verge"

exposure_probabilities <- function(model_prob_csv, conc_data_csv, id_col,
                                   prob_cols, pop_well_col, conc_raw_col,
                                   pwell_col, conc_cutoffs, default_sdlog = 1,
                                   cat_label = NULL) {
  loader <- tryCatch(
    get("load_and_process_exposure_data", envir = asNamespace("geoExposeR")),
    error = function(e) NULL
  )
  rows <- NULL
  if (is.function(loader)) {
    args <- list(
      model_prob_csv = model_prob_csv, conc_data_csv = conc_data_csv,
      prob_cols = prob_cols, pop_well_col = pop_well_col,
      conc_mean_col = "conc_meanlog", conc_sd_col = "conc_sdlog",
      conc_raw_col = conc_raw_col, default_sdlog = default_sdlog,
      pwell_col = pwell_col, id_col = id_col, conc_cutoffs = conc_cutoffs,
      format_ids = TRUE
    )
    args <- args[names(args) %in% names(formals(loader))]
    rows <- tryCatch(
      suppressMessages(do.call(loader, args)),
      error = function(e) NULL
    )
  }
  if (!is.null(rows)) {
    method <- "package"
    ids <- rows$datmatx_prob[[id_col]]
    P <- rows$rasterprob_combined
    w <- rows$cellpop
  } else {
    method <- "replica"
    prob <- data.table::fread(model_prob_csv, showProgress = FALSE)
    conc <- data.table::fread(conc_data_csv, showProgress = FALSE)
    if (!identical(as.character(prob[[id_col]]),
                   as.character(conc[[id_col]]))) {
      stop("The probability and concentration files are not in the same ",
           "row order; the replica path cannot pair them.")
    }
    P <- combine_probabilities(
      as.matrix(prob[, prob_cols, with = FALSE]), conc[[conc_raw_col]],
      conc[[pwell_col]], conc_cutoffs, default_sdlog
    )
    ids <- prob[[id_col]]
    w <- prob[[pop_well_col]]
  }
  out <- aggregate_by_id(P, ids, w)
  colnames(out) <- if (is.null(cat_label)) prob_cols else cat_label
  attr(out, "method") <- method
  out
}

n_used <- function(data, formula, target = NULL) {
  f <- if (is.character(formula)) {
    stats::as.formula(paste(if (is.null(target)) "" else target, formula))
  } else {
    formula
  }
  vars <- intersect(all.vars(f), names(data))
  sum(stats::complete.cases(as.data.frame(data)[vars]))
}

# Coefficient table of a fitted model as term / (y.level) / estimate / SE.
# Internal; mirrors the package's tidy step for each engine.
tidy_oracle_fit <- function(fit) {
  if (inherits(fit, "mblogit")) {
    cf <- summary(fit)$coefficients
    rn <- rownames(cf)
    return(data.frame(
      y.level = sub("~.*", "", rn), term = sub("^[^~]*~", "", rn),
      estimate = cf[, "Estimate"], std.error = cf[, "Std. Error"],
      stringsAsFactors = FALSE, row.names = NULL
    ))
  }
  if (inherits(fit, "multinom")) {
    co <- stats::coef(fit)
    se <- summary(fit)$standard.errors
    grid <- expand.grid(y.level = rownames(co), term = colnames(co),
                        stringsAsFactors = FALSE)
    grid$estimate <- as.vector(co)
    grid$std.error <- as.vector(se)
    return(grid)
  }
  cf <- stats::coef(summary(fit))
  data.frame(term = rownames(cf), estimate = cf[, "Estimate"],
             std.error = cf[, "Std. Error"], stringsAsFactors = FALSE,
             row.names = NULL)
}

fit_oracle <- function(data, true_col, formula, target, cat_label,
                       ref = cat_label[1], model_family = NULL,
                       model_type = "mixed",
                       exposure_level_col = "ExposureLevel") {
  d <- as.data.frame(data)
  d[[exposure_level_col]] <- stats::relevel(
    factor(as.character(d[[true_col]]), levels = cat_label), ref = ref
  )
  multinomial <- is.character(model_family) &&
    tolower(model_family) == "multinomial"
  family <- if (is.null(model_family) || multinomial) {
    NULL
  } else if (is.character(model_family)) {
    get(model_family, mode = "function")()
  } else if (is.function(model_family)) {
    model_family()
  } else {
    model_family
  }
  if ((multinomial || (!is.null(family) && family$family == "binomial")) &&
        is.character(d[[target]])) {
    d[[target]] <- factor(d[[target]])
  }
  f <- if (is.character(formula)) {
    stats::as.formula(paste(target, formula))
  } else {
    stats::update(formula, paste(target, "~ ."))
  }
  muffled <- 0L
  fit_it <- function() {
    if (multinomial && model_type == "fixed") {
      d_used <- droplevels(d[stats::complete.cases(d[intersect(all.vars(f),
                                                         names(d))]), ])
      return(nnet::multinom(f, data = d_used, trace = FALSE, Hess = TRUE))
    }
    if (multinomial) {
      bars <- reformulas::findbars(f)
      random <- lapply(bars, function(b) {
        stats::as.formula(paste("~", paste(deparse(b), collapse = " ")))
      })
      if (length(random) == 1) random <- random[[1]]
      out <- NULL
      utils::capture.output(
        out <- mclogit::mblogit(reformulas::nobars(f), random = random,
                                data = d, trace = FALSE)
      )
      return(out)
    }
    if (model_type == "fixed") {
      if (is.null(family)) return(stats::lm(f, data = d))
      return(stats::glm(f, data = d, family = family))
    }
    if (is.null(family)) {
      return(lme4::lmer(f, data = d,
                        control = lme4::lmerControl(calc.derivs = FALSE)))
    }
    lme4::glmer(f, data = d, family = family,
                control = lme4::glmerControl(calc.derivs = FALSE))
  }
  fit <- withCallingHandlers(
    fit_it(),
    warning = function(w) {
      if (grepl(MCLOGIT_INNER_PATTERN, conditionMessage(w))) {
        muffled <<- muffled + 1L
        invokeRestart("muffleWarning")
      }
    }
  )
  tab <- tidy_oracle_fit(fit)
  terms <- paste0("as.factor(", exposure_level_col, ")", cat_label)
  tab <- tab[tab$term %in% terms, , drop = FALSE]
  tab$term <- cat_label[match(tab$term, terms)]
  z <- stats::qnorm(0.975)
  tab$conf.low <- tab$estimate - z * tab$std.error
  tab$conf.high <- tab$estimate + z * tab$std.error
  tab$n <- n_used(d, f)
  tab$n_mclogit_warnings <- muffled
  rownames(tab) <- NULL
  if (inherits(fit, "lmerMod")) {
    # Variance components, for analysis_attenuation()
    vc <- as.data.frame(lme4::VarCorr(fit))
    vc <- vc[is.na(vc$var2), , drop = FALSE]
    attr(tab, "varcomp") <- stats::setNames(vc$vcov, vc$grp)
  }
  tab
}

analysis_attenuation <- function(P, data, true_col, formula, target,
                                 cat_label, oracle = NULL,
                                 ref = cat_label[1],
                                 id_col = "participant_id",
                                 exposure_level_col = "ExposureLevel") {
  d <- as.data.frame(data)
  f <- if (is.character(formula)) {
    stats::as.formula(paste(target, formula))
  } else {
    stats::update(formula, paste(target, "~ ."))
  }
  # The rows the model fit uses
  d <- d[stats::complete.cases(d[intersect(all.vars(f), names(d))]), ,
         drop = FALSE]
  exposure <- paste0("as.factor(", exposure_level_col, ")")
  fixed <- reformulas::nobars(f)
  if (!exposure %in% attr(stats::terms(fixed), "term.labels")) {
    stop("The formula has no ", exposure, " term")
  }
  fixed <- stats::update(fixed, paste(". ~ . -", exposure))
  covariates <- stats::model.matrix(fixed, d)[, -1, drop = FALSE]
  ids <- as.character(d[[id_col]])
  P <- as.matrix(P)
  if (is.null(rownames(P)) || !all(ids %in% rownames(P))) {
    stop("P needs one row per analysed ", id_col, ", named by it")
  }
  P <- P[ids, , drop = FALSE]
  vc <- if (is.null(oracle)) NULL else attr(oracle, "varcomp")
  if (is.null(vc)) {
    # glmer, mblogit or a fixed-effects fit: the covariates only
    return(attenuation_matrix(P, d[[true_col]], cat_label, ref, covariates))
  }
  group <- setdiff(names(vc), "Residual")
  bars <- reformulas::findbars(f)
  if (length(group) != 1 || length(bars) != 1 ||
        !identical(deparse(bars[[1]][[2]]), "1") ||
        !identical(deparse(bars[[1]][[3]]), group)) {
    stop("analysis_attenuation() handles one random intercept, (1 | unit)")
  }
  attenuation_matrix(P, d[[true_col]], cat_label, ref, covariates,
                     unit = d[[group]], tau2 = vc[[group]],
                     sigma2 = vc[["Residual"]])
}

run_call <- function(label, args, output_root, quiet = TRUE) {
  if (!dir.exists(output_root)) {
    dir.create(output_root, recursive = TRUE)
  }
  args$output_dir <- file.path(output_root, label)
  warns <- character(0)
  muffled <- 0L
  err <- NULL
  res <- NULL
  t0 <- proc.time()[["elapsed"]]
  printed <- utils::capture.output(
    res <- tryCatch(
      withCallingHandlers(
        do.call(geoExposeR::perform_sensitivity_analysis, args),
        warning = function(w) {
          msg <- conditionMessage(w)
          if (grepl(MCLOGIT_INNER_PATTERN, msg)) {
            muffled <<- muffled + 1L
          } else {
            warns <<- c(warns, msg)
          }
          invokeRestart("muffleWarning")
        },
        message = function(m) {
          if (quiet) invokeRestart("muffleMessage")
        }
      ),
      error = function(e) {
        err <<- conditionMessage(e)
        NULL
      }
    )
  )
  if (!quiet && length(printed) > 0) {
    printed <- printed[nzchar(trimws(printed))]
    if (length(printed) > 0) cat(printed, sep = "\n")
  }
  structure(
    list(
      label = label,
      results = res,
      elapsed = proc.time()[["elapsed"]] - t0,
      warnings = warns,
      n_mclogit_warnings = muffled,
      error = err,
      output_dir = args$output_dir
    ),
    class = "sim_call"
  )
}

print_call <- function(call, exponentiate = FALSE, digits = 3) {
  cat(sprintf(
    "[%s] %.1f s, %d warning(s), %d muffled mclogit warning(s)\n",
    call$label, call$elapsed, length(call$warnings), call$n_mclogit_warnings
  ))
  if (!is.null(call$error)) {
    cat("  ERROR:", call$error, "\n")
    return(invisible(call))
  }
  for (w in unique(call$warnings)) cat("  warning:", w, "\n")
  for (tg in names(call$results)) {
    r <- call$results[[tg]]
    if (is.null(r)) next
    r <- as.data.frame(r)
    r$term <- as.character(r$term)
    if (exponentiate) {
      r$OR <- exp(r$q.mi)
      r$OR.low <- exp(r$conf.low)
      r$OR.high <- exp(r$conf.high)
    }
    num <- vapply(r, is.numeric, logical(1))
    r[num] <- lapply(r[num], function(x) signif(x, digits + 1))
    cat("  target:", tg, "\n")
    print(r, row.names = FALSE)
  }
  invisible(call)
}

# "est [low, high]" strings. Internal.
fmt_ci <- function(est, lo, hi, digits = 2) {
  f <- function(x) formatC(x, digits = digits, format = "f")
  ifelse(is.na(est), "", paste0(f(est), " [", f(lo), ", ", f(hi), "]"))
}

truth_table <- function(pooled, oracle, lambda, truth = NULL, analysis = "",
                        outcome = "") {
  p <- as.data.frame(pooled)
  p$term <- as.character(p$term)
  o <- as.data.frame(oracle)
  has_lev <- "y.level" %in% names(p)
  if (!has_lev) {
    p$y.level <- ""
  }
  if (!"y.level" %in% names(o)) {
    o$y.level <- ""
  }
  key <- paste(p$y.level, p$term, sep = "\r")
  okey <- paste(o$y.level, o$term, sep = "\r")
  oi <- match(key, okey)
  # A vector of one-category factors is a diagonal Lambda (no leakage)
  if (!is.matrix(lambda)) {
    labels <- names(lambda)
    lambda <- diag(lambda, length(lambda))
    dimnames(lambda) <- list(labels, labels)
  }
  if (is.null(rownames(lambda)) ||
        !identical(rownames(lambda), colnames(lambda))) {
    stop("lambda needs the same category labels as row and column names")
  }
  out <- data.frame(
    analysis = analysis,
    outcome = outcome,
    level = p$y.level,
    term = p$term,
    generating = NA_real_,
    population = NA_real_,
    oracle = o$estimate[oi],
    oracle.low = o$conf.low[oi],
    oracle.high = o$conf.high[oi],
    lambda = unname(diag(lambda)[match(p$term, rownames(lambda))]),
    expected = NA_real_,
    stringsAsFactors = FALSE
  )
  # Expected estimate: Lambda %*% (oracle estimates), within each outcome level
  for (lev in unique(out$level)) {
    i <- which(out$level == lev)
    o_lev <- out$oracle[i][match(colnames(lambda), out$term[i])]
    out$expected[i] <- as.vector(lambda %*% o_lev)[
      match(out$term[i], rownames(lambda))
    ]
  }
  out$q.mi <- p$q.mi
  out$conf.low <- p$conf.low
  out$conf.high <- p$conf.high
  out$ratio <- out$q.mi / out$oracle
  if (!is.null(truth) && nrow(truth) > 0) {
    t <- as.data.frame(truth)
    tlev <- if ("y_level" %in% names(t)) as.character(t$y_level) else ""
    tlev <- rep_len(tlev, nrow(t))
    tlev[is.na(tlev)] <- ""
    ti <- match(key, paste(tlev, t$term, sep = "\r"))
    pick <- function(col) {
      if (col %in% names(t)) as.numeric(t[[col]][ti]) else NA_real_
    }
    out$generating <- pick("generating_effect")
    out$population <- pick("population_oracle")
  }
  out
}

print_truth_table <- function(x, digits = 2) {
  f <- function(v) ifelse(is.na(v), "", formatC(v, digits = digits,
                                                 format = "f"))
  # A ratio to an oracle whose interval includes 0 is meaningless: leave it
  # blank
  ratio <- x$ratio
  ratio[is.na(x$oracle.low) | (x$oracle.low <= 0 & x$oracle.high >= 0)] <- NA
  cols <- list(
    analysis = x$analysis,
    outcome = ifelse(nzchar(x$level), paste(x$outcome, x$level), x$outcome),
    term = x$term,
    true = f(x$generating),
    population = f(x$population),
    `oracle [95% CI]` = fmt_ci(x$oracle, x$oracle.low, x$oracle.high, digits),
    lambda = f(x$lambda),
    `Lambda x oracle` = f(x$expected),
    `geoExposeR [95% CI]` = fmt_ci(x$q.mi, x$conf.low, x$conf.high, digits),
    `q.mi / oracle` = f(ratio)
  )
  # Drop columns that are empty in every row (e.g. no analysis labels)
  cols <- cols[vapply(cols, function(v) any(nzchar(v)), logical(1))]
  widths <- mapply(function(v, nm) max(nchar(c(v, nm))), cols, names(cols))
  row_text <- function(vals) {
    paste0(" ", paste(sprintf("%-*s", widths, vals), collapse = "  "))
  }
  cat(row_text(names(cols)), "\n", sep = "")
  for (i in seq_along(cols[[1]])) {
    cat(row_text(vapply(cols, `[`, "", i)), "\n", sep = "")
  }
  invisible(as.data.frame(cols, check.names = FALSE))
}
