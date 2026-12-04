# Simulation study of geoExposeR: scenarios, data-generating mechanism,
# methods and performance measures. Planned and reported with the ADEMP
# structure of Morris, White and Crowther (2019, Stat Med 38:2074-2102); see
# README.md in this directory.

cat_label <- c("<5", "5-10", "10+")
cutoffs <- c(5, 10)

# --- Scenarios ---------------------------------------------------------------

# Prediction-error SD of the exposure model on the log scale (total SD of the
# true log-concentration 1.2): s = 0.4, 0.8 and 1.1 give correlations of
# about 0.94, 0.75 and 0.40 between predicted and true log-concentration.
accuracy_levels <- c(high = 0.4, moderate = 0.8, low = 1.1)
# Mean log-concentration: a skewed category distribution (about 84%, 10% and
# 6% of units below 5, 5-10 and 10 or more) like private-well arsenic, and a
# balanced one (about 50%, 22% and 28%)
distribution_levels <- c(skewed = 0.4, balanced = log(5))
# Effects of the 5-10 and 10+ categories, in residual-SD units of the outcome
effect_levels <- list(
  null = c(0, 0), small = c(0.1, 0.2), moderate = c(0.25, 0.5)
)

scenario <- function(study, G = 200, accuracy = "moderate",
                     distribution = "balanced", effect = "null",
                     sdlog_assumed = NULL, icc = 0.1, rec_lambda = 4,
                     phi = 0, n_regions = 20, models = "mixed",
                     methods = c("oracle", "geoExposeR", "modal"),
                     ndraws = 20) {
  s <- accuracy_levels[[accuracy]]
  list(
    study = study, G = G, accuracy = accuracy, s = s,
    sdlog_assumed = if (is.null(sdlog_assumed)) s else sdlog_assumed,
    distribution = distribution, mu = distribution_levels[[distribution]],
    sigma_L = 1.2, effect = effect, beta = effect_levels[[effect]],
    icc = icc, rec_lambda = rec_lambda, phi = phi, n_regions = n_regions,
    models = models, methods = methods, ndraws = ndraws
  )
}

all_scenarios <- function() {
  sc <- list()
  add <- function(x) sc[[length(sc) + 1]] <<- x
  # A. Main study: accuracy x category distribution x number of units x effect
  for (G in c(50, 200, 1000)) {
    for (acc in names(accuracy_levels)) {
      for (dist in names(distribution_levels)) {
        for (eff in names(effect_levels)) {
          add(scenario("main", G = G, accuracy = acc, distribution = dist,
                       effect = eff))
        }
      }
    }
  }
  # B. Model choice: fixed-effects (lm) and mixed-effects (lmer, random unit
  # intercept) models when the records of a unit share its exposure
  for (icc in c(0, 0.1, 0.3)) {
    for (rec_lambda in c(1, 4, 19)) {
      for (eff in c("null", "moderate")) {
        add(scenario("model", icc = icc, rec_lambda = rec_lambda, effect = eff,
                     models = c("fixed", "mixed"),
                     methods = c("oracle", "geoExposeR")))
      }
    }
  }
  # C. Misspecified lognormal sdlog: the true prediction-error SD is 0.8
  for (dist in names(distribution_levels)) {
    for (sd_a in c(0.4, 0.6, 0.8, 1.0, 1.2)) {
      for (eff in c("null", "moderate")) {
        add(scenario("sdlog", distribution = dist, sdlog_assumed = sd_a,
                     effect = eff))
      }
    }
  }
  # D. Spatially correlated prediction errors: a share phi of the error
  # variance is shared by the units of each of 20 regions
  for (phi in c(0, 0.3, 0.6, 0.9)) {
    for (eff in c("null", "moderate")) {
      add(scenario("spatial", phi = phi, effect = eff))
    }
  }
  for (i in seq_along(sc)) {
    sc[[i]]$id <- sprintf("%s_%03d", sc[[i]]$study, i)
  }
  sc
}

# --- Data-generating mechanism -----------------------------------------------

# Category probabilities of a lognormal concentration with median exp(meanlog)
# and log-scale SD sdlog: Eq. (1) of the paper
category_probs <- function(meanlog, sdlog, cuts = cutoffs) {
  cdf <- outer(meanlog, log(cuts), function(m, c) stats::pnorm((c - m) / sdlog))
  cbind(cdf, 1) - cbind(0, cdf)
}

# One simulated study: G units with a predicted log-concentration (the
# exposure model's output) and a true one, and 1 + Poisson(rec_lambda) health
# records per unit with a continuous outcome
simulate_data <- function(sc) {
  G <- sc$G
  pred <- stats::rnorm(G, sc$mu, sqrt(sc$sigma_L^2 - sc$s^2))
  eps <- if (sc$phi > 0) {
    region <- sample(rep_len(seq_len(sc$n_regions), G))
    sqrt(sc$phi) * stats::rnorm(sc$n_regions)[region] +
      sqrt(1 - sc$phi) * stats::rnorm(G)
  } else {
    stats::rnorm(G)
  }
  true_cat <- findInterval(pred + sc$s * eps, log(cutoffs)) + 1L
  n_rec <- 1L + stats::rpois(G, sc$rec_lambda)
  unit <- rep(seq_len(G), n_rec)
  n <- length(unit)
  z <- stats::rnorm(n)
  y <- c(0, sc$beta)[true_cat[unit]] + 0.3 * z +
    stats::rnorm(G, 0, sqrt(sc$icc))[unit] +
    stats::rnorm(n, 0, sqrt(1 - sc$icc))
  ids <- sprintf("U%04d", seq_len(G))
  list(
    units = data.frame(id = ids, pred = pred, true_cat = true_cat),
    health = data.frame(id = ids[unit], y = y, z = z)
  )
}

# --- Methods -----------------------------------------------------------------

# Runs perform_sensitivity_analysis() on unit-level category probabilities.
# With pwell = 0 the analysis uses the lognormal probabilities of meanlog and
# sdlog (Eq. 1); with pwell = 100 it uses the modeled probabilities `probs`.
run_package <- function(dat, probs, meanlog, sdlog, pwell, ndraws, model,
                        seed) {
  dir <- tempfile("sim_")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  files <- file.path(dir, c("prob.csv", "conc.csv", "health.csv"))
  data.table::fwrite(data.frame(
    id = dat$units$id, p1 = probs[, 1], p2 = probs[, 2], p3 = probs[, 3],
    pop = 1
  ), files[1])
  data.table::fwrite(data.frame(
    id = dat$units$id, conc_meanlog = meanlog, conc_sdlog = sdlog,
    pwell = pwell
  ), files[2])
  data.table::fwrite(dat$health, files[3])
  formula <- if (model == "mixed") {
    "~ as.factor(ExposureLevel) + z + (1 | id)"
  } else {
    "~ as.factor(ExposureLevel) + z"
  }
  warns <- character(0)
  res <- withCallingHandlers(
    tryCatch(
      suppressMessages(geoExposeR::perform_sensitivity_analysis(
        ndraws = ndraws,
        model_prob_csv = files[1],
        conc_data_csv = files[2],
        birth_data_txt = files[3],
        regression_formula = formula,
        output_dir = file.path(dir, "out"),
        model_type = model,
        targets = "y",
        cat_label = cat_label,
        drop_cat_label_ref = cat_label[1],
        id_col = "id",
        record_id_col = "id",
        prob_cols = c("p1", "p2", "p3"),
        pop_well_col = "pop",
        conc_cutoffs = cutoffs,
        pwell_col = "pwell",
        seed = seed
      ))$y,
      error = function(e) {
        structure(conditionMessage(e), class = "sim_error")
      }
    ),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  out <- data.frame(
    term = cat_label[-1], est = NA_real_, se = NA_real_, lo = NA_real_,
    hi = NA_real_, p = NA_real_, df = NA_real_, m = NA_integer_,
    fmi = NA_real_, stringsAsFactors = FALSE
  )
  if (!inherits(res, "sim_error") && !is.null(res)) {
    k <- match(res$term, out$term)
    out$est[k] <- res$q.mi
    out$se[k] <- res$se.mi
    out$lo[k] <- res$conf.low
    out$hi[k] <- res$conf.high
    out$p[k] <- res$p.value
    out$df[k] <- res$df
    out$m[k] <- res$m
    out$fmi[k] <- res$fmi
  }
  out$error <- inherits(res, "sim_error")
  out$warn_skip <- any(grepl("were skipped", warns))
  out$warn_shortfall <- any(grepl("could not be estimated in every", warns))
  out
}

one_hot <- function(k, K = length(cat_label)) {
  diag(K)[k, , drop = FALSE]
}

# One replicate of a scenario: simulate the data, then apply each method with
# each model
run_replicate <- function(sc, rep_id, seed) {
  set.seed(seed)
  dat <- simulate_data(sc)
  probs <- category_probs(dat$units$pred, sc$sdlog_assumed)
  out <- list()
  for (model in sc$models) {
    for (method in sc$methods) {
      t0 <- proc.time()[["elapsed"]]
      r <- switch(method,
        # The truth: the category of the true concentration
        oracle = run_package(dat, one_hot(dat$units$true_cat),
                             dat$units$pred, sc$sdlog_assumed, 100, 1,
                             model, seed),
        # geoExposeR: ndraws imputations from the probabilities of Eq. (1)
        geoExposeR = run_package(dat, probs, dat$units$pred,
                                 sc$sdlog_assumed, 0, sc$ndraws, model,
                                 seed),
        # Naive single assignment of each unit's most probable category
        modal = run_package(dat, one_hot(max.col(probs, "first")),
                            dat$units$pred, sc$sdlog_assumed, 100, 1,
                            model, seed)
      )
      r$seconds <- proc.time()[["elapsed"]] - t0
      r$method <- method
      r$model <- model
      out[[length(out) + 1]] <- r
    }
  }
  res <- do.call(rbind, out)
  res$rep <- rep_id
  res$id <- sc$id
  res$share_cat <- paste(round(tabulate(dat$units$true_cat, 3) / sc$G, 3),
                         collapse = "/")
  res
}

# --- Estimands of the methods ------------------------------------------------

# Large-sample limits of the exposure coefficients. With D the indicators of
# the true 5-10 and 10+ categories and p(x) the imputation probabilities of a
# unit with predicted log-concentration x, an imputed category D* is drawn
# from p(x) independently of D given x, so the regression of the outcome on
# D* converges to Var(D*)^{-1} Cov(D*, D) beta, with
# Cov(D*, D) = Cov(p(x), D) and Var(D*) = diag(pi) - pi pi', where pi is the
# mean of p(x). The modal category converges to
# Var(M)^{-1} Cov(M, D) beta.
method_limits <- function(sc, n = 2e6, seed = 1) {
  set.seed(seed)
  pred <- stats::rnorm(n, sc$mu, sqrt(sc$sigma_L^2 - sc$s^2))
  true_cat <- findInterval(pred + sc$s * stats::rnorm(n), log(cutoffs)) + 1L
  D <- cbind(true_cat == 2, true_cat == 3) * 1
  p <- category_probs(pred, sc$sdlog_assumed)
  P <- p[, 2:3]
  pi_star <- colMeans(P)
  lambda_mi <- solve(diag(pi_star) - outer(pi_star, pi_star), stats::cov(P, D))
  mode <- max.col(p, "first")
  M <- cbind(mode == 2, mode == 3) * 1
  lambda_modal <- tryCatch(
    solve(stats::cov(M), stats::cov(M, D)),
    error = function(e) matrix(NA_real_, 2, 2)
  )
  data.frame(
    term = cat_label[-1],
    beta = sc$beta,
    limit_geoExposeR = as.vector(lambda_mi %*% sc$beta),
    limit_modal = as.vector(lambda_modal %*% sc$beta),
    share_true = as.vector(colMeans(D)),
    share_modal = as.vector(colMeans(M)),
    stringsAsFactors = FALSE
  )
}

# --- Performance measures ----------------------------------------------------

# Performance measures and their Monte Carlo standard errors (Morris et al.,
# 2019, Table 6) for one method, model and term, from the replicates with an
# estimate; `theta` is the true effect, and `limit` the method's
# large-sample limit
performance <- function(d, theta, limit) {
  n_rep <- nrow(d)
  d <- d[!is.na(d$est) & !is.na(d$se), , drop = FALSE]
  n <- nrow(d)
  if (n < 2) {
    # Not estimable in (almost) any replicate: the same columns, all NA
    na <- performance(
      data.frame(est = c(0, 1), se = 1, lo = -1, hi = 1, p = 1, m = 1,
                 fmi = NA_real_, seconds = NA_real_),
      theta = 0, limit = NA_real_
    )
    na[] <- NA
    na$n_rep <- n_rep
    na$n_est <- n
    return(na)
  }
  est <- d$est
  se2 <- d$se^2
  emp_se <- stats::sd(est)
  mod_se <- sqrt(mean(se2))
  cover <- mean(d$lo <= theta & theta <= d$hi)
  cover_limit <- if (is.na(limit)) NA_real_ else
    mean(d$lo <= limit & limit <= d$hi)
  reject <- mean(d$p < 0.05)
  data.frame(
    n_rep = n_rep,
    n_est = n,
    mean_est = mean(est),
    bias = mean(est) - theta,
    bias_mcse = emp_se / sqrt(n),
    rel_bias_pct = if (theta != 0) 100 * (mean(est) - theta) / theta else NA,
    rel_bias_mcse = if (theta != 0) 100 * emp_se / sqrt(n) / abs(theta) else NA,
    limit = limit,
    emp_se = emp_se,
    emp_se_mcse = emp_se / sqrt(2 * (n - 1)),
    mod_se = mod_se,
    mod_se_mcse = sqrt(stats::var(se2) / (4 * n * mod_se^2)),
    rel_err_se_pct = 100 * (mod_se / emp_se - 1),
    rel_err_se_mcse = 100 * (mod_se / emp_se) *
      sqrt(stats::var(se2) / (4 * n * mod_se^4) + 1 / (2 * (n - 1))),
    coverage = cover,
    coverage_mcse = sqrt(cover * (1 - cover) / n),
    coverage_limit = cover_limit,
    reject = reject,
    reject_mcse = sqrt(reject * (1 - reject) / n),
    mean_m = mean(d$m),
    mean_fmi = mean(d$fmi, na.rm = TRUE),
    mean_seconds = mean(d$seconds)
  )
}
