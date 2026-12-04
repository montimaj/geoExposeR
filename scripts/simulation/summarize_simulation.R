# Performance measures of the simulation study (see README.md in this
# directory), from the replicates saved by run_simulation.R.
#
# Usage, from the repository root:
#   Rscript scripts/simulation/summarize_simulation.R
#
# Writes results/performance.csv (every scenario, method, model and term) and
# results/tables.md (the tables of README.md).

here <- "scripts/simulation"
source(file.path(here, "sim_functions.R"))
raw_files <- list.files(file.path(here, "results", "raw"), full.names = TRUE)
stopifnot(length(raw_files) > 0)

perf <- do.call(rbind, lapply(raw_files, function(f) {
  x <- readRDS(f)
  sc <- x$scenario
  res <- x$results
  lim <- method_limits(sc)
  out <- list()
  for (model in sc$models) {
    for (method in sc$methods) {
      for (k in seq_along(cat_label[-1])) {
        term <- cat_label[-1][k]
        d <- res[res$method == method & res$model == model & res$term == term, ]
        limit <- switch(method,
          oracle = lim$beta[k],
          geoExposeR = lim$limit_geoExposeR[k],
          modal = lim$limit_modal[k]
        )
        p <- performance(d, theta = sc$beta[k], limit = limit)
        out[[length(out) + 1]] <- cbind(
          data.frame(
            id = sc$id, study = sc$study, G = sc$G, accuracy = sc$accuracy,
            s = sc$s, sdlog_assumed = sc$sdlog_assumed,
            distribution = sc$distribution, effect = sc$effect, icc = sc$icc,
            records_per_unit = 1 + sc$rec_lambda, phi = sc$phi,
            model = model, method = method, term = term, beta = sc$beta[k],
            share_true = lim$share_true[k], n_failed = x$n_failed,
            n_errors = sum(d$error), share_skip = mean(d$warn_skip),
            share_shortfall = mean(d$warn_shortfall),
            stringsAsFactors = FALSE
          ),
          p
        )
      }
    }
  }
  do.call(rbind, out)
}))
perf <- perf[order(perf$id, perf$model, perf$method, perf$term), ]
data.table::fwrite(perf, file.path(here, "results", "performance.csv"))

# --- Markdown tables ---------------------------------------------------------

fmt <- function(x, digits = 1) {
  ifelse(is.na(x), "–", formatC(x, format = "f", digits = digits))
}
pct <- function(x, digits = 1) fmt(100 * x, digits)
method_names <- c(oracle = "Oracle", geoExposeR = "geoExposeR",
                  modal = "Modal")
md_table <- function(df, header) {
  c(
    paste0("| ", paste(header, collapse = " | "), " |"),
    paste0("|", paste(rep("---", length(header)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |"))
  )
}
lines <- character(0)
add <- function(...) lines <<- c(lines, ...)

# Main study: one table per effect size, one row per scenario and term
main <- perf[perf$study == "main", ]
agg <- function(d, col) tapply(d[[col]], d$key, mean)
main$key <- paste(main$G, main$distribution, main$accuracy, main$method,
                  sep = "|")
for (eff in c("null", "small", "moderate")) {
  d <- main[main$effect == eff, ]
  add("", paste0("### Main study: ", c(null = "no effect",
    small = "small effects (0.1 and 0.2)",
    moderate = "moderate effects (0.25 and 0.5)")[[eff]]), "")
  rows <- list()
  for (G in c(50, 200, 1000)) {
    for (dist in c("skewed", "balanced")) {
      for (acc in c("high", "moderate", "low")) {
        for (term in cat_label[-1]) {
          r <- d[d$G == G & d$distribution == dist & d$accuracy == acc &
                   d$term == term, ]
          if (nrow(r) == 0) next
          get <- function(method, col) {
            v <- r[r$method == method, col]
            if (length(v) == 0) NA else v
          }
          if (eff == "null") {
            rows[[length(rows) + 1]] <- c(
              G, dist, acc, term,
              sapply(c("oracle", "geoExposeR", "modal"), function(m)
                paste0(pct(get(m, "reject")), " (", pct(get(m, "n_est") /
                                                         get(m, "n_rep"), 0),
                       ")")),
              fmt(get("geoExposeR", "rel_err_se_pct")),
              fmt(get("geoExposeR", "mean_fmi"), 2)
            )
          } else {
            rows[[length(rows) + 1]] <- c(
              G, dist, acc, term, fmt(r$beta[1], 2),
              sapply(c("oracle", "geoExposeR", "modal"), function(m)
                paste0(fmt(get(m, "mean_est"), 3))),
              fmt(get("geoExposeR", "limit"), 3),
              sapply(c("oracle", "geoExposeR", "modal"), function(m)
                pct(get(m, "coverage"))),
              pct(get("geoExposeR", "coverage_limit")),
              sapply(c("oracle", "geoExposeR", "modal"), function(m)
                pct(get(m, "reject"))),
              fmt(get("geoExposeR", "mean_fmi"), 2)
            )
          }
        }
      }
    }
  }
  rows <- do.call(rbind, rows)
  header <- if (eff == "null") {
    c("Units", "Distribution", "Accuracy", "Term",
      "Type I error, % (estimable, %): Oracle", "geoExposeR", "Modal",
      "geoExposeR SE rel. error, %", "geoExposeR mean fmi")
  } else {
    c("Units", "Distribution", "Accuracy", "Term", "Effect",
      "Mean estimate: Oracle", "geoExposeR", "Modal",
      "geoExposeR limit (Λβ)",
      "Coverage of effect, %: Oracle", "geoExposeR", "Modal",
      "geoExposeR coverage of Λβ, %",
      "Power, %: Oracle", "geoExposeR", "Modal", "geoExposeR mean fmi")
  }
  add(md_table(rows, header))
}

# Table: model choice
d <- perf[perf$study == "model", ]
if (nrow(d)) {
  add("", "### Model choice (G = 200, moderate accuracy, balanced; averaged over the two exposure terms)", "")
  rows <- list()
  for (eff in c("null", "moderate")) {
    for (icc in sort(unique(d$icc))) {
      for (rpu in sort(unique(d$records_per_unit))) {
        for (method in c("oracle", "geoExposeR")) {
          r <- d[d$effect == eff & d$icc == icc & d$records_per_unit == rpu &
                   d$method == method, ]
          if (nrow(r) == 0) next
          # Average over the two terms
          val <- function(model, col) mean(r[r$model == model, col])
          rows[[length(rows) + 1]] <- c(
            eff, icc, rpu, method_names[[method]],
            pct(val("fixed", "reject")), pct(val("mixed", "reject")),
            pct(val("fixed", "coverage_limit")),
            pct(val("mixed", "coverage_limit")),
            fmt(val("fixed", "rel_err_se_pct")),
            fmt(val("mixed", "rel_err_se_pct"))
          )
        }
      }
    }
  }
  add(md_table(do.call(rbind, rows), c(
    "Effect", "ICC", "Records per unit (mean)", "Method",
    "Rejection, %: fixed", "mixed", "Coverage of limit, %: fixed", "mixed",
    "SE rel. error, %: fixed", "mixed"
  )))
}

# Table: sdlog misspecification
d <- perf[perf$study == "sdlog", ]
if (nrow(d)) {
  add("", "### Misspecified sdlog (true 0.8; G = 200, moderate accuracy)", "")
  rows <- list()
  for (dist in c("skewed", "balanced")) {
    for (sd_a in sort(unique(d$sdlog_assumed))) {
      for (term in cat_label[-1]) {
        r0 <- d[d$distribution == dist & d$sdlog_assumed == sd_a &
                  d$term == term & d$effect == "null", ]
        r1 <- d[d$distribution == dist & d$sdlog_assumed == sd_a &
                  d$term == term & d$effect == "moderate", ]
        if (nrow(r0) == 0 || nrow(r1) == 0) next
        g <- function(r, m, col) r[r$method == m, col]
        rows[[length(rows) + 1]] <- c(
          dist, fmt(sd_a, 1), term,
          pct(g(r0, "geoExposeR", "reject")), pct(g(r0, "modal", "reject")),
          fmt(g(r1, "geoExposeR", "mean_est"), 3),
          fmt(g(r1, "modal", "mean_est"), 3), fmt(r1$beta[1], 2),
          pct(g(r1, "geoExposeR", "coverage")), pct(g(r1, "modal", "coverage")),
          pct(g(r1, "geoExposeR", "reject")), pct(g(r1, "modal", "reject"))
        )
      }
    }
  }
  add(md_table(do.call(rbind, rows), c(
    "Distribution", "Assumed sdlog", "Term",
    "Type I error, %: geoExposeR", "Modal",
    "Mean estimate: geoExposeR", "Modal", "Effect",
    "Coverage, %: geoExposeR", "Modal", "Power, %: geoExposeR", "Modal"
  )))
}

# Table: spatially correlated errors
d <- perf[perf$study == "spatial", ]
if (nrow(d)) {
  add("", "### Spatially correlated prediction errors (G = 200, 20 regions)", "")
  rows <- list()
  for (phi in sort(unique(d$phi))) {
    for (term in cat_label[-1]) {
      r0 <- d[d$phi == phi & d$term == term & d$effect == "null", ]
      r1 <- d[d$phi == phi & d$term == term & d$effect == "moderate", ]
      if (nrow(r0) == 0 || nrow(r1) == 0) next
      g <- function(r, m, col) r[r$method == m, col]
      rows[[length(rows) + 1]] <- c(
        fmt(phi, 1), term,
        sapply(c("oracle", "geoExposeR", "modal"), function(m)
          pct(g(r0, m, "reject"))),
        fmt(g(r1, "geoExposeR", "mean_est"), 3),
        fmt(g(r1, "geoExposeR", "emp_se"), 3),
        fmt(g(r1, "geoExposeR", "rel_err_se_pct")),
        pct(g(r1, "geoExposeR", "coverage")),
        pct(g(r1, "geoExposeR", "coverage_limit"))
      )
    }
  }
  add(md_table(do.call(rbind, rows), c(
    "phi", "Term", "Type I error, %: Oracle", "geoExposeR", "Modal",
    "geoExposeR (moderate effect): mean estimate", "empirical SE",
    "SE rel. error, %", "coverage of effect, %", "coverage of Λβ, %"
  )))
}
writeLines(lines, file.path(here, "results", "tables.md"))
message("Summarized ", length(raw_files), " scenarios")
