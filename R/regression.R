#' Perform Regression Analysis
#'
#' This function performs regression analysis on multiply imputed data and pools
#' the results using Rubin's Rules. It supports fixed-effects, random-effects,
#' and mixed-effects models, each available in a linear variant (Gaussian /
#' identity link) or a non-linear variant (generalized models with a `family`,
#' e.g. logistic or Poisson).
#'
#' The fitting engine is selected from the combination of `model_type` and
#' `model_family`:
#'
#' \tabular{lll}{
#'   \strong{model_type} \tab \strong{linear (model_family = NULL)} \tab
#'     \strong{non-linear (model_family set)} \cr
#'   `"fixed"`  \tab [stats::lm()]   \tab [stats::glm()]  \cr
#'   `"random"` \tab [lme4::lmer()]  \tab [lme4::glmer()] \cr
#'   `"mixed"`  \tab [lme4::lmer()]  \tab [lme4::glmer()]
#' }
#'
#' Multi-level categorical outcomes are supported via multinomial logistic
#' regression (`model_family = "multinomial"`): fixed-effects fits use
#' [nnet::multinom()], while random- and mixed-effects fits use
#' [mclogit::mblogit()]. Multinomial results include a `y.level` column
#' identifying the outcome category (relative to the reference level) that each
#' pooled estimate refers to.
#'
#' An imputed dataset in which the records the model uses fall in fewer than
#' two exposure categories has no exposure contrast. It is skipped with a
#' warning (see [drop_single_category_datasets()]), and the exposure terms are
#' pooled over the remaining datasets.
#'
#' Categorical targets are converted to factors before fitting: a character
#' target of a `"binomial"` or `"quasibinomial"` model, and any non-factor
#' target (character, integer or logical codes) of a multinomial model, as
#' [nnet::multinom()] already does for fixed effects. The first level in
#' sorted order is the reference outcome. A binomial target with more than two
#' categories among the records the model uses stops the analysis, because the
#' model would contrast the first category with all the others combined.
#'
#' The exposure coefficients are found by the names the model gives the
#' exposure factor, `as.factor(<exposure_level_col>)<category>`, so
#' `regression_formula` must write the exposure that way.
#'
#' @param births A data frame containing the birth data with imputation
#'   identifiers.
#' @param targets A character vector of target variables (health outcomes).
#'   Names that are not syntactic R names (e.g. `"Birth Weight"`) are quoted
#'   in the model formula.
#' @param cat_label A character vector of exposure categories (excluding
#'   reference).
#' @param exposure_level_col A character string for the exposure level column
#'   name.
#' @param regression_formula A formula object or character string for the
#'   regression model.
#' @param output_dir A character string for the output directory path.
#' @param model_type A character string selecting the effects structure. One of
#'   `"mixed"` (default, fixed + random effects), `"random"` (random-intercept
#'   only), or `"fixed"` (no random effects).
#' @param model_family The error distribution / link for non-linear
#'   (generalized) models. Accepts `NULL` (default, a linear/Gaussian model), a
#'   family name such as `"binomial"` or `"poisson"`, the special value
#'   `"multinomial"` (multi-level categorical outcome, fitted with
#'   [nnet::multinom()] for fixed effects or [mclogit::mblogit()] for
#'   random-/mixed-effects), a [stats::family()] object, or a family-generating
#'   function. When non-`NULL`, generalized models are fitted.
#' @return A named list with one element per target: a data frame of pooled
#'   results for the exposure terms, whose `term` column holds the category
#'   labels (`cat_label`), or `NULL` (with a warning) when no exposure
#'   coefficient is estimated in any of the target's models, for example
#'   because the exposure is aliased with a unit-level term such as a fixed
#'   effect of the exposure units. Each data frame is also written, as
#'   returned, to `<target>_pooled_results.csv` in `output_dir`.
#'
#' @keywords internal
regression_analysis <- function(
  births,
  targets,
  cat_label,
  exposure_level_col,
  regression_formula,
  output_dir,
  model_type = "mixed",
  model_family = NULL
) {
  # Validate inputs
  if (!".id" %in% names(births)) {
    stop("births data must contain '.id' column for imputation grouping")
  }
  if (!all(targets %in% names(births))) {
    missing_targets <- setdiff(targets, names(births))
    stop(
      "Target variables not found in data: ",
      paste(missing_targets, collapse = ", ")
    )
  }
  if (!exposure_level_col %in% names(births)) {
    stop(
      "births data must contain the exposure column '", exposure_level_col,
      "' (exposure_level_col)"
    )
  }
  # With no record, there is nothing to fit (e.g. every health record was
  # dropped for lack of an imputed exposure)
  if (nrow(births) == 0) {
    stop(
      "births data has no records to fit. If every health record was dropped ",
      "for lack of an imputed exposure (apply_imputation_fallback = FALSE), ",
      "check that the health records' identifiers match those of the ",
      "exposure data."
    )
  }
  # Multinomial (multi-level categorical) outcomes use dedicated engines
  # (nnet::multinom, mclogit::mblogit) rather than a stats family object.
  is_multinomial <- is_multinomial_spec(model_family)
  # Resolve the (optional) family once for all targets
  family_obj <- if (is_multinomial) NULL else resolve_model_family(model_family)
  is_binomial <- !is.null(family_obj) &&
    family_obj$family %in% c("binomial", "quasibinomial")
  # Pre-compute exposure factor terms to avoid repeated string operations
  exposure_terms <- paste0("as.factor(", exposure_level_col, ")", cat_label)
  # Exposure coefficients are contrasts with the reference (first) category.
  # Each target's models are checked for it below (warn_absent_reference()).
  # It is the first level that as.factor() gives the exposure in the model
  # formula (numeric codes sort numerically).
  ref_level <- levels(as.factor(births[[exposure_level_col]]))[1]
  # Initialize results list
  results <- vector("list", length(targets))
  names(results) <- targets
  # Process each target variable
  for (var in targets) {
    message("Processing target variable: ", var)
    # Create formula for current target. The response is quoted, so a target
    # name that is not a syntactic R name (e.g. "Birth Weight") still parses.
    response <- paste0("`", var, "`")
    full_formula <- if (is.character(regression_formula)) {
      as.formula(paste(response, regression_formula))
    } else {
      update(regression_formula, paste(response, "~ ."))
    }
    # For categorical models, coerce the response into a factor so that
    # glm()/glmer()/multinom()/mblogit() can model it: a character binomial
    # response (e.g. "high"/"normal" read from a text file), and any
    # non-factor multinomial response (integer or logical codes too, which
    # mblogit would reject although multinom accepts them). The first factor
    # level is treated as the reference category.
    if ((is_binomial && is.character(births[[var]])) ||
          (is_multinomial && !is.factor(births[[var]]))) {
      births[[var]] <- factor(births[[var]])
    }
    # A binomial model contrasts the first category with all the others
    # combined, so a third category would silently join the events
    if (is_binomial && is.factor(births[[var]])) {
      outcome_levels <- levels(droplevels(
        births[[var]][model_rows_used(births, full_formula)]
      ))
      if (length(outcome_levels) > 2) {
        stop(
          "For target '", var, "', the records the model uses have ",
          length(outcome_levels), " outcome categories (",
          paste0("'", outcome_levels, "'", collapse = ", "),
          "), but a binomial model ",
          "needs two: it would contrast '", outcome_levels[1], "' with all ",
          "the others combined. Recode the target to two categories, or use ",
          "model_family = \"multinomial\".",
          call. = FALSE
        )
      }
    }
    # Skip imputed datasets with no exposure contrast: the records the model
    # uses fall in fewer than two exposure categories there
    fit_data <- drop_single_category_datasets(
      births, full_formula, exposure_level_col, var
    )
    # In a kept dataset whose records lack the reference category, the model
    # uses a different baseline, so its coefficients are not comparable
    warn_absent_reference(
      fit_data, full_formula, exposure_level_col, ref_level, var
    )
    # Fit models for each imputed dataset with error handling
    model_fits <- tryCatch({
      fit_data %>%
        dplyr::group_by(.data$.id) %>%
        dplyr::do(
          fitmodel = fit_single_model(
            formula = full_formula,
            data = .,
            model_type = model_type,
            family_obj = family_obj,
            is_multinomial = is_multinomial
          )
        )
    }, error = function(e) {
      stop("Model fitting failed for ", var, ": ", e$message)
    })
    # Extract coefficients and standard errors more efficiently. Multinomial
    # models additionally carry a "y.level" column (the outcome category).
    model_results <- lapply(model_fits$fitmodel, function(model) {
      model_summary <- tidy_fixed_effects(model, model_type, is_multinomial)
      keep_cols <- intersect(
        c("term", "estimate", "std.error", "y.level"),
        names(model_summary)
      )
      # Filter for exposure terms only
      model_summary[model_summary$term %in% exposure_terms, keep_cols]
    })
    # Combine results across imputations
    combined_results <- do.call(rbind, model_results)
    if (nrow(combined_results) == 0) {
      exposure_term <- paste0("as.factor(", exposure_level_col, ")")
      fixed_labels <- attr(
        stats::terms(reformulas::nobars(full_formula), allowDotAsName = TRUE),
        "term.labels"
      )
      if (exposure_term %in% fixed_labels) {
        # The term is in the model (perform_sensitivity_analysis() validates
        # this), so every one of its coefficients was dropped as aliased
        warning(
          "No exposure coefficient could be estimated for ", var, " in any ",
          "imputed dataset: the ", exposure_term, " terms are aliased, i.e. ",
          "collinear with other terms of regression_formula. All records of ",
          "an exposure unit share one imputed exposure, so a unit-level term ",
          "such as as.factor() of the unit identifier, or a covariate that is ",
          "constant within units, absorbs the exposure. Remove that term; a ",
          "random intercept for the units, such as (1 | <identifier>) with ",
          "model_type = \"mixed\", keeps the exposure estimable."
        )
      } else {
        warning(
          "No exposure terms found in model for ", var, ". The exposure ",
          "coefficients are looked up as ", exposure_term, "<category> for ",
          "the categories in cat_label, so write the exposure as ",
          exposure_term, " in regression_formula and check its factor levels."
        )
      }
      next
    }
    # Pool results using Rubin's Rules for each exposure term
    pooled_results <- pool_estimates_by_term(
      combined_results,
      exposure_terms,
      model_fits$fitmodel[[1]],
      model_type,
      n_imputations = length(model_fits$fitmodel),
      target = var
    )
    # Rename pooled results terms to match exposure categories
    pooled_results$term <- factor(
      pooled_results$term,
      levels = exposure_terms,
      labels = cat_label
    )
    # Save results, with the same term labels as the returned table
    output_file <- file.path(output_dir, paste0(var, "_pooled_results.csv"))
    data.table::fwrite(pooled_results, output_file)
    # Store in results list
    results[[var]] <- pooled_results
  }
  return(results)
}

#' Drop Imputed Datasets Without an Exposure Contrast
#'
#' Finds the imputed datasets (`.id`) in which the records the model uses
#' (complete cases for the variables in `formula`) fall in fewer than two
#' exposure categories, including a dataset in which the model uses no record.
#' No exposure contrast can be estimated there, and the fit would stop with
#' "contrasts can be applied only to factors with 2 or more levels". Those
#' datasets are dropped with a warning, so the exposure terms are pooled over
#' the rest; if every dataset is affected, the function stops.
#'
#' @param births Stacked imputed datasets with an `.id` column and the
#'   exposure column.
#' @param formula The model formula for one target.
#' @param exposure_level_col Name of the imputed exposure column.
#' @param target Name of the target, used in messages.
#' @return `births` without the affected datasets.
#'
#' @keywords internal
drop_single_category_datasets <- function(births, formula, exposure_level_col,
                                          target) {
  used <- model_rows_used(births, formula)
  ids <- as.character(births$.id)
  dataset_ids <- unique(ids)
  n_categories <- vapply(
    split(as.character(births[[exposure_level_col]])[used],
          factor(ids[used], levels = dataset_ids)),
    function(x) length(unique(x)),
    integer(1)
  )
  single <- names(n_categories)[n_categories < 2]
  if (length(single) == 0) {
    return(births)
  }
  if (length(single) == length(dataset_ids)) {
    stop(
      "Model fitting failed for ", target, ": in every imputed dataset, the ",
      "records used by the model fall in fewer than two exposure categories, ",
      "so no exposure effect can be estimated.",
      call. = FALSE
    )
  }
  n_left <- length(dataset_ids) - length(single)
  warning(
    "For target '", target, "', ", length(single), " of ",
    length(dataset_ids), " imputed datasets were skipped because the ",
    "records used by the model fall in fewer than two exposure categories, ",
    "so no exposure contrast can be estimated there. ",
    if (n_left == 1) {
      paste0(
        "The exposure terms come from the one remaining dataset, so their ",
        "intervals leave out the uncertainty from exposure imputation. "
      )
    } else {
      paste0("The exposure terms are pooled over the other ", n_left,
             " datasets. ")
    },
    "If this happens often, merge rare categories or check the exposure ",
    "probabilities.",
    call. = FALSE
  )
  # `keep` is a single symbol, so data.table evaluates it in this scope rather
  # than as a column of `births` (a column named `single` or `ids` would
  # otherwise be used instead of the local variables)
  keep <- !ids %in% single
  births[keep, ]
}

#' Records a Model Uses
#'
#' Flags the rows with no missing value in any variable of `formula`, the
#' complete cases that a model fit with the default `na.action` would use.
#'
#' @param data A data frame or data.table.
#' @param formula A model formula.
#' @return A logical vector with one element per row of `data`.
#'
#' @keywords internal
model_rows_used <- function(data, formula) {
  model_vars <- intersect(all.vars(formula), names(data))
  Reduce(`&`, lapply(model_vars, function(v) !is.na(data[[v]])),
         rep(TRUE, nrow(data)))
}

#' Warn When the Reference Exposure Category Is Absent
#'
#' Exposure coefficients are contrasts with the reference category. In an
#' imputed dataset in which no record the model uses has that category, the
#' model uses a different baseline, so its coefficients are not comparable
#' with those of the other datasets. Run after
#' [drop_single_category_datasets()], so skipped datasets are not counted.
#'
#' @param fit_data Stacked imputed datasets (with `.id`) that will be fitted.
#' @param formula The model formula for one target.
#' @param exposure_level_col Name of the imputed exposure column.
#' @param ref_level The reference exposure category.
#' @param target Name of the target, used in messages.
#' @return `NULL`, invisibly; called for its warning.
#'
#' @keywords internal
warn_absent_reference <- function(fit_data, formula, exposure_level_col,
                                  ref_level, target) {
  used <- model_rows_used(fit_data, formula)
  ids <- as.character(fit_data$.id)
  has_ref <- vapply(
    split(as.character(fit_data[[exposure_level_col]])[used] == ref_level,
          factor(ids[used], levels = unique(ids))),
    function(x) any(x, na.rm = TRUE),
    logical(1)
  )
  if (!all(has_ref)) {
    warning(
      "For target '", target, "', the reference exposure category '",
      ref_level, "' was drawn for no record the model uses in ", sum(!has_ref),
      " of ",
      length(has_ref), " imputed datasets. Their exposure coefficients are ",
      "contrasts with a different category, so the pooled estimates mix ",
      "contrasts. Choose a more common reference category ",
      "(drop_cat_label_ref) or merge rare categories.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Resolve a model family specification to a family object
#'
#' Normalizes the `model_family` argument into either `NULL` (linear model) or a
#' [stats::family()] object usable by [stats::glm()] / [lme4::glmer()].
#'
#' @param model_family `NULL`, a family name (character), a family object, or a
#'   family-generating function.
#' @return `NULL` for linear models, otherwise a family object.
#'
#' @keywords internal
resolve_model_family <- function(model_family) {
  if (is.null(model_family)) {
    return(NULL)
  }
  if (inherits(model_family, "family")) {
    return(model_family)
  }
  if (is.function(model_family)) {
    return(model_family())
  }
  # Character family name (e.g. "binomial", "poisson")
  family_fun <- tryCatch(
    get(model_family, mode = "function"),
    error = function(e) {
      stop("Unknown model_family: '", model_family, "'")
    }
  )
  family_fun()
}

#' Test whether a model_family requests a multinomial model
#'
#' @param model_family A `model_family` specification.
#' @return `TRUE` if `model_family` is the string `"multinomial"` (case
#'   insensitive), otherwise `FALSE`.
#'
#' @keywords internal
is_multinomial_spec <- function(model_family) {
  is.character(model_family) &&
    length(model_family) == 1 &&
    tolower(model_family) == "multinomial"
}

#' Fit a single regression model
#'
#' Dispatches to the appropriate fitting engine based on `model_type`, whether
#' a generalized `family_obj` was supplied, and `is_multinomial`.
#'
#' The [lme4::lmer()] and [lme4::glmer()] fits use `calc.derivs = FALSE`,
#' which skips lme4's finite-difference gradient and Hessian checks (and their
#' convergence warnings). [lme4::glmer()] standard errors then come from the
#' model's `RX` matrix rather than a finite-difference Hessian.
#'
#' @param formula A model formula.
#' @param data A data frame for a single imputed dataset.
#' @param model_type One of `"fixed"`, `"random"`, or `"mixed"`.
#' @param family_obj `NULL` for a linear model, or a family object for a
#'   generalized (non-linear) model.
#' @param is_multinomial Logical; if `TRUE`, fit a multinomial logistic model:
#'   [nnet::multinom()] for `model_type = "fixed"`, otherwise
#'   [mclogit::mblogit()] (see [fit_multinomial_mixed()]).
#' @return A fitted model object.
#'
#' @keywords internal
fit_single_model <- function(formula, data, model_type, family_obj,
                             is_multinomial = FALSE) {
  if (is_multinomial) {
    # Multi-level categorical outcome: multinomial logistic regression.
    if (model_type == "fixed") {
      # Fixed effects only: nnet::multinom. Hess = TRUE stores the Hessian so
      # that standard errors can be computed without re-evaluating the
      # (grouped) data frame at summary() time. Unlike the other engines,
      # multinom keeps unused factor levels and reports a zero estimate for an
      # exposure category drawn for no record, so drop them first.
      # Levels are dropped among the records the model uses, so a category
      # present only in records with a missing value is not kept as an empty,
      # zero-estimate column.
      return(nnet::multinom(
        formula,
        data = droplevels(data[model_rows_used(data, formula), , drop = FALSE]),
        trace = FALSE, Hess = TRUE
      ))
    }
    # Random- or mixed-effects multinomial: mclogit::mblogit, which takes the
    # random-effects structure through a separate `random` argument.
    return(fit_multinomial_mixed(formula, data))
  }
  if (model_type == "fixed") {
    # No random effects: ordinary linear / generalized linear model
    if (is.null(family_obj)) {
      stats::lm(formula, data = data)
    } else {
      stats::glm(formula, data = data, family = family_obj)
    }
  } else {
    # Random-effects or mixed-effects model via lme4
    if (is.null(family_obj)) {
      lme4::lmer(
        formula,
        data = data,
        control = lme4::lmerControl(calc.derivs = FALSE)
      )
    } else {
      lme4::glmer(
        formula,
        data = data,
        family = family_obj,
        control = lme4::glmerControl(calc.derivs = FALSE)
      )
    }
  }
}

#' Fit a random-/mixed-effects multinomial model
#'
#' Splits an `lme4`-style formula (with inline random-effects terms such as
#' `(1 | group)`) into a fixed-effects formula ([reformulas::nobars()]) plus a
#' `random` specification (see [random_bar_terms()]), and fits a
#' baseline-category multinomial logistic model with [mclogit::mblogit()].
#' Each random-effects term is passed as written, so nested grouping such as
#' `(1 | state/county)`, which mblogit fits natively, is kept.
#'
#' @param formula A model formula containing at least one random-effects term.
#' @param data A data frame for a single imputed dataset.
#' @return A fitted [mclogit::mblogit()] model object.
#'
#' @keywords internal
fit_multinomial_mixed <- function(formula, data) {
  # Separate the fixed-effects part from the random-effects terms.
  fixed_formula <- reformulas::nobars(formula)
  # Each term becomes a one-sided formula, built from the call itself rather
  # than from deparsed text, which a long term would split over several lines
  random_spec <- lapply(random_bar_terms(formula), function(bar) {
    stats::as.formula(call("~", bar), env = environment(formula))
  })
  # mblogit accepts a single random formula or a list of them.
  if (length(random_spec) == 1) {
    random_spec <- random_spec[[1]]
  }
  mclogit::mblogit(
    fixed_formula,
    random = random_spec,
    data = data,
    trace = FALSE
  )
}

#' Random-effects terms of an lme4-style formula
#'
#' Collects the `|` terms of a formula as written. Unlike
#' [reformulas::findbars()], it does not expand nested grouping such as
#' `(1 | state/county)` into `(1 | county:state) + (1 | state)`: mblogit
#' rejects the `:` grouping but fits the nested form natively. Double-bar
#' terms such as `(x || group)` are split into independent terms with
#' [reformulas::expandDoubleVerts()], as lme4 does.
#'
#' @param formula A model formula.
#' @return A list of calls, one per random-effects term (e.g. `1 | group`).
#'
#' @keywords internal
random_bar_terms <- function(formula) {
  collect <- function(x) {
    if (!is.call(x)) {
      return(list())
    }
    if (identical(x[[1]], as.name("|"))) {
      return(list(x))
    }
    unlist(lapply(as.list(x)[-1], collect), recursive = FALSE)
  }
  expanded <- reformulas::expandDoubleVerts(formula)
  # The right-hand side is the last element of a one- or two-sided formula
  collect(expanded[[length(expanded)]])
}

#' Tidy the fixed-effect coefficients of a fitted model
#'
#' Returns a uniform data frame of fixed-effect terms regardless of the fitting
#' engine used.
#'
#' @param model A fitted model object (`lm`, `glm`, `lmerMod`, `glmerMod`,
#'   `multinom`, or `mblogit`).
#' @param model_type One of `"fixed"`, `"random"`, or `"mixed"`.
#' @param is_multinomial Logical; if `TRUE`, the model is a multinomial
#'   [nnet::multinom()] or [mclogit::mblogit()] fit and the returned data frame
#'   additionally contains a `y.level` column.
#' @return A data frame with `term`, `estimate`, and `std.error` columns (plus
#'   `y.level` for multinomial models).
#'
#' @keywords internal
tidy_fixed_effects <- function(model, model_type, is_multinomial = FALSE) {
  if (is_multinomial) {
    return(tidy_multinomial(model))
  }
  if (model_type == "fixed") {
    # lm / glm: pull the coefficient table from the model summary
    coef_table <- stats::coef(summary(model))
    data.frame(
      term = rownames(coef_table),
      estimate = coef_table[, "Estimate"],
      std.error = coef_table[, "Std. Error"],
      stringsAsFactors = FALSE,
      row.names = NULL
    )
  } else {
    # lmer / glmer: use broom.mixed to extract fixed effects
    model_summary <- broom.mixed::tidy(model, effects = "fixed")
    as.data.frame(
      model_summary[, c("term", "estimate", "std.error")]
    )
  }
}

#' Tidy the coefficients of a multinomial model
#'
#' Converts the coefficient and standard-error tables of a multinomial model
#' into a long data frame with one row per (outcome level, term) combination.
#' Handles both fixed-effects [nnet::multinom()] fits and random-/mixed-effects
#' [mclogit::mblogit()] fits.
#'
#' @param model A fitted [nnet::multinom()] or [mclogit::mblogit()] model object.
#' @return A data frame with `y.level`, `term`, `estimate`, and `std.error`
#'   columns.
#'
#' @keywords internal
tidy_multinomial <- function(model) {
  if (inherits(model, "mblogit")) {
    # mclogit::mblogit summary rownames are "<level>~<term>".
    coef_table <- summary(model)$coefficients
    row_labels <- rownames(coef_table)
    return(data.frame(
      y.level = sub("~.*", "", row_labels),
      term = sub("^[^~]*~", "", row_labels),
      estimate = coef_table[, "Estimate"],
      std.error = coef_table[, "Std. Error"],
      stringsAsFactors = FALSE,
      row.names = NULL
    ))
  }
  coefs <- stats::coef(model)
  std_errors <- summary(model)$standard.errors
  if (is.matrix(coefs)) {
    # Three or more outcome levels: rows are non-reference outcome levels,
    # columns are model terms.
    grid <- expand.grid(
      y.level = rownames(coefs),
      term = colnames(coefs),
      stringsAsFactors = FALSE
    )
    grid$estimate <- as.vector(coefs)
    grid$std.error <- as.vector(std_errors)
    grid[, c("y.level", "term", "estimate", "std.error")]
  } else {
    # Two outcome levels: coefficients are a single named vector, like a binary
    # logistic model. The single non-reference level is the second level.
    data.frame(
      y.level = model$lev[2],
      term = names(coefs),
      estimate = as.numeric(coefs),
      std.error = as.numeric(std_errors),
      stringsAsFactors = FALSE
    )
  }
}

#' Extract residual degrees of freedom from a fitted model
#'
#' @param model A fitted model object.
#' @param model_type One of `"fixed"`, `"random"`, or `"mixed"`.
#' @return An integer number of residual degrees of freedom, or `Inf` if it
#'   cannot be determined.
#'
#' @keywords internal
extract_df_residual <- function(model, model_type) {
  if (inherits(model, c("multinom", "mblogit", "mclogit"))) {
    # Multinomial fits have no residual df: use Inf as the complete-data df.
    # pool_single_estimate() still applies Rubin's df when B > 0.
    return(Inf)
  }
  tryCatch({
    if (model_type == "fixed") {
      as.integer(stats::df.residual(model))
    } else {
      as.integer(broom.mixed::glance(model)$df.residual)
    }
  }, error = function(e) {
    warning(
      "Could not extract degrees of freedom; using Rubin's degrees of ",
      "freedom without a complete-data cap"
    )
    Inf
  })
}

#' Pool regression estimates using Rubin's Rules
#'
#' @param combined_results Data frame with term, estimate, and std.error columns
#' @param exposure_terms Character vector of exposure terms to pool
#' @param reference_model A fitted model to extract degrees of freedom
#' @param model_type One of `"fixed"`, `"random"`, or `"mixed"`. Used to select
#'   how residual degrees of freedom are extracted. Defaults to `"mixed"`.
#' @param n_imputations Number of imputed datasets to which a model was fitted,
#'   or `NULL` to skip the check. When supplied, a warning lists every exposure
#'   term (per outcome level for multinomial models) that could be estimated in
#'   fewer datasets, because such terms are pooled over fewer imputations, or
#'   omitted when no dataset estimates them.
#' @param target Optional name of the outcome, used in that warning.
#' @return Data frame with pooled estimates and confidence intervals, or `NULL`
#'   when no exposure term is estimable in any dataset. When
#'   `combined_results` contains a `y.level` column (multinomial models),
#'   estimates are pooled per outcome level and the column is retained.
#'
#' @keywords internal
pool_estimates_by_term <- function(
  combined_results,
  exposure_terms,
  reference_model,
  model_type = "mixed",
  n_imputations = NULL,
  target = NULL
) {
  # A data.table would evaluate the row filters below with its columns in
  # scope, so its `term` column would replace the loop variable `term` and
  # every row would be pooled into every term
  combined_results <- as.data.frame(combined_results)
  # Get degrees of freedom from reference model
  deg_freedom <- extract_df_residual(reference_model, model_type)
  # Multinomial models carry an outcome-level dimension; pool within each level.
  has_levels <- "y.level" %in% names(combined_results)
  outcome_levels <- if (has_levels) {
    unique(combined_results$y.level)
  } else {
    NA_character_
  }
  pooled_list <- list()
  # Terms estimable in fewer than all imputed datasets (e.g. a category drawn
  # for no record in some datasets)
  shortfalls <- character(0)
  for (lev in outcome_levels) {
    for (term in exposure_terms) {
      term_data <- if (has_levels) {
        combined_results[
          combined_results$y.level == lev & combined_results$term == term,
        ]
      } else {
        combined_results[combined_results$term == term, ]
      }
      if (!is.null(n_imputations) && nrow(term_data) < n_imputations) {
        shortfalls <- c(shortfalls, paste0(
          if (has_levels) paste0(lev, ": ") else "",
          term, " (", nrow(term_data), " of ", n_imputations, ")"
        ))
      }
      if (nrow(term_data) == 0) {
        next
      }
      # Apply Rubin's Rules
      pooled_estimate <- pool_single_estimate(
        estimates = term_data$estimate,
        std_errors = term_data$std.error,
        df = deg_freedom
      )
      # Add identifiers
      pooled_estimate$term <- term
      if (has_levels) {
        pooled_estimate$y.level <- lev
      }
      pooled_list[[length(pooled_list) + 1]] <- pooled_estimate
    }
  }
  if (length(shortfalls) > 0) {
    warning(
      if (!is.null(target)) paste0("For target '", target, "', some") else "Some",
      " exposure terms could not be estimated in every imputed dataset ",
      "(for example, because a category was drawn for no record), so they ",
      "are pooled over fewer imputations: ",
      paste(shortfalls, collapse = "; "),
      ". Terms estimable in no dataset are omitted from the results. ",
      "Check category counts across imputations or merge rare categories.",
      call. = FALSE
    )
  }
  # Combine results
  if (length(pooled_list) == 0) {
    return(NULL)
  }
  pooled_results <- do.call(rbind, pooled_list)
  # Reorder columns for clarity
  base_cols <- c(
    "term", "q.mi", "se.mi", "statistic",
    "conf.low", "conf.high", "p.value"
  )
  ordered_cols <- if (has_levels) c("y.level", base_cols) else base_cols
  pooled_results <- pooled_results[, ordered_cols]
  return(pooled_results)
}

#' Apply Rubin's Rules to pool a single parameter estimate
#'
#' @param estimates Numeric vector of parameter estimates across imputations
#' @param std_errors Numeric vector of standard errors across imputations
#' @param df Complete-data (residual) degrees of freedom; `Inf` for
#'   large-sample models such as multinomial fits. With between-imputation
#'   variance, inference uses Rubin's (1987) degrees of freedom
#'   \eqn{(m - 1)(1 + 1/r)^2}, capped at `df`.
#' @return Data frame with pooled estimate and inference
#'
#' @keywords internal
pool_single_estimate <- function(estimates, std_errors, df) {
  m <- length(estimates)
  if (m == 1) {
    # Single imputation case
    return(data.frame(
      q.mi = estimates[1],
      se.mi = std_errors[1],
      statistic = estimates[1] / std_errors[1],
      conf.low = estimates[1] + std_errors[1] * qt(0.025, df),
      conf.high = estimates[1] + std_errors[1] * qt(0.975, df),
      p.value = 2 * pt(
        abs(estimates[1] / std_errors[1]), df, lower.tail = FALSE
      )
    ))
  }
  # Multiple imputation case - apply Rubin's Rules
  # Pooled estimate
  q_bar <- mean(estimates)
  # Within-imputation variance
  u_bar <- mean(std_errors^2)
  # Between-imputation variance
  b <- sum((estimates - q_bar)^2) / (m - 1)
  # Total variance
  t_var <- u_bar + (1 + 1 / m) * b
  se_pooled <- sqrt(t_var)
  # Test statistic
  t_stat <- q_bar / se_pooled
  # Rubin's (1987) degrees of freedom, capped at the complete-data value. This
  # also applies when df is infinite (multinomial models), where it is the
  # only small-m correction.
  if (b > 0) {
    r <- (1 + 1 / m) * b / u_bar
    df_adjusted <- (m - 1) * (1 + 1 / r)^2
    df_final <- min(df, df_adjusted)
  } else {
    df_final <- df
  }
  # Confidence intervals and p-value
  t_critical <- qt(0.975, df_final)
  conf_low <- q_bar - t_critical * se_pooled
  conf_high <- q_bar + t_critical * se_pooled
  p_value <- 2 * pt(abs(t_stat), df_final, lower.tail = FALSE)
  return(data.frame(
    q.mi = q_bar,
    se.mi = se_pooled,
    statistic = t_stat,
    conf.low = conf_low,
    conf.high = conf_high,
    p.value = p_value
  ))
}
