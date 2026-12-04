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
#' Every pooled exposure coefficient is a contrast with the reference category,
#' so an imputed dataset is skipped, with a warning, when the records the model
#' uses there fall in fewer than two exposure categories (no exposure contrast)
#' or include no record in the reference category (the model would contrast
#' the other categories with a different baseline). The exposure terms are
#' pooled over the remaining datasets (see [fit_target_dataset()] and
#' [pool_target_fits()]).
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
#' [perform_sensitivity_analysis()] does not call this function: it fits each
#' imputed dataset as soon as it is built, with the same helpers, so that only
#' one imputed dataset is held in memory. This function fits stacked imputed
#' datasets with the same result.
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
#'   returned, to `<target>_pooled_results.csv` in `output_dir`. See
#'   [pool_estimates_by_term()] for its columns.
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
  # A plain data frame: data.table would evaluate row filters with the data's
  # columns in scope
  births <- as.data.frame(births)
  spec <- regression_spec(
    targets, cat_label, exposure_level_col, regression_formula, model_type,
    model_family
  )
  # Exposure coefficients are contrasts with the reference (first) category:
  # the first level that as.factor() gives the exposure in the model formula
  # (numeric codes sort numerically)
  ref_level <- levels(as.factor(births[[exposure_level_col]]))[1]
  # The imputed datasets, in the order of their identifiers
  dataset_ids <- sort(unique(births$.id))
  # Initialize results list
  results <- vector("list", length(targets))
  names(results) <- targets
  # Process each target variable
  for (var in targets) {
    message("Processing target variable: ", var)
    full_formula <- spec$formulas[[var]]
    # For categorical models, coerce the response into a factor so that
    # glm()/glmer()/multinom()/mblogit() can model it (see
    # outcome_needs_factor()). The first factor level is the reference.
    if (outcome_needs_factor(births[[var]], spec)) {
      births[[var]] <- factor(births[[var]])
    }
    # A binomial model contrasts the first category with all the others
    # combined, so a third category would silently join the events
    check_binomial_outcome(births, var, full_formula, spec)
    # Fit the target in each imputed dataset
    fits <- vector("list", length(dataset_ids))
    for (k in seq_along(dataset_ids)) {
      in_dataset <- births$.id == dataset_ids[k]
      fits[[k]] <- fit_target_dataset(
        births[in_dataset, , drop = FALSE], var, full_formula, ref_level, spec,
        need_df = !any_fitted(fits)
      )
    }
    results[var] <- list(pool_target_fits(
      fits, var, full_formula, ref_level, spec, output_dir
    ))
  }
  return(results)
}

#' Regression Settings Shared by All Targets
#'
#' @inheritParams regression_analysis
#' @return A list with the model formula of each target (`formulas`), the
#'   multinomial flag, the family object, the binomial flag, the exposure
#'   coefficient names (`exposure_terms`) and the arguments it was given.
#'
#' @keywords internal
regression_spec <- function(targets, cat_label, exposure_level_col,
                            regression_formula, model_type, model_family) {
  # Multinomial (multi-level categorical) outcomes use dedicated engines
  # (nnet::multinom, mclogit::mblogit) rather than a stats family object.
  is_multinomial <- is_multinomial_spec(model_family)
  # Resolve the (optional) family once for all targets
  family_obj <- if (is_multinomial) NULL else resolve_model_family(model_family)
  is_binomial <- !is.null(family_obj) &&
    family_obj$family %in% c("binomial", "quasibinomial")
  # Create formula for each target. The response is quoted, so a target name
  # that is not a syntactic R name (e.g. "Birth Weight") still parses.
  formulas <- lapply(targets, function(var) {
    response <- paste0("`", var, "`")
    if (is.character(regression_formula)) {
      as.formula(paste(response, regression_formula))
    } else {
      update(regression_formula, paste(response, "~ ."))
    }
  })
  names(formulas) <- targets
  list(
    formulas = formulas,
    is_multinomial = is_multinomial,
    family_obj = family_obj,
    is_binomial = is_binomial,
    exposure_terms = paste0("as.factor(", exposure_level_col, ")", cat_label),
    cat_label = cat_label,
    exposure_level_col = exposure_level_col,
    model_type = model_type
  )
}

#' Whether a Target Is Converted to a Factor
#'
#' A character target of a binomial or quasibinomial model, and any non-factor
#' target (character, integer or logical codes, which mblogit would reject
#' although multinom accepts them) of a multinomial model.
#'
#' @param y The target column.
#' @param spec The result of [regression_spec()].
#' @return `TRUE` or `FALSE`.
#'
#' @keywords internal
outcome_needs_factor <- function(y, spec) {
  (spec$is_binomial && is.character(y)) ||
    (spec$is_multinomial && !is.factor(y))
}

#' Stop When a Binomial Target Has More Than Two Categories
#'
#' A binomial model contrasts the first category with all the others combined,
#' so a third category among the records the model uses would silently join
#' the events.
#'
#' @param data The data (one or several imputed datasets).
#' @param var The target.
#' @param formula The target's model formula.
#' @param spec The result of [regression_spec()].
#' @param seen_levels Outcome categories already seen in other imputed
#'   datasets, counted with those of `data`.
#' @return The outcome categories of the records the model uses (with
#'   `seen_levels`), invisibly; called for its error.
#'
#' @keywords internal
check_binomial_outcome <- function(data, var, formula, spec,
                                   seen_levels = character(0)) {
  if (!spec$is_binomial || !is.factor(data[[var]])) {
    return(invisible(seen_levels))
  }
  used_levels <- levels(droplevels(data[[var]][model_rows_used(data, formula)]))
  outcome_levels <- levels(data[[var]])
  outcome_levels <- outcome_levels[
    outcome_levels %in% union(seen_levels, used_levels)
  ]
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
  invisible(outcome_levels)
}

#' Fit One Target in One Imputed Dataset
#'
#' Checks that the records the model uses (complete cases for the variables of
#' `formula`) contain an exposure contrast with the reference category, fits
#' the model, and keeps only its exposure coefficients. The imputed dataset is
#' skipped, without fitting, when those records fall in fewer than two
#' exposure categories (status `"single"`), including when the model uses no
#' record, or when none of them is in the reference category (status
#' `"no_reference"`): the model would then contrast the other categories with
#' a different baseline, so its coefficients would not estimate the same
#' parameters as those of the other datasets.
#'
#' @param data One imputed dataset.
#' @param var The target.
#' @param formula The target's model formula.
#' @param ref_level The reference exposure category.
#' @param spec The result of [regression_spec()].
#' @param need_df Logical; whether to extract the model's residual degrees of
#'   freedom (only the first fitted dataset's are used).
#' @return A list with `status` (`"fitted"`, `"single"` or `"no_reference"`)
#'   and, when fitted, `coefs` (the exposure terms' `term`, `estimate`,
#'   `std.error` and, for multinomial models, `y.level`) and `df`.
#'
#' @keywords internal
fit_target_dataset <- function(data, var, formula, ref_level, spec,
                               need_df = TRUE) {
  used <- model_rows_used(data, formula)
  exposure <- as.character(data[[spec$exposure_level_col]])[used]
  if (length(unique(exposure)) < 2) {
    return(list(status = "single"))
  }
  if (!any(exposure == ref_level, na.rm = TRUE)) {
    return(list(status = "no_reference"))
  }
  model <- tryCatch(
    fit_single_model(
      formula = formula,
      data = data,
      model_type = spec$model_type,
      family_obj = spec$family_obj,
      is_multinomial = spec$is_multinomial
    ),
    error = function(e) {
      stop("Model fitting failed for ", var, ": ", e$message)
    }
  )
  # Keep the exposure coefficients and standard errors. Multinomial models
  # additionally carry a "y.level" column (the outcome category).
  model_summary <- tidy_fixed_effects(
    model, spec$model_type, spec$is_multinomial
  )
  keep_cols <- intersect(
    c("term", "estimate", "std.error", "y.level"),
    names(model_summary)
  )
  list(
    status = "fitted",
    coefs = model_summary[model_summary$term %in% spec$exposure_terms,
                          keep_cols],
    df = if (need_df) extract_df_residual(model, spec$model_type) else NULL
  )
}

#' Whether Any Imputed Dataset Has Been Fitted
#'
#' @param fits A list of [fit_target_dataset()] results (`NULL` for datasets
#'   not yet processed).
#' @return `TRUE` or `FALSE`.
#'
#' @keywords internal
any_fitted <- function(fits) {
  any(vapply(fits, function(f) identical(f$status, "fitted"), logical(1)))
}

#' Pool the Fits of One Target
#'
#' Warns about the imputed datasets that were skipped (see
#' [fit_target_dataset()]), pools the exposure coefficients of the others with
#' Rubin's rules ([pool_estimates_by_term()]), and writes them to
#' `<target>_pooled_results.csv` in `output_dir`. Stops if every dataset was
#' skipped.
#'
#' @param fits A list of [fit_target_dataset()] results, one per imputed
#'   dataset.
#' @param var The target.
#' @param formula The target's model formula.
#' @param ref_level The reference exposure category.
#' @param spec The result of [regression_spec()].
#' @param output_dir The output directory.
#' @return The pooled results (with the category labels in `term`), or `NULL`
#'   with a warning when no exposure coefficient was estimated.
#'
#' @keywords internal
pool_target_fits <- function(fits, var, formula, ref_level, spec, output_dir) {
  status <- vapply(fits, `[[`, character(1), "status")
  n_total <- length(fits)
  n_single <- sum(status == "single")
  n_no_ref <- sum(status == "no_reference")
  n_fitted <- n_total - n_single - n_no_ref
  if (n_fitted == 0) {
    stop(
      "Model fitting failed for ", var, ": in every imputed dataset, the ",
      if (n_no_ref == 0) {
        paste0(
          "records used by the model fall in fewer than two exposure ",
          "categories, so no exposure effect can be estimated."
        )
      } else {
        paste0(
          "records used by the model fall in fewer than two exposure ",
          "categories (", n_single, " datasets) or include none in the ",
          "reference category '", ref_level, "' (", n_no_ref, " datasets), ",
          "so no exposure effect can be estimated. Choose a more common ",
          "reference category (drop_cat_label_ref) or merge rare categories."
        )
      },
      call. = FALSE
    )
  }
  pooled_over <- if (n_fitted == 1) {
    paste0(
      "The exposure terms come from the one remaining dataset, so their ",
      "intervals leave out the uncertainty from exposure imputation. "
    )
  } else {
    paste0("The exposure terms are pooled over the other ", n_fitted,
           " datasets. ")
  }
  if (n_single > 0) {
    warning(
      "For target '", var, "', ", n_single, " of ", n_total,
      " imputed datasets were skipped because the records used by the ",
      "model fall in fewer than two exposure categories, so no exposure ",
      "contrast can be estimated there. ", pooled_over,
      "If this happens often, merge rare categories or check the exposure ",
      "probabilities.",
      call. = FALSE
    )
  }
  if (n_no_ref > 0) {
    warning(
      "For target '", var, "', ", n_no_ref, " of ", n_total,
      " imputed datasets were skipped because the reference exposure ",
      "category '", ref_level, "' was drawn for no record the model uses ",
      "there, so their exposure coefficients would be contrasts with a ",
      "different category. ", pooled_over,
      "If this happens often, choose a more common reference category ",
      "(drop_cat_label_ref) or merge rare categories.",
      call. = FALSE
    )
  }
  fitted <- fits[status == "fitted"]
  # Combine results across imputations
  combined_results <- do.call(rbind, lapply(fitted, `[[`, "coefs"))
  if (nrow(combined_results) == 0) {
    exposure_term <- paste0("as.factor(", spec$exposure_level_col, ")")
    fixed_labels <- attr(
      stats::terms(reformulas::nobars(formula), allowDotAsName = TRUE),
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
    return(NULL)
  }
  # Pool results using Rubin's Rules for each exposure term
  pooled_results <- pool_estimates_by_term(
    combined_results,
    spec$exposure_terms,
    n_imputations = n_fitted,
    target = var,
    df = fitted[[1]]$df
  )
  # Rename pooled results terms to match exposure categories
  pooled_results$term <- factor(
    pooled_results$term,
    levels = spec$exposure_terms,
    labels = spec$cat_label
  )
  # Save results, with the same term labels as the returned table
  output_file <- file.path(output_dir, paste0(var, "_pooled_results.csv"))
  data.table::fwrite(pooled_results, output_file)
  pooled_results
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
#' @param reference_model A fitted model to extract degrees of freedom from,
#'   used when `df` is `NULL`.
#' @param model_type One of `"fixed"`, `"random"`, or `"mixed"`. Used to select
#'   how residual degrees of freedom are extracted. Defaults to `"mixed"`.
#' @param n_imputations Number of imputed datasets to which a model was fitted,
#'   or `NULL` to skip the check. When supplied, a warning lists every exposure
#'   term (per outcome level for multinomial models) that could be estimated in
#'   fewer datasets, because such terms are pooled over fewer imputations, or
#'   omitted when no dataset estimates them.
#' @param target Optional name of the outcome, used in that warning.
#' @param df Optional complete-data (residual) degrees of freedom. When `NULL`
#'   (the default), they are extracted from `reference_model`.
#' @return Data frame with pooled estimates and confidence intervals, or `NULL`
#'   when no exposure term is estimable in any dataset. Its columns are
#'   `term`, `q.mi` (pooled estimate), `se.mi` (pooled standard error),
#'   `statistic`, `conf.low`, `conf.high`, `p.value`, `df` (the degrees of
#'   freedom of the t reference distribution), `m` (the number of imputed
#'   datasets pooled for the term), `ubar` (within-imputation variance),
#'   `b` (between-imputation variance), `riv` (relative increase in variance
#'   due to the imputation) and `fmi` (fraction of missing information); see
#'   [pool_single_estimate()]. When `combined_results` contains a `y.level`
#'   column (multinomial models), estimates are pooled per outcome level and
#'   the column is retained, first.
#'
#' @keywords internal
pool_estimates_by_term <- function(
  combined_results,
  exposure_terms,
  reference_model = NULL,
  model_type = "mixed",
  n_imputations = NULL,
  target = NULL,
  df = NULL
) {
  # A data.table would evaluate the row filters below with its columns in
  # scope, so its `term` column would replace the loop variable `term` and
  # every row would be pooled into every term
  combined_results <- as.data.frame(combined_results)
  # Get degrees of freedom from reference model
  deg_freedom <- if (is.null(df)) {
    extract_df_residual(reference_model, model_type)
  } else {
    df
  }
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
  # Whether a shortfall term is estimable in only one dataset
  single_dataset <- FALSE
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
        single_dataset <- single_dataset || nrow(term_data) == 1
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
      "The 'm' column gives the number of datasets pooled for each term. ",
      if (single_dataset) {
        paste0(
          "A term estimable in only one dataset has no between-imputation ",
          "variance, so its standard error and p-value treat the imputed ",
          "exposure as known: increase ndraws. "
        )
      } else {
        ""
      },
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
    "conf.low", "conf.high", "p.value",
    "df", "m", "ubar", "b", "riv", "fmi"
  )
  ordered_cols <- if (has_levels) c("y.level", base_cols) else base_cols
  pooled_results <- pooled_results[, ordered_cols]
  return(pooled_results)
}

#' Apply Rubin's Rules to pool a single parameter estimate
#'
#' With `m` estimates \eqn{\hat Q_l} and squared standard errors
#' \eqn{\hat U_l}, the pooled estimate is \eqn{\bar Q}, the mean of the
#' estimates, and its variance is \eqn{T = \bar U + (1 + 1/m) B}, where
#' \eqn{\bar U} is the mean within-imputation variance and \eqn{B} the
#' between-imputation variance of the estimates. Inference uses a t
#' distribution with Rubin's (1987) degrees of freedom
#' \eqn{(m - 1)(1 + 1/r)^2}, where \eqn{r = (1 + 1/m) B / \bar U} is the
#' relative increase in variance, capped at the complete-data value `df`. The
#' fraction of missing information is
#' \eqn{\gamma = (r + 2 / (\nu + 3)) / (r + 1)}, with \eqn{\nu} those degrees of
#' freedom, as in [mice::pool()].
#'
#' @param estimates Numeric vector of parameter estimates across imputations
#' @param std_errors Numeric vector of standard errors across imputations
#' @param df Complete-data (residual) degrees of freedom; `Inf` for
#'   large-sample models such as multinomial fits.
#' @return Data frame with the pooled estimate (`q.mi`), standard error
#'   (`se.mi`), `statistic`, 95% confidence limits, `p.value`, degrees of
#'   freedom (`df`), number of estimates pooled (`m`), within- and
#'   between-imputation variances (`ubar`, `b`), relative increase in variance
#'   (`riv`) and fraction of missing information (`fmi`). With a single
#'   estimate, `b`, `riv` and `fmi` are `NA`.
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
      ),
      df = df,
      m = 1L,
      ubar = std_errors[1]^2,
      b = NA_real_,
      riv = NA_real_,
      fmi = NA_real_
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
  # Relative increase in variance due to the imputation
  r <- (1 + 1 / m) * b / u_bar
  # Rubin's (1987) degrees of freedom, capped at the complete-data value. This
  # also applies when df is infinite (multinomial models), where it is the
  # only small-m correction.
  if (b > 0) {
    df_adjusted <- (m - 1) * (1 + 1 / r)^2
    df_final <- min(df, df_adjusted)
  } else {
    df_final <- df
  }
  # Fraction of missing information, as mice::pool() reports it
  fmi <- (r + 2 / (df_final + 3)) / (r + 1)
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
    p.value = p_value,
    df = df_final,
    m = m,
    ubar = u_bar,
    b = b,
    riv = r,
    fmi = fmi
  ))
}

#' Suggest the Number of Imputed Datasets
#'
#' Applies von Hippel's (2020) two-stage quadratic rule to the pooled exposure
#' effects. With a fraction of missing information \eqn{\gamma}, about
#' \eqn{1 + \frac{1}{2}(\gamma / cv)^2} pooled imputations give the pooled
#' standard errors a coefficient of variation of `cv` across repetitions of
#' the analysis with different seeds. Because `fmi` is itself estimated from
#' the `m` imputations of the first stage, the rule uses the upper limit of
#' its confidence interval, \eqn{F = \mathrm{logit}^{-1}(\mathrm{logit}
#' (\hat\gamma) + z_{1 - \alpha/2}\sqrt{2/m})}. A term pooled over fewer
#' than `ndraws` datasets (skipped datasets, or a category drawn for no record
#' in some) needs proportionally more imputed datasets, so each term's
#' suggestion is \eqn{\lceil(1 + \frac{1}{2}(F / cv)^2)\,
#' \mathit{ndraws} / m\rceil}, and the largest over the targets and exposure
#' terms is returned.
#'
#' @param results A named list of pooled results, one data frame (or `NULL`)
#'   per target, as [perform_sensitivity_analysis()] returns them.
#' @param ndraws The number of imputed datasets of the analysis.
#' @param cv Target coefficient of variation of the pooled standard errors.
#' @param alpha One minus the confidence level of the interval for `fmi`.
#' @return The suggested number of imputed datasets, invisibly, or `NA` when
#'   no term was pooled over two or more datasets. A message reports it when
#'   it exceeds `ndraws`, that is, when some term was pooled over fewer
#'   datasets than the rule requires.
#'
#' @keywords internal
suggest_ndraws <- function(results, ndraws, cv = 0.05, alpha = 0.05) {
  rows <- do.call(rbind, lapply(names(results), function(target) {
    r <- results[[target]]
    if (is.null(r) || nrow(r) == 0) {
      return(NULL)
    }
    term <- if ("y.level" %in% names(r)) {
      paste0(r$y.level, ": ", r$term)
    } else {
      r$term
    }
    data.frame(
      target = target, term = term, fmi = r$fmi, m = r$m,
      stringsAsFactors = FALSE
    )
  }))
  if (!is.null(rows)) {
    rows <- rows[rows$m >= 2 & is.finite(rows$fmi), , drop = FALSE]
  }
  if (is.null(rows) || nrow(rows) == 0) {
    return(invisible(NA_integer_))
  }
  z <- stats::qnorm(1 - alpha / 2)
  rows$fmi_upper <- stats::plogis(stats::qlogis(rows$fmi) + z * sqrt(2 / rows$m))
  # Datasets to pool, and the imputed datasets that give that many pooled
  # datasets at the share pooled for the term
  rows$needed <- ceiling(1 + 0.5 * (rows$fmi_upper / cv)^2)
  rows$suggested <- ceiling(rows$needed * ndraws / rows$m)
  top <- rows[which.max(rows$suggested), ]
  if (top$suggested > ndraws) {
    message(
      "The pooled standard errors may change noticeably with the seed. For ",
      "standard errors with a coefficient of variation of about ", 100 * cv,
      "% across seeds, von Hippel's (2020) two-stage quadratic rule, ",
      "1 + (1/2)(F/", cv, ")^2 with F the upper ", 100 * (1 - alpha),
      "% confidence limit of the fraction of missing information (fmi), ",
      "calls for ", top$needed, " pooled datasets for target '", top$target,
      "', term '", top$term, "' (fmi ", signif(top$fmi, 2), ", F ",
      signif(top$fmi_upper, 2), "), which was pooled over ", top$m, " of the ",
      ndraws, " imputed datasets. Run the analysis again with ndraws = ",
      top$suggested,
      if (top$m < ndraws) {
        paste0(", which allows for the same share of datasets left out")
      },
      "."
    )
  }
  invisible(as.integer(top$suggested))
}
