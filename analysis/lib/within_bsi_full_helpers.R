# Complete-factor within-BSI analysis. Functions have no file-writing side effects.
# Exact diagnostics and support counts must stay highly_sensitive.

WB_KEY_FACTORS <- c(
  "imd_quintile", "ethnicity6", "frailty", "abx_prior_year_cat", "abx_6w",
  "covid_6w", "diabetes", "ckd35", "copd", "cancer",
  "immunosuppression_dx", "care_home"
)

wb_spec <- function(path = "analysis/lib/within_bsi_factor_spec.csv") {
  s <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                colClasses = c(raw_level = "character", level = "character"))
  stopifnot(nrow(s) == 97L, length(unique(s$variable)) == 70L,
            !anyDuplicated(s[c("variable", "raw_level")]),
            all(WB_KEY_FACTORS %in% s$variable),
            length(unique(s$variable[s$section == "Clinical history"])) == 60L,
            length(unique(s$variable[s$section == "Patient characteristics"])) == 10L,
            identical(s$level[s$variable == "ethnicity6"],
                      c("White", "Mixed", "South Asian", "Black", "Other", "Not stated")))
  for (v in unique(s$variable)) {
    z <- s[s$variable == v, ]
    stopifnot(sum(z$reference) == as.integer(nrow(z) > 1L))
  }
  s
}

wb_history_sources <- function(spec) {
  binary <- names(which(table(spec$variable) == 1L))
  c(setdiff(binary, c("autoimmune_disease_full", "ra_connective_tissue",
                      "thyroid_disease_full")),
    "autoimmune_disease", "ra", "connective_tissue_disorder", "ibd",
    "multiple_sclerosis", "thyroid_disease", "hypothyroidism") |> unique()
}

wb_boolean <- function(x, name, allow_missing = FALSE) {
  a <- tolower(trimws(as.character(x)))
  invalid <- !is.na(a) & !a %in% c("true", "t", "1", "false", "f", "0")
  if ((!allow_missing && anyNA(a)) || any(invalid)) {
    stop("Missing or invalid Boolean values in ", name, "; absence is not imputed.")
  }
  value <- a %in% c("true", "t", "1")
  value[is.na(a)] <- NA
  value
}

wb_numeric <- function(x, name) {
  a <- suppressWarnings(as.numeric(x))
  if (any(!is.na(x) & is.na(a)) || any(!is.na(a) & !is.finite(a))) {
    stop("Invalid numeric values in ", name)
  }
  a
}

wb_dates <- function(x, name) {
  a <- as.Date(x)
  if (anyNA(a)) stop("Missing or invalid dates in ", name)
  a
}

wb_join <- function(base, extra) {
  for (d in list(base, extra)) {
    if (!all(c("patient_id", "index_date") %in% names(d)) ||
        anyNA(d$patient_id) || anyDuplicated(d$patient_id)) {
      stop("Inputs require unique, non-missing patient IDs and index dates.")
    }
  }
  if (!setequal(base$patient_id, extra$patient_id)) {
    stop("Full-factor extract does not cover exactly the established BSI cohort.")
  }
  ix <- match(base$patient_id, extra$patient_id)
  base$index_date <- wb_dates(base$index_date, "base index_date")
  dates <- wb_dates(extra$index_date[ix], "extra index_date")
  if (!identical(base$index_date, dates)) stop("Index dates disagree between inputs.")
  extra_names <- setdiff(names(extra), c("patient_id", "index_date"))
  if (length(intersect(extra_names, names(base)))) stop("Unexpected overlapping input columns.")
  cbind(base, extra[ix, extra_names, drop = FALSE])
}

wb_prepare <- function(base, extra, spec) {
  d <- wb_join(base, extra)
  required <- unique(c("age", "sex", "bsi_acquisition", "has_amr", "bmi",
                       wb_history_sources(spec),
                       setdiff(spec$variable, c("autoimmune_disease_full",
                         "ra_connective_tissue", "thyroid_disease_full", "bmi_category"))))
  missing <- setdiff(required, names(d))
  if (length(missing)) stop("Required columns missing: ", paste(missing, collapse = ", "))
  flow <- data.frame(stage = "input", n = nrow(d))
  d <- d[d$index_date >= as.Date("2017-06-01") &
           d$index_date <= as.Date("2025-06-30"), , drop = FALSE]
  flow <- rbind(flow, data.frame(stage = "study_window", n = nrow(d)))
  d$sex <- tolower(as.character(d$sex))
  d <- d[!is.na(d$sex) & d$sex %in% c("female", "male"), , drop = FALSE]
  flow <- rbind(flow, data.frame(stage = "recorded_female_or_male", n = nrow(d)))
  d$age <- wb_numeric(d$age, "age")
  if (any(d$age < 0, na.rm = TRUE)) stop("Negative age in cohort.")
  d <- d[!is.na(d$age), , drop = FALSE]
  flow <- rbind(flow, data.frame(stage = "observed_age", n = nrow(d)))
  if (anyNA(d$bsi_acquisition) || any(!d$bsi_acquisition %in% c("CA", "HA"))) {
    stop("Expected the current exhaustive CA/HA acquisition classification.")
  }
  d$has_amr_int <- as.integer(wb_boolean(d$has_amr, "has_amr"))
  for (v in wb_history_sources(spec)) {
    # care_home combines an event flag with a nullable address field. With no
    # positive event and an unknown address flag, ehrQL correctly returns NULL.
    # Preserve that missing value for model-specific complete-case handling.
    d[[v]] <- wb_boolean(d[[v]], v, allow_missing = v == "care_home")
  }
  d$autoimmune_disease_full <- d$autoimmune_disease | d$ra |
    d$connective_tissue_disorder | d$ibd | d$multiple_sclerosis
  d$ra_connective_tissue <- d$ra | d$connective_tissue_disorder
  d$thyroid_disease_full <- d$thyroid_disease | d$hypothyroidism
  d$bmi <- wb_numeric(d$bmi, "bmi")
  if (any(d$bmi < 10 | d$bmi > 100, na.rm = TRUE)) stop("BMI outside extraction definition.")
  d$bmi_category <- ifelse(is.na(d$bmi), "Missing",
    ifelse(d$bmi < 18.5, "Underweight", ifelse(d$bmi < 25, "Normal",
    ifelse(d$bmi < 35, "25 to <35", ifelse(d$bmi < 40, "35 to <40", "40 or more")))))
  d$bmi_category[d$age < 18] <- NA_character_
  d$adult <- d$age >= 18
  # Centring/scaling improves conditioning, with the same quadratic age space
  # as age + I(age^2), including the intercept. It does not change focal ORs.
  d$age_c <- (d$age - 60) / 10
  d$sex <- factor(d$sex, levels = c("female", "male"))
  for (v in unique(spec$variable)) {
    z <- spec[spec$variable == v, ]
    if (nrow(z) == 1L) {
      d[[v]] <- factor(ifelse(d[[v]], "TRUE", "FALSE"), levels = c("FALSE", "TRUE"))
    } else {
      a <- as.character(d[[v]])
      if (any(!is.na(a) & !a %in% z$raw_level)) stop("Unknown category in ", v)
      # Missing-record categories are already explicit in the extraction.
      # Any actual NA is retained for model-specific complete-case handling.
      d[[v]] <- factor(a, levels = z$raw_level)
    }
  }
  # Analysis frame contains no identifiers, dates or unused patient columns.
  keep <- unique(c("has_amr_int", "age", "age_c", "sex", "adult",
                    "bsi_acquisition", spec$variable))
  list(data = d[, keep, drop = FALSE], flow = flow)
}

wb_formula <- function(variable, model) {
  adjust <- c("age_c", "I(age_c^2)", "sex")
  if (model == "inequality_adj") adjust <- c(adjust, "imd_quintile", "ethnicity6")
  if (!model %in% c("age_sex_adj", "inequality_adj")) stop("Unknown model.")
  reformulate(unique(c(variable, adjust)), response = "has_amr_int")
}

wb_support <- function(d, variable, requested) {
  counts <- table(factor(as.character(d[[variable]]), levels = requested),
                  factor(d$has_amr_int, levels = c(0, 1)))
  data.frame(raw_level = requested, n_non_amr = as.numeric(counts[, 1]),
             n_amr = as.numeric(counts[, 2]))
}

wb_fit <- function(d, variable, model, spec) {
  z <- spec[spec$variable == variable, ]
  f <- wb_formula(variable, model)
  used <- all.vars(f)
  a <- droplevels(d[complete.cases(d[, used, drop = FALSE]), used, drop = FALSE])
  requested <- if (nrow(z) == 1L) c("FALSE", "TRUE") else z$raw_level
  support <- wb_support(a, variable, requested)
  ref <- requested[[1]]
  # Generic public 'unavailable' status does not reveal a small cell count.
  out <- z
  out$model <- model
  out$or <- out$ci_low <- out$ci_high <- out$p_value <- NA_real_
  out$factor_p_value <- NA_real_
  out$status <- "unavailable"
  out$ci_method <- "Wald, 95%, pointwise"
  diag <- data.frame(variable = variable, model = model,
    cohort_n = nrow(d), model_n = nrow(a), n_amr = sum(a$has_amr_int),
    n_non_amr = sum(a$has_amr_int == 0), omitted = nrow(d) - nrow(a),
    formula = paste(deparse(f), collapse = " "),
    fit_status = "not_fitted", converged = FALSE, rank = NA_integer_,
    parameters = NA_integer_, iterations = NA_integer_,
    warning = "", min_outcomes_per_parameter = NA_real_)
  finish <- function(reason) {
    diag$fit_status <- reason
    list(estimates = out, diagnostics = diag, support = support)
  }
  if (nrow(a) == 0 || length(unique(a$has_amr_int)) < 2L) return(finish("no_outcome_variation"))
  if (!ref %in% as.character(a[[variable]])) return(finish("reference_absent"))
  categorical <- used[vapply(a, is.factor, logical(1))]
  if (any(vapply(a[categorical], nlevels, integer(1)) < 2L)) {
    return(finish("constant_required_factor"))
  }
  # Zero outcome cells in any observed model category can cause separation.
  # Do not drop covariates or merge categories to rescue these models.
  if (any(vapply(categorical, function(v) {
    any(table(a[[v]], factor(a$has_amr_int, levels = c(0, 1))) == 0)
  }, logical(1)))) return(finish("zero_outcome_cell"))
  warnings <- character()
  fit <- tryCatch(withCallingHandlers(
    glm(f, data = a, family = binomial(), na.action = na.fail,
        control = glm.control(epsilon = 1e-8, maxit = 100)),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
    }), error = function(e) { warnings <<- c(warnings, conditionMessage(e)); NULL })
  diag$warning <- paste(unique(warnings), collapse = " | ")
  if (is.null(fit)) return(finish("fit_error"))
  diag$converged <- fit$converged
  diag$rank <- fit$rank
  diag$parameters <- length(coef(fit))
  diag$iterations <- fit$iter
  diag$min_outcomes_per_parameter <- min(diag$n_amr, diag$n_non_amr) / fit$rank
  if (!isTRUE(fit$converged) || isTRUE(fit$boundary) || length(warnings)) {
    return(finish("convergence_or_boundary_review"))
  }
  if (fit$rank < length(coef(fit)) || any(!is.finite(coef(fit)))) {
    return(finish("rank_deficient"))
  }
  b <- coef(fit)
  v <- vcov(fit)
  se <- sqrt(diag(v))
  if (any(!is.finite(se)) || any(se > 10)) return(finish("unstable_precision_review"))
  # The focal factor is the first formula term. Use design-matrix assignments
  # to identify it; substring matching could mix overlapping variable names.
  mm <- model.matrix(fit)
  terms <- colnames(mm)[attr(mm, "assign") == 1L]
  level_terms <- setNames(terms, levels(a[[variable]])[-1L])
  ref_support <- support[support$raw_level == ref, c("n_non_amr", "n_amr")]
  for (i in seq_len(nrow(out))) {
    counts <- support[support$raw_level == out$raw_level[i], c("n_non_amr", "n_amr")]
    if (any(c(unlist(ref_support), unlist(counts)) <= 7L)) next
    if (out$reference[i]) {
      out$or[i] <- 1
      out$status[i] <- "reference"
      next
    }
    term <- unname(level_terms[out$raw_level[i]])
    if (is.na(term)) next
    values <- exp(c(b[term], b[term] - qnorm(.975) * se[term],
                    b[term] + qnorm(.975) * se[term]))
    if (any(!is.finite(values)) || any(values <= 0)) next
    out$or[i] <- values[1]; out$ci_low[i] <- values[2]; out$ci_high[i] <- values[3]
    out$p_value[i] <- 2 * pnorm(-abs(b[term] / se[term]))
    out$status[i] <- "estimated"
  }
  # A joint Wald test per factor respects the multi-level factor definition.
  # Withhold it if any planned contrast is unavailable or any cell is sparse.
  if (all(out$status != "unavailable") && all(support[, c("n_non_amr", "n_amr")] > 7)) {
    test <- tryCatch(as.numeric(crossprod(b[terms], solve(v[terms, terms, drop = FALSE], b[terms]))),
                     error = function(e) NA_real_)
    if (is.finite(test)) out$factor_p_value <- pchisq(test, length(terms), lower.tail = FALSE)
  }
  finish("fitted")
}

wb_counts <- function(d) {
  # Disjoint atoms allow the release step to check complementary disclosure
  # across CA/HA, COVID exclusion, and the adult-only BMI model population.
  as.data.frame(table(
    acquisition = factor(d$bsi_acquisition, levels = c("CA", "HA")),
    covid = factor(d$covid_6w, levels = c("FALSE", "TRUE")),
    adult = factor(d$adult, levels = c(FALSE, TRUE)),
    outcome = factor(d$has_amr_int, levels = c(0, 1))
  ), responseName = "n", stringsAsFactors = FALSE)
}

wb_release_counts <- function(atoms) {
  # If a small atom could be recovered by differencing, withhold the entire
  # related family of counts. Exact flow/model counts remain server-only.
  safe <- !any(atoms$n >= 1 & atoms$n <= 7)
  round5 <- function(n) 5 * round(n / 5)
  results <- list()
  for (cohort in c("all", "CA", "HA")) for (subset in c("main", "no_pericovid")) {
    for (population in c("all_ages", "adults_bmi")) {
      a <- atoms
      if (cohort != "all") a <- a[a$acquisition == cohort, ]
      if (subset == "no_pericovid") a <- a[a$covid == "FALSE", ]
      if (population == "adults_bmi") a <- a[a$adult == "TRUE", ]
      counts <- c(sum(a$n[a$outcome == "1"]), sum(a$n[a$outcome == "0"]))
      ok <- safe && all(counts > 7)
      counts <- if (ok) round5(counts) else c(NA_real_, NA_real_)
      results[[length(results) + 1L]] <- data.frame(cohort, subset, population,
        n_amr = counts[1], n_non_amr = counts[2], n_total = sum(counts),
        pct_amr = if (ok) 100 * counts[1] / sum(counts) else NA_real_,
        status = if (ok) "rounded" else "unavailable")
    }
  }
  do.call(rbind, results)
}

wb_multiplicity <- function(estimates) {
  estimates$factor_p_holm <- NA_real_
  families <- interaction(estimates$cohort, estimates$subset, estimates$model, drop = TRUE)
  for (family in levels(families)) {
    ix <- which(families == family)
    a <- estimates[ix, ]
    distinct <- !duplicated(a$variable)
    p <- a$factor_p_value[distinct]
    # Use the full planned family, counting unavailable tests as p=1.
    # Holm controls familywise error under arbitrary dependence of factors.
    q <- p.adjust(ifelse(is.na(p), 1, p), method = "holm")
    q[is.na(p)] <- NA_real_
    estimates$factor_p_holm[ix] <- q[match(a$variable, a$variable[distinct])]
  }
  estimates
}

wb_release_diagnostics <- function(diagnostics, atoms) {
  # Exact warnings, model support and exclusion counts remain highly_sensitive.
  # This small aggregate view makes failed fits and actual model denominators
  # reviewable without exposing the small cells that caused a failure.
  out <- diagnostics[, c("cohort", "subset", "variable", "model")]
  out$model_status <- ifelse(diagnostics$fit_status == "fitted", "fit_passed", "needs_review")
  out$n_amr <- out$n_non_amr <- out$n_model <- NA_real_
  baseline <- wb_release_counts(atoms)
  for (variable in unique(diagnostics$variable)) {
    ix <- which(diagnostics$variable == variable)
    z <- diagnostics[ix, ]
    small <- FALSE
    for (j in seq_len(nrow(z))) {
      a <- atoms
      if (z$cohort[j] != "all") a <- a[a$acquisition == z$cohort[j], ]
      if (z$subset[j] == "no_pericovid") a <- a[a$covid == "FALSE", ]
      if (variable == "bmi_category") a <- a[a$adult == "TRUE", ]
      expected <- c(sum(a$n[a$outcome == "1"]), sum(a$n[a$outcome == "0"]))
      observed <- c(z$n_amr[j], z$n_non_amr[j])
      omitted <- expected - observed
      stopifnot(all(omitted >= 0))
      small <- small || any(observed <= 7) || any(omitted > 0 & omitted <= 7)
    }
    # Recover disjoint atoms of the two nested model populations (M1 within
    # M0), both nested COVID populations, and the CA/HA split. This catches
    # complementary small exclusions hidden by large marginal denominators.
    for (acquisition in c("CA", "HA")) for (outcome in c("n_amr", "n_non_amr")) {
      get_n <- function(subset, model) {
        zz <- z[z$cohort == acquisition & z$subset == subset & z$model == model, ]
        if (nrow(zz) == 0L) return(NA_real_)
        stopifnot(nrow(zz) == 1L)
        zz[[outcome]]
      }
      m0 <- get_n("main", "age_sex_adj"); m1 <- get_n("main", "inequality_adj")
      s0 <- get_n("no_pericovid", "age_sex_adj"); s1 <- get_n("no_pericovid", "inequality_adj")
      cells <- if (variable == "covid_6w") c(m1, m0 - m1) else
        c(s1, m1 - s1, s0 - s1, (m0 - s0) - (m1 - s1))
      stopifnot(!anyNA(cells), all(cells >= 0))
      small <- small || any(cells > 0 & cells <= 7)
    }
    if (small || any(baseline$status == "unavailable")) next
    out$n_amr[ix] <- 5 * round(z$n_amr / 5)
    out$n_non_amr[ix] <- 5 * round(z$n_non_amr / 5)
    out$n_model[ix] <- out$n_amr[ix] + out$n_non_amr[ix]
  }
  out
}
