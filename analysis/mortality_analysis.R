######################################################################
# IDAIRE-BSI: 30-day all-cause mortality analyses
#
# The release table contains:
#   1. mortality summaries for resistance-coded and non-resistance-coded
#      BSI;
#   2. unadjusted, age-sex adjusted, and fully adjusted resistance
#      associations;
#   3. age-sex adjusted associations for the full risk-factor layout;
#   4. monthly age-standardised 30-day case-fatality;
#   5. segmented mortality-trend models, overall and by IMD.
######################################################################

suppressPackageStartupMessages({
  library(broom)
  library(tidyverse)
})


CASES_CSV <- "output/dataset.csv.gz"
CASE_EXTRA_CSV <- "output/full_factors/cases.csv.gz"
SPEC_CSV <- "output/tables/full_risk_factor_or_table.csv"
OUTPUT_CSV <- "output/release/mortality.csv"

WINDOW_START <- as.Date("2017-06-01")
WINDOW_END <- as.Date("2025-06-30")
COVID_START <- as.Date("2020-03-01")
COVID_END <- as.Date("2021-12-31")
POST_COVID_START <- as.Date("2022-01-01")

dir.create(dirname(OUTPUT_CSV), recursive = TRUE, showWarnings = FALSE)

as_flag <- function(x) {
  tolower(as.character(x)) %in% c("1", "true", "t")
}

round5 <- function(x) round(x / 5) * 5
sdc_n <- function(x) if_else(x > 0 & x <= 7, NA_real_, round5(x))

empty_result <- function() {
  tibble(
    record_type = character(),
    cohort = character(),
    resistance_status = character(),
    imd_quintile = character(),
    interval_start = as.Date(character()),
    model = character(),
    variable = character(),
    label = character(),
    level = character(),
    comparison = character(),
    estimate = double(),
    ci_low = double(),
    ci_high = double(),
    p_value = double(),
    numerator = double(),
    denominator = double(),
    percent = double(),
    unit = character(),
    status = character(),
    note = character()
  )
}

format_result <- function(
  record_type,
  cohort,
  resistance_status = "all",
  imd_quintile = "All",
  interval_start = as.Date(NA),
  model = NA_character_,
  variable = NA_character_,
  label = NA_character_,
  level = NA_character_,
  comparison = NA_character_,
  estimate = NA_real_,
  ci_low = NA_real_,
  ci_high = NA_real_,
  p_value = NA_real_,
  numerator = NA_real_,
  denominator = NA_real_,
  percent = NA_real_,
  unit = NA_character_,
  status = "reported",
  note = NA_character_
) {
  tibble(
    record_type, cohort, resistance_status, imd_quintile,
    interval_start, model, variable, label, level, comparison,
    estimate, ci_low, ci_high, p_value, numerator, denominator,
    percent, unit, status, note
  )
}


cases <- read_csv(
  CASES_CSV,
  col_types = cols(
    date_of_death = col_date(),
    ons_date_of_death = col_date(),
    death_date = col_date(),
    first_covid_sgss_date = col_date(),
    first_covid_primary_care_date = col_date(),
    first_covid_hospital_date = col_date()
  ),
  show_col_types = FALSE
)
case_extra <- read_csv(CASE_EXTRA_CSV, show_col_types = FALSE) %>%
  select(-any_of("index_date"))
df <- cases %>%
  inner_join(case_extra, by = "patient_id") %>%
  mutate(
    index_date = as.Date(index_date),
    age = suppressWarnings(as.numeric(age)),
    bmi = suppressWarnings(as.numeric(bmi)),
    sex = tolower(as.character(sex)),
    has_amr = as_flag(has_amr),
    death30 = as_flag(death_within_30_days),
    bsi_acquisition = as.character(bsi_acquisition),
    month_date = as.Date(format(index_date, "%Y-%m-01"))
  ) %>%
  filter(
    index_date >= WINDOW_START,
    index_date <= WINDOW_END,
    sex %in% c("female", "male"),
    bsi_acquisition %in% c("CA", "HA")
  )

spec <- read_csv(SPEC_CSV, show_col_types = FALSE) %>%
  distinct(
    section, display_order, variable, label, raw_level, level, reference
  )

base_flags <- intersect(
  c(
    "abx_6w", "care_home", "covid_6w",
    "activity_limitation", "alcohol_problems", "anaemia",
    "anorexia_bulimia", "anxiety", "arthritis", "asthma",
    "atrial_fibrillation", "autoimmune_disease", "cancer", "stroke_tia",
    "ckd35", "cld", "chronic_sinusitis", "connective_tissue_disorder",
    "copd", "dementia", "depression", "diabetes", "diverticular_disease",
    "dizziness", "dvt", "dyspnoea", "epilepsy", "falls", "foot_problems",
    "fragility_fracture", "hearing_loss", "heart_failure",
    "heart_valve_disease", "hemiplegia", "hiv", "housebound",
    "hyperlipidaemia", "hypertension", "hypotension_syncope",
    "hypothyroidism", "immunosuppression_dx", "ibd", "ibs", "chd",
    "learning_disability", "memory_cognitive_problems",
    "mobility_transfer_problems", "multiple_sclerosis", "osteoporosis",
    "pancreatitis", "parkinsons", "peptic_ulcer", "pad",
    "prostate_disorder", "psoriasis_eczema", "ra", "psychosis_bipolar",
    "skin_ulcer", "sleep_disturbance", "social_vulnerability",
    "thyroid_disease", "urinary_incontinence", "visual_impairment",
    "weight_loss_anorexia"
  ),
  names(df)
)

df <- df %>%
  mutate(across(all_of(base_flags), as_flag)) %>%
  mutate(
    autoimmune_disease_full = autoimmune_disease | ra |
      connective_tissue_disorder | ibd | multiple_sclerosis,
    ra_connective_tissue = ra | connective_tissue_disorder,
    thyroid_disease_full = thyroid_disease | hypothyroidism,
    bmi_category = case_when(
      age < 18 ~ NA_character_,
      is.na(bmi) ~ "Missing",
      bmi < 18.5 ~ "Underweight",
      bmi < 25 ~ "Normal",
      bmi < 35 ~ "25 to <35",
      bmi < 40 ~ "35 to <40",
      TRUE ~ "40 or more"
    ),
    age_band5 = cut(
      age,
      breaks = c(seq(0, 90, by = 5), Inf),
      right = FALSE,
      labels = c(
        paste0(seq(0, 85, by = 5), "-", seq(4, 89, by = 5)),
        "90+"
      )
    ),
    sex = factor(sex, levels = c("female", "male")),
    imd_quintile = factor(
      imd_quintile,
      levels = c(
        "5 (least deprived)", "4", "3", "2",
        "1 (most deprived)", "unknown"
      )
    ),
    ethnicity6 = factor(
      ethnicity6,
      levels = c(
        "White", "Asian or Asian British", "Black or Black British",
        "Chinese or Other Ethnic Groups", "Mixed", "Missing"
      )
    ),
    frailty = factor(
      frailty, levels = c("none", "mild", "moderate", "severe")
    ),
    abx_prior_year_cat = factor(
      abx_prior_year_cat, levels = c("0", "1", "2-3", "4+")
    )
  )

missing_variables <- setdiff(unique(spec$variable), names(df))
if (length(missing_variables) > 0) {
  stop("Missing mortality variables: ", paste(missing_variables, collapse = ", "))
}

cohorts <- list(
  all = df,
  CA = df %>% filter(bsi_acquisition == "CA"),
  HA = df %>% filter(bsi_acquisition == "HA")
)


# =====================================================================
# SUMMARY
# =====================================================================
summarise_mortality <- function(data, cohort_name) {
  bind_rows(
    data %>% mutate(resistance_status = "all"),
    data %>% mutate(
      resistance_status = if_else(
        has_amr, "resistance_coded", "no_resistance_code"
      )
    )
  ) %>%
    group_by(resistance_status) %>%
    summarise(
      deaths = sum(death30),
      total = n(),
      .groups = "drop"
    ) %>%
    mutate(
      sparse = (deaths > 0 & deaths <= 7) |
        (total > 0 & total <= 7),
      released_numerator = sdc_n(deaths),
      released_denominator = sdc_n(total),
      released_percent = if_else(
        sparse | is.na(released_numerator) |
          is.na(released_denominator) | released_denominator == 0,
        NA_real_,
        round(100 * released_numerator / released_denominator, 1)
      )
    ) %>%
    pmap_dfr(function(
      resistance_status, deaths, total, sparse, released_numerator,
      released_denominator, released_percent
    ) {
      format_result(
        record_type = "mortality_summary",
        cohort = cohort_name,
        resistance_status = resistance_status,
        model = "unadjusted",
        variable = "death_within_30_days",
        label = "30-day all-cause mortality",
        level = "Death",
        comparison = NA_character_,
        numerator = released_numerator,
        denominator = released_denominator,
        percent = released_percent,
        unit = "percent",
        status = if_else(sparse, "suppressed", "reported")
      )
    })
}

summary_rows <- imap_dfr(cohorts, summarise_mortality)


# =====================================================================
# RESISTANCE-CODE ASSOCIATION WITH 30-DAY MORTALITY
# =====================================================================
FULL_ADJUSTERS <- c(
  "age", "I(age^2)", "sex", "imd_quintile", "ethnicity6", "frailty",
  "abx_prior_year_cat", "abx_6w", "covid_6w", "diabetes", "ckd35",
  "copd", "cancer", "immunosuppression_dx", "care_home"
)

safe_glm_term <- function(data, formula, term) {
  model <- tryCatch(
    suppressWarnings(glm(formula, family = binomial, data = data)),
    error = function(e) NULL
  )
  if (is.null(model) || !isTRUE(model$converged)) return(tibble())
  coefficients <- summary(model)$coefficients
  if (!term %in% rownames(coefficients)) return(tibble())
  beta <- coefficients[term, "Estimate"]
  se <- coefficients[term, "Std. Error"]
  tibble(
    term = term,
    estimate = exp(beta),
    conf.low = exp(beta - 1.96 * se),
    conf.high = exp(beta + 1.96 * se),
    p.value = coefficients[term, "Pr(>|z|)"]
  )
}

fit_resistance_models <- function(data, cohort_name) {
  counts <- table(
    factor(data$death30, levels = c(FALSE, TRUE)),
    factor(data$has_amr, levels = c(FALSE, TRUE))
  )
  sparse <- any(counts > 0 & counts <= 7)

  model_spec <- list(
    unadjusted = c("has_amr"),
    age_sex_adjusted = c("has_amr", "age", "I(age^2)", "sex"),
    fully_adjusted = c("has_amr", FULL_ADJUSTERS)
  )

  imap_dfr(model_spec, function(terms, model_name) {
    formula <- as.formula(
      paste("death30 ~", paste(unique(terms), collapse = " + "))
    )
    estimate <- safe_glm_term(data, formula, "has_amrTRUE")
    if (nrow(estimate) == 0) {
      estimate <- tibble(
        estimate = NA_real_, conf.low = NA_real_,
        conf.high = NA_real_, p.value = NA_real_
      )
    }
    format_result(
      record_type = "resistance_mortality_or",
      cohort = cohort_name,
      model = model_name,
      variable = "has_amr",
      label = "Resistance coding",
      level = "Resistance-coded",
      comparison = "Resistance-coded vs no resistance code",
      estimate = if_else(sparse, NA_real_, estimate$estimate[[1]]),
      ci_low = if_else(sparse, NA_real_, estimate$conf.low[[1]]),
      ci_high = if_else(sparse, NA_real_, estimate$conf.high[[1]]),
      p_value = if_else(sparse, NA_real_, estimate$p.value[[1]]),
      unit = "odds ratio",
      status = case_when(
        sparse ~ "suppressed",
        is.na(estimate$estimate[[1]]) ~ "not_estimable",
        TRUE ~ "estimated"
      )
    )
  })
}

resistance_or <- imap_dfr(cohorts, fit_resistance_models)


# =====================================================================
# FULL RISK-FACTOR MORTALITY TABLE
# =====================================================================
fit_factor_mortality <- function(data, cohort_name, variable_spec) {
  variable <- variable_spec$variable[[1]]
  requested_levels <- variable_spec$raw_level
  reference_level <- variable_spec$raw_level[variable_spec$reference][[1]]
  reference_label <- variable_spec$level[variable_spec$reference][[1]]

  d <- data %>%
    filter(!is.na(.data[[variable]])) %>%
    mutate(
      risk = factor(
        as.character(.data[[variable]]),
        levels = requested_levels
      ),
      risk = relevel(risk, ref = reference_level)
    )

  model <- tryCatch(
    suppressWarnings(glm(
      death30 ~ risk + age + I(age^2) + sex,
      family = binomial,
      data = d
    )),
    error = function(e) NULL
  )
  empty_estimates <- tibble(
    raw_level = character(),
    estimate = double(),
    ci_low = double(),
    ci_high = double(),
    p_value = double()
  )
  estimates <- if (is.null(model) || !isTRUE(model$converged)) {
    empty_estimates
  } else {
    tryCatch(
      tidy(model, conf.int = FALSE, exponentiate = FALSE) %>%
        filter(str_starts(term, "risk")) %>%
        transmute(
          raw_level = str_remove(term, "^risk"),
          estimate = exp(estimate),
          ci_low = exp(log(estimate) - 1.96 * std.error),
          ci_high = exp(log(estimate) + 1.96 * std.error),
          p_value = p.value
        ),
      error = function(e) empty_estimates
    )
  }

  variable_spec %>%
    left_join(estimates, by = "raw_level") %>%
    rowwise() %>%
    mutate(
      ref_death = sum(
        d$death30 & as.character(d$risk) == reference_level,
        na.rm = TRUE
      ),
      ref_survive = sum(
        !d$death30 & as.character(d$risk) == reference_level,
        na.rm = TRUE
      ),
      level_death = sum(
        d$death30 & as.character(d$risk) == raw_level,
        na.rm = TRUE
      ),
      level_survive = sum(
        !d$death30 & as.character(d$risk) == raw_level,
        na.rm = TRUE
      ),
      sparse = any(
        c(ref_death, ref_survive, level_death, level_survive) > 0 &
          c(ref_death, ref_survive, level_death, level_survive) <= 7
      ),
      estimate = case_when(
        sparse ~ NA_real_,
        reference ~ 1,
        TRUE ~ estimate
      ),
      ci_low = if_else(reference | sparse, NA_real_, ci_low),
      ci_high = if_else(reference | sparse, NA_real_, ci_high),
      p_value = if_else(reference | sparse, NA_real_, p_value),
      status = case_when(
        sparse ~ "suppressed",
        reference ~ "reference",
        is.na(estimate) ~ "not_estimable",
        TRUE ~ "estimated"
      )
    ) %>%
    ungroup() %>%
    transmute(
      record_type = "risk_factor_mortality_or",
      cohort = cohort_name,
      resistance_status = "all",
      imd_quintile = "All",
      interval_start = as.Date(NA),
      model = "age_sex_adjusted",
      variable,
      label,
      level,
      comparison = if_else(reference, "Reference", paste0(
        level, " vs ", reference_label
      )),
      estimate,
      ci_low,
      ci_high,
      p_value,
      numerator = NA_real_,
      denominator = NA_real_,
      percent = NA_real_,
      unit = "odds ratio",
      status,
      note = "One factor per model, adjusted for age, age squared, and sex."
    )
}

fit_binary_mortality <- function(data, cohort_name, variable_spec) {
  variable <- variable_spec$variable[[1]]
  d <- data %>%
    transmute(
      death30, age, sex,
      risk = as_flag(.data[[variable]])
    )
  counts <- table(
    factor(d$death30, levels = c(FALSE, TRUE)),
    factor(d$risk, levels = c(FALSE, TRUE))
  )
  sparse <- any(counts > 0 & counts <= 7)
  estimate <- safe_glm_term(
    d,
    death30 ~ risk + age + I(age^2) + sex,
    "riskTRUE"
  )
  if (nrow(estimate) == 0) {
    estimate <- tibble(
      estimate = NA_real_, conf.low = NA_real_,
      conf.high = NA_real_, p.value = NA_real_
    )
  }

  format_result(
    record_type = "risk_factor_mortality_or",
    cohort = cohort_name,
    model = "age_sex_adjusted",
    variable = variable,
    label = variable_spec$label[[1]],
    level = "Present",
    comparison = "Recorded vs no recorded history",
    estimate = if_else(sparse, NA_real_, estimate$estimate[[1]]),
    ci_low = if_else(sparse, NA_real_, estimate$conf.low[[1]]),
    ci_high = if_else(sparse, NA_real_, estimate$conf.high[[1]]),
    p_value = if_else(sparse, NA_real_, estimate$p.value[[1]]),
    unit = "odds ratio",
    status = case_when(
      sparse ~ "suppressed",
      is.na(estimate$estimate[[1]]) ~ "not_estimable",
      TRUE ~ "estimated"
    ),
    note = "One factor per model, adjusted for age, age squared, and sex."
  )
}

factor_spec <- spec %>% filter(raw_level != "TRUE")
binary_spec <- spec %>% filter(raw_level == "TRUE")

fit_full_mortality <- function(data, cohort_name) {
  factor_rows <- factor_spec %>%
    group_split(variable) %>%
    map_dfr(~ fit_factor_mortality(data, cohort_name, .x))
  binary_rows <- binary_spec %>%
    group_split(variable) %>%
    map_dfr(~ fit_binary_mortality(data, cohort_name, .x))
  bind_rows(factor_rows, binary_rows)
}

risk_factor_or <- imap_dfr(cohorts, fit_full_mortality)


# =====================================================================
# MONTHLY AGE-STANDARDISED CASE-FATALITY
# =====================================================================
age_weights <- df %>%
  filter(!is.na(age_band5)) %>%
  count(age_band5, name = "standard_n") %>%
  mutate(weight = standard_n / sum(standard_n)) %>%
  select(age_band5, weight)

trend_frames <- bind_rows(
  imap_dfr(cohorts, function(d, cohort_name) {
    bind_rows(
      d %>% mutate(
        cohort = cohort_name,
        resistance_status = "all",
        imd_group = "All"
      ),
      d %>% mutate(
        cohort = cohort_name,
        resistance_status = if_else(
          has_amr, "resistance_coded", "no_resistance_code"
        ),
        imd_group = "All"
      )
    )
  }),
  df %>%
    filter(as.character(imd_quintile) %in% levels(imd_quintile)[1:5]) %>%
    mutate(
      cohort = "all",
      resistance_status = "all",
      imd_group = as.character(imd_quintile)
    )
)

monthly_age <- trend_frames %>%
  filter(!is.na(age_band5)) %>%
  group_by(
    cohort, resistance_status, imd_group, month_date, age_band5
  ) %>%
  summarise(
    deaths = sum(death30),
    total = n(),
    .groups = "drop"
  ) %>%
  left_join(age_weights, by = "age_band5")

monthly_standardised <- monthly_age %>%
  group_by(cohort, resistance_status, imd_group, month_date) %>%
  summarise(
    estimate = 100 * sum(weight * deaths / total),
    se = 100 * sqrt(sum(
      weight^2 * (deaths / total) * (1 - deaths / total) / total
    )),
    deaths_total = sum(deaths),
    case_total = sum(total),
    .groups = "drop"
  ) %>%
  mutate(
    sparse = (deaths_total > 0 & deaths_total <= 7) |
      (case_total > 0 & case_total <= 7),
    ci_low = pmax(0, estimate - 1.96 * se),
    ci_high = pmin(100, estimate + 1.96 * se)
  ) %>%
  pmap_dfr(function(
    cohort, resistance_status, imd_group, month_date,
    estimate, se, deaths_total, case_total, sparse, ci_low, ci_high
  ) {
    format_result(
      record_type = "monthly_age_standardised_mortality",
      cohort = cohort,
      resistance_status = resistance_status,
      imd_quintile = imd_group,
      interval_start = month_date,
      model = "direct_standardisation",
      variable = "death_within_30_days",
      label = "30-day all-cause case-fatality",
      level = "Death",
      estimate = if_else(sparse, NA_real_, round(estimate, 1)),
      ci_low = if_else(sparse, NA_real_, round(ci_low, 1)),
      ci_high = if_else(sparse, NA_real_, round(ci_high, 1)),
      numerator = if_else(sparse, NA_real_, round5(deaths_total)),
      denominator = if_else(sparse, NA_real_, round5(case_total)),
      percent = NA_real_,
      unit = "age-standardised percent",
      status = if_else(sparse, "suppressed", "reported"),
      note = paste(
        "Direct age-standardised analytical estimate, rounded to one",
        "decimal place. Displayed aggregate counts are SDC-controlled",
        "and are not a crude percentage."
      )
    )
  })


# =====================================================================
# SEGMENTED MORTALITY TREND MODELS
# =====================================================================
add_design <- function(data) {
  data %>%
    mutate(
      time = 12L * (lubridate::year(month_date) -
        lubridate::year(WINDOW_START)) +
        lubridate::month(month_date) - lubridate::month(WINDOW_START),
      covid_time = 12L * (lubridate::year(COVID_START) -
        lubridate::year(WINDOW_START)) +
        lubridate::month(COVID_START) - lubridate::month(WINDOW_START),
      post_covid_time = 12L * (lubridate::year(POST_COVID_START) -
        lubridate::year(WINDOW_START)) +
        lubridate::month(POST_COVID_START) - lubridate::month(WINDOW_START),
      step_covid = as.integer(month_date >= COVID_START),
      time_after_covid = pmax(0L, time - covid_time),
      step_post_covid = as.integer(month_date >= POST_COVID_START),
      time_after_post_covid = pmax(0L, time - post_covid_time),
      month = factor(lubridate::month(month_date), levels = 1:12),
      covid_time = NULL,
      post_covid_time = NULL
    )
}

fit_mortality_its <- function(data, cohort_name, resistance_name) {
  d <- data %>% add_design()
  model <- tryCatch(
    suppressWarnings(glm(
      death30 ~ age + I(age^2) + sex + time + step_covid +
        time_after_covid + step_post_covid + time_after_post_covid + month,
      family = quasibinomial,
      data = d
    )),
    error = function(e) NULL
  )
  if (is.null(model) || !isTRUE(model$converged)) {
    return(format_result(
      record_type = "mortality_its",
      cohort = cohort_name,
      resistance_status = resistance_name,
      model = "age_sex_adjusted_segmented_logistic",
      variable = "not_estimable",
      label = "Not estimable",
      unit = "odds ratio",
      status = "not_estimable",
      note = "The segmented mortality model did not converge."
    ))
  }

  labels <- tribble(
    ~term, ~label,
    "time", "Pre-COVID monthly slope",
    "step_covid", "Level change at March 2020",
    "time_after_covid", "Monthly slope change at March 2020",
    "step_post_covid", "Level change at January 2022",
    "time_after_post_covid", "Monthly slope change at January 2022"
  )

  tidy(model, conf.int = FALSE, exponentiate = FALSE) %>%
    inner_join(labels, by = "term") %>%
    transmute(
      record_type = "mortality_its",
      cohort = cohort_name,
      resistance_status = resistance_name,
      imd_quintile = "All",
      interval_start = as.Date(NA),
      model = "age_sex_adjusted_segmented_logistic",
      variable = term,
      label,
      level = NA_character_,
      comparison = NA_character_,
      estimate = exp(estimate),
      ci_low = exp(log(estimate) - 1.96 * std.error),
      ci_high = exp(log(estimate) + 1.96 * std.error),
      p_value = p.value,
      numerator = NA_real_,
      denominator = NA_real_,
      percent = NA_real_,
      unit = "odds ratio",
      status = "estimated",
      note = paste(
        "Age, sex, and seasonality adjusted segmented logistic model",
        "with explicit boundaries."
      )
    )
}

its_rows <- imap_dfr(cohorts, function(d, cohort_name) {
  bind_rows(
    fit_mortality_its(d, cohort_name, "all"),
    fit_mortality_its(
      d %>% filter(has_amr),
      cohort_name,
      "resistance_coded"
    ),
    fit_mortality_its(
      d %>% filter(!has_amr),
      cohort_name,
      "no_resistance_code"
    )
  )
})

fit_mortality_imd <- function(data) {
  d <- data %>%
    filter(as.character(imd_quintile) %in% levels(imd_quintile)[1:5]) %>%
    add_design()
  model <- tryCatch(
    suppressWarnings(glm(
      death30 ~ age + I(age^2) + sex + time + step_covid +
        time_after_covid + step_post_covid + time_after_post_covid +
        imd_quintile + imd_quintile:step_covid +
        imd_quintile:step_post_covid + month,
      family = quasibinomial,
      data = d
    )),
    error = function(e) NULL
  )
  if (is.null(model) || !isTRUE(model$converged)) return(empty_result())
  no_covid_interaction <- update(
    model, . ~ . - imd_quintile:step_covid
  )
  no_post_interaction <- update(
    model, . ~ . - imd_quintile:step_post_covid
  )
  no_boundary_interactions <- update(
    model,
    . ~ . - imd_quintile:step_covid - imd_quintile:step_post_covid
  )
  p_covid <- anova(no_covid_interaction, model, test = "F")$`Pr(>F)`[2]
  p_post <- anova(no_post_interaction, model, test = "F")$`Pr(>F)`[2]
  p_all <- anova(no_boundary_interactions, model, test = "F")$`Pr(>F)`[2]

  bind_rows(
    tidy(model, conf.int = FALSE, exponentiate = FALSE) %>%
      filter(str_detect(term, "imd_quintile")) %>%
      transmute(
        record_type = "mortality_imd_interaction",
        cohort = "all",
        resistance_status = "all",
        imd_quintile = "Multiple",
        interval_start = as.Date(NA),
        model = "age_sex_adjusted_segmented_logistic",
        variable = term,
        label = if_else(
          str_detect(term, "step_covid"),
          "IMD by March 2020 level change",
          if_else(
            str_detect(term, "step_post_covid"),
            "IMD by January 2022 level change",
            "IMD main effect in the pre-COVID period"
          )
        ),
        level = NA_character_,
        comparison = NA_character_,
        estimate = exp(estimate),
        ci_low = exp(log(estimate) - 1.96 * std.error),
        ci_high = exp(log(estimate) + 1.96 * std.error),
        p_value = p.value,
        numerator = NA_real_,
        denominator = NA_real_,
        percent = NA_real_,
        unit = "odds ratio",
        status = "estimated",
        note = paste(
          "Age, sex, and seasonality adjusted segmented logistic model",
          "with explicit boundaries."
        )
      ),
    pmap_dfr(
      tribble(
        ~variable, ~label, ~p_value,
        "imd_quintile:step_covid",
        "Joint IMD by March 2020 level change", p_covid,
        "imd_quintile:step_post_covid",
        "Joint IMD by January 2022 level change", p_post,
        "imd_quintile:period_boundaries",
        "Joint IMD by both period boundaries", p_all
      ),
      function(variable, label, p_value) {
        format_result(
          record_type = "mortality_imd_interaction",
          cohort = "all",
          imd_quintile = "Multiple",
          model = "age_sex_adjusted_segmented_logistic",
          variable = variable,
          label = label,
          p_value = p_value,
          unit = "odds ratio",
          note = "Quasi-F comparison with the specified interaction removed."
        )
      }
    )
  )
}

imd_its_rows <- fit_mortality_imd(df)


bind_rows(
  summary_rows,
  resistance_or,
  risk_factor_or,
  monthly_standardised,
  its_rows,
  imd_its_rows
) %>%
  mutate(
    across(c(estimate, ci_low, ci_high), ~ round(.x, 4)),
    p_value = signif(p_value, 3)
  ) %>%
  write_csv(OUTPUT_CSV, na = "")

cat("Wrote", OUTPUT_CSV, "\n")
