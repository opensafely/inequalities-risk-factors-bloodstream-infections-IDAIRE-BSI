######################################################################
# IDAIRE-BSI: deprivation-gap attenuation analysis
#
# This is a descriptive nested-model analysis. It reports:
#   A. prespecified nested models;
#   B. marginal and unique attenuation for each measured factor;
#   C. exact order-independent Shapley allocation across eight
#      prespecified clinical and health-care domains.
#
# The estimand is change in the IMD Q1 versus Q5 log odds ratio. It is
# not a causal decomposition.
######################################################################

suppressPackageStartupMessages({
  library(survival)
  library(tidyverse)
})


MATCHED_CSV <- "output/matched/matched_combined_round3.csv.gz"
CASES_CSV <- "output/dataset.csv.gz"
CONTROLS_CSV <- "output/dataset_controls_inherited.csv.gz"
CASE_EXTRA_CSV <- "output/full_factors/cases.csv.gz"
CONTROL_EXTRA_CSV <- "output/full_factors/controls.csv.gz"
SPEC_CSV <- "output/tables/full_risk_factor_or_table.csv"
OUTPUT_CSV <- "output/release/imd_gap_attenuation.csv"

IMD_Q1_TERM <- "imd_quintile1 (most deprived)"

dir.create(dirname(OUTPUT_CSV), recursive = TRUE, showWarnings = FALSE)

as_case <- function(x) {
  as.integer(tolower(as.character(x)) %in% c("1", "true", "t"))
}

as_flag <- function(x) {
  tolower(as.character(x)) %in% c("1", "true", "t")
}


matched <- read_csv(
  MATCHED_CSV,
  col_select = c(patient_id, set_id, case),
  col_types = cols(
    patient_id = col_double(),
    set_id = col_double(),
    case = col_character()
  ),
  name_repair = "unique_quiet",
  show_col_types = FALSE
) %>%
  transmute(patient_id, set_id, case = as_case(case))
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
controls <- read_csv(CONTROLS_CSV, show_col_types = FALSE)
case_extra <- read_csv(CASE_EXTRA_CSV, show_col_types = FALSE) %>%
  select(-any_of("index_date"))
control_extra <- read_csv(CONTROL_EXTRA_CSV, show_col_types = FALSE) %>%
  select(-any_of("index_date"))

case_data <- matched %>%
  filter(case == 1) %>%
  inner_join(cases, by = "patient_id") %>%
  inner_join(case_extra, by = "patient_id")
control_data <- matched %>%
  filter(case == 0) %>%
  inner_join(controls, by = c("patient_id", "set_id")) %>%
  inner_join(control_extra, by = c("patient_id", "set_id"))

df <- bind_rows(case_data, control_data) %>%
  mutate(
    index_date = as.Date(index_date),
    age = suppressWarnings(as.numeric(age)),
    bmi = suppressWarnings(as.numeric(bmi))
  ) %>%
  filter(
    index_date >= as.Date("2017-06-01"),
    index_date <= as.Date("2025-06-30")
  )

valid_sets <- df %>%
  group_by(set_id) %>%
  summarise(
    valid = all(tolower(as.character(sex)) %in% c("female", "male")),
    .groups = "drop"
  ) %>%
  filter(valid) %>%
  pull(set_id)
df <- df %>% filter(set_id %in% valid_sets)

spec <- read_csv(SPEC_CSV, show_col_types = FALSE) %>%
  distinct(variable, label)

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
    ),
    bmi_category = factor(
      bmi_category,
      levels = c(
        "Normal", "Underweight", "25 to <35",
        "35 to <40", "40 or more", "Missing"
      )
    ),
    smoking_status = factor(
      smoking_status, levels = c("N", "E", "S", "M")
    ),
    multimorbidity_band = factor(
      multimorbidity_band, levels = c("0", "1", "2", "3+")
    )
  )

factor_variables <- setdiff(unique(spec$variable), "imd_quintile")
missing_variables <- setdiff(factor_variables, names(df))
if (length(missing_variables) > 0) {
  stop("Missing attenuation variables: ", paste(missing_variables, collapse = ", "))
}

# Explicit missing categories prevent changing the analytic sample between
# nested models. Boolean histories have already been mapped to FALSE when
# absent.
df <- df %>%
  mutate(
    ethnicity6 = fct_na_value_to_level(ethnicity6, level = "Missing"),
    frailty = fct_na_value_to_level(frailty, level = "none"),
    abx_prior_year_cat = fct_na_value_to_level(
      abx_prior_year_cat, level = "0"
    ),
    bmi_category = fct_na_value_to_level(
      bmi_category, level = "Missing"
    ),
    smoking_status = fct_na_value_to_level(smoking_status, level = "M"),
    multimorbidity_band = fct_na_value_to_level(
      multimorbidity_band, level = "0"
    )
  ) %>%
  filter(!is.na(imd_quintile))

valid_sets_after <- df %>%
  group_by(set_id) %>%
  summarise(
    has_case = any(case == 1),
    has_control = any(case == 0),
    .groups = "drop"
  ) %>%
  filter(has_case, has_control) %>%
  pull(set_id)
df <- df %>% filter(set_id %in% valid_sets_after)

n_q1_cases <- sum(
  df$case == 1 & df$imd_quintile == "1 (most deprived)"
)
n_q1_controls <- sum(
  df$case == 0 & df$imd_quintile == "1 (most deprived)"
)


make_formula <- function(adjusters) {
  rhs <- unique(c("imd_quintile", adjusters))
  as.formula(
    paste("case ~", paste(rhs, collapse = " + "), "+ strata(set_id)")
  )
}

fit_imd <- function(adjusters) {
  model <- tryCatch(
    suppressWarnings(
      clogit(make_formula(adjusters), data = df, method = "efron")
    ),
    error = function(e) NULL
  )
  if (is.null(model)) {
    return(c(beta = NA_real_, se = NA_real_))
  }
  coefficients <- tryCatch(summary(model)$coefficients, error = function(e) NULL)
  if (is.null(coefficients) || !IMD_Q1_TERM %in% rownames(coefficients)) {
    return(c(beta = NA_real_, se = NA_real_))
  }
  c(
    beta = unname(coefficients[IMD_Q1_TERM, "coef"]),
    se = unname(coefficients[IMD_Q1_TERM, "se(coef)"])
  )
}

make_row <- function(
  record_type, item, label, adjusters, fit,
  delta_logor = NA_real_, share_total = NA_real_,
  rank = NA_integer_, status = "estimated", note = NA_character_
) {
  beta <- unname(fit["beta"])
  se <- unname(fit["se"])
  tibble(
    record_type,
    item,
    label,
    adjusters = paste(adjusters, collapse = " | "),
    imd_q1_logor = beta,
    imd_q1_or = exp(beta),
    ci_low = exp(beta - 1.96 * se),
    ci_high = exp(beta + 1.96 * se),
    delta_logor,
    share_total_attenuation = share_total,
    rank,
    status,
    note
  )
}


if (n_q1_cases <= 7 || n_q1_controls <= 7) {
  make_row(
    "suppressed", "all", "Insufficient IMD Q1 observations",
    character(), c(beta = NA_real_, se = NA_real_),
    status = "suppressed",
    note = "IMD Q1 case or control count was 1 to 7."
  ) %>%
    write_csv(OUTPUT_CSV, na = "")
  quit(save = "no", status = 0)
}


# =====================================================================
# PANEL A: NESTED MODELS
# =====================================================================
established_factors <- intersect(
  c(
    "ethnicity6", "abx_prior_year_cat", "abx_6w", "frailty",
    "care_home", "covid_6w", "diabetes", "ckd35", "copd",
    "cancer", "immunosuppression_dx"
  ),
  factor_variables
)

nested_models <- list(
  imd_only = character(),
  ethnicity = c("ethnicity6"),
  established_factors = established_factors,
  all_measured_factors = factor_variables
)
nested_labels <- c(
  imd_only = "IMD only",
  ethnicity = "IMD and ethnicity",
  established_factors = "Plus established clinical and health-care factors",
  all_measured_factors = "Plus all measured factors"
)

nested_fits <- map(nested_models, fit_imd)
nested_rows <- imap_dfr(nested_models, function(adjusters, item) {
  make_row(
    "nested_model", item, nested_labels[[item]], adjusters,
    nested_fits[[item]]
  )
})


# =====================================================================
# PANEL B: FACTOR-LEVEL MARGINAL AND UNIQUE ATTENUATION
# =====================================================================
baseline_adjusters <- intersect("ethnicity6", factor_variables)
scan_variables <- setdiff(factor_variables, baseline_adjusters)
baseline_fit <- fit_imd(baseline_adjusters)
full_fit <- fit_imd(factor_variables)
total_attenuation <- unname(baseline_fit["beta"] - full_fit["beta"])

factor_labels <- spec %>%
  distinct(variable, label) %>%
  deframe()

factor_scan <- map_dfr(scan_variables, function(variable) {
  marginal_fit <- fit_imd(unique(c(baseline_adjusters, variable)))
  without_fit <- fit_imd(setdiff(factor_variables, variable))
  marginal_delta <- unname(baseline_fit["beta"] - marginal_fit["beta"])
  unique_delta <- unname(without_fit["beta"] - full_fit["beta"])

  bind_rows(
    make_row(
      "factor_marginal", variable, factor_labels[[variable]],
      unique(c(baseline_adjusters, variable)), marginal_fit,
      delta_logor = marginal_delta,
      share_total = marginal_delta / total_attenuation,
      note = "Added singly to the common IMD and ethnicity baseline."
    ),
    make_row(
      "factor_unique", variable, factor_labels[[variable]],
      setdiff(factor_variables, variable), without_fit,
      delta_logor = unique_delta,
      share_total = unique_delta / total_attenuation,
      note = "Change after removing the factor from the full model."
    )
  )
}) %>%
  group_by(record_type) %>%
  mutate(rank = dense_rank(desc(delta_logor))) %>%
  ungroup()


# =====================================================================
# PANEL C: EXACT DOMAIN SHAPLEY ALLOCATION
# =====================================================================
domain_members <- list(
  antibiotics_recent_infection = intersect(
    c("abx_prior_year_cat", "abx_6w", "covid_6w"),
    scan_variables
  ),
  frailty_function = intersect(
    c(
      "frailty", "care_home", "activity_limitation", "falls",
      "fragility_fracture", "housebound", "mobility_transfer_problems",
      "weight_loss_anorexia", "foot_problems", "skin_ulcer",
      "urinary_incontinence"
    ),
    scan_variables
  ),
  cardiometabolic_vascular = intersect(
    c(
      "bmi_category", "diabetes", "hypertension", "hyperlipidaemia",
      "chd", "atrial_fibrillation", "heart_failure",
      "heart_valve_disease", "pad", "stroke_tia", "dvt"
    ),
    scan_variables
  ),
  respiratory = intersect(
    c("asthma", "copd", "chronic_sinusitis", "dyspnoea"),
    scan_variables
  ),
  renal_hepatic_gastrointestinal = intersect(
    c(
      "ckd35", "cld", "ibd", "ibs", "diverticular_disease",
      "pancreatitis", "peptic_ulcer"
    ),
    scan_variables
  ),
  cancer_immune_inflammatory = intersect(
    c(
      "cancer", "immunosuppression_dx", "autoimmune_disease_full",
      "connective_tissue_disorder", "ra_connective_tissue",
      "psoriasis_eczema", "hiv", "arthritis"
    ),
    scan_variables
  ),
  neurological_cognitive = intersect(
    c(
      "dementia", "epilepsy", "hemiplegia",
      "memory_cognitive_problems", "multiple_sclerosis",
      "parkinsons", "learning_disability"
    ),
    scan_variables
  )
)

assigned <- unique(unlist(domain_members, use.names = FALSE))
domain_members$mental_health_sensory_other <- setdiff(
  scan_variables, assigned
)

domain_labels <- c(
  antibiotics_recent_infection = "Antibiotics and recent infection",
  frailty_function = "Frailty, mobility, and function",
  cardiometabolic_vascular = "Cardiometabolic and vascular",
  respiratory = "Respiratory",
  renal_hepatic_gastrointestinal = "Renal, hepatic, and gastrointestinal",
  cancer_immune_inflammatory = "Cancer, immune, and inflammatory",
  neurological_cognitive = "Neurological and cognitive",
  mental_health_sensory_other = "Mental health, sensory, and other chronic"
)

domain_names <- names(domain_members)
k <- length(domain_names)
coalition_beta <- rep(NA_real_, 2^k)

for (mask in 0:(2^k - 1)) {
  included <- which(as.logical(intToBits(mask)[seq_len(k)]))
  variables <- unique(c(
    baseline_adjusters,
    unlist(domain_members[included], use.names = FALSE)
  ))
  coalition_beta[mask + 1] <- fit_imd(variables)["beta"]
}

shapley_value <- function(domain_index) {
  contribution <- 0
  for (mask in 0:(2^k - 1)) {
    bits <- as.logical(intToBits(mask)[seq_len(k)])
    if (bits[domain_index]) next
    size <- sum(bits)
    with_domain <- bitwOr(mask, bitwShiftL(1L, domain_index - 1L))
    weight <- factorial(size) * factorial(k - size - 1) / factorial(k)
    contribution <- contribution + weight * (
      coalition_beta[mask + 1] - coalition_beta[with_domain + 1]
    )
  }
  contribution
}

domain_rows <- map_dfr(seq_along(domain_names), function(i) {
  domain <- domain_names[[i]]
  delta <- shapley_value(i)
  make_row(
    "domain_shapley",
    domain,
    domain_labels[[domain]],
    domain_members[[domain]],
    c(beta = NA_real_, se = NA_real_),
    delta_logor = delta,
    share_total = delta / total_attenuation,
    note = paste(
      "Exact order-independent Shapley allocation across eight",
      "prespecified domains; descriptive, not causal."
    )
  )
}) %>%
  mutate(rank = dense_rank(desc(delta_logor)))


bind_rows(nested_rows, factor_scan, domain_rows) %>%
  mutate(
    across(
      c(
        imd_q1_logor, imd_q1_or, ci_low, ci_high,
        delta_logor, share_total_attenuation
      ),
      ~ round(.x, 5)
    )
  ) %>%
  write_csv(OUTPUT_CSV, na = "")

cat("Wrote", OUTPUT_CSV, "\n")
