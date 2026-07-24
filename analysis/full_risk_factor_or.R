######################################################################
# IDAIRE-BSI: full matched risk-factor odds-ratio table
#
# This analysis follows the structure of van Staa et al, Infection
# 2024, Tables 2 and 3. Each characteristic is fitted in a separate
# conditional logistic regression:
#
#   resistance-coded BSI case ~ characteristic + strata(matched set)
#
# The resulting estimates are crude matched odds ratios. Existing
# cohort variables are combined with the additional second-pass
# clinical-history extracts. Only one disclosure-controlled aggregate
# table is written for release. The forest plot is produced locally
# from that table and is not an OpenSAFELY server output.
######################################################################

library(broom)
library(dplyr)
library(purrr)
library(readr)
library(stringr)
library(survival)
library(tibble)
library(tidyr)


# =====================================================================
# INPUTS AND OUTPUT
# =====================================================================
MATCHED_CSV <- "output/matched/matched_combined_round3.csv.gz"
CASES_CSV <- "output/dataset.csv.gz"
CONTROLS_CSV <- "output/dataset_controls_inherited.csv.gz"
CASE_EXTRA_CSV <- "output/full_factors/cases.csv.gz"
CONTROL_EXTRA_CSV <- "output/full_factors/controls.csv.gz"
OUTPUT_CSV <- "output/tables/full_risk_factor_or_table.csv"

dir.create(dirname(OUTPUT_CSV), showWarnings = FALSE, recursive = TRUE)


# =====================================================================
# HELPERS
# =====================================================================
as_case <- function(x) {
  tolower(as.character(x)) %in% c("1", "true", "t")
}

as_history_flag <- function(x) {
  value <- tolower(as.character(x))
  coalesce(value %in% c("1", "true", "t"), FALSE)
}

cell_n <- function(data, variable, level, outcome) {
  sum(
    as.character(data[[variable]]) == level & data$case == outcome,
    na.rm = TRUE
  )
}

safe_tidy_clogit <- function(formula, data) {
  model <- tryCatch(
    clogit(formula, data = data),
    error = function(e) {
      message("Model failed: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(model)) {
    return(tibble())
  }

  tryCatch(
    tidy(model, exponentiate = TRUE, conf.int = TRUE),
    error = function(e) {
      message("Model tidying failed: ", conditionMessage(e))
      tibble()
    }
  )
}


# =====================================================================
# LOAD THE ESTABLISHED MATCHED COHORT
# =====================================================================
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
) |>
  transmute(
    patient_id,
    set_id,
    case = as.integer(as_case(case))
  )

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
case_extra <- read_csv(CASE_EXTRA_CSV, show_col_types = FALSE) |>
  select(-any_of("index_date"))
control_extra <- read_csv(CONTROL_EXTRA_CSV, show_col_types = FALSE) |>
  select(-any_of("index_date"))

df_cases <- matched |>
  filter(case == 1) |>
  inner_join(cases, by = "patient_id") |>
  inner_join(case_extra, by = "patient_id")

df_controls <- matched |>
  filter(case == 0) |>
  inner_join(controls, by = c("patient_id", "set_id")) |>
  inner_join(control_extra, by = c("patient_id", "set_id"))

df <- bind_rows(df_cases, df_controls) |>
  mutate(
    index_date = as.Date(index_date),
    age = suppressWarnings(as.numeric(age)),
    bmi = suppressWarnings(as.numeric(bmi))
  ) |>
  filter(
    index_date >= as.Date("2017-06-01"),
    index_date <= as.Date("2025-06-30")
  )

# Remove an entire matched set if any member is not recorded as female or
# male. Matching is not repeated.
valid_sex_sets <- df |>
  group_by(set_id) |>
  summarise(
    valid_sex = all(tolower(as.character(sex)) %in% c("female", "male")),
    .groups = "drop"
  ) |>
  filter(valid_sex) |>
  pull(set_id)
df <- df |> filter(set_id %in% valid_sex_sets)

# The case-side CA/HA label is the cohort label for the whole matched set.
case_acquisition <- df |>
  filter(case == 1) |>
  select(set_id, case_acquisition = bsi_acquisition) |>
  distinct()
df <- df |>
  select(-any_of("case_acquisition")) |>
  left_join(case_acquisition, by = "set_id")


# =====================================================================
# HARMONISE EXISTING AND SECOND-PASS VARIABLES
# =====================================================================
history_variables <- c(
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
  "hypothyroidism",
  "immunosuppression_dx", "ibd", "ibs", "chd",
  "learning_disability", "memory_cognitive_problems",
  "mobility_transfer_problems", "multiple_sclerosis", "osteoporosis",
  "pancreatitis", "parkinsons", "peptic_ulcer", "pad",
  "prostate_disorder", "psoriasis_eczema", "ra", "psychosis_bipolar",
  "skin_ulcer", "sleep_disturbance", "social_vulnerability",
  "thyroid_disease", "urinary_incontinence", "visual_impairment",
  "weight_loss_anorexia"
)

missing_history <- setdiff(history_variables, names(df))
if (length(missing_history) > 0) {
  stop(
    "Required full-factor variables are missing: ",
    paste(missing_history, collapse = ", ")
  )
}

df <- df |>
  mutate(across(all_of(history_variables), as_history_flag)) |>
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
    )
  )


# =====================================================================
# DISPLAY SPECIFICATION
# =====================================================================
factor_spec <- tribble(
  ~section, ~display_order, ~variable, ~label, ~level, ~level_label, ~reference,
  "Patient characteristics", 1, "imd_quintile", "Index of Multiple Deprivation", "5 (least deprived)", "5, least deprived", TRUE,
  "Patient characteristics", 2, "imd_quintile", "Index of Multiple Deprivation", "4", "4", FALSE,
  "Patient characteristics", 3, "imd_quintile", "Index of Multiple Deprivation", "3", "3", FALSE,
  "Patient characteristics", 4, "imd_quintile", "Index of Multiple Deprivation", "2", "2", FALSE,
  "Patient characteristics", 5, "imd_quintile", "Index of Multiple Deprivation", "1 (most deprived)", "1, most deprived", FALSE,
  "Patient characteristics", 6, "ethnicity6", "Ethnicity", "White", "White", TRUE,
  "Patient characteristics", 7, "ethnicity6", "Ethnicity", "Asian or Asian British", "Asian or Asian British", FALSE,
  "Patient characteristics", 8, "ethnicity6", "Ethnicity", "Black or Black British", "Black or Black British", FALSE,
  "Patient characteristics", 9, "ethnicity6", "Ethnicity", "Chinese or Other Ethnic Groups", "Chinese or other ethnic groups", FALSE,
  "Patient characteristics", 10, "ethnicity6", "Ethnicity", "Mixed", "Mixed", FALSE,
  "Patient characteristics", 11, "ethnicity6", "Ethnicity", "Missing", "Missing", FALSE,
  "Patient characteristics", 12, "frailty", "Frailty", "none", "None", TRUE,
  "Patient characteristics", 13, "frailty", "Frailty", "mild", "Mild", FALSE,
  "Patient characteristics", 14, "frailty", "Frailty", "moderate", "Moderate", FALSE,
  "Patient characteristics", 15, "frailty", "Frailty", "severe", "Severe", FALSE,
  "Patient characteristics", 16, "bmi_category", "Body-mass index", "Normal", "Normal", TRUE,
  "Patient characteristics", 17, "bmi_category", "Body-mass index", "Underweight", "Underweight", FALSE,
  "Patient characteristics", 18, "bmi_category", "Body-mass index", "25 to <35", "25 to <35 kg/m2", FALSE,
  "Patient characteristics", 19, "bmi_category", "Body-mass index", "35 to <40", "35 to <40 kg/m2", FALSE,
  "Patient characteristics", 20, "bmi_category", "Body-mass index", "40 or more", "40 kg/m2 or more", FALSE,
  "Patient characteristics", 21, "bmi_category", "Body-mass index", "Missing", "Missing", FALSE,
  "Patient characteristics", 22, "smoking_status", "Smoking", "N", "Never", TRUE,
  "Patient characteristics", 23, "smoking_status", "Smoking", "E", "Former", FALSE,
  "Patient characteristics", 24, "smoking_status", "Smoking", "S", "Current", FALSE,
  "Patient characteristics", 25, "smoking_status", "Smoking", "M", "Missing", FALSE,
  "Patient characteristics", 26, "abx_prior_year_cat", "Prior-year antibiotic courses", "0", "0", TRUE,
  "Patient characteristics", 27, "abx_prior_year_cat", "Prior-year antibiotic courses", "1", "1", FALSE,
  "Patient characteristics", 28, "abx_prior_year_cat", "Prior-year antibiotic courses", "2-3", "2-3", FALSE,
  "Patient characteristics", 29, "abx_prior_year_cat", "Prior-year antibiotic courses", "4+", "4 or more", FALSE,
  "Patient characteristics", 30, "multimorbidity_band", "Number of long-term conditions", "0", "0", TRUE,
  "Patient characteristics", 31, "multimorbidity_band", "Number of long-term conditions", "1", "1", FALSE,
  "Patient characteristics", 32, "multimorbidity_band", "Number of long-term conditions", "2", "2", FALSE,
  "Patient characteristics", 33, "multimorbidity_band", "Number of long-term conditions", "3+", "3 or more", FALSE
)

binary_spec <- tribble(
  ~section, ~display_order, ~variable, ~label, ~comparison,
  "Patient characteristics", 34, "abx_6w", "Antibiotics within 6 weeks", "Recorded vs none",
  "Patient characteristics", 35, "care_home", "Care-home residence", "Recorded vs not recorded",
  "Patient characteristics", 36, "covid_6w", "Peri-index COVID-19", "Recorded vs not recorded",
  "Clinical history", 101, "activity_limitation", "Activity limitations", "Recorded vs no recorded history",
  "Clinical history", 102, "alcohol_problems", "Alcohol problems", "Recorded vs no recorded history",
  "Clinical history", 103, "anaemia", "Anaemia", "Recorded vs no recorded history",
  "Clinical history", 104, "anorexia_bulimia", "Anorexia or bulimia", "Recorded vs no recorded history",
  "Clinical history", 105, "anxiety", "Anxiety", "Recorded vs no recorded history",
  "Clinical history", 106, "arthritis", "Arthritis", "Recorded vs no recorded history",
  "Clinical history", 107, "asthma", "Asthma", "Recorded vs no recorded history",
  "Clinical history", 108, "atrial_fibrillation", "Atrial fibrillation", "Recorded vs no recorded history",
  "Clinical history", 109, "autoimmune_disease_full", "Autoimmune disease", "Recorded vs no recorded history",
  "Clinical history", 110, "cancer", "Cancer", "Recorded vs no recorded history",
  "Clinical history", 111, "stroke_tia", "Cerebrovascular disease", "Recorded vs no recorded history",
  "Clinical history", 112, "ckd35", "Chronic kidney disease", "Recorded vs no recorded history",
  "Clinical history", 113, "cld", "Chronic liver disease or viral hepatitis", "Recorded vs no recorded history",
  "Clinical history", 114, "chronic_sinusitis", "Chronic sinusitis", "Recorded vs no recorded history",
  "Clinical history", 115, "connective_tissue_disorder", "Connective tissue disorder", "Recorded vs no recorded history",
  "Clinical history", 116, "copd", "COPD", "Recorded vs no recorded history",
  "Clinical history", 117, "dementia", "Dementia", "Recorded vs no recorded history",
  "Clinical history", 118, "depression", "Depression", "Recorded vs no recorded history",
  "Clinical history", 119, "diabetes", "Diabetes", "Recorded vs no recorded history",
  "Clinical history", 120, "diverticular_disease", "Diverticular disease", "Recorded vs no recorded history",
  "Clinical history", 121, "dizziness", "Dizziness", "Recorded vs no recorded history",
  "Clinical history", 122, "dvt", "Deep-vein thrombosis", "Recorded vs no recorded history",
  "Clinical history", 123, "dyspnoea", "Dyspnoea", "Recorded vs no recorded history",
  "Clinical history", 124, "epilepsy", "Epilepsy", "Recorded vs no recorded history",
  "Clinical history", 125, "falls", "Falls", "Recorded vs no recorded history",
  "Clinical history", 126, "foot_problems", "Foot problems", "Recorded vs no recorded history",
  "Clinical history", 127, "fragility_fracture", "Fragility fracture", "Recorded vs no recorded history",
  "Clinical history", 128, "hearing_loss", "Hearing impairment", "Recorded vs no recorded history",
  "Clinical history", 129, "heart_failure", "Heart failure", "Recorded vs no recorded history",
  "Clinical history", 130, "heart_valve_disease", "Heart valve disease", "Recorded vs no recorded history",
  "Clinical history", 131, "hemiplegia", "Hemiplegia", "Recorded vs no recorded history",
  "Clinical history", 132, "hiv", "HIV", "Recorded vs no recorded history",
  "Clinical history", 133, "housebound", "Housebound", "Recorded vs no recorded history",
  "Clinical history", 134, "hyperlipidaemia", "Hyperlipidaemia", "Recorded vs no recorded history",
  "Clinical history", 135, "hypertension", "Hypertension", "Recorded vs no recorded history",
  "Clinical history", 136, "hypotension_syncope", "Hypotension or syncope", "Recorded vs no recorded history",
  "Clinical history", 137, "immunosuppression_dx", "Immunodeficiency disorder", "Recorded vs no recorded history",
  "Clinical history", 138, "ibd", "Inflammatory bowel disease", "Recorded vs no recorded history",
  "Clinical history", 139, "ibs", "Irritable bowel syndrome", "Recorded vs no recorded history",
  "Clinical history", 140, "chd", "Ischaemic heart disease", "Recorded vs no recorded history",
  "Clinical history", 141, "learning_disability", "Learning disability", "Recorded vs no recorded history",
  "Clinical history", 142, "memory_cognitive_problems", "Memory or cognitive problems", "Recorded vs no recorded history",
  "Clinical history", 143, "mobility_transfer_problems", "Mobility or transfer problems", "Recorded vs no recorded history",
  "Clinical history", 144, "multiple_sclerosis", "Multiple sclerosis", "Recorded vs no recorded history",
  "Clinical history", 145, "osteoporosis", "Osteoporosis", "Recorded vs no recorded history",
  "Clinical history", 146, "pancreatitis", "Pancreatitis", "Recorded vs no recorded history",
  "Clinical history", 147, "parkinsons", "Parkinson disease", "Recorded vs no recorded history",
  "Clinical history", 148, "peptic_ulcer", "Peptic ulcer disease", "Recorded vs no recorded history",
  "Clinical history", 149, "pad", "Peripheral arterial disease", "Recorded vs no recorded history",
  "Clinical history", 150, "prostate_disorder", "Prostate disorders", "Recorded vs no recorded history",
  "Clinical history", 151, "psoriasis_eczema", "Psoriasis or eczema", "Recorded vs no recorded history",
  "Clinical history", 152, "ra_connective_tissue", "Rheumatoid arthritis or connective tissue disorder", "Recorded vs no recorded history",
  "Clinical history", 153, "psychosis_bipolar", "Schizophrenia or bipolar disorder", "Recorded vs no recorded history",
  "Clinical history", 154, "skin_ulcer", "Skin ulcer", "Recorded vs no recorded history",
  "Clinical history", 155, "sleep_disturbance", "Sleep disturbance", "Recorded vs no recorded history",
  "Clinical history", 156, "social_vulnerability", "Social vulnerability", "Recorded vs no recorded history",
  "Clinical history", 157, "thyroid_disease_full", "Thyroid disease", "Recorded vs no recorded history",
  "Clinical history", 158, "urinary_incontinence", "Urinary incontinence", "Recorded vs no recorded history",
  "Clinical history", 159, "visual_impairment", "Visual impairment", "Recorded vs no recorded history",
  "Clinical history", 160, "weight_loss_anorexia", "Weight loss or anorexia", "Recorded vs no recorded history"
)


# =====================================================================
# FIT CATEGORICAL CHARACTERISTICS
# =====================================================================
fit_factor <- function(variable_spec, data_frame) {
  variable <- variable_spec$variable[[1]]
  requested_levels <- variable_spec$level
  data <- data_frame |>
    filter(!is.na(case), !is.na(set_id), !is.na(.data[[variable]])) |>
    mutate(risk = factor(as.character(.data[[variable]]), levels = requested_levels))

  reference_level <- variable_spec$level[variable_spec$reference][[1]]
  estimates <- tibble(
    level = character(),
    or = double(),
    ci_low = double(),
    ci_high = double(),
    p_value = double()
  )

  if (nrow(data) > 0 && reference_level %in% as.character(data$risk)) {
    model_data <- data |>
      filter(!is.na(risk)) |>
      mutate(risk = relevel(droplevels(risk), ref = reference_level))

    if (n_distinct(model_data$risk) > 1) {
      estimates <- safe_tidy_clogit(
        case ~ risk + strata(set_id),
        model_data
      ) |>
        filter(str_starts(term, "risk")) |>
        transmute(
          level = str_remove(term, "^risk"),
          or = estimate,
          ci_low = conf.low,
          ci_high = conf.high,
          p_value = p.value
        )
    }
  }

  variable_spec |>
    left_join(estimates, by = "level") |>
    rowwise() |>
    mutate(
      reference_case_n = cell_n(data, variable, reference_level, 1),
      reference_control_n = cell_n(data, variable, reference_level, 0),
      level_case_n = cell_n(data, variable, level, 1),
      level_control_n = cell_n(data, variable, level, 0),
      sparse = any(c(
        reference_case_n, reference_control_n,
        level_case_n, level_control_n
      ) <= 7),
      or = if_else(reference & !sparse, 1, if_else(sparse, NA_real_, or)),
      ci_low = if_else(reference | sparse, NA_real_, ci_low),
      ci_high = if_else(reference | sparse, NA_real_, ci_high),
      p_value = if_else(reference | sparse, NA_real_, p_value),
      status = case_when(
        sparse ~ "suppressed",
        reference ~ "reference",
        is.na(or) ~ "not_estimable",
        TRUE ~ "estimated"
      ),
      comparison = if_else(reference, "Reference", paste0(level_label, " vs ", variable_spec$level_label[variable_spec$reference][[1]]))
    ) |>
    ungroup() |>
    select(
      section, display_order, variable, label, raw_level = level,
      level = level_label,
      comparison, reference, or, ci_low, ci_high, p_value, status
    )
}

# =====================================================================
# FIT BINARY CHARACTERISTICS
# =====================================================================
fit_binary <- function(
  section, display_order, variable, label, comparison, data_frame
) {
  data <- data_frame |>
    filter(!is.na(case), !is.na(set_id), !is.na(.data[[variable]])) |>
    transmute(case, set_id, risk = as_history_flag(.data[[variable]]))

  counts <- table(
    factor(data$case, levels = c(0, 1)),
    factor(data$risk, levels = c(FALSE, TRUE))
  )
  sparse <- any(counts <= 7)

  estimate <- tibble()
  if (!sparse && nrow(data) > 0 && n_distinct(data$risk) > 1) {
    estimate <- safe_tidy_clogit(
      case ~ risk + strata(set_id),
      data
    ) |>
      filter(term == "riskTRUE") |>
      transmute(
        or = estimate,
        ci_low = conf.low,
        ci_high = conf.high,
        p_value = p.value
      )
  }

  if (nrow(estimate) == 0) {
    estimate <- tibble(
      or = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_,
      p_value = NA_real_
    )
  }

  tibble(
    section = section,
    display_order = display_order,
    variable = variable,
    label = label,
    raw_level = "TRUE",
    level = "Present",
    comparison = comparison,
    reference = FALSE,
    or = if_else(sparse, NA_real_, estimate$or),
    ci_low = if_else(sparse, NA_real_, estimate$ci_low),
    ci_high = if_else(sparse, NA_real_, estimate$ci_high),
    p_value = if_else(sparse, NA_real_, estimate$p_value),
    status = case_when(
      sparse ~ "suppressed",
      is.na(or) ~ "not_estimable",
      TRUE ~ "estimated"
    )
  )
}

# =====================================================================
# RELEASE TABLE
# =====================================================================
cohorts <- list(
  all = df,
  CA = df |> filter(case_acquisition == "CA"),
  HA = df |> filter(case_acquisition == "HA")
)

fit_cohort <- function(data_frame, cohort_name) {
  factor_results <- factor_spec |>
    group_split(variable) |>
    map_dfr(~ fit_factor(.x, data_frame))

  binary_results <- pmap_dfr(
    binary_spec,
    ~ fit_binary(..1, ..2, ..3, ..4, ..5, data_frame)
  )

  bind_rows(factor_results, binary_results) |>
    arrange(display_order) |>
    mutate(
      cohort = cohort_name,
      model = "crude_matched",
      outcome = "resistance-coded BSI versus no recorded BSI",
      across(c(or, ci_low, ci_high), ~ round(.x, 3)),
      p_value = signif(p_value, 3)
    ) |>
    select(
      cohort, model, outcome, section, display_order, variable, label,
      raw_level, level, comparison, reference, or, ci_low, ci_high,
      p_value, status
    )
}

results <- imap_dfr(cohorts, fit_cohort)

write_csv(results, OUTPUT_CSV, na = "")
message(
  "Saved ", OUTPUT_CSV, " with ", nrow(results),
  " display rows. Estimates suppressed where any contributing cell was 1-7."
)
