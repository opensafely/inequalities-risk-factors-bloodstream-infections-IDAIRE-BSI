######################################################################
# IDAIRE-BSI: full matched baseline table
#
# Reports the established matched case and control cohorts for all, CA,
# and HA BSI. Counts are rounded to the nearest 5 and cells of 1 to 7
# are suppressed. The factor layout is read from the full forest output
# so the baseline and forest use identical definitions.
######################################################################

suppressPackageStartupMessages({
  library(tidyverse)
})


MATCHED_CSV <- "output/matched/matched_combined_round3.csv.gz"
CASES_CSV <- "output/dataset.csv.gz"
CONTROLS_CSV <- "output/dataset_controls_inherited.csv.gz"
CASE_EXTRA_CSV <- "output/full_factors/cases.csv.gz"
CONTROL_EXTRA_CSV <- "output/full_factors/controls.csv.gz"
SPEC_CSV <- "output/tables/full_risk_factor_or_table.csv"
OUTPUT_CSV <- "output/release/baseline_full.csv"

dir.create(dirname(OUTPUT_CSV), recursive = TRUE, showWarnings = FALSE)

as_case <- function(x) {
  as.integer(tolower(as.character(x)) %in% c("1", "true", "t"))
}

as_flag <- function(x) {
  tolower(as.character(x)) %in% c("1", "true", "t")
}

round5 <- function(x) round(x / 5) * 5
sdc_n <- function(x) if_else(x > 0 & x <= 7, NA_real_, round5(x))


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

case_acquisition <- df %>%
  filter(case == 1) %>%
  distinct(set_id, case_acquisition = bsi_acquisition)
df <- df %>%
  select(-any_of("case_acquisition")) %>%
  left_join(case_acquisition, by = "set_id")

spec <- read_csv(SPEC_CSV, show_col_types = FALSE) %>%
  distinct(
    section, display_order, variable, label, raw_level, level, reference
  )

binary_variables <- spec %>%
  filter(raw_level == "TRUE") %>%
  pull(variable) %>%
  unique()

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
    sex_display = case_when(
      tolower(as.character(sex)) == "female" ~ "Female",
      tolower(as.character(sex)) == "male" ~ "Male",
      TRUE ~ "Unknown"
    ),
    age_group = case_when(
      age < 18 ~ "0-17",
      age < 30 ~ "18-29",
      age < 40 ~ "30-39",
      age < 50 ~ "40-49",
      age < 60 ~ "50-59",
      age < 70 ~ "60-69",
      age < 80 ~ "70-79",
      age >= 80 ~ "80+",
      TRUE ~ "Missing"
    ),
    imd_unknown = is.na(imd_quintile) |
      tolower(as.character(imd_quintile)) == "unknown",
    bmi_not_applicable_under18 = !is.na(age) & age < 18,
    region_baseline = coalesce(na_if(as.character(region), ""), "Unknown"),
    rural_urban_baseline = coalesce(
      na_if(as.character(rural_urban), ""), "Unknown"
    ),
    study_period = case_when(
      index_date < as.Date("2020-03-01") ~ "Before March 2020",
      index_date < as.Date("2022-01-01") ~ "March 2020 to December 2021",
      TRUE ~ "January 2022 onwards"
    )
  )

core_spec <- tribble(
  ~section, ~display_order, ~variable, ~label, ~raw_level, ~level, ~reference,
  "Matching and core characteristics", -109, "sex_display", "Sex", "Female", "Female", FALSE,
  "Matching and core characteristics", -108, "sex_display", "Sex", "Male", "Male", FALSE,
  "Matching and core characteristics", -99, "age_group", "Age group", "0-17", "0-17 years", FALSE,
  "Matching and core characteristics", -98, "age_group", "Age group", "18-29", "18-29 years", FALSE,
  "Matching and core characteristics", -97, "age_group", "Age group", "30-39", "30-39 years", FALSE,
  "Matching and core characteristics", -96, "age_group", "Age group", "40-49", "40-49 years", FALSE,
  "Matching and core characteristics", -95, "age_group", "Age group", "50-59", "50-59 years", FALSE,
  "Matching and core characteristics", -94, "age_group", "Age group", "60-69", "60-69 years", FALSE,
  "Matching and core characteristics", -93, "age_group", "Age group", "70-79", "70-79 years", FALSE,
  "Matching and core characteristics", -92, "age_group", "Age group", "80+", "80 years or older", FALSE,
  "Matching and core characteristics", -49, "rural_urban_baseline", "Rural or urban residence", "Urban", "Urban", FALSE,
  "Matching and core characteristics", -48, "rural_urban_baseline", "Rural or urban residence", "Rural", "Rural", FALSE,
  "Matching and core characteristics", -47, "rural_urban_baseline", "Rural or urban residence", "Unknown", "Unknown", FALSE,
  "Matching and core characteristics", -39, "study_period", "Study period", "Before March 2020", "Before March 2020", FALSE,
  "Matching and core characteristics", -38, "study_period", "Study period", "March 2020 to December 2021", "March 2020 to December 2021", FALSE,
  "Matching and core characteristics", -37, "study_period", "Study period", "January 2022 onwards", "January 2022 onwards", FALSE,
  "Patient characteristics", 6, "imd_unknown", "Index of Multiple Deprivation", "TRUE", "Unknown", FALSE,
  "Patient characteristics", 15, "bmi_not_applicable_under18", "Body-mass index", "TRUE", "Not applicable, age under 18 years", FALSE
)

region_values <- sort(unique(df$region_baseline))
region_spec <- tibble(
  section = "Matching and core characteristics",
  display_order = -79 + seq_along(region_values),
  variable = "region_baseline",
  label = "Region",
  raw_level = region_values,
  level = region_values,
  reference = FALSE
)

baseline_spec <- bind_rows(core_spec, region_spec, spec)

missing_variables <- setdiff(unique(baseline_spec$variable), names(df))
if (length(missing_variables) > 0) {
  stop("Missing baseline variables: ", paste(missing_variables, collapse = ", "))
}


cohorts <- list(
  all = df,
  CA = df %>% filter(case_acquisition == "CA"),
  HA = df %>% filter(case_acquisition == "HA")
)

count_one <- function(data, spec_row, group_value) {
  d <- data %>% filter(case == group_value)
  variable <- spec_row$variable[[1]]
  raw_level <- spec_row$raw_level[[1]]
  denominator_exact <- nrow(d)
  if (raw_level == "TRUE") {
    count_exact <- sum(as_flag(d[[variable]]), na.rm = TRUE)
  } else {
    count_exact <- sum(
      as.character(d[[variable]]) == raw_level,
      na.rm = TRUE
    )
  }
  sparse <- (count_exact > 0 & count_exact <= 7) |
    (denominator_exact > 0 & denominator_exact <= 7)
  released_n <- sdc_n(count_exact)
  released_denominator <- sdc_n(denominator_exact)
  released_percent <- if (
    sparse || is.na(released_n) || is.na(released_denominator) ||
      released_denominator == 0
  ) {
    NA_real_
  } else {
    round(100 * released_n / released_denominator, 1)
  }

  spec_row %>%
    transmute(
      record_type = "categorical",
      section,
      display_order,
      variable,
      label,
      level,
      group = if_else(group_value == 1, "case", "control"),
      n = released_n,
      denominator = released_denominator,
      percent = released_percent,
      median = NA_real_,
      q1 = NA_real_,
      q3 = NA_real_,
      status = if_else(sparse, "suppressed", "reported")
    )
}

summarise_cohort <- function(data, cohort_name) {
  categorical <- map_dfr(c(1L, 0L), function(group_value) {
    map_dfr(
      seq_len(nrow(baseline_spec)),
      ~ count_one(data, baseline_spec[.x, ], group_value)
    )
  })

  continuous <- map_dfr(c(1L, 0L), function(group_value) {
    d <- data %>% filter(case == group_value)
    tibble(
      record_type = "continuous",
      section = "Patient characteristics",
      display_order = -110,
      variable = "age",
      label = "Age at index date",
      level = "Median (IQR)",
      group = if_else(group_value == 1L, "case", "control"),
      n = sdc_n(sum(!is.na(d$age))),
      denominator = sdc_n(nrow(d)),
      percent = NA_real_,
      median = median(d$age, na.rm = TRUE),
      q1 = unname(quantile(d$age, 0.25, na.rm = TRUE)),
      q3 = unname(quantile(d$age, 0.75, na.rm = TRUE)),
      status = "reported"
    )
  })

  bind_rows(continuous, categorical) %>%
    mutate(cohort = cohort_name, .before = 1)
}

imap_dfr(cohorts, summarise_cohort) %>%
  arrange(cohort, group, display_order, variable, level) %>%
  write_csv(OUTPUT_CSV, na = "")

cat("Wrote", OUTPUT_CSV, "\n")
