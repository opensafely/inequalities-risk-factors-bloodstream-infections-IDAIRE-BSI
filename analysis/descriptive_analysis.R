######################################################################
# IDAIRE-BSI Study — Descriptive Analysis
#
# Produces:
#   Tables:
#     - table1_overall.csv          (Table 1: demographics + comorbidities)
#     - table1_by_period.csv        (Table 1 stratified by COVID period)
#     - table_mortality.csv         (Mortality summary)
#     - table_sepsis_primary_dx.csv (Primary ICD-10 diagnosis frequency
#                                     among resistant BSI cases)
#     - table_covid_status.csv      (COVID-19 status summary)
#
#   Figures:
#     - fig_cases_by_year.png       (Annual trend)
#     - fig_cases_by_year_month.png (Monthly trend)
#     - fig_age_distribution.png    (Age distribution)
#     - fig_comorbidity_prevalence.png (Comorbidity prevalence bar chart)
#     - fig_region_distribution.png (Regional distribution)
#     - fig_ethnicity_distribution.png (Ethnicity distribution)
#     - fig_imd_distribution.png    (IMD quintile distribution)
#     - fig_mortality_by_period.png (Mortality by COVID period)
#
# OpenSAFELY disclosure control:
#   - Counts rounded to nearest 5
#   - Cells with count ≤5 redacted as "[REDACTED]"
#   - Percentages calculated from rounded counts
######################################################################

library(tidyverse)

# =====================================================================
# SETUP
# =====================================================================

# Create output directories
dir.create("output/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)

# Read dataset
df <- read_csv(
  "output/dataset.csv.gz",
  col_types = cols(.default = col_character())
)

# Convert types
df <- df %>%
  mutate(
    across(c(age, multimorbidity_count, index_year, index_month),
           as.integer),
    # imd_quintile kept as character: values are "1 (most deprived)", "2", ..., "5 (least deprived)", "unknown"
    across(c(has_amr,
             copd, alcohol_problems, atrial_fibrillation, cancer,
             dementia, diabetes, epilepsy, heart_failure, ibs,
             psychosis_bipolar, anxiety_depression, chd, stroke_tia,
             connective_tissue_disorder, hearing_loss,
             hypertension, asthma,
             resp_disease, ckd35, cld,
             severe_mental_illness, cns_disease,
             immunosuppression_dx,
             chemotherapy, asplenia, severe_obesity, learning_disability,
             covid_sgss_before_bsi, covid_primary_care_before_bsi,
             covid_hospital_before_bsi, covid_any_before_bsi,
             covid_6w,
             abx_6w,
             care_home,
             housebound, pad, vte, organ_transplant, ibd, ra,
             parkinsons, hiv, osteoporosis, hypothyroidism,
             has_migration_code,
             has_english_proficiency_code,
             amr_u820_penicillin, amr_u821_methicillin, amr_u822_esbl,
             amr_u828_other_betalactam, amr_u829_betalactam_unspec,
             amr_u830_vancomycin, amr_u831_vanco_related,
             amr_u832_quinolones, amr_u837_multiple,
             amr_u838_other_single, amr_u839_unspec,
             death_within_30_days, death_within_90_days, death_within_365_days),
           ~ . == "True" | . == "TRUE" | . == "T"),
    across(c(index_date, sepsis_admission_date,
             sepsis_discharge_date,
             date_of_death, ons_date_of_death,
             first_covid_sgss_date, first_covid_primary_care_date,
             first_covid_hospital_date),
           as.Date)
  )

cat("Dataset loaded:", nrow(df), "patients\n")
cat("  All BSI:", nrow(df), "\n")
cat("  Resistant (has_amr):", sum(df$has_amr, na.rm = TRUE), "\n")

# Analytic study window (2017-06-01 to 2025-06-30): 2017 onboarding ramp +
# 2025 HES lag are artefacts; restrict at analysis layer (extraction not re-run).
win_pre <- nrow(df)
df <- df %>% filter(as.Date(index_date) >= as.Date("2017-06-01"), as.Date(index_date) <= as.Date("2025-06-30"))
cat("Study-window restriction (2017-06 to 2025-06):", nrow(df), "of", win_pre, "kept.\n")


# =====================================================================
# DISCLOSURE CONTROL FUNCTIONS
# OpenSAFELY SDC rules: https://docs.opensafely.org/outputs/sdc/
#   - All counts rounded to nearest 5
#   - Counts where original value is 1-7 redacted
#   - True zeros (original = 0) preserved
#   - Percentages calculated from rounded counts
#   - Totals = sum of rounded individual values
# =====================================================================

round5 <- function(x) {
  # Round to nearest 5
  round(x / 5) * 5
}

# Apply SDC: round to 5, redact if original 1-7, preserve true zeros
sdc_count <- function(n) {
  rounded <- round5(n)
  ifelse(n > 0 & n <= 7, NA_real_, rounded)
}

# Format a single count with percentage, applying rounding and redaction
format_count_pct <- function(count, total) {
  # Redact if original count is 1-7 (OpenSAFELY threshold)
  if (is.na(count) | (count > 0 & count <= 7)) {
    return("[REDACTED]")
  }
  n_r <- round5(count)
  total_r <- round5(total)
  if (total_r == 0) return("[REDACTED]")
  pct <- round(100 * n_r / total_r, 1)
  paste0(n_r, " (", pct, "%)")
}

# Vectorised version (handles empty data gracefully)
v_format_count_pct <- function(counts, total) {
  if (length(counts) == 0) return(character(0))
  as.character(mapply(format_count_pct, counts, total))
}


# =====================================================================
# HELPER: Summarise a categorical variable
# =====================================================================

summarise_categorical <- function(data, var, var_label) {
  total_n <- nrow(data)
  # Coerce missing-like values to a single explicit "Unknown" level so
  # Table 1 shows a row for them. Step 1 / model code is unaffected —
  # it reads the raw NA values from the dataset and uses complete-case
  # analysis automatically (clogit drops rows with any predictor NA).
  data %>%
    mutate(!!sym(var) := dplyr::case_when(
      is.na(.data[[var]])                        ~ "Unknown",
      as.character(.data[[var]]) == ""           ~ "Unknown",
      as.character(.data[[var]]) == "NA"         ~ "Unknown",
      tolower(as.character(.data[[var]])) == "missing"  ~ "Unknown",
      tolower(as.character(.data[[var]])) == "unknown"  ~ "Unknown",
      TRUE                                       ~ as.character(.data[[var]])
    )) %>%
    count(!!sym(var)) %>%
    mutate(
      value = v_format_count_pct(n, total_n),
      variable = var_label,
      level = as.character(!!sym(var))
    ) %>%
    select(variable, level, value)
}

# Summarise a binary (TRUE/FALSE) variable
summarise_binary <- function(data, var, var_label) {
  total_n <- nrow(data)
  n_true <- sum(data[[var]], na.rm = TRUE)
  tibble(
    variable = var_label,
    level = "Yes",
    value = format_count_pct(n_true, total_n)
  )
}


# =====================================================================
# TABLE 1: OVERALL
# =====================================================================

cat("Generating Table 1...\n")

total_n <- nrow(df)

# --- Demographics ---
# Age summary
age_summary <- tibble(
  variable = "Age at BSI",
  level = paste0("Median (IQR): ", median(df$age, na.rm = TRUE),
                 " (", quantile(df$age, 0.25, na.rm = TRUE), "-",
                 quantile(df$age, 0.75, na.rm = TRUE), ")"),
  value = as.character(round5(total_n))
)

age_band_tbl <- summarise_categorical(df, "age_band", "Age band")
sex_tbl <- summarise_categorical(df, "sex", "Sex")
imd_tbl <- summarise_categorical(df, "imd_quintile", "IMD quintile")
region_tbl <- summarise_categorical(df, "region", "Region")
ethnicity_tbl <- summarise_categorical(df, "ethnicity6", "Ethnicity (6 groups)")
smoking_tbl <- summarise_categorical(df, "smoking_status", "Smoking status")
frailty_tbl <- summarise_categorical(df, "frailty", "Frailty")
rural_urban_tbl <- summarise_categorical(df, "rural_urban", "Rural/urban")
period_tbl <- summarise_categorical(df, "period", "COVID period")
acquisition_tbl <- summarise_categorical(df, "bsi_acquisition",
                                         "BSI acquisition (UKHSA: HOHA/COHA/COCA)")
acquisition_basis_tbl <- summarise_categorical(df, "bsi_acquisition_basis",
                                               "BSI acquisition basis (audit)")
acquisition_proxy_tbl <- summarise_categorical(
  df, "bsi_acquisition_proxy",
  "BSI acquisition (sensitivity, admission_method-based)"
)

# --- Binary variables ---
binary_vars <- tribble(
  ~var,                          ~label,
  "copd",                        "COPD",
  "alcohol_problems",            "Alcohol problems",
  "atrial_fibrillation",         "Atrial fibrillation",
  "cancer",                      "Cancer",
  "dementia",                    "Dementia",
  "diabetes",                    "Diabetes",
  "epilepsy",                    "Epilepsy",
  "heart_failure",               "Heart failure",
  "ibs",                         "Irritable bowel syndrome",
  "psychosis_bipolar",           "Psychosis/bipolar",
  "anxiety_depression",          "Anxiety/depression",
  "chd",                         "Coronary heart disease",
  "stroke_tia",                  "Stroke/TIA",
  "connective_tissue_disorder",  "Connective tissue disorder",
  "hearing_loss",                "Hearing loss",
  "hypertension",                "Hypertension",
  "asthma",                      "Asthma",
  "resp_disease",                "Respiratory disease (PRIMIS)",
  "ckd35",                       "CKD stage 3-5 (PRIMIS)",
  "cld",                         "Chronic liver disease",
  "severe_mental_illness",       "Severe mental illness",
  "cns_disease",                 "CNS disease",
  "immunosuppression_dx",        "Immunosuppression (diagnosis)",
  "chemotherapy",                "Chemotherapy",
  "asplenia",                    "Asplenia",
  "severe_obesity",              "Severe obesity",
  "learning_disability",         "Learning disability",
  "has_migration_code",          "Migration code recorded",
  "has_english_proficiency_code","English proficiency code",
  "covid_any_before_bsi",        "Any COVID-19 before BSI",
  "covid_sgss_before_bsi",       "SGSS positive test before BSI",
  "covid_primary_care_before_bsi","COVID primary care code before BSI",
  "covid_hospital_before_bsi",   "COVID hospital code before BSI",
  "covid_6w",                    "COVID-19 within 6 weeks of BSI",
  "abx_6w",                     "Antibiotic in past 6 weeks",
  "care_home",                   "Care home resident",
  "housebound",                  "Housebound",
  "pad",                         "Peripheral arterial disease",
  "vte",                         "Venous thromboembolism",
  "organ_transplant",            "Organ transplant",
  "ibd",                         "Inflammatory bowel disease",
  "ra",                          "Rheumatoid arthritis",
  "parkinsons",                  "Parkinson's disease",
  "hiv",                         "HIV/AIDS",
  "osteoporosis",                "Osteoporosis",
  "hypothyroidism",              "Hypothyroidism",
  "death_within_30_days",        "30-day mortality",
  "death_within_90_days",        "90-day mortality",
  "death_within_365_days",       "365-day mortality",
)

binary_tbl <- binary_vars %>%
  pmap_dfr(function(var, label) {
    summarise_binary(df, var, label)
  })

# Multimorbidity
mm_summary <- tibble(
  variable = "Multimorbidity count",
  level = paste0("Median (IQR): ",
                 median(df$multimorbidity_count, na.rm = TRUE),
                 " (", quantile(df$multimorbidity_count, 0.25, na.rm = TRUE), "-",
                 quantile(df$multimorbidity_count, 0.75, na.rm = TRUE), ")"),
  value = as.character(round5(total_n))
)
mm_band_tbl <- summarise_categorical(df, "multimorbidity_band", "Multimorbidity band")

# Antibiotic use in past year (categorical)
abx_year_tbl <- summarise_categorical(df, "abx_prior_year_cat", "Antibiotics in prior year")
abx_classes_6w_tbl <- summarise_categorical(df, "abx_classes_6w", "Antibiotic classes in past 6 weeks")
abx_classes_yr_tbl <- summarise_categorical(df, "abx_classes_prior_year", "Antibiotic classes in prior year")

# Combine Table 1
table1 <- bind_rows(
  tibble(variable = "Total N", level = "", value = as.character(round5(total_n))),
  age_summary,
  age_band_tbl,
  sex_tbl,
  ethnicity_tbl,
  imd_tbl,
  smoking_tbl,
  frailty_tbl,
  rural_urban_tbl,
  region_tbl,
  period_tbl,
  acquisition_tbl,
  acquisition_basis_tbl,
  acquisition_proxy_tbl,
  mm_summary,
  mm_band_tbl,
  binary_tbl,
  abx_year_tbl,
  abx_classes_6w_tbl,
  abx_classes_yr_tbl
)

write_csv(table1, "output/tables/table1_overall.csv")
cat("  Saved table1_overall.csv\n")


# =====================================================================
# TABLE 1 BY COVID PERIOD
# =====================================================================

cat("Generating Table 1 by COVID period...\n")

table1_by_period <- df %>%
  group_by(period) %>%
  group_map(~ {
    d <- .x
    p <- .y$period
    n <- nrow(d)

    demo <- bind_rows(
      tibble(variable = "N", level = "", value = as.character(round5(n))),
      tibble(variable = "Age median (IQR)", level = "",
             value = paste0(median(d$age, na.rm = TRUE), " (",
                            quantile(d$age, 0.25, na.rm = TRUE), "-",
                            quantile(d$age, 0.75, na.rm = TRUE), ")")),
      summarise_categorical(d, "sex", "Sex"),
      summarise_categorical(d, "ethnicity6", "Ethnicity"),
      summarise_categorical(d, "imd_quintile", "IMD quintile"),
      summarise_categorical(d, "frailty", "Frailty"),
      summarise_categorical(d, "abx_prior_year_cat", "Antibiotics in prior year"),
      summarise_categorical(d, "bsi_acquisition",
                            "BSI acquisition (UKHSA: HOHA/COHA/COCA)"),
      summarise_categorical(d, "bsi_acquisition_proxy",
                            "BSI acquisition (sensitivity)"),
    )

    # Key binary outcomes (extended for Round 3)
    key_binary <- c("has_amr",
                    "hypertension", "diabetes", "ckd35", "copd",
                    "heart_failure", "cancer", "dementia",
                    "abx_6w",
                    "care_home", "has_migration_code",
                    "covid_any_before_bsi", "covid_6w",
                    "death_within_30_days", "death_within_90_days",
                    "death_within_365_days")

    bin_rows <- map_dfr(key_binary, function(v) {
      summarise_binary(d, v, v)
    })

    bind_rows(demo, bin_rows) %>% mutate(period = p)
  }) %>%
  bind_rows()

write_csv(table1_by_period, "output/tables/table1_by_period.csv")
cat("  Saved table1_by_period.csv\n")


# =====================================================================
# TABLE: MORTALITY
# =====================================================================

cat("Generating mortality table...\n")

mortality_tbl <- df %>%
  group_by(period) %>%
  summarise(
    n_raw = n(),
    deaths_30d_raw = sum(death_within_30_days, na.rm = TRUE),
    deaths_90d_raw = sum(death_within_90_days, na.rm = TRUE),
    deaths_365d_raw = sum(death_within_365_days, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    n = sdc_count(n_raw),
    deaths_30d = sdc_count(deaths_30d_raw),
    deaths_90d = sdc_count(deaths_90d_raw),
    deaths_365d = sdc_count(deaths_365d_raw),
    pct_30d = ifelse(!is.na(deaths_30d) & !is.na(n) & n > 0,
                     round(100 * deaths_30d / n, 1), NA_real_),
    pct_90d = ifelse(!is.na(deaths_90d) & !is.na(n) & n > 0,
                     round(100 * deaths_90d / n, 1), NA_real_),
    pct_365d = ifelse(!is.na(deaths_365d) & !is.na(n) & n > 0,
                      round(100 * deaths_365d / n, 1), NA_real_)
  ) %>%
  select(-ends_with("_raw"))

write_csv(mortality_tbl, "output/tables/table_mortality.csv")
cat("  Saved table_mortality.csv\n")


# =====================================================================
# TABLE: PRIMARY ICD-10 DIAGNOSIS FREQUENCY (resistant cases only)
# =====================================================================
# Note: this tabulates the primary ICD-10 diagnosis of the resistant-
# BSI index admission, NOT the U82/U83 AMR subcode breakdown. The
# U82/U83 subcode breakdown is produced in a separate table once the
# dataset definition emits per-subcode flags (Round 3 scope).

cat("Generating primary-diagnosis table (resistant cases)...\n")

primary_dx_tbl <- df %>%
  filter(has_amr) %>%
  count(sepsis_primary_diagnosis) %>%
  mutate(
    n_raw = n,
    n = sdc_count(n_raw),
    pct = ifelse(!is.na(n), round(100 * n / round5(total_n), 1), NA_real_)
  ) %>%
  select(-n_raw) %>%
  arrange(desc(n))

write_csv(primary_dx_tbl, "output/tables/table_sepsis_primary_dx.csv")
cat("  Saved table_sepsis_primary_dx.csv\n")


# =====================================================================
# TABLE: AMR U82/U83 SUBCODE FREQUENCY (resistant cases only)
# =====================================================================

cat("Generating AMR U82/U83 subcode table...\n")

amr_subcode_vars <- tribble(
  ~var,                         ~code,   ~label,
  "amr_u820_penicillin",        "U82.0", "Penicillin",
  "amr_u821_methicillin",       "U82.1", "Methicillin",
  "amr_u822_esbl",              "U82.2", "Extended-spectrum betalactamase (ESBL)",
  "amr_u828_other_betalactam",  "U82.8", "Other betalactam antibiotics",
  "amr_u829_betalactam_unspec", "U82.9", "Betalactam, unspecified",
  "amr_u830_vancomycin",        "U83.0", "Vancomycin",
  "amr_u831_vanco_related",     "U83.1", "Other vancomycin-related",
  "amr_u832_quinolones",        "U83.2", "Quinolones",
  "amr_u837_multiple",          "U83.7", "Multiple antibiotics",
  "amr_u838_other_single",      "U83.8", "Other single specified antibiotic",
  "amr_u839_unspec",            "U83.9", "Unspecified",
)

resistant_df <- df %>% filter(has_amr)
n_resistant_raw <- nrow(resistant_df)
n_resistant <- round5(n_resistant_raw)

amr_subcode_tbl <- amr_subcode_vars %>%
  mutate(
    n_raw = map_int(var, ~ sum(resistant_df[[.x]], na.rm = TRUE)),
    n = sdc_count(n_raw),
    pct = ifelse(!is.na(n) & n_resistant > 0,
                 round(100 * n / n_resistant, 1),
                 NA_real_)
  ) %>%
  select(code, label, n, pct) %>%
  arrange(desc(n))

write_csv(amr_subcode_tbl, "output/tables/table_amr_subcodes.csv")
cat("  Saved table_amr_subcodes.csv\n")


# =====================================================================
# TABLE: COVID STATUS
# =====================================================================

cat("Generating COVID status table...\n")

covid_tbl <- df %>%
  group_by(period) %>%
  summarise(
    n_raw = n(),
    covid_any_raw = sum(covid_any_before_bsi, na.rm = TRUE),
    covid_sgss_raw = sum(covid_sgss_before_bsi, na.rm = TRUE),
    covid_gp_raw = sum(covid_primary_care_before_bsi, na.rm = TRUE),
    covid_hosp_raw = sum(covid_hospital_before_bsi, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    n = sdc_count(n_raw),
    covid_any = sdc_count(covid_any_raw),
    covid_sgss = sdc_count(covid_sgss_raw),
    covid_gp = sdc_count(covid_gp_raw),
    covid_hosp = sdc_count(covid_hosp_raw)
  ) %>%
  select(-ends_with("_raw"))

write_csv(covid_tbl, "output/tables/table_covid_status.csv")
cat("  Saved table_covid_status.csv\n")


# =====================================================================
# FIGURES
# =====================================================================

# Theme for all plots
theme_idaire <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 11, colour = "grey40"),
    axis.title = element_text(size = 11),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )


# --- Figure 1: Annual trend ---
cat("Generating figures...\n")

annual <- df %>%
  count(index_year) %>%
  mutate(n = sdc_count(n)) %>%
  filter(!is.na(n))

p1 <- ggplot(annual, aes(x = index_year, y = n)) +
  geom_col(fill = "#2c7fb8", width = 0.7) +
  geom_text(aes(label = n), vjust = -0.3, size = 3.5) +
  labs(
    title = "BSI Cases by Year",
    subtitle = "IDAIRE-BSI Study (2017-2025)",
    x = "Year", y = "Number of cases (rounded)"
  ) +
  scale_x_continuous(breaks = seq(2017, 2025)) +
  theme_idaire

ggsave("output/figures/fig_cases_by_year.png", p1,
       width = 10, height = 6, dpi = 300)


# --- Figure 2: Monthly trend ---
monthly_counts <- df %>%
  mutate(year_month = as.Date(paste0(index_year, "-",
                                      sprintf("%02d", index_month), "-01"))) %>%
  count(year_month) %>%
  mutate(n = sdc_count(n))

# Underlying data for output-check reviewer (same SDC as the figure)
write_csv(monthly_counts, "output/tables/data_cases_by_year_month.csv",
          na = "[REDACTED]")

monthly <- monthly_counts %>% filter(!is.na(n))

p2 <- ggplot(monthly, aes(x = year_month, y = n)) +
  geom_line(colour = "#2c7fb8", linewidth = 0.8) +
  geom_point(colour = "#2c7fb8", size = 1.5) +
  geom_vline(xintercept = as.Date("2020-03-01"),
             linetype = "dashed", colour = "red", alpha = 0.7) +
  geom_vline(xintercept = as.Date("2022-01-01"),
             linetype = "dashed", colour = "red", alpha = 0.7) +
  annotate("text", x = as.Date("2020-03-01"), y = max(monthly$n, na.rm = TRUE),
           label = "COVID start", hjust = -0.1, size = 3, colour = "red") +
  annotate("text", x = as.Date("2022-01-01"), y = max(monthly$n, na.rm = TRUE),
           label = "Post-COVID", hjust = -0.1, size = 3, colour = "red") +
  labs(
    title = "BSI Cases by Month",
    subtitle = "Dashed lines mark COVID period boundaries",
    x = "Month", y = "Number of cases (rounded)"
  ) +
  scale_x_date(date_breaks = "6 months", date_labels = "%b %Y") +
  theme_idaire +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("output/figures/fig_cases_by_year_month.png", p2,
       width = 12, height = 6, dpi = 300)


# --- Figure 3: Age distribution (SDC-compliant) ---
age_counts <- df %>%
  mutate(age_bin = cut(age, breaks = seq(0, 110, by = 5), right = FALSE,
                       labels = paste0(seq(0, 105, by = 5), "-", seq(4, 109, by = 5)))) %>%
  count(age_bin) %>%
  mutate(n = sdc_count(n))

# Underlying data for output-check reviewer (same SDC as the figure)
write_csv(age_counts, "output/tables/data_age_distribution.csv",
          na = "[REDACTED]")

age_binned <- age_counts %>% filter(!is.na(n))

p3 <- ggplot(age_binned, aes(x = age_bin, y = n)) +
  geom_col(fill = "#2c7fb8", alpha = 0.8) +
  labs(
    title = "Age Distribution of BSI Cases",
    subtitle = "Counts rounded to nearest 5; small cells redacted",
    x = "Age at BSI (years)", y = "Number of cases (rounded)"
  ) +
  theme_idaire +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("output/figures/fig_age_distribution.png", p3,
       width = 10, height = 6, dpi = 300)


# --- Figure 4: Comorbidity prevalence ---
comorbidity_vars <- c(
  "hypertension", "diabetes", "ckd35", "copd", "chd", "heart_failure",
  "atrial_fibrillation", "cancer", "anxiety_depression", "dementia",
  "asthma", "stroke_tia", "hearing_loss", "epilepsy",
  "psychosis_bipolar", "ibs", "connective_tissue_disorder",
  "alcohol_problems", "severe_obesity", "learning_disability"
)

comorbidity_labels <- c(
  "Hypertension", "Diabetes", "CKD stage 3-5", "COPD", "CHD", "Heart failure",
  "Atrial fibrillation", "Cancer", "Anxiety/depression", "Dementia",
  "Asthma", "Stroke/TIA", "Hearing loss", "Epilepsy",
  "Psychosis/bipolar", "IBS", "Connective tissue",
  "Alcohol problems", "Severe obesity", "Learning disability"
)

total_rounded <- round5(nrow(df))
comorb_prev_full <- tibble(
  condition = comorbidity_labels,
  variable  = comorbidity_vars,
  n_rounded = map_int(comorbidity_vars, ~ {
    n_true <- sum(df[[.x]], na.rm = TRUE)
    if (n_true > 0 & n_true <= 7) return(NA_integer_)
    as.integer(round5(n_true))
  }),
  total_rounded = total_rounded
) %>%
  mutate(prevalence = ifelse(is.na(n_rounded), NA_real_,
                             round(100 * n_rounded / total_rounded, 1)))

# Underlying CSV for fig_comorbidity_prevalence (figure-paired output).
write_csv(comorb_prev_full, "output/tables/data_comorbidity_prevalence.csv",
          na = "[REDACTED]")

comorb_prev <- comorb_prev_full %>%
  filter(!is.na(prevalence)) %>%
  arrange(desc(prevalence)) %>%
  mutate(condition = fct_reorder(condition, prevalence))

p4 <- ggplot(comorb_prev, aes(x = condition, y = prevalence)) +
  geom_col(fill = "#41b6c4") +
  geom_text(aes(label = paste0(prevalence, "%")), hjust = -0.1, size = 3) +
  coord_flip() +
  labs(
    title = "Comorbidity Prevalence in BSI Cases",
    x = "", y = "Prevalence (%)"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_idaire

ggsave("output/figures/fig_comorbidity_prevalence.png", p4,
       width = 10, height = 8, dpi = 300)


# --- Figure 5: Region distribution ---
region_counts <- df %>%
  count(region) %>%
  mutate(n = sdc_count(n))

# Underlying data for output-check reviewer (same SDC as the figure)
write_csv(region_counts, "output/tables/data_region_distribution.csv",
          na = "[REDACTED]")

region_data <- region_counts %>%
  filter(!is.na(n)) %>%
  mutate(region = fct_reorder(region, n))

p5 <- ggplot(region_data, aes(x = region, y = n)) +
  geom_col(fill = "#253494") +
  coord_flip() +
  labs(
    title = "BSI Cases by Region",
    x = "", y = "Number of cases (rounded)"
  ) +
  theme_idaire

ggsave("output/figures/fig_region_distribution.png", p5,
       width = 9, height = 6, dpi = 300)


# --- Figure 6: Ethnicity distribution ---
eth_counts <- df %>%
  filter(!is.na(ethnicity6) & ethnicity6 != "Missing") %>%
  count(ethnicity6) %>%
  mutate(n = sdc_count(n))

# Underlying data for output-check reviewer (same SDC as the figure)
write_csv(eth_counts, "output/tables/data_ethnicity_distribution.csv",
          na = "[REDACTED]")

eth_data <- eth_counts %>%
  filter(!is.na(n)) %>%
  mutate(ethnicity6 = fct_reorder(ethnicity6, n))

p6 <- ggplot(eth_data, aes(x = ethnicity6, y = n)) +
  geom_col(fill = "#7fcdbb") +
  coord_flip() +
  labs(
    title = "BSI Cases by Ethnicity",
    x = "", y = "Number of cases (rounded)"
  ) +
  theme_idaire

ggsave("output/figures/fig_ethnicity_distribution.png", p6,
       width = 9, height = 5, dpi = 300)


# --- Figure 7: IMD quintile distribution ---
imd_data <- df %>%
  filter(!is.na(imd_quintile) & imd_quintile != "unknown") %>%
  count(imd_quintile) %>%
  mutate(
    n = sdc_count(n),
    imd_quintile = factor(imd_quintile,
                          levels = c("1 (most deprived)", "2", "3", "4", "5 (least deprived)"))
  )

# Underlying CSV for fig_imd_distribution (figure-paired output).
write_csv(imd_data, "output/tables/data_imd_distribution.csv",
          na = "[REDACTED]")

p7 <- ggplot(imd_data, aes(x = imd_quintile, y = n)) +
  geom_col(fill = "#c7e9b4") +
  labs(
    title = "BSI Cases by IMD Quintile",
    subtitle = "Index of Multiple Deprivation (1 = most deprived)",
    x = "IMD Quintile", y = "Number of cases (rounded)"
  ) +
  theme_idaire

ggsave("output/figures/fig_imd_distribution.png", p7,
       width = 8, height = 6, dpi = 300)


# --- Figure 8: Mortality by COVID period ---
mort_long <- mortality_tbl %>%
  select(period, pct_30d, pct_90d, pct_365d) %>%
  pivot_longer(starts_with("pct"), names_to = "timepoint", values_to = "pct") %>%
  mutate(
    timepoint = recode(timepoint,
                       "pct_30d" = "30-day",
                       "pct_90d" = "90-day",
                       "pct_365d" = "365-day"),
    timepoint = factor(timepoint, levels = c("30-day", "90-day", "365-day")),
    period = factor(period, levels = c("pre_covid", "during_covid", "post_covid"))
  ) %>%
  filter(!is.na(pct))

p8 <- ggplot(mort_long, aes(x = period, y = pct, fill = timepoint)) +
  geom_col(position = "dodge") +
  labs(
    title = "Mortality Following BSI by COVID Period",
    x = "Period", y = "Mortality (%)", fill = "Follow-up"
  ) +
  scale_fill_manual(values = c("#fdae6b", "#e6550d", "#a63603")) +
  theme_idaire

ggsave("output/figures/fig_mortality_by_period.png", p8,
       width = 9, height = 6, dpi = 300)


cat("\n=== Descriptive analysis complete ===\n")
cat("Tables saved to output/tables/\n")
cat("Figures saved to output/figures/\n")
