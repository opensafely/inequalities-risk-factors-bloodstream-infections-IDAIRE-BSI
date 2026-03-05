######################################################################
# IDAIRE-BSI Study — Descriptive Analysis
#
# Produces:
#   Tables:
#     - table1_overall.csv          (Table 1: demographics + comorbidities)
#     - table1_by_period.csv        (Table 1 stratified by COVID period)
#     - table_mortality.csv         (Mortality summary)
#     - table_amr_codes.csv         (AMR code frequency)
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
    across(c(age, imd_quintile, multimorbidity_count, index_year, index_month),
           as.integer),
    across(c(copd, alcohol_problems, atrial_fibrillation, cancer, ckd,
             dementia, diabetes, epilepsy, heart_failure, ibs,
             psychosis_bipolar, anxiety_depression, chd, stroke_tia,
             connective_tissue_disorder, hearing_loss,
             hypertension, asthma,
             resp_disease, chd_primis, ckd35, cld, diabetes_primis,
             severe_mental_illness, cns_disease,
             immunosuppression_dx, immunosuppression_rx,
             chemotherapy, asplenia, severe_obesity, learning_disability,
             covid_sgss_before_bsi, covid_primary_care_before_bsi,
             covid_hospital_before_bsi, covid_any_before_bsi,
             has_migration_code, has_migration_code_yamina,
             has_english_proficiency_code,
             death_within_30_days, death_within_90_days, death_within_365_days),
           ~ . == "True" | . == "TRUE" | . == "T"),
    across(c(index_date, resistant_bsi_admission_date,
             resistant_bsi_discharge_date,
             date_of_death, ons_date_of_death,
             first_covid_sgss_date, first_covid_primary_care_date,
             first_covid_hospital_date),
           as.Date)
  )

cat("Dataset loaded:", nrow(df), "patients\n")


# =====================================================================
# DISCLOSURE CONTROL FUNCTIONS
# =====================================================================

round5 <- function(x) {
  # Round to nearest 5
  round(x / 5) * 5
}

# Format a single count with percentage, applying rounding and redaction
format_count_pct <- function(count, total) {
  n_r <- round5(count)
  total_r <- round5(total)
  if (is.na(n_r) | n_r <= 5) {
    return("[REDACTED]")
  }
  pct <- round(100 * n_r / total_r, 1)
  paste0(n_r, " (", pct, "%)")
}

# Vectorised version
v_format_count_pct <- function(counts, total) {
  mapply(format_count_pct, counts, total)
}


# =====================================================================
# HELPER: Summarise a categorical variable
# =====================================================================

summarise_categorical <- function(data, var, var_label) {
  total_n <- nrow(data)
  data %>%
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
period_tbl <- summarise_categorical(df, "period", "COVID period")

# --- Binary variables ---
binary_vars <- tribble(
  ~var,                          ~label,
  "copd",                        "COPD",
  "alcohol_problems",            "Alcohol problems",
  "atrial_fibrillation",         "Atrial fibrillation",
  "cancer",                      "Cancer",
  "ckd",                         "Chronic kidney disease",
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
  "chd_primis",                  "CHD (PRIMIS)",
  "ckd35",                       "CKD stage 3-5 (PRIMIS)",
  "cld",                         "Chronic liver disease",
  "diabetes_primis",             "Diabetes (PRIMIS)",
  "severe_mental_illness",       "Severe mental illness",
  "cns_disease",                 "CNS disease",
  "immunosuppression_dx",        "Immunosuppression (diagnosis)",
  "immunosuppression_rx",        "Immunosuppression (medication)",
  "chemotherapy",                "Chemotherapy",
  "asplenia",                    "Asplenia",
  "severe_obesity",              "Severe obesity",
  "learning_disability",         "Learning disability",
  "has_migration_code",          "Migration code recorded",
  "has_migration_code_yamina",   "Migration code (Yamina)",
  "has_english_proficiency_code","English proficiency code",
  "covid_any_before_bsi",        "Any COVID-19 before BSI",
  "covid_sgss_before_bsi",       "SGSS positive test before BSI",
  "covid_primary_care_before_bsi","COVID primary care code before BSI",
  "covid_hospital_before_bsi",   "COVID hospital code before BSI",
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

# Combine Table 1
table1 <- bind_rows(
  tibble(variable = "Total N", level = "", value = as.character(round5(total_n))),
  age_summary,
  age_band_tbl,
  sex_tbl,
  ethnicity_tbl,
  imd_tbl,
  region_tbl,
  period_tbl,
  mm_summary,
  mm_band_tbl,
  binary_tbl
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
    )

    # Key binary outcomes
    key_binary <- c("hypertension", "diabetes", "ckd", "copd",
                    "heart_failure", "cancer", "dementia",
                    "covid_any_before_bsi",
                    "death_within_30_days", "death_within_90_days")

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
    n = round5(n()),
    deaths_30d = round5(sum(death_within_30_days, na.rm = TRUE)),
    deaths_90d = round5(sum(death_within_90_days, na.rm = TRUE)),
    deaths_365d = round5(sum(death_within_365_days, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(
    across(starts_with("deaths"), ~ ifelse(. <= 5, NA_real_, .)),
    pct_30d = round(100 * deaths_30d / n, 1),
    pct_90d = round(100 * deaths_90d / n, 1),
    pct_365d = round(100 * deaths_365d / n, 1)
  )

write_csv(mortality_tbl, "output/tables/table_mortality.csv")
cat("  Saved table_mortality.csv\n")


# =====================================================================
# TABLE: AMR CODE FREQUENCY
# =====================================================================

cat("Generating AMR code table...\n")

amr_tbl <- df %>%
  count(resistant_bsi_primary_diagnosis) %>%
  mutate(
    n = round5(n),
    n = ifelse(n <= 5, NA_real_, n),
    pct = round(100 * n / round5(total_n), 1)
  ) %>%
  arrange(desc(n))

write_csv(amr_tbl, "output/tables/table_amr_codes.csv")
cat("  Saved table_amr_codes.csv\n")


# =====================================================================
# TABLE: COVID STATUS
# =====================================================================

cat("Generating COVID status table...\n")

covid_tbl <- df %>%
  group_by(period) %>%
  summarise(
    n = round5(n()),
    covid_any = round5(sum(covid_any_before_bsi, na.rm = TRUE)),
    covid_sgss = round5(sum(covid_sgss_before_bsi, na.rm = TRUE)),
    covid_gp = round5(sum(covid_primary_care_before_bsi, na.rm = TRUE)),
    covid_hosp = round5(sum(covid_hospital_before_bsi, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(across(starts_with("covid"), ~ ifelse(. <= 5, NA_real_, .)))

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
  mutate(n = round5(n))

p1 <- ggplot(annual, aes(x = index_year, y = n)) +
  geom_col(fill = "#2c7fb8", width = 0.7) +
  geom_text(aes(label = n), vjust = -0.3, size = 3.5) +
  labs(
    title = "Resistant BSI Cases by Year",
    subtitle = "IDAIRE-BSI Study (2017-2025)",
    x = "Year", y = "Number of cases (rounded)"
  ) +
  scale_x_continuous(breaks = seq(2017, 2025)) +
  theme_idaire

ggsave("output/figures/fig_cases_by_year.png", p1,
       width = 10, height = 6, dpi = 300)


# --- Figure 2: Monthly trend ---
monthly <- df %>%
  mutate(year_month = as.Date(paste0(index_year, "-",
                                      sprintf("%02d", index_month), "-01"))) %>%
  count(year_month) %>%
  mutate(n = round5(n))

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
    title = "Resistant BSI Cases by Month",
    subtitle = "Dashed lines mark COVID period boundaries",
    x = "Month", y = "Number of cases (rounded)"
  ) +
  scale_x_date(date_breaks = "6 months", date_labels = "%b %Y") +
  theme_idaire +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("output/figures/fig_cases_by_year_month.png", p2,
       width = 12, height = 6, dpi = 300)


# --- Figure 3: Age distribution ---
p3 <- ggplot(df, aes(x = age)) +
  geom_histogram(binwidth = 5, fill = "#2c7fb8", colour = "white", alpha = 0.8) +
  labs(
    title = "Age Distribution of Resistant BSI Cases",
    x = "Age at BSI (years)", y = "Frequency"
  ) +
  theme_idaire

ggsave("output/figures/fig_age_distribution.png", p3,
       width = 8, height = 6, dpi = 300)


# --- Figure 4: Comorbidity prevalence ---
comorbidity_vars <- c(
  "hypertension", "diabetes", "ckd", "copd", "chd", "heart_failure",
  "atrial_fibrillation", "cancer", "anxiety_depression", "dementia",
  "asthma", "stroke_tia", "hearing_loss", "epilepsy",
  "psychosis_bipolar", "ibs", "connective_tissue_disorder",
  "alcohol_problems", "severe_obesity", "learning_disability"
)

comorbidity_labels <- c(
  "Hypertension", "Diabetes", "CKD", "COPD", "CHD", "Heart failure",
  "Atrial fibrillation", "Cancer", "Anxiety/depression", "Dementia",
  "Asthma", "Stroke/TIA", "Hearing loss", "Epilepsy",
  "Psychosis/bipolar", "IBS", "Connective tissue",
  "Alcohol problems", "Severe obesity", "Learning disability"
)

comorb_prev <- tibble(
  condition = comorbidity_labels,
  prevalence = map_dbl(comorbidity_vars, ~ {
    round(100 * mean(df[[.x]], na.rm = TRUE), 1)
  })
) %>%
  arrange(desc(prevalence)) %>%
  mutate(condition = fct_reorder(condition, prevalence))

p4 <- ggplot(comorb_prev, aes(x = condition, y = prevalence)) +
  geom_col(fill = "#41b6c4") +
  geom_text(aes(label = paste0(prevalence, "%")), hjust = -0.1, size = 3) +
  coord_flip() +
  labs(
    title = "Comorbidity Prevalence in Resistant BSI Cases",
    x = "", y = "Prevalence (%)"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_idaire

ggsave("output/figures/fig_comorbidity_prevalence.png", p4,
       width = 10, height = 8, dpi = 300)


# --- Figure 5: Region distribution ---
region_data <- df %>%
  count(region) %>%
  mutate(
    n = round5(n),
    region = fct_reorder(region, n)
  )

p5 <- ggplot(region_data, aes(x = region, y = n)) +
  geom_col(fill = "#253494") +
  coord_flip() +
  labs(
    title = "Resistant BSI Cases by Region",
    x = "", y = "Number of cases (rounded)"
  ) +
  theme_idaire

ggsave("output/figures/fig_region_distribution.png", p5,
       width = 9, height = 6, dpi = 300)


# --- Figure 6: Ethnicity distribution ---
eth_data <- df %>%
  filter(!is.na(ethnicity6) & ethnicity6 != "Missing") %>%
  count(ethnicity6) %>%
  mutate(
    n = round5(n),
    ethnicity6 = fct_reorder(ethnicity6, n)
  )

p6 <- ggplot(eth_data, aes(x = ethnicity6, y = n)) +
  geom_col(fill = "#7fcdbb") +
  coord_flip() +
  labs(
    title = "Resistant BSI Cases by Ethnicity",
    x = "", y = "Number of cases (rounded)"
  ) +
  theme_idaire

ggsave("output/figures/fig_ethnicity_distribution.png", p6,
       width = 9, height = 5, dpi = 300)


# --- Figure 7: IMD quintile distribution ---
imd_data <- df %>%
  filter(!is.na(imd_quintile)) %>%
  count(imd_quintile) %>%
  mutate(n = round5(n))

p7 <- ggplot(imd_data, aes(x = factor(imd_quintile), y = n)) +
  geom_col(fill = "#c7e9b4") +
  labs(
    title = "Resistant BSI Cases by IMD Quintile",
    subtitle = "1 = most deprived, 5 = least deprived",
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
    title = "Mortality Following Resistant BSI by COVID Period",
    x = "Period", y = "Mortality (%)", fill = "Follow-up"
  ) +
  scale_fill_manual(values = c("#fdae6b", "#e6550d", "#a63603")) +
  theme_idaire

ggsave("output/figures/fig_mortality_by_period.png", p8,
       width = 9, height = 6, dpi = 300)


cat("\n=== Descriptive analysis complete ===\n")
cat("Tables saved to output/tables/\n")
cat("Figures saved to output/figures/\n")
dir.create("output/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)

# Read dataset
df <- read_csv(
  "output/dataset.csv",
  col_types = cols(.default = col_character())
)

# Convert types
df <- df %>%
  mutate(
    across(c(age, imd_quintile, multimorbidity_count, index_year, index_month),
           as.integer),
    across(c(copd, alcohol_problems, atrial_fibrillation, cancer, ckd,
             dementia, diabetes, epilepsy, heart_failure, ibs,
             psychosis_bipolar, anxiety_depression, chd, stroke_tia,
             connective_tissue_disorder, hearing_loss,
             hypertension, asthma,
             resp_disease, chd_primis, ckd35, cld, diabetes_primis,
             severe_mental_illness, cns_disease,
             immunosuppression_dx, immunosuppression_rx,
             chemotherapy, asplenia, severe_obesity, learning_disability,
             covid_sgss_before_bsi, covid_primary_care_before_bsi,
             covid_hospital_before_bsi, covid_any_before_bsi,
             has_migration_code, has_migration_code_yamina,
             has_english_proficiency_code,
             death_within_30_days, death_within_90_days, death_within_365_days),
           ~ . == "True" | . == "TRUE" | . == "T"),
    across(c(index_date, resistant_bsi_admission_date,
             resistant_bsi_discharge_date,
             date_of_death, ons_date_of_death,
             first_covid_sgss_date, first_covid_primary_care_date,
             first_covid_hospital_date),
           as.Date)
  )

cat("Dataset loaded:", nrow(df), "patients\n")


# =====================================================================
# DISCLOSURE CONTROL FUNCTIONS
# =====================================================================

round5 <- function(x) {
  # Round to nearest 5
  round(x / 5) * 5
}

# Format a single count with percentage, applying rounding and redaction
format_count_pct <- function(count, total) {
  n_r <- round5(count)
  total_r <- round5(total)
  if (is.na(n_r) | n_r <= 5) {
    return("[REDACTED]")
  }
  pct <- round(100 * n_r / total_r, 1)
  paste0(n_r, " (", pct, "%)")
}

# Vectorised version
v_format_count_pct <- function(counts, total) {
  mapply(format_count_pct, counts, total)
}


# =====================================================================
# HELPER: Summarise a categorical variable
# =====================================================================

summarise_categorical <- function(data, var, var_label) {
  total_n <- nrow(data)
  data %>%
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
period_tbl <- summarise_categorical(df, "period", "COVID period")

# --- Binary variables ---
binary_vars <- tribble(
  ~var,                          ~label,
  "copd",                        "COPD",
  "alcohol_problems",            "Alcohol problems",
  "atrial_fibrillation",         "Atrial fibrillation",
  "cancer",                      "Cancer",
  "ckd",                         "Chronic kidney disease",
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
  "chd_primis",                  "CHD (PRIMIS)",
  "ckd35",                       "CKD stage 3-5 (PRIMIS)",
  "cld",                         "Chronic liver disease",
  "diabetes_primis",             "Diabetes (PRIMIS)",
  "severe_mental_illness",       "Severe mental illness",
  "cns_disease",                 "CNS disease",
  "immunosuppression_dx",        "Immunosuppression (diagnosis)",
  "immunosuppression_rx",        "Immunosuppression (medication)",
  "chemotherapy",                "Chemotherapy",
  "asplenia",                    "Asplenia",
  "severe_obesity",              "Severe obesity",
  "learning_disability",         "Learning disability",
  "has_migration_code",          "Migration code recorded",
  "has_migration_code_yamina",   "Migration code (Yamina)",
  "has_english_proficiency_code","English proficiency code",
  "covid_any_before_bsi",        "Any COVID-19 before BSI",
  "covid_sgss_before_bsi",       "SGSS positive test before BSI",
  "covid_primary_care_before_bsi","COVID primary care code before BSI",
  "covid_hospital_before_bsi",   "COVID hospital code before BSI",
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

# Combine Table 1
table1 <- bind_rows(
  tibble(variable = "Total N", level = "", value = as.character(round5(total_n))),
  age_summary,
  age_band_tbl,
  sex_tbl,
  ethnicity_tbl,
  imd_tbl,
  region_tbl,
  period_tbl,
  mm_summary,
  mm_band_tbl,
  binary_tbl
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
    )

    # Key binary outcomes
    key_binary <- c("hypertension", "diabetes", "ckd", "copd",
                    "heart_failure", "cancer", "dementia",
                    "covid_any_before_bsi",
                    "death_within_30_days", "death_within_90_days")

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
    n = round5(n()),
    deaths_30d = round5(sum(death_within_30_days, na.rm = TRUE)),
    deaths_90d = round5(sum(death_within_90_days, na.rm = TRUE)),
    deaths_365d = round5(sum(death_within_365_days, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(
    across(starts_with("deaths"), ~ ifelse(. <= 5, NA_real_, .)),
    pct_30d = round(100 * deaths_30d / n, 1),
    pct_90d = round(100 * deaths_90d / n, 1),
    pct_365d = round(100 * deaths_365d / n, 1)
  )

write_csv(mortality_tbl, "output/tables/table_mortality.csv")
cat("  Saved table_mortality.csv\n")


# =====================================================================
# TABLE: AMR CODE FREQUENCY
# =====================================================================

cat("Generating AMR code table...\n")

amr_tbl <- df %>%
  count(resistant_bsi_primary_diagnosis) %>%
  mutate(
    n = round5(n),
    n = ifelse(n <= 5, NA_real_, n),
    pct = round(100 * n / round5(total_n), 1)
  ) %>%
  arrange(desc(n))

write_csv(amr_tbl, "output/tables/table_amr_codes.csv")
cat("  Saved table_amr_codes.csv\n")


# =====================================================================
# TABLE: COVID STATUS
# =====================================================================

cat("Generating COVID status table...\n")

covid_tbl <- df %>%
  group_by(period) %>%
  summarise(
    n = round5(n()),
    covid_any = round5(sum(covid_any_before_bsi, na.rm = TRUE)),
    covid_sgss = round5(sum(covid_sgss_before_bsi, na.rm = TRUE)),
    covid_gp = round5(sum(covid_primary_care_before_bsi, na.rm = TRUE)),
    covid_hosp = round5(sum(covid_hospital_before_bsi, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(across(starts_with("covid"), ~ ifelse(. <= 5, NA_real_, .)))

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
  mutate(n = round5(n))

p1 <- ggplot(annual, aes(x = index_year, y = n)) +
  geom_col(fill = "#2c7fb8", width = 0.7) +
  geom_text(aes(label = n), vjust = -0.3, size = 3.5) +
  labs(
    title = "Resistant BSI Cases by Year",
    subtitle = "IDAIRE-BSI Study (2017-2025)",
    x = "Year", y = "Number of cases (rounded)"
  ) +
  scale_x_continuous(breaks = seq(2017, 2025)) +
  theme_idaire

ggsave("output/figures/fig_cases_by_year.png", p1,
       width = 10, height = 6, dpi = 300)


# --- Figure 2: Monthly trend ---
monthly <- df %>%
  mutate(year_month = as.Date(paste0(index_year, "-",
                                      sprintf("%02d", index_month), "-01"))) %>%
  count(year_month) %>%
  mutate(n = round5(n))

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
    title = "Resistant BSI Cases by Month",
    subtitle = "Dashed lines mark COVID period boundaries",
    x = "Month", y = "Number of cases (rounded)"
  ) +
  scale_x_date(date_breaks = "6 months", date_labels = "%b %Y") +
  theme_idaire +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave("output/figures/fig_cases_by_year_month.png", p2,
       width = 12, height = 6, dpi = 300)


# --- Figure 3: Age distribution ---
p3 <- ggplot(df, aes(x = age)) +
  geom_histogram(binwidth = 5, fill = "#2c7fb8", colour = "white", alpha = 0.8) +
  labs(
    title = "Age Distribution of Resistant BSI Cases",
    x = "Age at BSI (years)", y = "Frequency"
  ) +
  theme_idaire

ggsave("output/figures/fig_age_distribution.png", p3,
       width = 8, height = 6, dpi = 300)


# --- Figure 4: Comorbidity prevalence ---
comorbidity_vars <- c(
  "hypertension", "diabetes", "ckd", "copd", "chd", "heart_failure",
  "atrial_fibrillation", "cancer", "anxiety_depression", "dementia",
  "asthma", "stroke_tia", "hearing_loss", "epilepsy",
  "psychosis_bipolar", "ibs", "connective_tissue_disorder",
  "alcohol_problems", "severe_obesity", "learning_disability"
)

comorbidity_labels <- c(
  "Hypertension", "Diabetes", "CKD", "COPD", "CHD", "Heart failure",
  "Atrial fibrillation", "Cancer", "Anxiety/depression", "Dementia",
  "Asthma", "Stroke/TIA", "Hearing loss", "Epilepsy",
  "Psychosis/bipolar", "IBS", "Connective tissue",
  "Alcohol problems", "Severe obesity", "Learning disability"
)

comorb_prev <- tibble(
  condition = comorbidity_labels,
  prevalence = map_dbl(comorbidity_vars, ~ {
    round(100 * mean(df[[.x]], na.rm = TRUE), 1)
  })
) %>%
  arrange(desc(prevalence)) %>%
  mutate(condition = fct_reorder(condition, prevalence))

p4 <- ggplot(comorb_prev, aes(x = condition, y = prevalence)) +
  geom_col(fill = "#41b6c4") +
  geom_text(aes(label = paste0(prevalence, "%")), hjust = -0.1, size = 3) +
  coord_flip() +
  labs(
    title = "Comorbidity Prevalence in Resistant BSI Cases",
    x = "", y = "Prevalence (%)"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_idaire

ggsave("output/figures/fig_comorbidity_prevalence.png", p4,
       width = 10, height = 8, dpi = 300)


# --- Figure 5: Region distribution ---
region_data <- df %>%
  count(region) %>%
  mutate(
    n = round5(n),
    region = fct_reorder(region, n)
  )

p5 <- ggplot(region_data, aes(x = region, y = n)) +
  geom_col(fill = "#253494") +
  coord_flip() +
  labs(
    title = "Resistant BSI Cases by Region",
    x = "", y = "Number of cases (rounded)"
  ) +
  theme_idaire

ggsave("output/figures/fig_region_distribution.png", p5,
       width = 9, height = 6, dpi = 300)


# --- Figure 6: Ethnicity distribution ---
eth_data <- df %>%
  filter(!is.na(ethnicity6) & ethnicity6 != "Missing") %>%
  count(ethnicity6) %>%
  mutate(
    n = round5(n),
    ethnicity6 = fct_reorder(ethnicity6, n)
  )

p6 <- ggplot(eth_data, aes(x = ethnicity6, y = n)) +
  geom_col(fill = "#7fcdbb") +
  coord_flip() +
  labs(
    title = "Resistant BSI Cases by Ethnicity",
    x = "", y = "Number of cases (rounded)"
  ) +
  theme_idaire

ggsave("output/figures/fig_ethnicity_distribution.png", p6,
       width = 9, height = 5, dpi = 300)


# --- Figure 7: IMD quintile distribution ---
imd_data <- df %>%
  filter(!is.na(imd_quintile)) %>%
  count(imd_quintile) %>%
  mutate(n = round5(n))

p7 <- ggplot(imd_data, aes(x = factor(imd_quintile), y = n)) +
  geom_col(fill = "#c7e9b4") +
  labs(
    title = "Resistant BSI Cases by IMD Quintile",
    subtitle = "1 = most deprived, 5 = least deprived",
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
    title = "Mortality Following Resistant BSI by COVID Period",
    x = "Period", y = "Mortality (%)", fill = "Follow-up"
  ) +
  scale_fill_manual(values = c("#fdae6b", "#e6550d", "#a63603")) +
  theme_idaire

ggsave("output/figures/fig_mortality_by_period.png", p8,
       width = 9, height = 6, dpi = 300)


cat("\n=== Descriptive analysis complete ===\n")
cat("Tables saved to output/tables/\n")
cat("Figures saved to output/figures/\n")