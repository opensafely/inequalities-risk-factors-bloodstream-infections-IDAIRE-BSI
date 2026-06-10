######################################################################
# IDAIRE-BSI Study — Step 1 (companion): Univariate Odds-Ratio Table
#
# A ~60-characteristic CRUDE / univariate odds-ratio table for the
# matched case-control cohort (resistance-coded BSI cases vs no-BSI
# general-population controls). Requested by Matt Inada-Kim in the
# layout of the team's Sepsis & Health Inequality paper: one row per
# characteristic level, crude OR (95% CI), p.
#
# This is the SAME estimand as step1_conditional_logistic.R's "crude"
# (M0) tier — case ~ characteristic + strata(set_id) — but extended
# from the 12 prespecified PREDICTORS to the full prespecified set of
# ~60 patient characteristics emitted by dataset_definition.py
# (demographics, IMD, ethnicity, region, rural/urban, smoking,
# frailty, care home, housebound, migration / English proficiency,
# ~39 comorbidities, antibiotic exposure, COVID exposure,
# multimorbidity). It fits ONE separate univariate conditional
# logistic regression per characteristic and stacks the results.
#
# It is a standalone, read-only consumer of the same inputs as
# step1_conditional_logistic.R; it does not change any existing file.
#
# Inputs (identical to step1_conditional_logistic.R):
#   output/matched/matched_combined_round3.csv.gz  — patient_id, set_id, case
#   output/dataset.csv.gz                          — case covariates @ index
#   output/dataset_controls_inherited.csv.gz       — control covariates @ inherited index
#
# Cohort: "all" only (every matched set). Unlike step1, this companion
# does NOT split by HOHA / COHA / COCA — Matt's table is the headline
# whole-cohort univariate screen. (Onset-stratified univariate tables
# can be added later by looping `cohorts` as step1 does; the SDC and
# fitting machinery below are already cohort-keyed to make that cheap.)
#
# Outputs:
#   output/tables/step1_univariate_or_table.csv   (moderately_sensitive)
#     columns: variable, level, term, or, ci_low, ci_high, p_value
#     (cohort column retained = "all" for forward-compatibility)
#   output/tables/step1_univariate_term_counts.csv (highly_sensitive)
#     SDC-rounded n_cases / n_controls per (cohort, variable, level),
#     kept server-side only — co-releasing exact counts with the OR
#     table risks reconstructive disclosure of small strata.
#
# SDC (identical rule to step1_conditional_logistic.R):
#   - cohort_n / term counts rounded to nearest 5, 1-7 redacted.
#   - An OR row is suppressed (or / ci / p -> NA) where the underlying
#     cohort x characteristic-level has <=7 cases OR <=7 controls.
#   See https://docs.opensafely.org/outputs/sdc/.
#
# Reference-level conventions (identical to step1):
#   IMD ref = "5 (least deprived)"; ethnicity6 ref = "White";
#   frailty ref = "none"; abx_prior_year_cat ref = "0";
#   booleans ref = FALSE; multimorbidity_band ref = "0";
#   age_band ref = "0-17"; sex ref = "female"; rural_urban ref = "Urban";
#   smoking ref = "N" (never); region ref = first alphabetical (label
#   only, no clinical reference). Continuous characteristics (age,
#   multimorbidity_count, abx class counts) are entered linearly and
#   the OR is per +1 unit.
######################################################################

library(survival)
library(broom)
library(tidyverse)


# =====================================================================
# CONFIG
# =====================================================================
MATCHED_CSV  <- "output/matched/matched_combined_round3.csv.gz"
CASES_CSV    <- "output/dataset.csv.gz"
CONTROLS_CSV <- "output/dataset_controls_inherited.csv.gz"

dir.create("output/tables", showWarnings = FALSE, recursive = TRUE)

round5    <- function(x) round(x / 5) * 5
sdc_count <- function(n) ifelse(n > 0 & n <= 7, NA_real_, round5(n))


# =====================================================================
# PRESPECIFIED CHARACTERISTICS (~60)
# =====================================================================
# Every patient characteristic emitted by dataset_definition.py that is
# also re-extracted for controls in dataset_definition_controls_
# inherited.py (a characteristic must exist on BOTH sides to be a valid
# univariate predictor). Grouped for readability; the fitter loops over
# the flattened union.
#
# Deliberately EXCLUDED (and why):
#   - has_amr, amr_u8* subcodes, sepsis_*, bsi_acquisition*,
#     prior_admission_*, death_*, period, index_year/month,
#     ethnicity_sus, first_covid_*_date  -> case-only or post-/at-event
#     fields, not pre-existing patient characteristics, and several
#     would condition on the matched structure (e.g. bsi_acquisition is
#     a property of the case's BSI, undefined for controls).
#   - covid_hospital/primary_care/sgss_before_bsi -> components of
#     covid_any_before_bsi; the combined flag is reported instead to
#     avoid three near-collinear rows. (Easy to re-add to a group below
#     if Matt wants the source breakdown.)
#
# NOTE on near-duplicates that ARE kept as separate rows by design,
# matching how the Sepsis & Health Inequality table presents both a
# banded and a continuous view: age (continuous) + age_band (categorical);
# multimorbidity_count (continuous) + multimorbidity_band (categorical);
# ethnicity6 + ethnicity16. They are univariate (one model each) so
# there is no collinearity between them.

DEMOGRAPHICS <- c(
  "age",            # continuous, OR per +1 year
  "age_band",       # categorical
  "sex",
  "imd_quintile",
  "ethnicity6",
  "ethnicity16",
  "region",
  "rural_urban"
)

INEQUALITY <- c(
  "smoking_status",
  "care_home",
  "housebound",
  "has_migration_code",
  "has_english_proficiency_code"
)

FRAILTY_MULTIMORB <- c(
  "frailty",
  "multimorbidity_count",   # continuous, OR per +1 condition
  "multimorbidity_band"
)

# 39 comorbidity / clinical-risk-group flags (all boolean, ref = FALSE).
COMORBIDITIES <- c(
  # Bristol multimorbidity (15 here; CKD via PRIMIS below)
  "copd", "alcohol_problems", "atrial_fibrillation", "cancer",
  "dementia", "diabetes", "epilepsy", "heart_failure", "ibs",
  "psychosis_bipolar", "anxiety_depression", "chd", "stroke_tia",
  "connective_tissue_disorder", "hearing_loss",
  # QOF / NHSD
  "hypertension", "asthma",
  # PRIMIS clinical risk groups
  "resp_disease", "ckd35", "cld", "severe_mental_illness",
  "cns_disease", "immunosuppression_dx", "chemotherapy", "asplenia",
  "severe_obesity", "learning_disability",
  # Additional risk factors (CPRD paper)
  "housebound_dup_placeholder",  # housebound already in INEQUALITY; see filter below
  "pad", "vte", "organ_transplant", "ibd", "ra", "parkinsons",
  "hiv", "osteoporosis", "hypothyroidism"
)
# housebound is conceptually an inequality/functional marker; keep it in
# INEQUALITY only (drop the placeholder so it is not fitted twice).
COMORBIDITIES <- setdiff(COMORBIDITIES, "housebound_dup_placeholder")

EXPOSURES <- c(
  "abx_6w",                 # boolean
  "abx_prior_year_cat",     # categorical 0 / 1 / 2-3 / 4+
  "abx_classes_6w",         # continuous, distinct classes in 6w
  "abx_classes_prior_year", # continuous, distinct classes prior year
  "covid_6w",               # boolean
  "covid_any_before_bsi"    # boolean
)

# ---------------------------------------------------------------------
# HOOK: eFI category variable (another agent is building the electronic
# Frailty Index). When that variable is added to dataset_definition.py
# AND dataset_definition_controls_inherited.py, add its column name(s)
# here and (if categorical) register reference levels in FACTOR_LEVELS
# below. Example once ready:
#   EXTRA_VARS <- c("efi_category")
# and add to FACTOR_LEVELS:
#   efi_category = c("fit", "mild", "moderate", "severe")
# Nothing else needs to change — the fitter, SDC suppression, and the
# counts diagnostic all iterate over CHARACTERISTICS, so a new entry is
# picked up automatically.
# ---------------------------------------------------------------------
EXTRA_VARS <- character(0)

CHARACTERISTICS <- c(
  DEMOGRAPHICS, INEQUALITY, FRAILTY_MULTIMORB,
  COMORBIDITIES, EXPOSURES, EXTRA_VARS
)
CHARACTERISTICS <- unique(CHARACTERISTICS)

# Continuous characteristics: entered linearly (OR per +1 unit), never
# factor()-ed, and not subject to per-level sparse suppression (a single
# whole-cohort fit, suppressed only if the cohort itself is tiny).
CONTINUOUS_VARS <- c("age", "multimorbidity_count",
                     "abx_classes_6w", "abx_classes_prior_year")

# Boolean characteristics (ref = FALSE). Read as character from CSV then
# coerced. Listed explicitly so we coerce exactly these and nothing else.
BOOL_VARS <- c(
  # comorbidities
  "copd", "alcohol_problems", "atrial_fibrillation", "cancer",
  "dementia", "diabetes", "epilepsy", "heart_failure", "ibs",
  "psychosis_bipolar", "anxiety_depression", "chd", "stroke_tia",
  "connective_tissue_disorder", "hearing_loss",
  "hypertension", "asthma",
  "resp_disease", "ckd35", "cld", "severe_mental_illness",
  "cns_disease", "immunosuppression_dx", "chemotherapy", "asplenia",
  "severe_obesity", "learning_disability",
  "pad", "vte", "organ_transplant", "ibd", "ra", "parkinsons",
  "hiv", "osteoporosis", "hypothyroidism",
  # inequality / exposures booleans
  "care_home", "housebound",
  "has_migration_code", "has_english_proficiency_code",
  "abx_6w", "covid_6w", "covid_any_before_bsi",
  # outcome flag (coerced for completeness, not a predictor)
  "has_amr"
)

# Reference-level conventions for categorical characteristics. Mirrors
# step1_conditional_logistic.R exactly where the variable is shared, and
# extends the same logic to the extra categoricals in this companion.
# (Booleans are handled by coercion to logical, so FALSE is the implicit
# reference and needs no entry here.)
FACTOR_LEVELS <- list(
  imd_quintile = c("5 (least deprived)", "4", "3", "2",
                   "1 (most deprived)", "unknown"),
  ethnicity6   = c("White", "Asian or Asian British",
                   "Black or Black British",
                   "Chinese or Other Ethnic Groups", "Mixed", "Missing"),
  ethnicity16  = c("White British", "White Irish", "Other White",
                   "White and Caribbean", "White and African",
                   "White and Asian", "Other Mixed", "Indian",
                   "Pakistani", "Bangladeshi", "Other Asian",
                   "Caribbean", "African", "Other Black", "Chinese",
                   "All other ethnic groups", "Missing"),
  frailty      = c("none", "mild", "moderate", "severe"),
  abx_prior_year_cat = c("0", "1", "2-3", "4+"),
  multimorbidity_band = c("0", "1", "2", "3+"),
  age_band     = c("0-17", "18-29", "30-39", "40-49", "50-59",
                   "60-69", "70-79", "80+", "missing"),
  sex          = c("female", "male"),
  rural_urban  = c("Urban", "Rural", "Unknown"),
  # Smoking status emitted as single-letter codes (N never / E ex /
  # S current / M missing). Reference = never (N).
  smoking_status = c("N", "E", "S", "M")
  # region: no fixed clinical reference. Left to alphabetical default;
  # a label-only reference, all levels reported.
)


# =====================================================================
# LOAD MATCHED DATA (identical join to step1_conditional_logistic.R)
# =====================================================================
cat("Loading matched pairs...\n")
matched <- read_csv(MATCHED_CSV, show_col_types = FALSE) %>%
  mutate(
    case = as.integer(case == 1 | case == TRUE | case == "True" | case == "1")
  ) %>%
  select(patient_id, set_id, case)

cases    <- read_csv(CASES_CSV,    show_col_types = FALSE)
controls <- read_csv(CONTROLS_CSV, show_col_types = FALSE)

df_cases    <- matched %>% filter(case == 1) %>%
  inner_join(cases,    by = "patient_id")
df_controls <- matched %>% filter(case == 0) %>%
  inner_join(controls, by = c("patient_id", "set_id"))

# Harmonise character types across cases (always character) and controls
# (may be numeric if dummy data wrote 0/1). Coerce every categorical
# characteristic that is present on both sides.
chr_cols <- intersect(
  setdiff(CHARACTERISTICS, CONTINUOUS_VARS),
  intersect(names(df_cases), names(df_controls))
)
df_cases    <- df_cases    %>% mutate(across(all_of(chr_cols), as.character))
df_controls <- df_controls %>% mutate(across(all_of(chr_cols), as.character))

df <- bind_rows(df_cases, df_controls) %>%
  mutate(case = as.integer(case))

# Coerce continuous characteristics to numeric.
present_cont <- intersect(CONTINUOUS_VARS, names(df))
df <- df %>%
  mutate(across(all_of(present_cont), ~ suppressWarnings(as.numeric(.))))

# Coerce booleans to logical (ref = FALSE).
present_bool <- intersect(BOOL_VARS, names(df))
df <- df %>%
  mutate(across(all_of(present_bool),
                ~ . == "True" | . == "TRUE" | . == TRUE | . == "1"))

# Apply reference-level factor ordering to the categoricals we manage.
for (v in names(FACTOR_LEVELS)) {
  if (v %in% names(df)) {
    df[[v]] <- factor(df[[v]], levels = FACTOR_LEVELS[[v]])
  }
}

stopifnot("set_id" %in% names(df))

# Analytic study window (2017-06-01 to 2025-06-30); see step1_conditional_logistic.R.
# Whole matched sets kept/dropped by case index_date (controls inherit it).
stopifnot("index_date" %in% names(df))
df <- df %>% filter(as.Date(index_date) >= as.Date("2017-06-01"), as.Date(index_date) <= as.Date("2025-06-30"))

# Reduce CHARACTERISTICS to those actually present (defensive: if a
# planned variable is missing from this extract, skip it rather than
# error, and warn so the gap is visible).
missing_chars <- setdiff(CHARACTERISTICS, names(df))
if (length(missing_chars) > 0) {
  warning("Characteristics requested but absent from the data (skipped): ",
          paste(missing_chars, collapse = ", "))
}
CHARACTERISTICS <- intersect(CHARACTERISTICS, names(df))

cat("Fitting", length(CHARACTERISTICS), "univariate characteristics on",
    nrow(df), "rows (cases =", sum(df$case == 1, na.rm = TRUE),
    ", controls =", sum(df$case == 0, na.rm = TRUE), ").\n")


# =====================================================================
# COHORT (this companion: "all" only; structured as a list so onset
# strata can be slotted in later exactly as step1 does)
# =====================================================================
cohorts <- list(all = df)


# =====================================================================
# COHORT N TABLE (SDC) — small headline file, mirrors step1 cohort_n
# =====================================================================
cohort_n <- imap_dfr(cohorts, function(d, name) {
  tibble(
    cohort     = name,
    n_cases    = sdc_count(sum(d$case == 1, na.rm = TRUE)),
    n_controls = sdc_count(sum(d$case == 0, na.rm = TRUE)),
    n_sets     = sdc_count(dplyr::n_distinct(d$set_id[d$case == 1]))
  )
})
write_csv(cohort_n, "output/tables/step1_univariate_cohort_n.csv")
cat("  Saved step1_univariate_cohort_n.csv\n")


# =====================================================================
# UNIVARIATE FIT HELPER
# =====================================================================
# One model per characteristic: case ~ characteristic + strata(set_id).
# Returns a tidy tibble of every non-reference term (continuous: one
# row; categorical: one row per non-reference level). Empty tibble on
# clogit failure (caught downstream by the fit-count sanity check).
fit_univariate <- function(data, cohort, characteristic) {
  f <- as.formula(paste0("case ~ ", characteristic, " + strata(set_id)"))
  m <- tryCatch(
    clogit(f, data = data),
    error = function(e) {
      message("clogit failed [", cohort, " / ", characteristic, "]: ",
              conditionMessage(e))
      NULL
    }
  )
  if (is.null(m)) return(tibble())

  est <- tryCatch(
    broom::tidy(m, exponentiate = TRUE, conf.int = TRUE),
    error = function(e) {
      message("tidy/CI failed [", cohort, " / ", characteristic,
              "]: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(est) || nrow(est) == 0) return(tibble())

  est %>%
    transmute(
      cohort,
      variable = characteristic,
      term,
      # Human-readable level: strip the variable-name prefix from the
      # broom term. For continuous vars term == variable -> level blank.
      level = ifelse(term == characteristic, "",
                     sub(paste0("^", characteristic), "", term)),
      or       = round(estimate, 3),
      ci_low   = round(conf.low,  3),
      ci_high  = round(conf.high, 3),
      p_value  = signif(p.value, 3)
    )
}


# =====================================================================
# RUN ALL UNIVARIATE FITS
# =====================================================================
or_raw <- imap_dfr(cohorts, function(d, cohort_name) {
  map_dfr(CHARACTERISTICS, function(ch) {
    cat("  fit:", cohort_name, "/", ch, "\n")
    fit_univariate(d, cohort_name, ch)
  })
})


# =====================================================================
# FIT-COUNT SANITY CHECK
# =====================================================================
# Each characteristic should yield >=1 row per cohort. A characteristic
# that produced zero rows = clogit/tidy failure (e.g. a level with no
# within-stratum discordance), which would otherwise silently disappear.
fit_seen <- or_raw %>% distinct(cohort, variable)
expected <- tidyr::crossing(cohort = names(cohorts),
                            variable = CHARACTERISTICS)
missing_fits <- anti_join(expected, fit_seen,
                          by = c("cohort", "variable"))
if (nrow(missing_fits) > 0) {
  warning("Univariate: characteristics with NO estimable rows (clogit/",
          "tidy failed or fully non-discordant):\n",
          paste(capture.output(print(missing_fits)), collapse = "\n"))
}


# =====================================================================
# SDC: SPARSE-STRATUM SUPPRESSION ON OR ROWS
# =====================================================================
# For each cohort x characteristic-level, count underlying cases and
# controls; suppress (NA) the OR / CI / p where either count <= 7.
# Identical policy to step1_conditional_logistic.R, generalised to the
# full characteristic set. Continuous characteristics have a blank level
# and are matched against a per-variable (not per-level) count, so they
# are suppressed only if the whole cohort is sparse — which it is not.
suppress_sparse <- function(or_tbl, cohorts, characteristics) {
  if (nrow(or_tbl) == 0) return(or_tbl)

  # Level-counts lookup keyed by (cohort, variable, level).
  # For categorical vars: one entry per observed level.
  # For continuous vars: a single entry with level "" and the full
  #   non-missing cohort case/control counts.
  level_counts <- imap_dfr(cohorts, function(d, name) {
    map_dfr(characteristics, function(v) {
      if (!v %in% names(d)) return(tibble())
      if (v %in% CONTINUOUS_VARS) {
        dd <- d %>% filter(!is.na(.data[[v]]))
        tibble(
          cohort     = name,
          variable   = v,
          level      = "",
          n_cases    = sum(dd$case == 1, na.rm = TRUE),
          n_controls = sum(dd$case == 0, na.rm = TRUE)
        )
      } else {
        d %>%
          filter(!is.na(.data[[v]])) %>%
          mutate(level = as.character(.data[[v]])) %>%
          group_by(level) %>%
          summarise(
            n_cases    = sum(case == 1, na.rm = TRUE),
            n_controls = sum(case == 0, na.rm = TRUE),
            .groups = "drop"
          ) %>%
          mutate(cohort = name, variable = v, .before = 1)
      }
    })
  })

  or_keyed <- or_tbl %>%
    left_join(level_counts, by = c("cohort", "variable", "level"))

  # Two reasons to suppress an estimable OR row:
  #   (a) sparse: the underlying level has <=7 cases or <=7 controls.
  #   (b) unverifiable: the count lookup did not match this row
  #       (n_cases is NA after the join) yet the row carries an OR. This
  #       can only happen for a level that was declared in FACTOR_LEVELS
  #       and is estimable but whose count key failed to join — a
  #       belt-and-braces guard so that NO released OR is ever backed by
  #       an unverified small cell. Rows that are already NA (e.g. factor
  #       levels with zero observations, which clogit cannot estimate)
  #       are unaffected.
  released <- or_keyed %>%
    mutate(
      sparse_flag      = !is.na(n_cases) & (n_cases <= 7 | n_controls <= 7),
      unverifiable_flag = is.na(n_cases) & !is.na(or),
      drop_flag        = sparse_flag | unverifiable_flag,
      or      = ifelse(drop_flag, NA_real_, or),
      ci_low  = ifelse(drop_flag, NA_real_, ci_low),
      ci_high = ifelse(drop_flag, NA_real_, ci_high),
      p_value = ifelse(drop_flag, NA_real_, p_value)
    ) %>%
    select(-n_cases, -n_controls, -sparse_flag,
           -unverifiable_flag, -drop_flag)

  attr(released, "level_counts_sdc") <- or_keyed %>%
    transmute(
      cohort, variable, level, term,
      n_cases    = sdc_count(n_cases),
      n_controls = sdc_count(n_controls)
    )
  released
}

or_table <- suppress_sparse(or_raw, cohorts, CHARACTERISTICS)

# Order rows: keep the prespecified characteristic order, levels within.
or_table <- or_table %>%
  mutate(variable = factor(variable, levels = CHARACTERISTICS)) %>%
  arrange(cohort, variable) %>%
  mutate(variable = as.character(variable))

write_csv(or_table, "output/tables/step1_univariate_or_table.csv")
cat("  Saved step1_univariate_or_table.csv (", nrow(or_table),
    " rows)\n", sep = "")

# Server-only diagnostic: SDC-rounded level counts behind each row, so
# reviewers can audit suppression without exact small-cell exposure.
write_csv(attr(or_table, "level_counts_sdc"),
          "output/tables/step1_univariate_term_counts.csv")
cat("  Saved step1_univariate_term_counts.csv (SDC-rounded, server-only)\n")


cat("\n=== Step 1 univariate OR table complete ===\n")
