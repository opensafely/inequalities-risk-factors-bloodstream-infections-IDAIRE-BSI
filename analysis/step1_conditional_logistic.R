######################################################################
# IDAIRE-BSI Study — Step 1: Conditional Logistic Regression
#
# Risk factors for RESISTANT bloodstream infection.
#
# Inputs (from match_cases_controls action):
#   output/matched/matched_combined_round3.csv.gz
#     cases (has_amr == TRUE) matched 1:6 to no-BSI controls on
#     sex and stepwise birth_year (±5y), with the inherited case
#     index_date carried into controls.
#
# Four cohorts are fitted in parallel, aligned with UKHSA / ESPAUR
# mandatory bacteraemia surveillance (HOHA / COHA / COCA), based on
# proxy implementations under TPP-APCS spell-level constraints:
#   1. all   — every matched set
#   2. HOHA  — BSI ICD-10 NOT in primary_diagnosis (proxy for
#              "specimen day 3+ of admission"; spell-level data does
#              not expose true day-of-onset)
#   3. COHA  — BSI in primary_diagnosis AND another APCS spell
#              discharged in the 28 days before index admission
#              (TPP cannot enforce same-trust; any prior TPP spell
#              counts as a proxy)
#   4. COCA  — BSI in primary_diagnosis AND no APCS spell discharged
#              in the prior 28 days
#
# A v1 `bsi_acquisition_proxy` field (admission_method-based) is
# reported in Table 1 as a sensitivity / audit stratum but is NOT
# used in this Step 1 cohort split.
#
# UKHSA QMI definitions:
#   https://www.gov.uk/government/statistics/hcai-qmi-report/
# ESPAUR FY 2024-25 E. coli benchmark: 66.3% COCA / 14.4% COHA /
# 19.2% HOHA.
#
# Outputs:
#   output/tables/step1_or_table.csv          OR + 95% CI per cohort
#   output/tables/step1_cohort_n.csv          N cases / N controls per cohort
#   output/figures/fig_step1_forest.png       Forest plot, 3-cohort overlay
#
# SDC: counts in step1_cohort_n.csv are rounded to nearest 5; cells
# 1-7 redacted. Effect estimates (OR + 95% CI) are not subject to SDC.
######################################################################

library(survival)
library(broom)
library(tidyverse)


# =====================================================================
# CONFIG
# =====================================================================
MATCHED_CSV   <- "output/matched/matched_combined_round3.csv.gz"
CASES_CSV     <- "output/dataset.csv.gz"
CONTROLS_CSV  <- "output/dataset_controls_inherited.csv.gz"

dir.create("output/tables",  showWarnings = FALSE, recursive = TRUE)
dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)

round5 <- function(x) round(x / 5) * 5
sdc_count <- function(n) ifelse(n > 0 & n <= 7, NA_real_, round5(n))


# =====================================================================
# LOAD MATCHED DATA
# =====================================================================
# Cases keep their covariates from `output/dataset.csv.gz` (extracted
# at index_date). Controls get covariates from
# `output/dataset_controls_inherited.csv.gz` (extracted at the
# matched case's index_date — addresses the time-misalignment Codex
# flagged in the Phase B/C review).
cat("Loading matched pairs...\n")
matched <- read_csv(MATCHED_CSV, show_col_types = FALSE) %>%
  mutate(
    case = as.integer(case == 1 | case == TRUE | case == "True" | case == "1")
  ) %>%
  select(patient_id, set_id, case)

cases     <- read_csv(CASES_CSV,    show_col_types = FALSE)
controls  <- read_csv(CONTROLS_CSV, show_col_types = FALSE)

# Each side takes its appropriate covariate source:
df_cases    <- matched %>% filter(case == 1) %>%
  inner_join(cases,    by = "patient_id")
# Controls dataset already carries set_id from matched_matches; join
# on BOTH (patient_id, set_id) so dplyr does not create set_id.x /
# set_id.y suffixes (which silently leave controls without a stratum
# key for clogit).
df_controls <- matched %>% filter(case == 0) %>%
  inner_join(controls, by = c("patient_id", "set_id"))

# Coerce shared categorical/character columns to a common type before
# bind_rows — readr type inference can disagree between cases and
# controls when one side has only "0" / NA values (the column is then
# inferred as numeric, the other as character). Force character for
# all known categorical/string covariates so the union holds together.
chr_cols <- intersect(
  c("abx_prior_year_cat", "frailty", "imd_quintile", "ethnicity6",
    "smoking_status", "rural_urban", "region",
    "bsi_acquisition_proxy", "bsi_acquisition_basis",
    "multimorbidity_band"),
  intersect(names(df_cases), names(df_controls))
)
df_cases    <- df_cases    %>% mutate(across(all_of(chr_cols), as.character))
df_controls <- df_controls %>% mutate(across(all_of(chr_cols), as.character))

df <- bind_rows(df_cases, df_controls) %>%
  mutate(
    case = as.integer(case),
    # ---- Categorical / factor coding ----
    imd_quintile         = factor(imd_quintile),
    ethnicity6           = factor(ethnicity6),
    frailty              = factor(frailty,
                                  levels = c("none", "mild", "moderate", "severe")),
    abx_prior_year_cat   = factor(abx_prior_year_cat,
                                  levels = c("0", "1", "2-3", "4+")),
    bsi_acquisition       = factor(bsi_acquisition,
                                   levels = c("HOHA", "COHA", "COCA")),
    bsi_acquisition_proxy = factor(bsi_acquisition_proxy,
                                   levels = c("community", "hospital", "unknown")),
    # ---- Boolean coercion (CSV stores "True"/"False") ----
    across(c(abx_6w, covid_any_before_bsi, diabetes, ckd35, copd,
             cancer, immunosuppression_dx, care_home, has_amr),
           ~ . == "True" | . == "TRUE" | . == TRUE | . == "1")
  )

stopifnot("set_id"          %in% names(df))
stopifnot("bsi_acquisition" %in% names(df))


# =====================================================================
# COHORT DEFINITIONS
# =====================================================================
# Primary CA/HA classification = v2 `bsi_acquisition`
#   community = sepsis in primary_diagnosis AND no prior admission
#               within 2 days of index admission
#   hospital  = prior admission within 2 days of index admission
#               (transfer / re-admission / superspell continuation),
#               OR sepsis only in secondary diagnoses
#   unknown   = otherwise (sparse residual category)
# Cases carry `bsi_acquisition`; controls inherit by stratum.
case_acq <- df %>%
  distinct(set_id, .keep_all = FALSE) %>%
  inner_join(
    df %>% filter(case == 1) %>% select(set_id, bsi_acquisition),
    by = "set_id"
  ) %>%
  rename(case_acquisition = bsi_acquisition)

df <- df %>% left_join(case_acq, by = "set_id")

cohorts <- list(
  all  = df,
  HOHA = df %>% filter(case_acquisition == "HOHA"),
  COHA = df %>% filter(case_acquisition == "COHA"),
  COCA = df %>% filter(case_acquisition == "COCA")
)


# =====================================================================
# MODEL SPEC
# =====================================================================
# Predictors are kept conservative for the framework; final manuscript
# model adds further multimorbidity counts and full antibiotic-class
# exposure, but those should be agreed with the team before runtime.
PREDICTORS <- c(
  "imd_quintile", "ethnicity6",
  "frailty",
  "abx_prior_year_cat", "abx_6w",
  "covid_any_before_bsi",
  "diabetes", "ckd35", "copd", "cancer", "immunosuppression_dx",
  "care_home"
)

formula_str <- paste(
  "case ~",
  paste(PREDICTORS, collapse = " + "),
  "+ strata(set_id)"
)
cat("Model formula:\n  ", formula_str, "\n", sep = "")


# =====================================================================
# FIT COHORT MODELS
# =====================================================================
fit_cohort <- function(name, data) {
  cat("\nFitting cohort:", name, "(N =", nrow(data),
      "; cases =", sum(data$case == 1), ")\n")

  m <- tryCatch(
    clogit(as.formula(formula_str), data = data),
    error = function(e) {
      message("clogit failed for cohort '", name, "': ", conditionMessage(e))
      return(NULL)
    }
  )
  if (is.null(m)) return(NULL)

  tidy(m, exponentiate = TRUE, conf.int = TRUE) %>%
    mutate(cohort = name)
}

results <- list()
cohort_n <- tibble()

for (name in names(cohorts)) {
  d  <- cohorts[[name]]
  n_cases    <- sum(d$case == 1, na.rm = TRUE)
  n_controls <- sum(d$case == 0, na.rm = TRUE)
  cohort_n <- bind_rows(
    cohort_n,
    tibble(
      cohort      = name,
      n_cases     = sdc_count(n_cases),
      n_controls  = sdc_count(n_controls)
    )
  )
  results[[name]] <- fit_cohort(name, d)
}

write_csv(cohort_n, "output/tables/step1_cohort_n.csv")
cat("\n  Saved step1_cohort_n.csv\n")


# =====================================================================
# COMBINED OR TABLE
# =====================================================================
# Drop cohorts whose clogit fit returned NULL (e.g. on dummy data with
# no non-missing observations). Fall back to an empty table + a
# placeholder figure so the action still emits its declared outputs
# and the pipeline does not hard-fail on dummy runs.
fitted_results <- purrr::compact(results)

empty_or_table <- tibble(
  cohort  = character(),
  term    = character(),
  or      = double(),
  ci_low  = double(),
  ci_high = double(),
  p_value = double()
)

if (length(fitted_results) == 0) {
  cat("\nWARNING: no cohort produced a clogit fit ",
      "(likely small dummy N or all rows missing in covariates).\n",
      sep = "")
  or_table <- empty_or_table
} else {
  or_table <- bind_rows(fitted_results) %>%
    transmute(
      cohort, term,
      or      = round(estimate, 3),
      ci_low  = round(conf.low,  3),
      ci_high = round(conf.high, 3),
      p_value = signif(p.value, 3)
    )
}

write_csv(or_table, "output/tables/step1_or_table.csv")
cat("  Saved step1_or_table.csv\n")


# =====================================================================
# FOREST PLOT
# =====================================================================
forest_df <- or_table %>%
  filter(!is.na(or), !is.na(ci_low), !is.na(ci_high))

if (nrow(forest_df) == 0) {
  # Placeholder figure when nothing was estimable (e.g. dummy run).
  p_forest <- ggplot() +
    annotate("text", x = 0.5, y = 0.5,
             label = "No cohort produced an estimable conditional logistic fit\n(likely insufficient non-missing data on this run)",
             size = 4, colour = "grey30") +
    theme_void()
} else {
  forest_df <- forest_df %>%
    mutate(
      term   = factor(term, levels = unique(term)),
      cohort = factor(cohort,
                      levels = c("all", "HOHA", "COHA", "COCA"),
                      labels = c("All", "HOHA", "COHA", "COCA"))
    )

  p_forest <- ggplot(forest_df,
                     aes(x = or, y = term, colour = cohort,
                         group = cohort)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high),
                   height = 0.2,
                   position = position_dodge(width = 0.5)) +
    geom_point(size = 2.5,
               position = position_dodge(width = 0.5)) +
    scale_x_log10() +
    scale_colour_manual(values = c("All"  = "#08306b",
                                   "HOHA" = "#d95f02",
                                   "COHA" = "#fdae6b",
                                   "COCA" = "#2c7fb8")) +
    labs(
      title    = "Step 1: Risk Factors for Resistant BSI",
      subtitle = "Adjusted ORs from conditional logistic regression (1:6 matched on sex + birth_year ±5y); UKHSA HOHA / COHA / COCA proxies",
      x        = "Adjusted odds ratio (log scale)",
      y        = NULL,
      colour   = "Cohort"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title       = element_text(face = "bold", size = 14),
      plot.subtitle    = element_text(size = 11, colour = "grey40"),
      legend.position  = "bottom",
      panel.grid.minor = element_blank()
    )
}

ggsave("output/figures/fig_step1_forest.png", p_forest,
       width = 12, height = 10, dpi = 300)
cat("  Saved fig_step1_forest.png\n")


cat("\n=== Step 1 conditional logistic regression complete ===\n")
