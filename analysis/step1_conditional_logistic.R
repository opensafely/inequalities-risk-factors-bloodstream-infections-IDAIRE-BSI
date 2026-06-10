######################################################################
# IDAIRE-BSI Study — Step 1: Conditional Logistic Regression (3-tier)
#
# Risk factors for RESISTANT bloodstream infection.
#
# Inputs (from match_cases_controls action + inherited extraction):
#   output/matched/matched_combined_round3.csv.gz
#     cases (has_amr == TRUE) matched 1:6 to no-BSI controls on
#     sex + stepwise birth_year (±5y), with the inherited case
#     index_date carried into controls.
#   output/dataset.csv.gz                         — case covariates @ index
#   output/dataset_controls_inherited.csv.gz      — control covariates @ inherited index
#
# Four cohorts, aligned with UKHSA / ESPAUR mandatory bacteraemia
# surveillance (HOHA / COHA / COCA) under TPP-APCS spell-level proxies:
#   1. all   — every matched set
#   2. HOHA  — BSI ICD-10 NOT in primary_diagnosis (proxy for "specimen
#              day 3+ of admission"; spell-level data do not expose
#              true day-of-onset)
#   3. COHA  — BSI in primary_diagnosis AND another APCS spell discharged
#              in the 28 days before index admission (TPP cannot enforce
#              same-trust; any prior TPP spell counts as a proxy)
#   4. COCA  — BSI in primary_diagnosis AND no APCS spell discharged
#              in the prior 28 days
#
# Three model tiers per cohort × predictor (post-Codex review):
#   M0 — crude       : case ~ predictor + strata(set_id)
#   M1 — inequality- : case ~ predictor + imd_quintile + ethnicity6 + strata(set_id)
#         adjusted     (NOT clinical-adjusted; age & sex matched out)
#   M2 — fully adj.  : case ~ all 12 prespecified predictors + strata(set_id)
#                      (one fit per cohort, OR for every term)
#
# Per-cohort fits = 12 crude + 12 inequality-adjusted + 1 fully adjusted = 25.
# Across 4 cohorts = 100 fits total.
#
# COVID predictor: peri-index ±6w (`covid_6w`, SGSS + GP only). NOT
# `covid_any_before_bsi` (lifetime, period-dependent). Codex flagged
# overlap if both are entered together — not done.
#
# Outputs (moderately_sensitive):
#   output/tables/step1_or_table.csv      OR + 95% CI per cohort/model/predictor term
#   output/tables/step1_cohort_n.csv      N cases / N controls per cohort (SDC)
#   output/tables/step1_vif.csv           VIF on M2 design matrix per cohort
#   output/figures/fig_step1_forest.png   Forest plot, fully adjusted (M2) only
#
# SDC: cohort_n round-5 + redact 1-7. OR rows suppressed (or → NA) where
# the underlying cohort × term level has cases or controls ≤ 7. Effect
# estimates themselves are not subject to SDC, but sparse-stratum
# suppression follows OpenSAFELY guidance on secondary disclosure
# (https://docs.opensafely.org/outputs/sdc/).
#
# UKHSA QMI definitions: https://www.gov.uk/government/statistics/hcai-qmi-report/
# ESPAUR FY 2024-25 E. coli benchmark: 66.3% COCA / 14.4% COHA / 19.2% HOHA.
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

round5    <- function(x) round(x / 5) * 5
sdc_count <- function(n) ifelse(n > 0 & n <= 7, NA_real_, round5(n))


# =====================================================================
# PRESPECIFIED PREDICTORS (post-Codex)
# =====================================================================
# COVID swapped to peri-index ±6w (covid_6w). care_home retained but
# VIF flagged separately for monitoring (Codex: "do not drop pre-emptively").
PREDICTORS <- c(
  "imd_quintile", "ethnicity6", "frailty",
  "abx_prior_year_cat", "abx_6w", "covid_6w",
  "diabetes", "ckd35", "copd", "cancer",
  "immunosuppression_dx", "care_home"
)

# Inequality-adjusted set (M1). NOT clinical (no frailty / comorbidity).
INEQ_ADJ <- c("imd_quintile", "ethnicity6")

# Boolean columns to coerce post-CSV-read (incl. covid_6w now).
BOOL_COLS <- c(
  "abx_6w", "covid_6w", "covid_any_before_bsi",
  "diabetes", "ckd35", "copd", "cancer",
  "immunosuppression_dx", "care_home", "has_amr"
)

# Categorical / character columns that may be type-mismatched between
# cases (always character) and controls (might be numeric if dummy 0s).
CHR_COLS_HARMONISE <- c(
  "abx_prior_year_cat", "frailty", "imd_quintile", "ethnicity6",
  "smoking_status", "rural_urban", "region",
  "bsi_acquisition", "bsi_acquisition_proxy", "bsi_acquisition_basis",
  "multimorbidity_band"
)


# =====================================================================
# LOAD MATCHED DATA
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

# Type harmonisation
chr_cols <- intersect(
  CHR_COLS_HARMONISE,
  intersect(names(df_cases), names(df_controls))
)
df_cases    <- df_cases    %>% mutate(across(all_of(chr_cols), as.character))
df_controls <- df_controls %>% mutate(across(all_of(chr_cols), as.character))

df <- bind_rows(df_cases, df_controls) %>%
  mutate(
    case = as.integer(case),
    # IMD: ref = quintile 5 (least deprived). NHS / IMD2019 convention is
    # quintile 1 = most deprived; without an explicit levels vector R falls
    # back to alphabetical order, which makes "1 (most deprived)" the
    # reference and inverts the sign of every IMD OR. Place "5 (least
    # deprived)" first so OR > 1 means more deprivation = higher risk.
    imd_quintile         = factor(imd_quintile,
                                  levels = c("5 (least deprived)",
                                             "4", "3", "2",
                                             "1 (most deprived)",
                                             "unknown")),
    # Ethnicity: ref = White (UK epidemiology convention). Alphabetical
    # default would set "Asian or Asian British" as reference.
    ethnicity6           = factor(ethnicity6,
                                  levels = c("White",
                                             "Asian or Asian British",
                                             "Black or Black British",
                                             "Chinese or Other Ethnic Groups",
                                             "Mixed",
                                             "Missing")),
    frailty              = factor(frailty,
                                  levels = c("none", "mild", "moderate", "severe")),
    abx_prior_year_cat   = factor(abx_prior_year_cat,
                                  levels = c("0", "1", "2-3", "4+")),
    bsi_acquisition       = factor(bsi_acquisition,
                                   levels = c("HOHA", "COHA", "COCA")),
    bsi_acquisition_proxy = factor(bsi_acquisition_proxy,
                                   levels = c("community", "hospital", "unknown")),
    across(all_of(intersect(BOOL_COLS, names(.))),
           ~ . == "True" | . == "TRUE" | . == TRUE | . == "1")
  )

stopifnot("set_id"          %in% names(df))
stopifnot("bsi_acquisition" %in% names(df))


# =====================================================================
# ANALYTIC STUDY WINDOW (2017-06-01 to 2025-06-30)
# =====================================================================
# The full extraction runs 2017-01 to 2025-12, but the first months of
# 2017 reflect OpenSAFELY onboarding ramp-up and the final months of
# 2025 reflect HES delayed submission / incomplete coding. Both tails
# are data artefacts, not true incidence, so every analysis is
# restricted to this window AT THE ANALYSIS LAYER (extraction and
# matching are NOT re-run). A case and its matched controls share one
# index_date (controls inherit the case index_date), so this filter
# keeps or drops whole matched sets and never breaks a matching pair.
STUDY_START <- as.Date("2017-06-01")
STUDY_END   <- as.Date("2025-06-30")
stopifnot("index_date" %in% names(df))
win_pre <- nrow(df)
df <- df %>% filter(as.Date(index_date) >= STUDY_START,
                    as.Date(index_date) <= STUDY_END)
cat("Study-window restriction (", format(STUDY_START), "to",
    format(STUDY_END), "): kept", nrow(df), "of", win_pre, "rows.\n")


# =====================================================================
# COHORT DEFINITIONS (UKHSA HOHA / COHA / COCA via case-side label)
# =====================================================================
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
# COHORT N TABLE (SDC)
# =====================================================================
# Cohort N including set-degradation distribution. Inherited extraction
# eligibility (1y registration at inherited date) can drop matched
# controls so set sizes may drop below 6:1 — record explicitly so the
# reviewer can see the loss of matching integrity. All counts SDC-
# rounded; sets with <=7 dropped controls reported as a single bucket.
bucket_set_size <- function(n) {
  case_when(
    n == 6        ~ "6_controls",
    n == 5        ~ "5_controls",
    n == 4        ~ "4_controls",
    n %in% 1:3    ~ "1_to_3_controls",
    n == 0        ~ "0_controls_dropped",
    TRUE          ~ as.character(n)
  )
}

cohort_n <- imap_dfr(cohorts, function(d, name) {
  set_sizes <- d %>% filter(case == 0) %>% count(set_id, name = "n_ctrls_in_set")
  case_set_ids <- d %>% filter(case == 1) %>% distinct(set_id)
  set_sizes_full <- case_set_ids %>%
    left_join(set_sizes, by = "set_id") %>%
    mutate(n_ctrls_in_set = replace_na(n_ctrls_in_set, 0L),
           bucket = bucket_set_size(n_ctrls_in_set))

  bucket_dist <- set_sizes_full %>% count(bucket) %>%
    mutate(n = sdc_count(n)) %>%
    pivot_wider(names_from = bucket, values_from = n, values_fill = 0,
                names_prefix = "sets_with_")

  tibble(
    cohort      = name,
    n_cases     = sdc_count(sum(d$case == 1, na.rm = TRUE)),
    n_controls  = sdc_count(sum(d$case == 0, na.rm = TRUE)),
    n_sets      = sdc_count(nrow(case_set_ids))
  ) %>%
    bind_cols(bucket_dist)
})
write_csv(cohort_n, "output/tables/step1_cohort_n.csv")
cat("  Saved step1_cohort_n.csv\n")


# =====================================================================
# 3-TIER FIT HELPERS
# =====================================================================
make_formula <- function(vars) {
  as.formula(paste("case ~", paste(unique(vars), collapse = " + "),
                   "+ strata(set_id)"))
}

fit_one <- function(data, cohort, model_type, predictor, vars) {
  f <- make_formula(vars)
  m <- tryCatch(clogit(f, data = data),
                error = function(e) {
                  message("clogit failed [", cohort, " / ", model_type,
                          " / ", predictor, "]: ", conditionMessage(e))
                  NULL
                })
  if (is.null(m)) return(tibble())

  tidy(m, exponentiate = TRUE, conf.int = TRUE) %>%
    transmute(
      cohort, model_type, predictor,
      term,
      or       = round(estimate, 3),
      ci_low   = round(conf.low,  3),
      ci_high  = round(conf.high, 3),
      p_value  = signif(p.value, 3)
    )
}

fit_tiered <- function(data, cohort) {
  cat("\nFitting cohort:", cohort,
      "(N =", nrow(data), "; cases =",
      sum(data$case == 1, na.rm = TRUE), ")\n")

  crude <- map_dfr(PREDICTORS, function(p) {
    fit_one(data, cohort, "crude", p, p)
  })

  ineq_adj <- map_dfr(PREDICTORS, function(p) {
    fit_one(data, cohort, "inequality_adj", p,
            c(p, setdiff(INEQ_ADJ, p)))
  })

  fully_adj <- fit_one(data, cohort, "fully_adj", "all", PREDICTORS)

  bind_rows(crude, ineq_adj, fully_adj)
}


# =====================================================================
# RUN ALL FITS
# =====================================================================
or_raw <- imap_dfr(cohorts, function(d, name) fit_tiered(d, name))


# =====================================================================
# FIT COUNT SANITY CHECK (Codex round-3 audit P1)
# =====================================================================
# `fit_one` returns an empty tibble on clogit failure (e.g. small cohort
# x fully-adjusted 12-predictor non-convergence). Without this check
# such failures silently drop OR rows. Expect 12 crude + 12 inequality
# + 1 fully-adjusted = 25 fits per cohort.
expected_per_cohort <- length(PREDICTORS) * 2L + 1L
fit_counts <- or_raw %>%
  distinct(cohort, model_type, predictor) %>%
  count(cohort, name = "n_fits")
cat("\nFits per cohort (expected ", expected_per_cohort,
    " each):\n", sep = "")
print(fit_counts)
short <- fit_counts %>% filter(n_fits < expected_per_cohort)
if (nrow(short) > 0) {
  warning(
    "Some cohorts have fewer fits than expected — clogit may have ",
    "failed silently for at least one (cohort, model, predictor):\n",
    paste(capture.output(print(short)), collapse = "\n")
  )
}


# =====================================================================
# SDC: SPARSE-STRATUM SUPPRESSION ON OR ROWS
# =====================================================================
# For each cohort × term level, count underlying cases and controls in
# the relevant covariate level. Suppress (NA) the OR / CI / p if either
# count <= 7 to avoid secondary disclosure of small strata.
# For each row, parse `term` -> source variable + level. broom's term
# names are concatenations of the source variable and the factor level
# (e.g. "imd_quintile2", "frailtysevere", "abx_6wTRUE"). Longest match
# wins, in case predictor names share prefixes.
parse_term_source <- function(term, predictors) {
  matches <- predictors[startsWith(term, predictors)]
  if (length(matches) == 0) return(c(source_var = NA_character_,
                                      source_level = NA_character_))
  best <- matches[which.max(nchar(matches))]
  c(source_var   = best,
    source_level = sub(paste0("^", best), "", term))
}

suppress_sparse <- function(or_tbl, cohorts) {
  if (nrow(or_tbl) == 0) return(or_tbl)

  # Pre-build a level-counts lookup keyed by (cohort, source_var, source_level).
  level_counts <- imap_dfr(cohorts, function(d, name) {
    map_dfr(PREDICTORS, function(p) {
      if (!p %in% names(d)) return(tibble())
      d %>%
        filter(!is.na(.data[[p]])) %>%
        mutate(source_level = as.character(.data[[p]])) %>%
        group_by(source_level) %>%
        summarise(
          n_cases    = sum(case == 1, na.rm = TRUE),
          n_controls = sum(case == 0, na.rm = TRUE),
          .groups = "drop"
        ) %>%
        mutate(cohort = name, source_var = p, .before = 1)
    })
  })

  parsed <- t(vapply(or_tbl$term, parse_term_source, predictors = PREDICTORS,
                     FUN.VALUE = c(source_var = "", source_level = "")))
  or_keyed <- or_tbl %>%
    mutate(
      source_var   = parsed[, "source_var"],
      source_level = parsed[, "source_level"]
    ) %>%
    left_join(level_counts,
              by = c("cohort", "source_var", "source_level"))

  # Suppress OR/CI/p where the underlying term level has counts <=7.
  # Drop exact counts from the released table (SDC: counts must be
  # rounded/redacted). A separate diagnostic file holds the SDC-rounded
  # counts for reviewer audit.
  released <- or_keyed %>%
    mutate(
      sparse_flag = !is.na(n_cases) & (n_cases <= 7 | n_controls <= 7),
      or      = ifelse(sparse_flag, NA_real_, or),
      ci_low  = ifelse(sparse_flag, NA_real_, ci_low),
      ci_high = ifelse(sparse_flag, NA_real_, ci_high),
      p_value = ifelse(sparse_flag, NA_real_, p_value)
    ) %>%
    select(-source_var, -source_level, -n_cases, -n_controls, -sparse_flag)

  attr(released, "level_counts_sdc") <- or_keyed %>%
    transmute(
      cohort, model_type, predictor, term,
      source_var, source_level,
      n_cases    = sdc_count(n_cases),
      n_controls = sdc_count(n_controls)
    )
  released
}

or_table <- suppress_sparse(or_raw, cohorts)
write_csv(or_table, "output/tables/step1_or_table.csv")
cat("  Saved step1_or_table.csv (", nrow(or_table), " rows)\n", sep = "")

# Separate diagnostic: SDC-rounded level counts so reviewers can audit
# why specific OR rows were suppressed without exposing exact counts.
write_csv(attr(or_table, "level_counts_sdc"),
          "output/tables/step1_term_level_counts.csv")
cat("  Saved step1_term_level_counts.csv (SDC-rounded)\n")


# =====================================================================
# VIF DIAGNOSTIC ON M2 DESIGN MATRIX
# =====================================================================
vif_design <- function(data, predictors) {
  cols_present <- intersect(predictors, names(data))
  cc <- data %>% select(all_of(cols_present)) %>% drop_na()
  if (nrow(cc) < 50 || ncol(cc) < 2) {
    return(tibble(column = character(), vif = double(), flag_vif_gt5 = logical()))
  }
  mm <- model.matrix(reformulate(cols_present), data = cc)
  mm <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
  mm <- mm[, apply(mm, 2, sd) > 0, drop = FALSE]
  if (ncol(mm) < 2) return(tibble())

  map_dfr(seq_len(ncol(mm)), function(j) {
    y <- mm[, j]
    x <- mm[, -j, drop = FALSE]
    r2 <- summary(lm(y ~ x))$r.squared
    tibble(column = colnames(mm)[j], vif = 1 / pmax(1 - r2, 1e-6))
  }) %>%
    mutate(flag_vif_gt5 = vif > 5)
}

vif_tbl <- imap_dfr(cohorts, function(d, name) {
  vif_design(d, PREDICTORS) %>% mutate(cohort = name, .before = 1)
})
write_csv(vif_tbl, "output/tables/step1_vif.csv")
cat("  Saved step1_vif.csv\n")


# =====================================================================
# FOREST PLOT — FULLY ADJUSTED (M2) ONLY
# =====================================================================
# Map broom term names to human-readable labels for the forest plot.
# Keys must match exactly: "TRUE" not "True"; quoted because of spaces,
# parens, and "+". Reference levels are NOT shown by clogit; this map
# covers only the non-reference terms that appear as estimable rows.
TERM_LABELS <- c(
  # Comorbidities (ref = FALSE)
  "diabetesTRUE"             = "Diabetes",
  "ckd35TRUE"                = "CKD stage 3-5",
  "copdTRUE"                 = "COPD",
  "cancerTRUE"               = "Cancer",
  "immunosuppression_dxTRUE" = "Immunosuppression",
  "care_homeTRUE"            = "Care home",
  # Peri-index exposures (ref = FALSE)
  "abx_6wTRUE"               = "Antibiotics +/-6w of index",
  "covid_6wTRUE"             = "COVID-19 +/-6w of index",
  # Frailty (ref = none)
  "frailtymild"              = "Frailty: mild (vs none)",
  "frailtymoderate"          = "Frailty: moderate (vs none)",
  "frailtysevere"            = "Frailty: severe (vs none)",
  # Antibiotics in prior year (ref = 0)
  "abx_prior_year_cat1"      = "Abx prior year: 1 (vs 0)",
  "abx_prior_year_cat2-3"    = "Abx prior year: 2-3 (vs 0)",
  "abx_prior_year_cat4+"     = "Abx prior year: 4+ (vs 0)",
  # IMD (ref = quintile 5 least deprived)
  "imd_quintile4"                  = "IMD Q4 (vs Q5)",
  "imd_quintile3"                  = "IMD Q3 (vs Q5)",
  "imd_quintile2"                  = "IMD Q2 (vs Q5)",
  "imd_quintile1 (most deprived)"  = "IMD Q1 most deprived (vs Q5)",
  "imd_quintileunknown"            = "IMD: unknown (vs Q5)",
  # Ethnicity (ref = White)
  "ethnicity6Asian or Asian British"         = "Asian or Asian British (vs White)",
  "ethnicity6Black or Black British"         = "Black or Black British (vs White)",
  "ethnicity6Chinese or Other Ethnic Groups" = "Chinese or Other (vs White)",
  "ethnicity6Mixed"                          = "Mixed (vs White)",
  "ethnicity6Missing"                        = "Ethnicity: missing (vs White)"
)

# Forest plot drops the missing/unknown ascertainment-artefact rows
# (ethnicity6Missing, imd_quintileunknown): their OR < 1 reflects
# incomplete coding, not a protective effect. They stay IN the model
# (so those patients are not dropped) but are not displayed, mirroring
# how NA/unknown strata are handled in the rate plots (Vicki feedback).
forest_df <- or_table %>%
  filter(model_type == "fully_adj",
         !is.na(or), !is.na(ci_low), !is.na(ci_high),
         !grepl("Missing$|unknown$", term))

if (nrow(forest_df) == 0) {
  p_forest <- ggplot() +
    annotate("text", x = 0.5, y = 0.5,
             label = "No fully adjusted estimates available\n(insufficient non-missing data on this run)",
             size = 4, colour = "grey30") +
    theme_void()
} else {
  forest_df <- forest_df %>%
    mutate(
      label = ifelse(term %in% names(TERM_LABELS),
                     unname(TERM_LABELS[term]),
                     term),
      label  = factor(label, levels = unique(label)),
      cohort = factor(cohort,
                      levels = c("all", "HOHA", "COHA", "COCA"))
    )

  p_forest <- ggplot(forest_df,
                     aes(x = or, y = label, colour = cohort, group = cohort)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high),
                   height = 0.2,
                   position = position_dodge(width = 0.5)) +
    geom_point(size = 2.5, position = position_dodge(width = 0.5)) +
    scale_x_log10() +
    scale_colour_manual(values = c("all"  = "#08306b",
                                   "HOHA" = "#d95f02",
                                   "COHA" = "#fdae6b",
                                   "COCA" = "#2c7fb8")) +
    labs(
      title    = "Step 1: Risk Factors for Resistant BSI (fully adjusted)",
      subtitle = "1:6 matched on sex + birth_year ±5y; UKHSA HOHA / COHA / COCA proxies; COVID = peri-index ±6w",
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
