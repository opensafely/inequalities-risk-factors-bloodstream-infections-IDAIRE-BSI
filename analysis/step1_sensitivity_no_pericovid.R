######################################################################
# IDAIRE-BSI Study — Step 1 SENSITIVITY: peri-COVID excluded cohort
#
# Re-runs the full Step 1 conditional logistic regression on the
# "no peri-COVID" matched cohort:
#   - Cases: only resistant BSI cases with no SGSS/GP COVID record
#            within +/-6 weeks of their BSI index date
#            (filtered in prepare_resistant_cases_no_pericovid.py)
#   - Controls: only controls with no SGSS/GP COVID record within
#               +/-6 weeks of their inherited (matched-case) index
#               date (filter applied in
#               dataset_definition_controls_inherited_no_pericovid.py)
#
# This addresses the question: are the AMR risk-factor estimates from
# Step 1 robust if we exclude peri-COVID cases AND peri-inherited-
# index COVID controls? (Concurrent COVID is a strong confounder for
# BSI risk; subgroup excluded here to isolate non-COVID drivers.)
#
# All other model spec (3-tier crude / inequality_adj / fully_adj,
# 12 prespecified predictors, all/CA/HA cohorts, VIF
# diagnostic, sparse SDC suppression) is identical to
# step1_conditional_logistic.R — this script just swaps the inputs
# and writes outputs to a parallel file path.
#
# Outputs (moderately_sensitive):
#   output/tables/step1_sens_or_table.csv
#   output/tables/step1_sens_cohort_n.csv
#   output/tables/step1_sens_vif.csv
#   output/figures/fig_step1_sens_forest.png
######################################################################

library(survival)
library(broom)
library(tidyverse)


# =====================================================================
# CONFIG (sensitivity-branch paths)
# =====================================================================
MATCHED_CSV   <- "output/matched/matched_combined_no_pericovid.csv.gz"
CASES_CSV     <- "output/matched/resistant_cases_no_pericovid.csv.gz"
CONTROLS_CSV  <- "output/dataset_controls_inherited_no_pericovid.csv.gz"

OUT_OR        <- "output/tables/step1_sens_or_table.csv"
OUT_N         <- "output/tables/step1_sens_cohort_n.csv"
OUT_VIF       <- "output/tables/step1_sens_vif.csv"
OUT_FIG       <- "output/figures/fig_step1_sens_forest.png"

dir.create("output/tables",  showWarnings = FALSE, recursive = TRUE)
dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)

round5    <- function(x) round(x / 5) * 5
sdc_count <- function(n) ifelse(n > 0 & n <= 7, NA_real_, round5(n))


# =====================================================================
# PRESPECIFIED PREDICTORS (identical to primary step1)
# =====================================================================
# `covid_6w` is structurally False here (excluded for both cases and
# inherited controls) — drop from sensitivity PREDICTORS to avoid
# non-estimable terms destabilising the fully adjusted clogit fit.
PREDICTORS <- c(
  "imd_quintile", "ethnicity6", "frailty",
  "abx_prior_year_cat", "abx_6w",
  "diabetes", "ckd35", "copd", "cancer",
  "immunosuppression_dx", "care_home"
)

INEQ_ADJ <- c("imd_quintile", "ethnicity6")

BOOL_COLS <- c(
  "abx_6w", "covid_6w", "covid_any_before_bsi",
  "diabetes", "ckd35", "copd", "cancer",
  "immunosuppression_dx", "care_home", "has_amr"
)

CHR_COLS_HARMONISE <- c(
  "abx_prior_year_cat", "frailty", "imd_quintile", "ethnicity6",
  "smoking_status", "rural_urban", "region",
  "bsi_acquisition", "bsi_acquisition_basis",
  "multimorbidity_band"
)


# =====================================================================
# LOAD MATCHED DATA
# =====================================================================
cat("Loading sensitivity matched pairs (no peri-COVID)...\n")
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

chr_cols <- intersect(CHR_COLS_HARMONISE,
                      intersect(names(df_cases), names(df_controls)))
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
                                   levels = c("CA", "HA")),
    across(all_of(intersect(BOOL_COLS, names(.))),
           ~ . == "True" | . == "TRUE" | . == TRUE | . == "1")
  )

stopifnot("set_id"          %in% names(df))
stopifnot("bsi_acquisition" %in% names(df))

# Analytic study window (2017-06-01 to 2025-06-30); see step1_conditional_logistic.R.
# Whole matched sets kept/dropped by case index_date (controls inherit it).
STUDY_START <- as.Date("2017-06-01")
STUDY_END   <- as.Date("2025-06-30")
stopifnot("index_date" %in% names(df))
win_pre <- nrow(df)
df <- df %>% filter(as.Date(index_date) >= STUDY_START, as.Date(index_date) <= STUDY_END)
cat("Study-window restriction:", nrow(df), "of", win_pre, "rows kept.\n")

# Remove the whole set if any member is not recorded as female or male.
valid_sex_sets <- df %>%
  group_by(set_id) %>%
  summarise(
    valid_sex = all(tolower(as.character(sex)) %in% c("female", "male")),
    .groups = "drop"
  ) %>%
  filter(valid_sex) %>%
  pull(set_id)
df <- df %>% filter(set_id %in% valid_sex_sets)

# =====================================================================
# COHORT DEFINITIONS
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
  all = df,
  CA = df %>% filter(case_acquisition == "CA"),
  HA = df %>% filter(case_acquisition == "HA")
)


# =====================================================================
# COHORT N TABLE (SDC)
# =====================================================================
# Cohort N including set-degradation distribution. Sensitivity branch
# loses controls post-match (peri-COVID exclusion) so set sizes can
# drop from 6:1 to 5/4/3/etc. Report distribution explicitly.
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
write_csv(cohort_n, OUT_N)
cat("  Saved", basename(OUT_N), "\n")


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
# RUN FITS + SDC SUPPRESS
# =====================================================================
or_raw <- imap_dfr(cohorts, function(d, name) fit_tiered(d, name))


# =====================================================================
# FIT COUNT SANITY CHECK (Codex round-3 audit P1)
# =====================================================================
# `fit_one` returns an empty tibble on clogit failure. Sensitivity branch
# is more vulnerable to non-convergence than the primary because peri-
# COVID exclusion shrinks every cohort. Expect 12 crude + 12 inequality +
# 1 fully-adjusted = 25 fits per cohort (covid_6w not in PREDICTORS here).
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
    "Sensitivity: some cohorts have fewer fits than expected — clogit ",
    "may have failed silently for at least one (cohort, model, predictor):\n",
    paste(capture.output(print(short)), collapse = "\n")
  )
}


# Term-keyed sparse suppression: parse term -> source variable + level.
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
write_csv(or_table, OUT_OR)
cat("  Saved", basename(OUT_OR), "(", nrow(or_table), "rows)\n")

# SDC-rounded level-counts diagnostic so reviewers can audit suppression.
write_csv(attr(or_table, "level_counts_sdc"),
          "output/tables/step1_sens_term_level_counts.csv")
cat("  Saved step1_sens_term_level_counts.csv (SDC-rounded)\n")


# =====================================================================
# VIF DIAGNOSTIC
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
write_csv(vif_tbl, OUT_VIF)
cat("  Saved", basename(OUT_VIF), "\n")


# =====================================================================
# FOREST PLOT — fully adjusted only
# =====================================================================
# Map broom term names to human-readable labels for the forest plot.
# Mirror of TERM_LABELS in step1_conditional_logistic.R; covid_6w entry
# is harmless here because covid_6w is not in PREDICTORS in this branch
# and therefore never appears as a term.
TERM_LABELS <- c(
  "diabetesTRUE"             = "Diabetes",
  "ckd35TRUE"                = "CKD stage 3-5",
  "copdTRUE"                 = "COPD",
  "cancerTRUE"               = "Cancer",
  "immunosuppression_dxTRUE" = "Immunosuppression",
  "care_homeTRUE"            = "Care home",
  "abx_6wTRUE"               = "Antibiotics +/-6w of index",
  "covid_6wTRUE"             = "COVID-19 +/-6w of index",
  "frailtymild"              = "Frailty: mild (vs none)",
  "frailtymoderate"          = "Frailty: moderate (vs none)",
  "frailtysevere"            = "Frailty: severe (vs none)",
  "abx_prior_year_cat1"      = "Abx prior year: 1 (vs 0)",
  "abx_prior_year_cat2-3"    = "Abx prior year: 2-3 (vs 0)",
  "abx_prior_year_cat4+"     = "Abx prior year: 4+ (vs 0)",
  "imd_quintile4"                  = "IMD Q4 (vs Q5)",
  "imd_quintile3"                  = "IMD Q3 (vs Q5)",
  "imd_quintile2"                  = "IMD Q2 (vs Q5)",
  "imd_quintile1 (most deprived)"  = "IMD Q1 most deprived (vs Q5)",
  "imd_quintileunknown"            = "IMD: unknown (vs Q5)",
  "ethnicity6Asian or Asian British"         = "Asian or Asian British (vs White)",
  "ethnicity6Black or Black British"         = "Black or Black British (vs White)",
  "ethnicity6Chinese or Other Ethnic Groups" = "Chinese or Other (vs White)",
  "ethnicity6Mixed"                          = "Mixed (vs White)",
  "ethnicity6Missing"                        = "Ethnicity: missing (vs White)"
)

forest_df <- or_table %>%
  filter(model_type == "fully_adj",
         !is.na(or), !is.na(ci_low), !is.na(ci_high))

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
      cohort = factor(cohort, levels = c("all", "CA", "HA"))
    )

  p_forest <- ggplot(forest_df,
                     aes(x = or, y = label, colour = cohort, group = cohort)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_errorbarh(aes(xmin = ci_low, xmax = ci_high),
                   height = 0.2, position = position_dodge(width = 0.5)) +
    geom_point(size = 2.5, position = position_dodge(width = 0.5)) +
    scale_x_log10() +
    scale_colour_manual(values = c(
      "all" = "#2f4858",
      "CA" = "#33658a",
      "HA" = "#f26419"
    )) +
    labs(
      title    = "Step 1 SENSITIVITY: Risk Factors for Resistant BSI (peri-COVID excluded)",
      subtitle = "Fully adjusted; cases AND controls with no SGSS/GP COVID +/-6w of (inherited) index",
      x        = "Adjusted odds ratio (log scale)",
      y        = NULL,
      colour   = "Cohort"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title       = element_text(face = "bold", size = 13),
      plot.subtitle    = element_text(size = 10, colour = "grey40"),
      legend.position  = "bottom",
      panel.grid.minor = element_blank()
    )
}

ggsave(OUT_FIG, p_forest, width = 12, height = 10, dpi = 300)
cat("  Saved", basename(OUT_FIG), "\n")


cat("\n=== Step 1 sensitivity (peri-COVID excluded) complete ===\n")
