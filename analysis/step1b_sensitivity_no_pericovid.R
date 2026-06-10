######################################################################
# IDAIRE-BSI Study — Step 1B SENSITIVITY: Within-BSI Resistance Risk
#                     Factors, peri-COVID excluded
#
# Sensitivity version of step1b_within_bsi.R. Identical unconditional
# logistic design, but BSI patients with a COVID-19 record within +/-6
# weeks of their BSI index (covid_6w == TRUE) are EXCLUDED, and
# covid_6w is dropped from the predictor set. This addresses the
# concern (Vicki) that the very high and cohort-variable covid_6w OR in
# the primary model is largely a differential-testing artefact: BSI
# inpatients (especially hospital-onset) are swabbed more often, so
# COVID is over-ascertained in resistance-coded cases. Excluding peri-
# COVID patients is cleaner than adjusting and tests whether the
# antibiotic, frailty, IMD and ethnicity associations hold without the
# COVID artefact. Mirrors the peri-COVID exclusion already applied to
# the matched case-control in step1_sensitivity_no_pericovid.R.
#
# Design:
#   - Population: hospital-only BSI cohort (output/dataset.csv.gz),
#     EXCLUDING patients with covid_6w == TRUE.
#   - Outcome: has_amr (TRUE = resistance-coded; FALSE = no resistance code).
#   - No 1:6 matching → age and sex MUST be in every model.
#   - covid_6w dropped from PREDICTORS (constant FALSE after exclusion).
#   - Same 4-cohort split as Step 1: all / HOHA / COHA / COCA, by the
#     case-side bsi_acquisition label that already exists on every row.
#
# Model tiers per cohort × predictor:
#   M0 age_sex_adj : has_amr ~ predictor + age + I(age^2) + sex
#                    (replaces step1's "crude" since age/sex are not
#                     matched out in the unconditional design)
#   M1 inequality_adj : + imd_quintile + ethnicity6
#   M2 fully_adj      : has_amr ~ all 11 prespecified predictors
#                       + age + I(age^2) + sex (one fit per cohort)
#
# Per cohort: 11 + 11 + 1 = 23 fits (covid_6w dropped). Across 4
# cohorts: 92 fits.
#
# Outputs (moderately_sensitive):
#   output/tables/step1b_sens_or_table.csv
#   output/tables/step1b_sens_cohort_n.csv
#   output/tables/step1b_sens_vif.csv
#   output/figures/fig_step1b_sens_forest.png
#
# Outputs (highly_sensitive):
#   output/tables/step1b_sens_term_level_counts.csv  (drives sparse SDC;
#     co-releasing it with the OR table would risk reconstructive
#     disclosure of small strata.)
#
# UKHSA HOHA/COHA/COCA proxy as in step1_conditional_logistic.R:
#   HOHA  = BSI ICD-10 NOT in primary_diagnosis
#   COHA  = BSI in primary_diagnosis AND another APCS spell discharged
#           in the 28 days before index admission
#   COCA  = BSI in primary_diagnosis AND no APCS spell in prior 28 days
#
# SDC: cohort_n round-5 + redact 1-7. OR rows suppressed (or → NA)
# where the underlying cohort × term level has <=7 AMR cases or
# <=7 non-AMR comparators. Effect estimates themselves are not subject
# to count-based SDC, but sparse-stratum suppression follows
# https://docs.opensafely.org/outputs/sdc/.
######################################################################

library(broom)
library(tidyverse)


# =====================================================================
# CONFIG
# =====================================================================
DATA_CSV <- "output/dataset.csv.gz"

dir.create("output/tables",  showWarnings = FALSE, recursive = TRUE)
dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)

round5    <- function(x) round(x / 5) * 5
sdc_count <- function(n) ifelse(n > 0 & n <= 7, NA_real_, round5(n))


# =====================================================================
# PRESPECIFIED PREDICTORS + ADJUSTMENT SETS
# =====================================================================
# covid_6w dropped: this branch excludes peri-index COVID patients, so
# covid_6w is constant FALSE and cannot be a predictor. It stays in
# BOOL_COLS below only so it can be coerced to logical for the exclusion
# filter. 11 predictors here vs 12 in the primary step1b.
PREDICTORS <- c(
  "imd_quintile", "ethnicity6", "frailty",
  "abx_prior_year_cat", "abx_6w",
  "diabetes", "ckd35", "copd", "cancer",
  "immunosuppression_dx", "care_home"
)

# Inequality-adjusted set (M1). Same as step1.
INEQ_ADJ <- c("imd_quintile", "ethnicity6")

# Always in every model: age (linear + quadratic) + sex.
# In step1 conditional, age and sex were matched out and therefore
# absent from the model. Here they must be modelled explicitly.
ALWAYS_ADJUST <- c("age", "I(age^2)", "sex")

BOOL_COLS <- c(
  "abx_6w", "covid_6w", "covid_any_before_bsi",
  "diabetes", "ckd35", "copd", "cancer",
  "immunosuppression_dx", "care_home", "has_amr"
)

CHR_COLS_HARMONISE <- c(
  "abx_prior_year_cat", "frailty", "imd_quintile", "ethnicity6",
  "smoking_status", "rural_urban", "region",
  "bsi_acquisition", "bsi_acquisition_proxy", "bsi_acquisition_basis",
  "multimorbidity_band", "sex"
)


# =====================================================================
# LOAD DATA
# =====================================================================
cat("Loading hospital-only BSI cohort...\n")
df <- read_csv(DATA_CSV, show_col_types = FALSE)

cat("Total rows:", nrow(df), "\n")
cat("has_amr distribution (raw):\n")
print(table(df$has_amr, useNA = "ifany"))


# =====================================================================
# TYPE HARMONISATION + FACTOR LEVELS
# =====================================================================
chr_cols <- intersect(CHR_COLS_HARMONISE, names(df))
df <- df %>% mutate(across(all_of(chr_cols), as.character))

df <- df %>%
  mutate(
    # Outcome: 0 / 1
    has_amr_int = as.integer(
      has_amr == "True" | has_amr == "TRUE" | has_amr == TRUE | has_amr == "1"
    ),
    # Numeric age (used linearly + quadratically)
    age = suppressWarnings(as.numeric(age))
  )

# Filter sex to male / female only BEFORE setting factor levels.
# In Round 2 release data, intersex and unknown each had ~10 patients
# (already at SDC redaction threshold), and including them in the
# unconditional logistic design causes complete/quasi-separation on
# almost every PREDICTOR × sex cell, which makes glm() fail to
# converge → profile.glm() inside broom::tidy(conf.int = TRUE) errors
# out → the whole map chain dies. Excluding them is consistent with
# step1's effective behaviour (intersex / unknown are SDC-suppressed
# after matching) and removes the convergence hazard.
sex_pre  <- nrow(df)
df <- df %>% filter(sex %in% c("male", "female"))
sex_post <- nrow(df)
cat("Filtered sex to male/female: kept", sex_post,
    "of", sex_pre, "rows (",
    sex_pre - sex_post, "intersex/unknown/NA dropped).\n")

df <- df %>%
  mutate(
    # Sex: ref = female (UK BSI/sepsis convention).
    sex = factor(sex, levels = c("female", "male")),
    # IMD: ref = quintile 5 (least deprived). Same as Step 1.
    imd_quintile = factor(imd_quintile,
                          levels = c("5 (least deprived)",
                                     "4", "3", "2",
                                     "1 (most deprived)",
                                     "unknown")),
    # Ethnicity: ref = White. Same as Step 1.
    ethnicity6 = factor(ethnicity6,
                        levels = c("White",
                                   "Asian or Asian British",
                                   "Black or Black British",
                                   "Chinese or Other Ethnic Groups",
                                   "Mixed",
                                   "Missing")),
    frailty = factor(frailty,
                     levels = c("none", "mild", "moderate", "severe")),
    abx_prior_year_cat = factor(abx_prior_year_cat,
                                levels = c("0", "1", "2-3", "4+")),
    bsi_acquisition = factor(bsi_acquisition,
                             levels = c("HOHA", "COHA", "COCA")),
    across(all_of(intersect(BOOL_COLS, names(.))),
           ~ . == "True" | . == "TRUE" | . == TRUE | . == "1")
  )

# SENSITIVITY EXCLUSION: drop BSI patients with peri-index COVID
# (covid_6w == TRUE; now coerced to logical above). This removes the
# differential-testing artefact discussed in the header.
covid_pre <- nrow(df)
# covid_6w is a boolean built via exists_for_patient(), so it should
# never be NA; guard explicitly so a future dataset-definition change
# cannot silently drop rows here.
stopifnot(!anyNA(df$covid_6w))
df <- df %>% filter(!covid_6w)
cat("Excluded peri-index COVID (covid_6w == TRUE):", covid_pre - nrow(df),
    "dropped;", nrow(df), "BSI patients remain for the sensitivity model.\n")

stopifnot("has_amr_int"     %in% names(df))
stopifnot("bsi_acquisition" %in% names(df))
stopifnot("age"             %in% names(df))
stopifnot("sex"             %in% names(df))

# Analytic study window (2017-06-01 to 2025-06-30); see step1b_within_bsi.R.
STUDY_START <- as.Date("2017-06-01")
STUDY_END   <- as.Date("2025-06-30")
stopifnot("index_date" %in% names(df))
win_pre <- nrow(df)
df <- df %>% filter(as.Date(index_date) >= STUDY_START, as.Date(index_date) <= STUDY_END)
cat("Study-window restriction:", nrow(df), "of", win_pre, "BSI patients kept.\n")


# =====================================================================
# COHORT DEFINITIONS (same as step1: all + UKHSA HOHA / COHA / COCA)
# =====================================================================
cohorts <- list(
  all  = df,
  HOHA = df %>% filter(bsi_acquisition == "HOHA"),
  COHA = df %>% filter(bsi_acquisition == "COHA"),
  COCA = df %>% filter(bsi_acquisition == "COCA")
)


# =====================================================================
# COHORT N TABLE (SDC)
# =====================================================================
cohort_n <- imap_dfr(cohorts, function(d, name) {
  n_amr     <- sum(d$has_amr_int == 1, na.rm = TRUE)
  n_non_amr <- sum(d$has_amr_int == 0, na.rm = TRUE)
  n_total   <- n_amr + n_non_amr

  n_amr_r     <- sdc_count(n_amr)
  n_non_amr_r <- sdc_count(n_non_amr)
  n_total_r   <- sdc_count(n_total)

  pct_amr <- if (is.na(n_amr_r) | is.na(n_total_r) | n_total_r == 0) {
    NA_real_
  } else {
    round(100 * n_amr_r / n_total_r, 1)
  }

  tibble(
    cohort     = name,
    n_total    = n_total_r,
    n_amr      = n_amr_r,
    n_non_amr  = n_non_amr_r,
    pct_amr    = pct_amr
  )
})
write_csv(cohort_n, "output/tables/step1b_sens_cohort_n.csv")
cat("  Saved step1b_sens_cohort_n.csv\n")


# =====================================================================
# 3-TIER FIT HELPERS
# =====================================================================
make_formula <- function(focal_vars, extra_adjust) {
  rhs <- unique(c(focal_vars, extra_adjust, ALWAYS_ADJUST))
  as.formula(paste("has_amr_int ~", paste(rhs, collapse = " + ")))
}

# Wald-CI fallback for cases where the fit converged but profile
# likelihood CI fails (broom -> confint.glm -> profile.glm). Wald CI
# is symmetric on the linear predictor, so we exponentiate around the
# point estimate. Used only when broom's profile path errors out;
# unconverged fits are caught earlier and skipped.
tidy_glm_safe <- function(m) {
  out <- tryCatch(
    broom::tidy(m, exponentiate = TRUE, conf.int = TRUE),
    error = function(e) {
      message("  profile CI failed (", conditionMessage(e),
              "); falling back to Wald CI.")
      coefs <- summary(m)$coefficients
      z <- qnorm(0.975)
      tibble::tibble(
        term      = rownames(coefs),
        estimate  = exp(coefs[, "Estimate"]),
        conf.low  = exp(coefs[, "Estimate"] - z * coefs[, "Std. Error"]),
        conf.high = exp(coefs[, "Estimate"] + z * coefs[, "Std. Error"]),
        std.error = coefs[, "Std. Error"],
        statistic = coefs[, "z value"],
        p.value   = coefs[, "Pr(>|z|)"]
      )
    }
  )
  out
}

fit_one <- function(data, cohort, model_type, predictor,
                    focal_vars, extra_adjust) {
  f <- make_formula(focal_vars, extra_adjust)
  m <- tryCatch(
    glm(f, data = data, family = binomial(link = "logit")),
    error = function(e) {
      message("glm failed [", cohort, " / ", model_type,
              " / ", predictor, "]: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(m)) return(tibble())

  # Skip non-converged fits before tidy(): otherwise profile.glm()
  # inside broom::tidy(conf.int = TRUE) raises "Original fit had no
  # converged" and the entire map chain dies. fit_count assertion
  # downstream will surface the missing rows so they aren't silent.
  if (!isTRUE(m$converged)) {
    message("glm did not converge [", cohort, " / ", model_type,
            " / ", predictor, "] — skipping.")
    return(tibble())
  }

  tidy_glm_safe(m) %>%
    # Drop intercept (unconditional logistic emits one; not informative).
    filter(term != "(Intercept)") %>%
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
      "(N =", nrow(data),
      "; AMR =", sum(data$has_amr_int == 1, na.rm = TRUE), ")\n")

  # M0: focal predictor + age/age^2/sex (no other adjustment).
  age_sex_adj <- map_dfr(PREDICTORS, function(p) {
    fit_one(data, cohort, "age_sex_adj", p,
            focal_vars = p, extra_adjust = character(0))
  })

  # M1: focal predictor + IMD + ethnicity6 + age/age^2/sex.
  ineq_adj <- map_dfr(PREDICTORS, function(p) {
    fit_one(data, cohort, "inequality_adj", p,
            focal_vars   = p,
            extra_adjust = setdiff(INEQ_ADJ, p))
  })

  # M2: all 11 predictors + age/age^2/sex (one fit per cohort).
  fully_adj <- fit_one(data, cohort, "fully_adj", "all",
                       focal_vars   = PREDICTORS,
                       extra_adjust = character(0))

  bind_rows(age_sex_adj, ineq_adj, fully_adj)
}


# =====================================================================
# RUN ALL FITS
# =====================================================================
or_raw <- imap_dfr(cohorts, function(d, name) fit_tiered(d, name))


# =====================================================================
# FIT COUNT SANITY CHECK (Codex round-3 audit P1)
# =====================================================================
expected_per_cohort <- length(PREDICTORS) * 2L + 1L  # 11*2+1 = 23 here
fit_counts <- or_raw %>%
  distinct(cohort, model_type, predictor) %>%
  count(cohort, name = "n_fits")
cat("\nFits per cohort (expected ", expected_per_cohort,
    " each):\n", sep = "")
print(fit_counts)
short <- fit_counts %>% filter(n_fits < expected_per_cohort)
if (nrow(short) > 0) {
  warning(
    "step1b: some cohorts have fewer fits than expected — glm may have ",
    "failed silently (small cohort × M2 11-predictor non-convergence?):\n",
    paste(capture.output(print(short)), collapse = "\n")
  )
}


# =====================================================================
# SDC: SPARSE-STRATUM SUPPRESSION ON OR ROWS
# =====================================================================
# Mirror of step1_conditional_logistic.R suppression logic, but the
# count keys are (n_amr, n_non_amr) rather than (n_cases, n_controls).
# Term -> source variable + level via longest-prefix match.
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
          n_amr     = sum(has_amr_int == 1, na.rm = TRUE),
          n_non_amr = sum(has_amr_int == 0, na.rm = TRUE),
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
      sparse_flag = !is.na(n_amr) & (n_amr <= 7 | n_non_amr <= 7),
      or      = ifelse(sparse_flag, NA_real_, or),
      ci_low  = ifelse(sparse_flag, NA_real_, ci_low),
      ci_high = ifelse(sparse_flag, NA_real_, ci_high),
      p_value = ifelse(sparse_flag, NA_real_, p_value)
    ) %>%
    select(-source_var, -source_level, -n_amr, -n_non_amr, -sparse_flag)

  attr(released, "level_counts_sdc") <- or_keyed %>%
    transmute(
      cohort, model_type, predictor, term,
      source_var, source_level,
      n_amr     = sdc_count(n_amr),
      n_non_amr = sdc_count(n_non_amr)
    )
  released
}

or_table <- suppress_sparse(or_raw, cohorts)
write_csv(or_table, "output/tables/step1b_sens_or_table.csv")
cat("  Saved step1b_sens_or_table.csv (", nrow(or_table), " rows)\n", sep = "")

write_csv(attr(or_table, "level_counts_sdc"),
          "output/tables/step1b_sens_term_level_counts.csv")
cat("  Saved step1b_sens_term_level_counts.csv (SDC-rounded, server-only)\n")


# =====================================================================
# VIF DIAGNOSTIC ON M2 DESIGN MATRIX (incl. age + sex)
# =====================================================================
vif_design <- function(data, cols) {
  cols_present <- intersect(cols, names(data))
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

# VIF design includes the unconditional always-adjust covariates.
vif_predictors <- c(PREDICTORS, "age", "sex")
vif_tbl <- imap_dfr(cohorts, function(d, name) {
  vif_design(d, vif_predictors) %>% mutate(cohort = name, .before = 1)
})
write_csv(vif_tbl, "output/tables/step1b_sens_vif.csv")
cat("  Saved step1b_sens_vif.csv\n")


# =====================================================================
# FOREST PLOT — FULLY ADJUSTED (M2) ONLY
# =====================================================================
# Same TERM_LABELS as step1_conditional_logistic.R. Adjustment-only
# terms (age, age^2, sex levels) are dropped from the plot — they are
# nuisance covariates, not the predictors of scientific interest.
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

# Terms that should NOT appear on the forest plot:
#   - adjustment-only nuisance covariates (age, age^2, sex levels)
#   - missing/unknown ascertainment-artefact rows (ethnicity6Missing,
#     imd_quintileunknown): their OR < 1 reflects incomplete coding,
#     not a protective effect. They stay IN the model but are not
#     displayed, mirroring the rate-plot treatment of NA/unknown
#     strata (Vicki feedback).
ADJUST_TERMS_PATTERN <- "^(age$|I\\(age\\^2\\)|sex[a-z]+)"
ARTEFACT_TERMS_PATTERN <- "Missing$|unknown$"

forest_df <- or_table %>%
  filter(model_type == "fully_adj",
         !is.na(or), !is.na(ci_low), !is.na(ci_high)) %>%
  filter(!grepl(ADJUST_TERMS_PATTERN, term),
         !grepl(ARTEFACT_TERMS_PATTERN, term))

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
      title    = "Step 1B: Resistant vs Non-resistant BSI within Hospital BSI Cohort (fully adjusted)",
      subtitle = "Unconditional logistic, has_amr ~ predictors + age + I(age^2) + sex; UKHSA HOHA / COHA / COCA proxies",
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

ggsave("output/figures/fig_step1b_sens_forest.png", p_forest,
       width = 12, height = 10, dpi = 300)
cat("  Saved fig_step1b_sens_forest.png\n")


cat("\n=== Step 1B (resistant vs non-resistant within BSI) complete ===\n")
