######################################################################
# IDAIRE-BSI Step 1 + GP contact frequency (additional analysis, Jul 2026)
#
# Adds the attended-GP-contact variable to the primary matched case-
# control model WITHOUT re-running matching. The contact column is
# joined onto the existing step1 model frame:
#   - cases:    output/dataset_contact_cohort.csv.gz (by patient_id)
#   - controls: output/dataset_controls_inherited.csv.gz (contact cols
#               added in the inherited pass; already carried in the frame)
#
# Three models on the primary ("all") cohort:
#   C0  contact only      : case ~ gp_contact_cat + strata(set_id)
#   C1  full + contact    : case ~ 12 predictors + gp_contact_cat + strata
#   C2  full - abx + cont : drops both antibiotic terms, to show how much
#                           of the contact signal overlaps prior antibiotics
#
# Collinearity (the meeting's concern): Spearman correlation between the
# attended-contact count and the prior-year antibiotic count, plus the
# contact odds ratio with and without the antibiotic terms in the model.
#
# Outputs (SDC: counts rounded to 5, cells 1-7 suppressed; no raw counts):
#   output/tables/step1_contact_or_table.csv
#   output/tables/step1_contact_collinearity.csv
######################################################################

suppressMessages({
  library(dplyr); library(readr); library(survival); library(tidyr); library(broom)
})

MATCHED_CSV  <- "output/matched/matched_combined_round3.csv.gz"
CASES_CSV    <- "output/dataset.csv.gz"
CONTROLS_CSV <- "output/dataset_controls_inherited.csv.gz"
CONTACT_CSV  <- "output/dataset_contact_cohort.csv.gz"

dir.create("output/tables", showWarnings = FALSE, recursive = TRUE)
round5    <- function(x) round(x / 5) * 5
sdc_count <- function(n) ifelse(n > 0 & n <= 7, NA_real_, round5(n))

PREDICTORS <- c(
  "imd_quintile", "ethnicity6", "frailty",
  "abx_prior_year_cat", "abx_6w", "covid_6w",
  "diabetes", "ckd35", "copd", "cancer",
  "immunosuppression_dx", "care_home"
)
BOOL_COLS <- c("abx_6w", "covid_6w", "diabetes", "ckd35", "copd",
               "cancer", "immunosuppression_dx", "care_home")
CONTACT_LEVELS <- c("0", "1-2", "3-5", "6+")

# ---------- load + join contact ----------
matched <- read_csv(MATCHED_CSV, show_col_types = FALSE) %>%
  mutate(case = as.integer(case == 1 | case == TRUE | case == "True" | case == "1")) %>%
  select(patient_id, set_id, case)
cases    <- read_csv(CASES_CSV,    show_col_types = FALSE)
controls <- read_csv(CONTROLS_CSV, show_col_types = FALSE)
contact  <- read_csv(CONTACT_CSV,  show_col_types = FALSE) %>%
  select(patient_id, gp_contact_12m, gp_contact_cat)

df_cases <- matched %>% filter(case == 1) %>%
  inner_join(cases, by = "patient_id") %>%
  left_join(contact, by = "patient_id")            # cases: contact from cohort file
df_controls <- matched %>% filter(case == 0) %>%
  inner_join(controls, by = c("patient_id", "set_id"))  # controls: contact already in file

chr_cols <- intersect(c("abx_prior_year_cat", "frailty", "imd_quintile",
                        "ethnicity6", "gp_contact_cat"),
                      intersect(names(df_cases), names(df_controls)))
df_cases    <- df_cases    %>% mutate(across(all_of(chr_cols), as.character))
df_controls <- df_controls %>% mutate(across(all_of(chr_cols), as.character))

df <- bind_rows(df_cases, df_controls) %>%
  mutate(
    case = as.integer(case),
    imd_quintile       = factor(imd_quintile,
                                levels = c("5 (least deprived)", "4", "3", "2",
                                           "1 (most deprived)", "unknown")),
    ethnicity6         = factor(ethnicity6,
                                levels = c("White", "Asian or Asian British",
                                           "Black or Black British",
                                           "Chinese or Other Ethnic Groups",
                                           "Mixed", "Missing")),
    frailty            = factor(frailty, levels = c("none", "mild", "moderate", "severe")),
    abx_prior_year_cat = factor(abx_prior_year_cat, levels = c("0", "1", "2-3", "4+")),
    gp_contact_cat     = factor(gp_contact_cat, levels = CONTACT_LEVELS),
    across(all_of(intersect(BOOL_COLS, names(.))),
           ~ . == "True" | . == "TRUE" | . == TRUE | . == "1")
  ) %>%
  filter(!is.na(gp_contact_cat))

# ---------- fit helper ----------
fit_contact <- function(data, model_type, rhs) {
  f <- as.formula(paste("case ~", paste(rhs, collapse = " + "), "+ strata(set_id)"))
  m <- tryCatch(clogit(f, data = data), error = function(e) NULL)
  if (is.null(m)) return(tibble())
  broom::tidy(m, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(grepl("gp_contact_cat", term)) %>%
    transmute(model_type,
              term = sub("gp_contact_cat", "contact ", term),
              or = round(estimate, 3),
              ci_low = round(conf.low, 3), ci_high = round(conf.high, 3),
              p_value = p.value)
}

or_tbl <- bind_rows(
  fit_contact(df, "contact_only",      "gp_contact_cat"),
  fit_contact(df, "full_plus_contact", c(PREDICTORS, "gp_contact_cat")),
  fit_contact(df, "full_minus_abx",    c(setdiff(PREDICTORS, c("abx_prior_year_cat", "abx_6w")),
                                         "gp_contact_cat"))
)

# ---------- SDC: suppress contact levels with sparse case/control counts ----------
lvl_counts <- df %>%
  mutate(grp = ifelse(case == 1, "cases", "controls")) %>%
  count(gp_contact_cat, grp) %>%
  pivot_wider(names_from = grp, values_from = n, values_fill = 0)
if (!"cases"    %in% names(lvl_counts)) lvl_counts$cases    <- 0L
if (!"controls" %in% names(lvl_counts)) lvl_counts$controls <- 0L
lvl_counts <- lvl_counts %>%
  mutate(cases = sdc_count(cases), controls = sdc_count(controls),
         suppress = is.na(cases) | is.na(controls))
suppress_lvls <- lvl_counts %>% filter(suppress) %>% pull(gp_contact_cat) %>% as.character()
if (nrow(or_tbl) > 0) {
  or_tbl <- or_tbl %>%
    mutate(across(c(or, ci_low, ci_high),
                  ~ ifelse(sub("contact ", "", term) %in% suppress_lvls, NA_real_, .)))
} else {
  message("No contact OR rows produced (models did not fit); writing empty table.")
  or_tbl <- tibble(model_type = character(), term = character(),
                   or = numeric(), ci_low = numeric(), ci_high = numeric(),
                   p_value = numeric())
}

write_csv(or_tbl, "output/tables/step1_contact_or_table.csv")

# ---------- collinearity with prior antibiotics ----------
abx_num <- df %>%
  mutate(abx_n = recode(as.character(abx_prior_year_cat),
                        "0" = 0, "1" = 1, "2-3" = 2.5, "4+" = 5, .default = NA_real_),
         contact_n = suppressWarnings(as.numeric(gp_contact_12m)))
rho <- suppressWarnings(cor(abx_num$contact_n, abx_num$abx_n,
                            method = "spearman", use = "complete.obs"))
collin <- tibble(
  metric = c("spearman_contact_vs_abx_prior_year",
             "contact6plus_OR_full_with_abx",
             "contact6plus_OR_full_without_abx"),
  value  = c(round(rho, 3),
             or_tbl %>% filter(model_type == "full_plus_contact",
                               grepl("6\\+", term)) %>% pull(or) %>% first(),
             or_tbl %>% filter(model_type == "full_minus_abx",
                               grepl("6\\+", term)) %>% pull(or) %>% first())
)
write_csv(collin, "output/tables/step1_contact_collinearity.csv")

cat("step1_with_contact done. Spearman(contact, abx) =", round(rho, 3), "\n")
print(or_tbl)
