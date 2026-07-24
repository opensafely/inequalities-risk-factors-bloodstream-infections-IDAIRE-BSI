######################################################################
# IDAIRE-BSI: single release table for the two forest specifications
#
#   fully_adjusted_12_factor: established conditional logistic model
#   crude_matched_60_factor: one conditional logistic model per factor
#
# Both are reported for all, CA, and HA BSI case sets. Reference rows are
# inserted for the four categorical factors in the adjusted forest.
######################################################################

suppressPackageStartupMessages({
  library(tidyverse)
})


STEP1_CSV <- "output/tables/step1_or_table.csv"
FULL_CSV <- "output/tables/full_risk_factor_or_table.csv"
OUTPUT_CSV <- "output/release/risk_factor_or.csv"

dir.create(dirname(OUTPUT_CSV), recursive = TRUE, showWarnings = FALSE)

PREDICTORS <- c(
  "imd_quintile", "ethnicity6", "frailty", "abx_prior_year_cat",
  "abx_6w", "covid_6w", "diabetes", "ckd35", "copd", "cancer",
  "immunosuppression_dx", "care_home"
)

term_source <- function(term) {
  matches <- PREDICTORS[str_starts(term, PREDICTORS)]
  if (length(matches) == 0) return(NA_character_)
  matches[which.max(nchar(matches))]
}


adjusted <- read_csv(STEP1_CSV, show_col_types = FALSE) %>%
  filter(model_type == "fully_adj") %>%
  mutate(source_variable = map_chr(term, term_source)) %>%
  transmute(
    analysis = "fully_adjusted_12_factor",
    cohort,
    model = "fully_adjusted",
    outcome = "resistance-coded BSI versus no recorded BSI",
    section = "Prespecified factors",
    display_order = match(source_variable, PREDICTORS),
    variable = source_variable,
    label = term,
    raw_level = term,
    level = term,
    comparison = term,
    reference = FALSE,
    or,
    ci_low,
    ci_high,
    p_value,
    status = if_else(is.na(or), "suppressed_or_not_estimable", "estimated")
  )


reference_spec <- tribble(
  ~variable, ~label, ~raw_level, ~level, ~comparison,
  "imd_quintile", "Index of Multiple Deprivation",
  "5 (least deprived)", "5, least deprived", "Reference",
  "ethnicity6", "Ethnicity", "White", "White", "Reference",
  "frailty", "Frailty", "none", "None", "Reference",
  "abx_prior_year_cat", "Prior-year antibiotic courses",
  "0", "0", "Reference"
)

references <- crossing(
  cohort = c("all", "CA", "HA"),
  reference_spec
) %>%
  mutate(
    analysis = "fully_adjusted_12_factor",
    model = "fully_adjusted",
    outcome = "resistance-coded BSI versus no recorded BSI",
    section = "Prespecified factors",
    display_order = 0L,
    reference = TRUE,
    or = 1,
    ci_low = NA_real_,
    ci_high = NA_real_,
    p_value = NA_real_,
    status = "reference"
  ) %>%
  select(all_of(names(adjusted)))


full <- read_csv(FULL_CSV, show_col_types = FALSE) %>%
  mutate(analysis = "crude_matched_60_factor", .before = 1)


bind_rows(adjusted, references, full) %>%
  arrange(analysis, cohort, display_order, variable, desc(reference)) %>%
  write_csv(OUTPUT_CSV, na = "")

cat("Wrote", OUTPUT_CSV, "\n")
