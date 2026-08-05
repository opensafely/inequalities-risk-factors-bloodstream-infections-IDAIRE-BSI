######################################################################
# IDAIRE-BSI: first-recorded age-standardised rates and ITS
#
# Exact case numerators come from the patient-level first-recorded case
# dataset. Age-specific at-risk denominators come from the already run
# ehrQL measures. Direct standardisation uses the 2013 European Standard
# Population. Monthly unique-patient burden is not reported.
#
# One disclosure-controlled release table contains:
#   1. monthly age-standardised first-recorded rates;
#   2. segmented quasi-Poisson estimates with explicit boundaries;
#   3. IMD by boundary interaction estimates.
######################################################################

suppressPackageStartupMessages({
  library(tidyverse)
})


CASES_CSV <- "output/first_recorded_cases.csv.gz"
MEASURES_DIRS <- file.path(
  "output/measures_extended",
  c("2017_2018", "2019_2020", "2021_2022", "2023_2024", "2025")
)
OUTPUT_CSV <- "output/release/rates_its.csv"

WINDOW_START <- as.Date("2017-06-01")
WINDOW_END <- as.Date("2025-06-30")
COVID_START <- as.Date("2020-03-01")
POST_COVID_START <- as.Date("2022-01-01")

IMD_LEVELS <- c(
  "5 (least deprived)", "4", "3", "2", "1 (most deprived)"
)
AGE_LEVELS <- c(
  paste0(seq(0, 85, by = 5), "-", seq(4, 89, by = 5)),
  "90+"
)

ESP2013 <- tribble(
  ~age_band, ~esp_weight,
  "0-4", 5000,
  "5-9", 5500,
  "10-14", 5500,
  "15-19", 5500,
  "20-24", 6000,
  "25-29", 6000,
  "30-34", 6500,
  "35-39", 7000,
  "40-44", 7000,
  "45-49", 7000,
  "50-54", 7000,
  "55-59", 6500,
  "60-64", 6000,
  "65-69", 5500,
  "70-74", 5000,
  "75-79", 4000,
  "80-84", 2500,
  "85-89", 1500,
  "90+", 1000
)

dir.create(dirname(OUTPUT_CSV), recursive = TRUE, showWarnings = FALSE)


as_flag <- function(x) {
  tolower(as.character(x)) %in% c("1", "true", "t")
}

round5 <- function(x) round(x / 5) * 5

month_number <- function(date) {
  12L * (lubridate::year(date) - lubridate::year(WINDOW_START)) +
    lubridate::month(date) - lubridate::month(WINDOW_START)
}

COVID_TIME <- month_number(COVID_START)
POST_COVID_TIME <- month_number(POST_COVID_START)


# =====================================================================
# EXACT FIRST-RECORDED NUMERATORS
# =====================================================================
cases <- read_csv(
  CASES_CSV,
  col_types = cols(index_date = col_date()),
  show_col_types = FALSE
) %>%
  transmute(
    index_date,
    age = suppressWarnings(as.numeric(age)),
    imd_quintile = as.character(imd_quintile),
    bsi_acquisition = as.character(bsi_acquisition),
    has_amr = as_flag(has_amr)
  ) %>%
  filter(
    index_date >= WINDOW_START,
    index_date <= WINDOW_END,
    bsi_acquisition %in% c("CA", "HA"),
    !is.na(age),
    age >= 0,
    age <= 110
  ) %>%
  mutate(
    interval_start = as.Date(format(index_date, "%Y-%m-01")),
    age_band = cut(
      age,
      breaks = c(seq(0, 90, by = 5), Inf),
      right = FALSE,
      labels = AGE_LEVELS
    ),
    age_band = as.character(age_band)
  )

case_events <- bind_rows(
  cases %>% mutate(acquisition = "all"),
  cases %>% mutate(acquisition = bsi_acquisition)
) %>%
  select(-bsi_acquisition)

case_events <- bind_rows(
  case_events %>% mutate(outcome = "bsi"),
  case_events %>% filter(has_amr) %>%
    mutate(outcome = "resistance_coded_bsi")
)

overall_counts <- case_events %>%
  count(outcome, acquisition, interval_start, age_band, name = "numerator")

imd_counts <- case_events %>%
  filter(acquisition == "all", imd_quintile %in% IMD_LEVELS) %>%
  count(
    outcome, acquisition, imd_quintile, interval_start, age_band,
    name = "numerator"
  )


# =====================================================================
# EXISTING AT-RISK DENOMINATORS
# =====================================================================
read_denominator <- function(file_name, by_imd = FALSE) {
  paths <- file.path(MEASURES_DIRS, file_name)
  d <- map_dfr(paths, ~ read_csv(.x, show_col_types = FALSE))
  if (!by_imd) d$imd_quintile <- "All"

  d %>%
    transmute(
      interval_start = as.Date(interval_start),
      age_band = as.character(age_band),
      imd_quintile = as.character(imd_quintile),
      denominator = suppressWarnings(as.numeric(denominator))
    ) %>%
    filter(
      interval_start >= WINDOW_START,
      interval_start <= WINDOW_END,
      age_band %in% AGE_LEVELS,
      !is.na(denominator),
      denominator > 0
    ) %>%
    distinct()
}

overall_denominator <- read_denominator("first_recorded_bsi_all.csv")
imd_denominator <- read_denominator(
  "first_recorded_bsi_all_imd.csv", by_imd = TRUE
) %>%
  filter(imd_quintile %in% IMD_LEVELS)

if (n_distinct(overall_denominator$interval_start) != 97L) {
  stop("Overall at-risk denominator does not contain all 97 study months.")
}
if (n_distinct(imd_denominator$interval_start) != 97L) {
  stop("IMD at-risk denominator does not contain all 97 study months.")
}

overall_raw <- crossing(
  overall_denominator,
  outcome = c("bsi", "resistance_coded_bsi"),
  acquisition = c("all", "CA", "HA")
) %>%
  left_join(
    overall_counts,
    by = c("outcome", "acquisition", "interval_start", "age_band")
  ) %>%
  mutate(numerator = replace_na(numerator, 0L))

imd_raw <- crossing(
  imd_denominator,
  outcome = c("bsi", "resistance_coded_bsi")
) %>%
  mutate(acquisition = "all") %>%
  left_join(
    imd_counts,
    by = c(
      "outcome", "acquisition", "imd_quintile",
      "interval_start", "age_band"
    )
  ) %>%
  mutate(numerator = replace_na(numerator, 0L))

raw <- bind_rows(overall_raw, imd_raw) %>%
  mutate(
    event_definition = "first_recorded",
    age_band = factor(age_band, levels = AGE_LEVELS)
  )


# =====================================================================
# DIRECT AGE STANDARDISATION
# =====================================================================
standardise_one <- function(data) {
  d <- data %>%
    left_join(ESP2013, by = c("age_band" = "age_band")) %>%
    filter(!is.na(esp_weight), denominator > 0)

  if (nrow(d) == 0 || sum(d$esp_weight) <= 0) {
    return(tibble(
      numerator = NA_real_, denominator = NA_real_,
      estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_
    ))
  }

  d <- d %>%
    mutate(
      weight = esp_weight / sum(esp_weight),
      age_rate = numerator / denominator,
      variance_component = weight^2 * numerator / denominator^2
    )

  multiplier <- 12 * 100000
  rate <- sum(d$weight * d$age_rate) * multiplier
  se <- sqrt(sum(d$variance_component)) * multiplier

  tibble(
    numerator = sum(d$numerator),
    denominator = sum(d$denominator),
    estimate = rate,
    ci_low = max(0, rate - 1.96 * se),
    ci_high = rate + 1.96 * se
  )
}

monthly <- raw %>%
  group_by(
    event_definition, outcome, acquisition, imd_quintile, interval_start
  ) %>%
  group_modify(~ standardise_one(.x)) %>%
  ungroup() %>%
  mutate(sparse = numerator > 0 & numerator <= 7) %>%
  transmute(
    record_type = "monthly_age_standardised_rate",
    event_definition,
    outcome,
    acquisition,
    imd_quintile,
    interval_start,
    parameter = "Age-standardised rate",
    term = NA_character_,
    estimate = if_else(sparse, NA_real_, round(estimate, 3)),
    ci_low = if_else(sparse, NA_real_, round(ci_low, 3)),
    ci_high = if_else(sparse, NA_real_, round(ci_high, 3)),
    p_value = NA_real_,
    numerator = if_else(sparse, NA_real_, round5(numerator)),
    denominator = round5(denominator),
    unit = "per 100000 person-years",
    note = paste(
      "Exact first-recorded case numerators; directly standardised",
      "to ESP2013 using eligible OpenSAFELY-TPP at-risk denominators."
    )
  )


# =====================================================================
# SEGMENTED ITS DESIGN
# =====================================================================
add_design <- function(data) {
  data %>%
    mutate(
      time = month_number(interval_start),
      step_covid = as.integer(interval_start >= COVID_START),
      time_after_covid = pmax(0L, time - COVID_TIME),
      step_post_covid = as.integer(interval_start >= POST_COVID_START),
      time_after_post_covid = pmax(0L, time - POST_COVID_TIME),
      month = factor(lubridate::month(interval_start), levels = 1:12),
      age_band = factor(age_band, levels = AGE_LEVELS)
    )
}

tidy_quasi <- function(model) {
  coefficients <- summary(model)$coefficients
  z <- qnorm(0.975)
  tibble(
    term = rownames(coefficients),
    beta = coefficients[, "Estimate"],
    se = coefficients[, "Std. Error"],
    estimate = exp(beta),
    ci_low = exp(beta - z * se),
    ci_high = exp(beta + z * se),
    p_value = coefficients[, "Pr(>|t|)"]
  )
}

model_placeholder <- function(data, scope, note) {
  tibble(
    record_type = scope,
    event_definition = first(data$event_definition),
    outcome = first(data$outcome),
    acquisition = first(data$acquisition),
    imd_quintile = if_else(scope == "its_overall", "All", "Multiple"),
    interval_start = as.Date(NA),
    parameter = "Not estimable",
    term = NA_character_,
    estimate = NA_real_,
    ci_low = NA_real_,
    ci_high = NA_real_,
    p_value = NA_real_,
    numerator = NA_real_,
    denominator = NA_real_,
    unit = "rate ratio",
    note = note
  )
}

fit_overall <- function(data) {
  d <- data %>%
    filter(imd_quintile == "All", denominator > 0) %>%
    add_design()

  if (nrow(d) < 100 || n_distinct(d$interval_start) < 97) {
    return(model_placeholder(d, "its_overall", "Insufficient monthly cells."))
  }

  tryCatch({
    model1 <- suppressWarnings(glm(
      numerator ~ offset(log(denominator)) + age_band + time +
        step_covid + time_after_covid + step_post_covid +
        time_after_post_covid + month,
      family = quasipoisson,
      data = d
    ))
    if (!isTRUE(model1$converged)) stop("First-stage model did not converge.")

    d <- d %>%
      mutate(model_residual = residuals(model1, type = "deviance")) %>%
      arrange(age_band, interval_start) %>%
      group_by(age_band) %>%
      mutate(lag_residual = lag(model_residual)) %>%
      ungroup() %>%
      filter(!is.na(lag_residual))

    model2 <- suppressWarnings(glm(
      numerator ~ offset(log(denominator)) + age_band + time +
        step_covid + time_after_covid + step_post_covid +
        time_after_post_covid + month + lag_residual,
      family = quasipoisson,
      data = d
    ))
    if (!isTRUE(model2$converged)) stop("Second-stage model did not converge.")

    labels <- tribble(
      ~term, ~parameter,
      "time", "Pre-COVID monthly slope",
      "step_covid", "Level change at March 2020",
      "time_after_covid", "Monthly slope change at March 2020",
      "step_post_covid", "Level change at January 2022",
      "time_after_post_covid", "Monthly slope change at January 2022"
    )

    tidy_quasi(model2) %>%
      inner_join(labels, by = "term") %>%
      transmute(
        record_type = "its_overall",
        event_definition = first(d$event_definition),
        outcome = first(d$outcome),
        acquisition = first(d$acquisition),
        imd_quintile = "All",
        interval_start = as.Date(NA),
        parameter,
        term,
        estimate = round(estimate, 4),
        ci_low = round(ci_low, 4),
        ci_high = round(ci_high, 4),
        p_value = signif(p_value, 3),
        numerator = NA_real_,
        denominator = NA_real_,
        unit = "rate ratio",
        note = paste(
          "Age, seasonality, denominator, and lag-1 deviance residual",
          "adjusted segmented quasi-Poisson model with explicit boundaries."
        )
      )
  }, error = function(e) {
    model_placeholder(d, "its_overall", paste("Model failed:", e$message))
  })
}

fit_imd_interaction <- function(data) {
  d <- data %>%
    filter(imd_quintile %in% IMD_LEVELS, denominator > 0) %>%
    mutate(imd_quintile = factor(imd_quintile, levels = IMD_LEVELS)) %>%
    add_design()

  if (nrow(d) < 300 || n_distinct(d$interval_start) < 97) {
    return(model_placeholder(
      d, "its_imd_interaction", "Insufficient IMD by month cells."
    ))
  }

  tryCatch({
    model <- suppressWarnings(glm(
      numerator ~ offset(log(denominator)) + age_band + time +
        step_covid + time_after_covid + step_post_covid +
        time_after_post_covid + imd_quintile +
        imd_quintile:step_covid + imd_quintile:step_post_covid + month,
      family = quasipoisson,
      data = d
    ))
    if (!isTRUE(model$converged)) stop("IMD interaction model did not converge.")

    no_covid_interaction <- update(
      model, . ~ . - imd_quintile:step_covid
    )
    no_post_interaction <- update(
      model, . ~ . - imd_quintile:step_post_covid
    )
    no_boundary_interactions <- update(
      model,
      . ~ . - imd_quintile:step_covid - imd_quintile:step_post_covid
    )
    p_covid <- anova(no_covid_interaction, model, test = "F")$`Pr(>F)`[2]
    p_post <- anova(no_post_interaction, model, test = "F")$`Pr(>F)`[2]
    p_all <- anova(no_boundary_interactions, model, test = "F")$`Pr(>F)`[2]

    terms <- tidy_quasi(model) %>%
      filter(str_detect(term, "imd_quintile")) %>%
      transmute(
        record_type = "its_imd_interaction",
        event_definition = first(d$event_definition),
        outcome = first(d$outcome),
        acquisition = first(d$acquisition),
        imd_quintile = "Multiple",
        interval_start = as.Date(NA),
        parameter = case_when(
          str_detect(term, "step_covid") ~ "IMD by March 2020 level change",
          str_detect(term, "step_post_covid") ~
            "IMD by January 2022 level change",
          TRUE ~ "IMD main effect in the pre-COVID period"
        ),
        term,
        estimate = round(estimate, 4),
        ci_low = round(ci_low, 4),
        ci_high = round(ci_high, 4),
        p_value = signif(p_value, 3),
        numerator = NA_real_,
        denominator = NA_real_,
        unit = "rate ratio",
        note = paste(
          "Age and seasonality adjusted segmented quasi-Poisson model",
          "with explicit boundaries."
        )
      )

    joint_rows <- tribble(
      ~parameter, ~term, ~p_value,
      "Joint IMD by March 2020 level change",
      "imd_quintile:step_covid (joint)", p_covid,
      "Joint IMD by January 2022 level change",
      "imd_quintile:step_post_covid (joint)", p_post,
      "Joint IMD by both period boundaries",
      "imd_quintile:period_boundaries (joint)", p_all
    ) %>%
      transmute(
        record_type = "its_imd_interaction",
        event_definition = first(d$event_definition),
        outcome = first(d$outcome),
        acquisition = first(d$acquisition),
        imd_quintile = "Multiple",
        interval_start = as.Date(NA),
        parameter,
        term,
        estimate = NA_real_,
        ci_low = NA_real_,
        ci_high = NA_real_,
        p_value = signif(p_value, 3),
        numerator = NA_real_,
        denominator = NA_real_,
        unit = "rate ratio",
        note = "Quasi-F comparison with the specified interaction removed."
      )

    bind_rows(terms, joint_rows)
  }, error = function(e) {
    model_placeholder(
      d, "its_imd_interaction", paste("Model failed:", e$message)
    )
  })
}


overall_groups <- raw %>%
  filter(imd_quintile == "All") %>%
  group_by(event_definition, outcome, acquisition) %>%
  group_split()
imd_groups <- raw %>%
  filter(imd_quintile %in% IMD_LEVELS, acquisition == "all") %>%
  group_by(event_definition, outcome, acquisition) %>%
  group_split()

its_overall <- map_dfr(overall_groups, fit_overall)
its_imd <- map_dfr(imd_groups, fit_imd_interaction)

bind_rows(its_overall, its_imd, monthly) %>%
  write_csv(OUTPUT_CSV, na = "")

cat("Wrote", OUTPUT_CSV, "\n")
