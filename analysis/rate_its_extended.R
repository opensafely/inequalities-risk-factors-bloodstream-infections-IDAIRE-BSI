######################################################################
# IDAIRE-BSI: age-standardised monthly rates and interrupted time series
#
# Inputs are age and IMD-specific ehrQL measures. Direct standardisation
# uses the 2013 European Standard Population. The numerator and
# denominator both come from the eligible OpenSAFELY-TPP population.
#
# One disclosure-controlled release table contains:
#   1. monthly age-standardised rates;
#   2. age-adjusted segmented quasi-Poisson model estimates;
#   3. IMD by period interaction estimates.
######################################################################

suppressPackageStartupMessages({
  library(tidyverse)
})


MEASURES_DIRS <- file.path(
  "output/measures_extended",
  c("2017_2018", "2019_2020", "2021_2022", "2023_2024", "2025")
)
OUTPUT_CSV <- "output/release/rates_its.csv"

WINDOW_START <- as.Date("2017-06-01")
WINDOW_END <- as.Date("2025-06-30")
COVID_START <- as.Date("2020-03-01")
COVID_END <- as.Date("2021-12-31")

IMD_LEVELS <- c(
  "5 (least deprived)", "4", "3", "2", "1 (most deprived)"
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

MEASURE_SPEC <- crossing(
  event_definition = c("monthly_unique", "first_recorded"),
  outcome = c("bsi", "resistance_coded_bsi"),
  acquisition = c("all", "CA", "HA")
) %>%
  mutate(
    file_stem = paste(
      event_definition,
      if_else(outcome == "bsi", "bsi", "resistant_bsi"),
      tolower(acquisition),
      sep = "_"
    )
  )

MEASURE_SPEC <- bind_rows(
  MEASURE_SPEC,
  crossing(
    event_definition = c("monthly_unique", "first_recorded"),
    outcome = c("bsi", "resistance_coded_bsi")
  ) %>%
    mutate(
      acquisition = "all",
      file_stem = paste(
        event_definition,
        if_else(outcome == "bsi", "bsi", "resistant_bsi"),
        "all_imd",
        sep = "_"
      )
    )
)

dir.create(dirname(OUTPUT_CSV), recursive = TRUE, showWarnings = FALSE)


read_one_measure <- function(event_definition, outcome, acquisition, file_stem) {
  paths <- file.path(MEASURES_DIRS, paste0(file_stem, ".csv"))
  d <- map_dfr(
    paths,
    ~ read_csv(.x, show_col_types = FALSE)
  )
  if (!"imd_quintile" %in% names(d)) {
    d$imd_quintile <- "All"
  }
  d %>%
    transmute(
      event_definition,
      outcome,
      acquisition,
      interval_start = as.Date(interval_start),
      interval_end = as.Date(interval_end),
      age_band = as.character(age_band),
      imd_quintile = as.character(imd_quintile),
      numerator = suppressWarnings(as.numeric(numerator)),
      denominator = suppressWarnings(as.numeric(denominator))
    )
}

raw <- pmap_dfr(MEASURE_SPEC, read_one_measure) %>%
  filter(
    interval_start >= WINDOW_START,
    interval_start <= WINDOW_END,
    age_band %in% ESP2013$age_band,
    !is.na(denominator),
    denominator > 0
  )

scoped <- raw


standardise_one <- function(data) {
  d <- data %>%
    left_join(ESP2013, by = "age_band") %>%
    filter(!is.na(esp_weight), denominator > 0, !is.na(numerator))

  if (nrow(d) == 0 || sum(d$esp_weight) <= 0) {
    return(tibble(
      numerator = NA_real_,
      denominator = NA_real_,
      estimate = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_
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

monthly <- scoped %>%
  # CA and HA supplement series are reported overall. IMD-specific monthly
  # series are retained for the all-acquisition analyses only, keeping the
  # single release file below OpenSAFELY's 5000-row limit.
  filter(imd_quintile == "All" | acquisition == "all") %>%
  group_by(
    event_definition, outcome, acquisition, imd_quintile,
    interval_start, interval_end
  ) %>%
  group_modify(~ standardise_one(.x)) %>%
  ungroup() %>%
  transmute(
    record_type = "monthly_age_standardised_rate",
    event_definition,
    outcome,
    acquisition,
    imd_quintile,
    interval_start,
    parameter = "Age-standardised rate",
    term = NA_character_,
    estimate = round(estimate, 3),
    ci_low = round(ci_low, 3),
    ci_high = round(ci_high, 3),
    p_value = NA_real_,
    numerator = round(numerator / 5) * 5,
    denominator = round(denominator / 5) * 5,
    unit = "per 100000 person-years",
    note = paste(
      "Directly standardised to ESP2013 using eligible",
      "OpenSAFELY-TPP registered-population denominators."
    )
  )


add_design <- function(data) {
  month_order <- sort(unique(data$interval_start))
  data %>%
    mutate(
      time = match(interval_start, month_order),
      period = case_when(
        interval_start < COVID_START ~ "pre_covid",
        interval_start <= COVID_END ~ "during_covid",
        TRUE ~ "post_covid"
      ),
      period = factor(
        period,
        levels = c("pre_covid", "during_covid", "post_covid")
      ),
      month = factor(lubridate::month(interval_start), levels = 1:12),
      age_band = factor(age_band, levels = ESP2013$age_band)
    ) %>%
    mutate(
      time_c = time - max(time[period == "pre_covid"], na.rm = TRUE)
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
    filter(imd_quintile == "All") %>%
    filter(!is.na(numerator), denominator > 0) %>%
    add_design()

  if (nrow(d) < 100 || n_distinct(d$period) < 3) {
    return(model_placeholder(d, "its_overall", "Insufficient monthly cells."))
  }

  tryCatch({
    model1 <- suppressWarnings(glm(
      numerator ~ offset(log(denominator)) +
        age_band + time_c + period + time_c:period + month,
      family = quasipoisson,
      data = d
    ))
    if (!isTRUE(model1$converged)) stop("First-stage model did not converge.")
    d <- d %>%
      mutate(
        model_residual = residuals(model1, type = "deviance")
      ) %>%
      arrange(age_band, interval_start) %>%
      group_by(age_band) %>%
      mutate(lag_residual = lag(model_residual)) %>%
      ungroup() %>%
      filter(!is.na(lag_residual))
    model2 <- suppressWarnings(glm(
      numerator ~ offset(log(denominator)) +
        age_band + time_c + period + time_c:period + month + lag_residual,
      family = quasipoisson,
      data = d
    ))
    if (!isTRUE(model2$converged)) stop("Second-stage model did not converge.")

    labels <- tribble(
      ~term, ~parameter,
      "time_c", "Pre-COVID monthly slope",
      "periodduring_covid", "Level change at March 2020",
      "periodpost_covid", "Level change at January 2022",
      "time_c:periodduring_covid", "Monthly slope change during COVID-19",
      "time_c:periodpost_covid", "Monthly slope change after COVID-19"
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
          "Age, seasonality, denominator, and lag-1 deviance",
          "residual adjusted segmented quasi-Poisson model."
        )
      )
  }, error = function(e) {
    model_placeholder(d, "its_overall", paste("Model failed:", e$message))
  })
}


fit_imd_interaction <- function(data) {
  d <- data %>%
    filter(
      imd_quintile %in% IMD_LEVELS,
      !is.na(numerator),
      denominator > 0
    ) %>%
    mutate(imd_quintile = factor(imd_quintile, levels = IMD_LEVELS)) %>%
    add_design()

  if (nrow(d) < 300 || n_distinct(d$period) < 3) {
    return(model_placeholder(
      d, "its_imd_interaction", "Insufficient IMD by month cells."
    ))
  }

  tryCatch({
    model <- suppressWarnings(glm(
      numerator ~ offset(log(denominator)) +
        age_band + time_c + period + imd_quintile +
        time_c:period + imd_quintile:period + month,
      family = quasipoisson,
      data = d
    ))
    if (!isTRUE(model$converged)) stop("IMD interaction model did not converge.")
    reduced <- update(model, . ~ . - imd_quintile:period)
    joint_p <- anova(reduced, model, test = "F")$`Pr(>F)`[2]

    terms <- tidy_quasi(model) %>%
      filter(str_detect(term, "imd_quintile")) %>%
      transmute(
        record_type = "its_imd_interaction",
        event_definition = first(d$event_definition),
        outcome = first(d$outcome),
        acquisition = first(d$acquisition),
        imd_quintile = "Multiple",
        interval_start = as.Date(NA),
        parameter = if_else(
          str_detect(term, ":"),
          "IMD by period interaction",
          "IMD main effect in the pre-COVID period"
        ),
        term,
        estimate = round(estimate, 4),
        ci_low = round(ci_low, 4),
        ci_high = round(ci_high, 4),
        p_value = signif(p_value, 3),
        numerator = NA_real_,
        denominator = NA_real_,
        unit = "rate ratio",
        note = "Age and seasonality adjusted segmented quasi-Poisson model."
      )

    bind_rows(
      terms,
      tibble(
        record_type = "its_imd_interaction",
        event_definition = first(d$event_definition),
        outcome = first(d$outcome),
        acquisition = first(d$acquisition),
        imd_quintile = "Multiple",
        interval_start = as.Date(NA),
        parameter = "Joint IMD by period interaction",
        term = "imd_quintile:period (joint)",
        estimate = NA_real_,
        ci_low = NA_real_,
        ci_high = NA_real_,
        p_value = signif(joint_p, 3),
        numerator = NA_real_,
        denominator = NA_real_,
        unit = "rate ratio",
        note = "Quasi-F comparison with the interaction removed."
      )
    )
  }, error = function(e) {
    model_placeholder(
      d, "its_imd_interaction", paste("Model failed:", e$message)
    )
  })
}


model_groups <- raw %>%
  group_by(event_definition, outcome, acquisition) %>%
  group_split()

its_overall <- map_dfr(model_groups, fit_overall)
its_imd <- model_groups %>%
  keep(~ first(.x$acquisition) == "all") %>%
  map_dfr(fit_imd_interaction)

# Put model rows first so automatic CSV readers infer term and p-value
# columns from populated values rather than the blank monthly fields.
bind_rows(its_overall, its_imd, monthly) %>%
  write_csv(OUTPUT_CSV, na = "")

cat("Wrote", OUTPUT_CSV, "\n")
