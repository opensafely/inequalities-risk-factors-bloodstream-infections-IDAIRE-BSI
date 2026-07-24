######################################################################
# IDAIRE-BSI: first-recorded BSI interrupted time-series analysis
#
# Inputs are SDC-processed ehrQL measures. The model specification matches
# analysis/its_analysis.R:
#   quasi-Poisson with an offset for the monthly at-risk denominator;
#   secular time, three pandemic periods, time by period interactions;
#   calendar-month seasonality; and a two-stage lag-1 deviance residual
#   adjustment for the overall models.
#
# The output is intentionally table-only. Publication figures are generated
# outside the SDE from the released aggregate monthly series and estimates.
######################################################################

suppressPackageStartupMessages({
  library(broom)
  library(tidyverse)
})


MEASURES_DIR <- "output/measures_first_recorded"
TABLE_DIR <- "output/tables_its_first_recorded"

COVID_START <- as.Date("2020-03-01")
COVID_END <- as.Date("2021-12-31")
POST_START <- as.Date("2022-01-01")
WINDOW_START <- as.Date("2017-06-01")
WINDOW_END <- as.Date("2025-06-30")

PERIOD_LEVELS <- c("pre_covid", "during_covid", "post_covid")
IMD_LEVELS <- c(
  "5 (least deprived)", "4", "3", "2", "1 (most deprived)"
)
IMD_REFERENCE <- "5 (least deprived)"

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)


read_measure <- function(path, outcome, scope, imd = "All") {
  d <- read_csv(path, show_col_types = FALSE) %>%
    mutate(
      interval_start = as.Date(interval_start),
      interval_end = as.Date(interval_end),
      numerator = suppressWarnings(as.numeric(numerator)),
      denominator = suppressWarnings(as.numeric(denominator)),
      ratio = suppressWarnings(as.numeric(ratio)),
      outcome = outcome,
      scope = scope
    )
  if (!"imd_quintile" %in% names(d)) {
    d$imd_quintile <- imd
  }
  d %>%
    select(
      outcome, scope, imd_quintile, interval_start, interval_end,
      numerator, denominator, ratio
    )
}


monthly <- bind_rows(
  read_measure(
    file.path(MEASURES_DIR, "first_recorded_bsi_rate.csv"),
    "First-recorded BSI", "overall"
  ),
  read_measure(
    file.path(MEASURES_DIR, "first_recorded_resistant_bsi_rate.csv"),
    "First-recorded resistance-coded BSI", "overall"
  ),
  read_measure(
    file.path(MEASURES_DIR, "first_recorded_bsi_rate_by_imd.csv"),
    "First-recorded BSI", "imd"
  ),
  read_measure(
    file.path(
      MEASURES_DIR, "first_recorded_resistant_bsi_rate_by_imd.csv"
    ),
    "First-recorded resistance-coded BSI", "imd"
  )
) %>%
  filter(interval_start >= WINDOW_START, interval_start <= WINDOW_END) %>%
  arrange(outcome, scope, imd_quintile, interval_start)

write_csv(
  monthly,
  file.path(TABLE_DIR, "first_recorded_monthly.csv"),
  na = ""
)


add_design <- function(d) {
  d <- d %>%
    arrange(interval_start) %>%
    mutate(
      period = case_when(
        interval_start < COVID_START ~ "pre_covid",
        interval_start <= COVID_END ~ "during_covid",
        TRUE ~ "post_covid"
      ),
      period = factor(period, levels = PERIOD_LEVELS),
      month = factor(lubridate::month(interval_start), levels = 1:12)
    )
  ordered_months <- sort(unique(d$interval_start))
  d$time <- match(d$interval_start, ordered_months)
  centre <- max(d$time[d$period == "pre_covid"], na.rm = TRUE)
  d$time_c <- d$time - centre
  d
}


tidy_scaled <- function(model, dispersion) {
  sm <- summary(model)$coefficients
  est <- sm[, "Estimate"]
  se_unscaled <- sm[, "Std. Error"] / sqrt(summary(model)$dispersion)
  se <- se_unscaled * sqrt(dispersion)
  z <- qnorm(0.975)
  tibble(
    term = rownames(sm),
    estimate = est,
    std_error = se,
    rr = exp(est),
    rr_low = exp(est - z * se),
    rr_high = exp(est + z * se),
    p_value = 2 * pnorm(-abs(est / se))
  )
}


placeholder <- function(outcome, model_scope, note) {
  tibble(
    outcome = outcome,
    model_scope = model_scope,
    parameter = "Not estimable in local dummy or sparse data",
    term = NA_character_,
    rr = NA_real_,
    rr_low = NA_real_,
    rr_high = NA_real_,
    p_value = NA_real_,
    note = note
  )
}


fit_overall <- function(d, outcome_label) {
  d <- d %>%
    filter(
      !is.na(numerator), !is.na(denominator), denominator > 0
    ) %>%
    add_design()

  if (
    nrow(d) < 36L ||
      length(unique(as.character(d$period))) < 3L ||
      any(table(d$period) < 6L)
  ) {
    return(placeholder(
      outcome_label, "overall",
      "Insufficient non-suppressed monthly cells for the segmented model."
    ))
  }

  result <- tryCatch({
    m1 <- glm(
      numerator ~ offset(log(denominator)) +
        time_c + period + time_c:period + month,
      family = quasipoisson,
      data = d
    )
    d$lagres <- as.numeric(dplyr::lag(residuals(m1)))
    d2 <- d %>% filter(!is.na(lagres))
    m2 <- glm(
      numerator ~ offset(log(denominator)) +
        time_c + period + time_c:period + month + lagres,
      family = quasipoisson,
      data = d2
    )
    dispersion <- sum(residuals(m2, type = "pearson")^2) / m2$df.residual
    rr <- tidy_scaled(m2, dispersion)

    parameters <- tribble(
      ~term, ~parameter,
      "time_c", "Pre-COVID monthly slope",
      "periodduring_covid", "Level change at Mar 2020, during versus pre-COVID",
      "periodpost_covid", "Level change at Jan 2022, post versus pre-COVID",
      "time_c:periodduring_covid", "Monthly slope change during COVID",
      "time_c:periodpost_covid", "Monthly slope change after COVID"
    )

    rr %>%
      inner_join(parameters, by = "term") %>%
      transmute(
        outcome = outcome_label,
        model_scope = "overall",
        parameter,
        term,
        rr = round(rr, 4),
        rr_low = round(rr_low, 4),
        rr_high = round(rr_high, 4),
        p_value = signif(p_value, 3),
        note = "Overall model includes lag-1 deviance residual adjustment."
      )
  }, error = function(e) {
    placeholder(
      outcome_label, "overall",
      paste("Model failed:", conditionMessage(e))
    )
  })

  result
}


fit_imd_interaction <- function(d, outcome_label) {
  d <- d %>%
    filter(
      imd_quintile %in% IMD_LEVELS,
      !is.na(numerator),
      !is.na(denominator),
      denominator > 0
    ) %>%
    add_design() %>%
    mutate(imd_quintile = factor(imd_quintile, levels = IMD_LEVELS))

  if (
    nrow(d) < 100L ||
      length(unique(as.character(d$period))) < 3L ||
      length(unique(d$imd_quintile)) < 5L
  ) {
    return(placeholder(
      outcome_label, "imd_interaction",
      "Insufficient non-suppressed IMD by month cells for the model."
    ))
  }

  d$imd_quintile <- relevel(d$imd_quintile, ref = IMD_REFERENCE)

  result <- tryCatch({
    full <- glm(
      numerator ~ offset(log(denominator)) +
        time_c + period + imd_quintile +
        time_c:period + imd_quintile:period + month,
      family = quasipoisson,
      data = d
    )
    reduced <- glm(
      numerator ~ offset(log(denominator)) +
        time_c + period + imd_quintile + time_c:period + month,
      family = quasipoisson,
      data = d
    )
    joint_p <- anova(reduced, full, test = "F")$`Pr(>F)`[2]
    dispersion <- sum(residuals(full, type = "pearson")^2) /
      full$df.residual

    terms <- tidy_scaled(full, dispersion) %>%
      filter(str_detect(term, "imd_quintile")) %>%
      transmute(
        outcome = outcome_label,
        model_scope = "imd_interaction",
        parameter = if_else(
          str_detect(term, ":"),
          "IMD by period interaction",
          "IMD main effect in the pre-COVID period"
        ),
        term,
        rr = round(rr, 4),
        rr_low = round(rr_low, 4),
        rr_high = round(rr_high, 4),
        p_value = signif(p_value, 3),
        note = paste(
          "IMD interaction model is seasonality-adjusted;",
          "the joint interaction test is autocorrelation-unadjusted."
        )
      )

    bind_rows(
      terms,
      tibble(
        outcome = outcome_label,
        model_scope = "imd_interaction",
        parameter = "Joint IMD by period interaction",
        term = "imd_quintile:period (joint)",
        rr = NA_real_,
        rr_low = NA_real_,
        rr_high = NA_real_,
        p_value = signif(joint_p, 3),
        note = "Quasi-F comparison of models with and without the interaction."
      )
    )
  }, error = function(e) {
    placeholder(
      outcome_label, "imd_interaction",
      paste("Model failed:", conditionMessage(e))
    )
  })

  result
}


outcomes <- c(
  "First-recorded BSI",
  "First-recorded resistance-coded BSI"
)

estimates <- map_dfr(outcomes, function(outcome_label) {
  overall <- monthly %>%
    filter(outcome == outcome_label, scope == "overall")
  imd <- monthly %>%
    filter(outcome == outcome_label, scope == "imd")
  bind_rows(
    fit_overall(overall, outcome_label),
    fit_imd_interaction(imd, outcome_label)
  )
})

write_csv(
  estimates,
  file.path(TABLE_DIR, "first_recorded_its_estimates.csv"),
  na = ""
)

cat("First-recorded ITS outputs written to", TABLE_DIR, "\n")
