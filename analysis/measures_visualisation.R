######################################################################
# IDAIRE-BSI Study — Measures Visualisation
#
# Reads the per-month measures CSVs produced by `generate_measures`
# and produces a set of trend / subgroup plots in `output/figures_measures/`.
# A separate "denominator trend" plot is included to investigate the
# 29% absolute decline in annual BSI counts seen in Round 2 (which is
# very likely a denominator/registration artefact rather than a true
# fall in incidence).
#
# All input CSVs are already SDC-compliant (counts rounded to the
# nearest 5, cells of 1-7 redacted by the OpenSAFELY measures
# framework). This script only plots the released values and does not
# re-apply SDC.
#
# Trend cutoff: 2025-06-30 (matches `sepsis_trend_analysis.R`).
######################################################################

library(tidyverse)
library(scales)
library(patchwork)


# =====================================================================
# CONSTANTS
# =====================================================================
TREND_START_DATE <- as.Date("2017-06-01")  # 2017 onboarding ramp + 2025 HES lag are artefacts
TREND_END_DATE  <- as.Date("2025-06-30")
# Annualise the per-month measures rates to per-100,000 person-years.
# OpenSAFELY measures emit `ratio = numerator / denominator` per
# monthly INTERVAL, i.e. cases per registered person per month.
# Multiply by 12 to convert to a per-person-year basis, then by 1e5
# to express as "per 100,000 person-years".
PER_100K_FACTOR <- 1e5 * 12
COVID_START     <- as.Date("2020-03-01")
COVID_END       <- as.Date("2021-12-31")

dir.create("output/figures_measures", showWarnings = FALSE, recursive = TRUE)
dir.create("output/tables_measures",  showWarnings = FALSE, recursive = TRUE)


# =====================================================================
# IO HELPERS
# =====================================================================

read_measure <- function(path, group_col = NULL) {
  df <- read_csv(path, show_col_types = FALSE) %>%
    mutate(
      interval_start = as.Date(interval_start),
      ratio          = as.numeric(ratio),
      numerator      = as.numeric(numerator),
      denominator    = as.numeric(denominator),
      rate_per_100k_person_yr = ratio * PER_100K_FACTOR
    ) %>%
    filter(interval_start >= TREND_START_DATE, interval_start <= TREND_END_DATE)
  if (!is.null(group_col) && group_col %in% names(df)) {
    df[[group_col]] <- as.character(df[[group_col]])
  }
  df
}

theme_idaire <- theme_minimal(base_size = 12) +
  theme(
    plot.title    = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 11, colour = "grey40"),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

covid_shading <- function() {
  list(
    annotate("rect",
             xmin = COVID_START, xmax = COVID_END,
             ymin = -Inf,        ymax = Inf,
             fill = "red",       alpha = 0.06)
  )
}

save_fig <- function(plot, name, w = 12, h = 6) {
  ggsave(
    file.path("output/figures_measures", paste0(name, ".png")),
    plot,
    width = w, height = h, dpi = 300
  )
  cat("  Saved", name, ".png\n", sep = "")
}


# =====================================================================
# 1. DENOMINATOR TREND
# Shows the registered eligible population over time. If the 2017→2024
# 29% fall in annual BSI counts is an artefact of TPP practice
# turnover, it should be visible here as a parallel decline in the
# denominator.
# =====================================================================
cat("Reading overall BSI rate (for denominator)...\n")
m_overall <- read_measure("output/measures/bsi_rate.csv")

denom_summary <- m_overall %>%
  select(interval_start, denominator) %>%
  mutate(
    year = lubridate::year(interval_start),
    rolling12 = zoo::rollmean(denominator, k = 12, fill = NA, align = "right")
  )

write_csv(denom_summary, "output/tables_measures/data_denominator_trend.csv")

p_denom <- ggplot(denom_summary, aes(x = interval_start)) +
  geom_line(aes(y = denominator), colour = "#2c7fb8", linewidth = 0.6, alpha = 0.6) +
  geom_line(aes(y = rolling12),  colour = "#08306b", linewidth = 0.9) +
  covid_shading() +
  scale_y_continuous(labels = comma) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  labs(
    title    = "Registered Eligible Population (Denominator)",
    subtitle = paste(
      "Monthly N (light) and 12-month rolling mean (dark) |",
      "Eligibility: registered ≥1 yr, alive, age 0-110 |",
      "Cutoff Jun 2025"
    ),
    x = "Month", y = "Registered patients (rounded to 5)"
  ) +
  theme_idaire

save_fig(p_denom, "fig_denominator_trend", w = 12, h = 6)


# =====================================================================
# 2. OVERALL BSI AND RESISTANT BSI RATE
# =====================================================================
cat("Reading resistant BSI rate...\n")
m_resistant <- read_measure("output/measures/resistant_bsi_rate.csv")

rate_overall <- m_overall %>%
  transmute(interval_start, interval_end, ratio, numerator, denominator,
            rate_per_100k_person_yr, type = "All BSI") %>%
  bind_rows(
    m_resistant %>%
      transmute(interval_start, interval_end, ratio, numerator, denominator,
                rate_per_100k_person_yr, type = "Resistant BSI")
  )

write_csv(rate_overall, "output/tables_measures/data_rate_overall.csv")

p_rate_overall <- ggplot(rate_overall, aes(x = interval_start, y = rate_per_100k_person_yr, colour = type)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.0, alpha = 0.5) +
  geom_smooth(method = "loess", se = FALSE, linewidth = 0.4, linetype = "dashed") +
  covid_shading() +
  scale_colour_manual(values = c("All BSI" = "#2c7fb8", "Resistant BSI" = "#d95f02")) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  labs(
    title    = "Monthly BSI and Resistant BSI Rate",
    subtitle = "Per 100,000 registered person-years | LOESS dashed | Cutoff Jun 2025",
    x = "Month", y = "Rate per 100,000 person-years",
    colour = NULL
  ) +
  theme_idaire

save_fig(p_rate_overall, "fig_rate_overall", w = 12, h = 6)


# =====================================================================
# 3. SUBGROUP PLOTS (IMD / region / age / sex)
# =====================================================================

plot_by_group <- function(measure_path, group_col, title, subtitle,
                         palette = NULL, levels_to_keep = NULL, n_facets = 1) {
  df <- read_measure(measure_path, group_col = group_col)

  # Drop NA / unknown / missing levels before plotting AND before
  # writing the underlying CSV. Case-insensitive so that "NA"/"na",
  # "Missing"/"missing", "Unknown"/"unknown", "N/A", and empty strings
  # all get filtered (Codex round-3 audit P0 — region uses literal "NA"
  # in some cells, age_band encoding uses lowercase "missing").
  if (!is.null(levels_to_keep)) {
    df <- df %>% filter(.data[[group_col]] %in% levels_to_keep)
  } else {
    drop_strings <- c("na", "n/a", "missing", "unknown", "")
    df <- df %>% filter(
      !is.na(.data[[group_col]]),
      !tolower(as.character(.data[[group_col]])) %in% drop_strings
    )
  }

  data_path <- file.path(
    "output/tables_measures",
    paste0("data_", tools::file_path_sans_ext(basename(measure_path)), ".csv")
  )
  write_csv(df, data_path)

  p <- ggplot(df, aes(x = interval_start, y = rate_per_100k_person_yr,
                      colour = .data[[group_col]])) +
    geom_line(linewidth = 0.6, alpha = 0.85) +
    covid_shading() +
    scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
    labs(title = title, subtitle = subtitle,
         x = "Month", y = "Rate per 100,000 person-years",
         colour = NULL) +
    theme_idaire +
    theme(legend.position = "right")

  if (!is.null(palette)) {
    p <- p + scale_colour_manual(values = palette)
  }
  p
}

# --- 3a. BSI rate by IMD ---
p_bsi_imd <- plot_by_group(
  "output/measures/bsi_rate_by_imd.csv", "imd_quintile",
  "BSI Rate by IMD Quintile",
  "1 = most deprived, 5 = least deprived | Cutoff Jun 2025",
  levels_to_keep = c("1 (most deprived)", "2", "3", "4", "5 (least deprived)")
)
save_fig(p_bsi_imd, "fig_bsi_rate_by_imd")

# --- 3b. Resistant BSI rate by IMD ---
p_res_imd <- plot_by_group(
  "output/measures/resistant_bsi_rate_by_imd.csv", "imd_quintile",
  "Resistant BSI Rate by IMD Quintile",
  "1 = most deprived, 5 = least deprived | Cutoff Jun 2025",
  levels_to_keep = c("1 (most deprived)", "2", "3", "4", "5 (least deprived)")
)
save_fig(p_res_imd, "fig_resistant_rate_by_imd")

# --- 3c. BSI rate by region ---
p_bsi_region <- plot_by_group(
  "output/measures/bsi_rate_by_region.csv", "region",
  "BSI Rate by NHS Region",
  "Cutoff Jun 2025"
)
save_fig(p_bsi_region, "fig_bsi_rate_by_region", w = 13)

# --- 3d. BSI rate by age band ---
p_bsi_age <- plot_by_group(
  "output/measures/bsi_rate_by_age.csv", "age_band",
  "BSI Rate by Age Band",
  "Cutoff Jun 2025"
)
save_fig(p_bsi_age, "fig_bsi_rate_by_age")

# --- 3e. BSI rate by sex ---
# intersex / unknown counts are SDC-redacted to NA in the released
# measures CSV, so they would render as legend keys with no lines.
# Restrict to male/female and simplify the palette accordingly.
p_bsi_sex <- plot_by_group(
  "output/measures/bsi_rate_by_sex.csv", "sex",
  "BSI Rate by Sex",
  "Cutoff Jun 2025",
  palette = c("female" = "#c994c7", "male" = "#3690c0"),
  levels_to_keep = c("male", "female")
)
save_fig(p_bsi_sex, "fig_bsi_rate_by_sex", w = 11, h = 5)


# =====================================================================
# 4. PERIOD-STRATIFIED COMPARISON (pre / during / post COVID)
# =====================================================================
cat("Computing period-stratified summaries...\n")

label_period <- function(date) {
  case_when(
    date <  as.Date("2020-03-01")                         ~ "pre_covid",
    date >= as.Date("2020-03-01") & date <= as.Date("2021-12-31") ~ "during_covid",
    date >= as.Date("2022-01-01")                         ~ "post_covid"
  )
}

# NOTE on SDC: each source `numerator` / `denominator` is already
# rounded to the nearest 5 by the OpenSAFELY measures framework.
# The period-level columns below sum those pre-rounded values across
# months, so column names are kept explicit
# (`sum_rounded_numerator` / `sum_rounded_denominator`) to make this
# provenance visible to SDC reviewers.
period_overall <- m_overall %>%
  mutate(period = label_period(interval_start)) %>%
  group_by(period) %>%
  summarise(
    months                  = n(),
    sum_rounded_numerator   = sum(numerator,   na.rm = TRUE),
    sum_rounded_denominator = sum(denominator, na.rm = TRUE),
    rate_per_100k_person_yr = sum_rounded_numerator /
                              (sum_rounded_denominator / 12) * 1e5
  )

period_resistant <- m_resistant %>%
  mutate(period = label_period(interval_start)) %>%
  group_by(period) %>%
  summarise(
    months                  = n(),
    sum_rounded_numerator   = sum(numerator,   na.rm = TRUE),
    sum_rounded_denominator = sum(denominator, na.rm = TRUE),
    rate_per_100k_person_yr = sum_rounded_numerator /
                              (sum_rounded_denominator / 12) * 1e5
  )

period_compare <- bind_rows(
  period_overall   %>% mutate(type = "All BSI"),
  period_resistant %>% mutate(type = "Resistant BSI")
) %>%
  mutate(period = factor(period,
                         levels = c("pre_covid", "during_covid", "post_covid")))

write_csv(period_compare, "output/tables_measures/data_rate_by_period.csv")

p_period <- ggplot(period_compare,
                   aes(x = period, y = rate_per_100k_person_yr, fill = type)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = sprintf("%.1f", rate_per_100k_person_yr)),
            position = position_dodge(width = 0.8),
            vjust = -0.3, size = 3) +
  scale_fill_manual(values = c("All BSI" = "#2c7fb8", "Resistant BSI" = "#d95f02")) +
  labs(title    = "BSI Rate by Pandemic Period",
       subtitle = "Period-aggregated rate per 100,000 person-years",
       x = NULL, y = "Rate per 100,000 person-years", fill = NULL) +
  theme_idaire

save_fig(p_period, "fig_rate_by_period", w = 9, h = 5)


cat("\n=== Measures visualisation complete ===\n")
