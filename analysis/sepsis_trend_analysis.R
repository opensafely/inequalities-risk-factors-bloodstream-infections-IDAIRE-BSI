######################################################################
# IDAIRE-BSI Study — BSI Monthly Trend Analysis
#
# Produces:
#   Tables:
#     - table_sepsis_monthly.csv    (Monthly BSI & resistant BSI counts)
#     - table_sepsis_annual.csv     (Annual summary)
#
#   Figures:
#     - fig_sepsis_monthly_trend.png  (Dual panel: counts + % resistant)
#     - fig_sepsis_annual_trend.png   (Annual bar chart)
#
# OpenSAFELY SDC rules applied throughout:
#   - All counts rounded to nearest 5
#   - Counts where original value 1-7 redacted as NA
#   - True zeros preserved
#   - Percentages calculated from rounded counts only
#   - Totals computed by summing rounded values (not rounding raw totals)
#   - Figures use only rounded/redacted data
#   - Redacted months excluded from percentage calculations
######################################################################

library(tidyverse)


# =====================================================================
# SETUP
# =====================================================================

dir.create("output/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)

# Read main dataset (all BSI patients with has_amr flag)
df <- read_csv(
  "output/dataset.csv.gz",
  col_types = cols(.default = col_character())
)

# Convert types needed for trend analysis
df <- df %>%
  mutate(
    index_year = as.integer(index_year),
    index_month = as.integer(index_month),
    index_date = as.Date(index_date),
    has_amr = has_amr == "True" | has_amr == "TRUE" | has_amr == "T"
  )

cat("BSI trend dataset loaded:", nrow(df), "patients\n")
cat("  With AMR:", sum(df$has_amr, na.rm = TRUE), "patients\n")

# =====================================================================
# TREND CUTOFF — guard against HES coding/upload lag
# =====================================================================
# The final months of any HES-APC extract under-count because hospital
# coding and upload lag by several months. In the Round 2 release,
# monthly BSI counts collapsed from ~5,200 in 2025-09 to 2,155 in
# 2025-11 and 80 in 2025-12, which is an artefact not a real decline.
# Primary trend cutoff is 2025-06-30, matching the manuscript window.
TREND_START_DATE <- as.Date("2017-06-01")  # 2017 onboarding ramp + 2025 HES lag are artefacts
TREND_END_DATE <- as.Date("2025-06-30")

df <- df %>% filter(index_date >= TREND_START_DATE, index_date <= TREND_END_DATE)
cat("  After trend cutoff (", format(TREND_END_DATE), "):", nrow(df),
    "patients\n")


# =====================================================================
# SDC FUNCTIONS — OpenSAFELY compliant
# =====================================================================
# Rules: https://docs.opensafely.org/outputs/sdc/
#   1. Round all counts to nearest 5
#   2. Redact any count where original value is 1-7 (inclusive)
#   3. True zeros (original = 0) are preserved
#   4. Percentages calculated from rounded counts only
#   5. Totals = sum of rounded individual values
#   6. Figures must use only rounded/redacted data

round5 <- function(x) {
  round(x / 5) * 5
}

# Apply SDC: round to 5, redact if original 1-7, preserve true zeros
sdc_count <- function(n) {
  rounded <- round5(n)
  # Original 1-7 → redact; original 0 → keep as 0; else → rounded
  ifelse(n > 0 & n <= 7, NA_real_, rounded)
}

# Calculate percentage from two SDC-processed counts
# Returns NA if numerator is redacted or denominator is 0/NA
sdc_pct <- function(numerator_sdc, denominator_sdc) {
  ifelse(
    is.na(numerator_sdc) | is.na(denominator_sdc) | denominator_sdc == 0,
    NA_real_,
    round(100 * numerator_sdc / denominator_sdc, 1)
  )
}

# Format count for display: NA → "[REDACTED]", else show number
format_sdc <- function(x) {
  ifelse(is.na(x), "[REDACTED]", as.character(x))
}


# =====================================================================
# MONTHLY TREND TABLE
# =====================================================================

cat("Generating monthly trend table...\n")

# Raw monthly counts
monthly_raw <- df %>%
  mutate(year_month = as.Date(paste0(index_year, "-",
                                      sprintf("%02d", index_month), "-01"))) %>%
  group_by(year_month, index_year, index_month) %>%
  summarise(
    n_sepsis_raw = n(),
    n_resistant_raw = sum(has_amr, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(year_month)

# Apply SDC
monthly_sdc <- monthly_raw %>%
  mutate(
    n_sepsis = sdc_count(n_sepsis_raw),
    n_resistant = sdc_count(n_resistant_raw),
    n_non_resistant = sdc_count(n_sepsis_raw - n_resistant_raw),
    pct_resistant = sdc_pct(n_resistant, n_sepsis)
  ) %>%
  select(year_month, index_year, index_month,
         n_sepsis, n_resistant, n_non_resistant, pct_resistant)

# Add total row: sum of rounded values (not rounding raw total)
total_row <- tibble(
  year_month = as.Date(NA),
  index_year = NA_integer_,
  index_month = NA_integer_,
  n_sepsis = sum(monthly_sdc$n_sepsis, na.rm = TRUE),
  n_resistant = sum(monthly_sdc$n_resistant, na.rm = TRUE),
  n_non_resistant = sum(monthly_sdc$n_non_resistant, na.rm = TRUE),
) %>%
  mutate(pct_resistant = sdc_pct(n_resistant, n_sepsis))

monthly_table <- bind_rows(monthly_sdc, total_row)

write_csv(monthly_table, "output/tables/table_sepsis_monthly.csv")
cat("  Saved table_sepsis_monthly.csv\n")
cat("  Months with data:", nrow(monthly_sdc), "\n")
cat("  Months redacted (BSI):",
    sum(is.na(monthly_sdc$n_sepsis)), "\n")
cat("  Months redacted (resistant):",
    sum(is.na(monthly_sdc$n_resistant)), "\n")


# =====================================================================
# ANNUAL TREND TABLE
# =====================================================================

cat("Generating annual trend table...\n")

annual_raw <- df %>%
  group_by(index_year) %>%
  summarise(
    n_sepsis_raw = n(),
    n_resistant_raw = sum(has_amr, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(index_year)

annual_sdc <- annual_raw %>%
  mutate(
    n_sepsis = sdc_count(n_sepsis_raw),
    n_resistant = sdc_count(n_resistant_raw),
    n_non_resistant = sdc_count(n_sepsis_raw - n_resistant_raw),
    pct_resistant = sdc_pct(n_resistant, n_sepsis)
  ) %>%
  select(index_year, n_sepsis, n_resistant, n_non_resistant, pct_resistant)

# Total row from summing rounded values
annual_total <- tibble(
  index_year = NA_integer_,
  n_sepsis = sum(annual_sdc$n_sepsis, na.rm = TRUE),
  n_resistant = sum(annual_sdc$n_resistant, na.rm = TRUE),
  n_non_resistant = sum(annual_sdc$n_non_resistant, na.rm = TRUE),
) %>%
  mutate(pct_resistant = sdc_pct(n_resistant, n_sepsis))

annual_table <- bind_rows(annual_sdc, annual_total)

write_csv(annual_table, "output/tables/table_sepsis_annual.csv")
cat("  Saved table_sepsis_annual.csv\n")


# =====================================================================
# FIGURES
# =====================================================================

# Theme
theme_idaire <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 11, colour = "grey40"),
    axis.title = element_text(size = 11),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )


# --- Figure 1: Monthly trend (dual panel) ---

cat("Generating monthly trend figure...\n")

# Only plot months with non-redacted data
plot_monthly <- monthly_sdc %>%
  filter(!is.na(n_sepsis))

# Panel A: Monthly counts (all BSI + resistant BSI)
p_counts <- plot_monthly %>%
  select(year_month, `All BSI` = n_sepsis, `Resistant BSI` = n_resistant) %>%
  pivot_longer(-year_month, names_to = "type", values_to = "count") %>%
  ggplot(aes(x = year_month, y = count, colour = type)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.2, alpha = 0.7) +
  # COVID period shading
  annotate("rect",
           xmin = as.Date("2020-03-01"), xmax = as.Date("2021-12-31"),
           ymin = -Inf, ymax = Inf,
           fill = "red", alpha = 0.08) +
  annotate("text", x = as.Date("2021-01-01"),
           y = max(plot_monthly$n_sepsis, na.rm = TRUE) * 0.95,
           label = "COVID period", size = 3, colour = "red", alpha = 0.6) +
  scale_colour_manual(values = c("All BSI" = "#2c7fb8",
                                  "Resistant BSI" = "#d95f02")) +
  scale_x_date(date_breaks = "6 months", date_labels = "%b\n%Y") +
  labs(
    title = "A) Monthly BSI and Resistant BSI Cases",
    subtitle = "Counts rounded to nearest 5; months with counts 1-7 redacted",
    x = NULL, y = "Number of patients (rounded)",
    colour = NULL
  ) +
  theme_idaire +
  theme(axis.text.x = element_text(size = 8))

# Panel B: Monthly percentage resistant
p_pct <- plot_monthly %>%
  filter(!is.na(pct_resistant)) %>%
  ggplot(aes(x = year_month, y = pct_resistant)) +
  geom_line(colour = "#d95f02", linewidth = 0.7) +
  geom_point(colour = "#d95f02", size = 1.2, alpha = 0.7) +
  geom_smooth(method = "loess", se = TRUE, colour = "grey50",
              linewidth = 0.5, alpha = 0.2) +
  # COVID period shading
  annotate("rect",
           xmin = as.Date("2020-03-01"), xmax = as.Date("2021-12-31"),
           ymin = -Inf, ymax = Inf,
           fill = "red", alpha = 0.08) +
  scale_x_date(date_breaks = "6 months", date_labels = "%b\n%Y") +
  scale_y_continuous(limits = c(0, NA)) +
  labs(
    title = "B) Proportion of BSI Cases with Antimicrobial Resistance",
    subtitle = "Percentage calculated from rounded counts; redacted months excluded",
    x = "Month", y = "Resistant BSI (%)",
  ) +
  theme_idaire +
  theme(axis.text.x = element_text(size = 8))

# Combine panels
library(patchwork)
p_combined <- p_counts / p_pct +
  plot_annotation(
    title = "Monthly Trends in BSI and Antimicrobial-Resistant BSI",
    subtitle = "IDAIRE-BSI Study, Jan 2017 to Jun 2025 | OpenSAFELY TPP",
    theme = theme(
      plot.title = element_text(face = "bold", size = 16),
      plot.subtitle = element_text(size = 12, colour = "grey40")
    )
  )

ggsave("output/figures/fig_sepsis_monthly_trend.png", p_combined,
       width = 14, height = 10, dpi = 300)
cat("  Saved fig_sepsis_monthly_trend.png\n")


# --- Figure 2: Annual bar chart ---

cat("Generating annual trend figure...\n")

plot_annual <- annual_sdc %>%
  filter(!is.na(n_sepsis) & !is.na(index_year))

p_annual <- plot_annual %>%
  select(index_year, `Non-resistant` = n_non_resistant,
         `Resistant` = n_resistant) %>%
  pivot_longer(-index_year, names_to = "type", values_to = "count") %>%
  mutate(type = factor(type, levels = c("Non-resistant", "Resistant"))) %>%
  ggplot(aes(x = factor(index_year), y = count, fill = type)) +
  geom_col(width = 0.7) +
  geom_text(
    data = plot_annual,
    aes(x = factor(index_year), y = n_sepsis,
        label = paste0(format_sdc(n_sepsis), "\n(",
                        format_sdc(pct_resistant), "%)")),
    inherit.aes = FALSE,
    vjust = -0.3, size = 3
  ) +
  scale_fill_manual(values = c("Non-resistant" = "#a6cee3",
                                "Resistant" = "#d95f02")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    title = "Annual BSI Cases: Total and Antimicrobial-Resistant",
    subtitle = "Stacked bars; labels show total (% resistant) | Counts rounded to nearest 5",
    x = "Year", y = "Number of patients (rounded)",
    fill = NULL
  ) +
  theme_idaire

ggsave("output/figures/fig_sepsis_annual_trend.png", p_annual,
       width = 12, height = 7, dpi = 300)
cat("  Saved fig_sepsis_annual_trend.png\n")


cat("\n=== BSI trend analysis complete ===\n")
