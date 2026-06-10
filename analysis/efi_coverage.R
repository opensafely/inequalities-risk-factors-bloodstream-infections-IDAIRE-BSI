######################################################################
# IDAIRE-BSI Study — electronic Frailty Index (eFI) coverage check
#
# PURPOSE
#   Decide whether the GP-recorded electronic Frailty Index (eFI) is
#   usable as the PRIMARY frailty measure for the resistant-BSI cohort,
#   or only as a SENSITIVITY measure alongside the existing NHSD
#   frailty-severity refsets (mild/mod/sev → get_frailty()).
#
#   The eFI is a single SNOMED concept (1084961000000105, "Electronic
#   Frailty Index score") whose continuous 0-1 value the GP system writes
#   back into the coded event's numeric_value. Coverage of that value is
#   NOT guaranteed: it depends on the practice's clinical system writing
#   the score back, and on TPP exposing it. This script quantifies that
#   coverage before any reliance is placed on eFI.
#
# INPUT
#   output/dataset.csv.gz   — the hospital-only BSI cohort (one row per
#                             first-incident BSI patient at index_date).
#   Required columns (added by the eFI block in dataset_definition.py):
#     efi_score      numeric  — numeric_value of the last efi_cod event
#                               on/before index_date (NA if none)
#     efi_category   chr      — fit / mild / moderate / severe / unknown
#                               (Clift cutoffs; "unknown" = no usable score)
#   Existing columns used: has_amr (bool), age, age_band, index_year.
#
# OUTPUT (moderately_sensitive)
#   output/tables/efi_coverage_overall.csv     — N & % with any eFI score,
#                                                 overall and by AMR status
#   output/tables/efi_score_distribution.csv   — score summary + Clift
#                                                 category distribution
#   output/tables/efi_coverage_by_ageband.csv  — coverage by 10y age band
#   output/tables/efi_coverage_by_year.csv     — coverage by index year
#   output/figures/fig_efi_coverage_by_year.png
#   output/figures/fig_efi_score_hist.png
#
# SDC
#   All released counts rounded to nearest 5; counts 1-7 redacted (NA).
#   Percentages are derived from SDC-rounded numerator/denominator so no
#   small-count can be back-calculated. Histogram uses SDC-rounded bin
#   counts and suppresses any bin with a raw count of 1-7.
######################################################################

library(tidyverse)

# ---------------------------------------------------------------------
# CONFIG / SDC HELPERS  (identical convention to step1_conditional_logistic.R)
# ---------------------------------------------------------------------
DATASET_CSV <- "output/dataset.csv.gz"

dir.create("output/tables",  showWarnings = FALSE, recursive = TRUE)
dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)

round5    <- function(x) round(x / 5) * 5
sdc_count <- function(n) ifelse(n > 0 & n <= 7, NA_real_, round5(n))

# Coverage % from SDC-rounded counts so no raw small count leaks.
sdc_pct <- function(num, den) {
  num_r <- sdc_count(num)
  den_r <- sdc_count(den)
  ifelse(is.na(num_r) | is.na(den_r) | den_r == 0,
         NA_real_,
         round(100 * num_r / den_r, 1))
}

# Clift / NHS standard eFI cutoffs (fit <=0.12, mild 0.12-0.24,
# moderate 0.24-0.36, severe >0.36). Kept here only to validate that the
# upstream efi_category derivation agrees with the raw score; the
# released category column is the authoritative one.
clift_cut <- function(score) {
  case_when(
    is.na(score)        ~ "unknown",
    score <= 0.12       ~ "fit",
    score <= 0.24       ~ "mild",
    score <= 0.36       ~ "moderate",
    TRUE                ~ "severe"
  )
}

# ---------------------------------------------------------------------
# LOAD
# ---------------------------------------------------------------------
cat("Loading", DATASET_CSV, "...\n")
df <- read_csv(DATASET_CSV, show_col_types = FALSE)

# Defensive: tolerate a run where the eFI block has not yet been added to
# dataset_definition.py, so this action fails loudly rather than silently
# producing an empty table that looks like "zero coverage".
required <- c("efi_score", "efi_category", "has_amr")
missing  <- setdiff(required, names(df))
if (length(missing) > 0) {
  stop("efi_coverage.R: dataset.csv.gz is missing required column(s): ",
       paste(missing, collapse = ", "),
       ". Add the eFI block to dataset_definition.py before running ",
       "this action (see analysis/codelists.py efi_score_codes).")
}

df <- df %>%
  mutate(
    has_amr  = as.character(has_amr) %in% c("TRUE", "True", "1"),
    amr_grp  = if_else(has_amr, "resistance_coded", "no_resistance_code"),
    efi_score = suppressWarnings(as.numeric(efi_score)),
    has_efi   = !is.na(efi_score),
    # Recompute Clift category from the raw score as a cross-check on the
    # upstream ehrQL derivation; flag any disagreement for the analyst.
    efi_category_check = clift_cut(efi_score)
  )

# Analytic study window (2017-06-01 to 2025-06-30); see manuscript methods.
stopifnot("index_date" %in% names(df))
win_pre <- nrow(df)
df <- df %>% filter(as.Date(index_date) >= as.Date("2017-06-01"), as.Date(index_date) <= as.Date("2025-06-30"))
cat("Study-window restriction (2017-06 to 2025-06):", nrow(df), "of", win_pre, "kept.\n")
n_total <- nrow(df)
cat("  Cohort N =", n_total, "\n")

# Sanity: upstream efi_category should match the raw-score recompute on
# every row with a usable score. Disagreement implies a cutoff or
# numeric_value problem upstream. Reported (rounded) for audit, never
# release-blocking.
disagree <- df %>%
  filter(has_efi, efi_category != efi_category_check) %>%
  nrow()
cat("  Rows where released efi_category != raw-score Clift recompute:",
    disagree, "(expect 0)\n")

# ---------------------------------------------------------------------
# 1. OVERALL COVERAGE (and by AMR status)
# ---------------------------------------------------------------------
coverage_overall <- bind_rows(
  df %>% summarise(stratum = "all", n = n(), n_with_efi = sum(has_efi)),
  df %>% group_by(amr_grp) %>%
    summarise(n = n(), n_with_efi = sum(has_efi), .groups = "drop") %>%
    rename(stratum = amr_grp)
) %>%
  transmute(
    stratum,
    n_total      = sdc_count(n),
    n_with_efi   = sdc_count(n_with_efi),
    pct_with_efi = sdc_pct(n_with_efi, n)
  )
write_csv(coverage_overall, "output/tables/efi_coverage_overall.csv")
cat("  Saved efi_coverage_overall.csv\n")

# ---------------------------------------------------------------------
# 2. SCORE DISTRIBUTION + CLIFT CATEGORY BREAKDOWN
# ---------------------------------------------------------------------
# Continuous summary on the recorded scores only. Min/max are disclosive
# at the tails for a near-continuous variable, so we release SDC-rounded
# percentiles (5th-95th) and the median/IQR rather than true extremes.
scored <- df %>% filter(has_efi)

if (nrow(scored) >= 8) {
  q <- quantile(scored$efi_score,
                probs = c(0.05, 0.25, 0.5, 0.75, 0.95),
                na.rm = TRUE, names = FALSE)
  score_summary <- tibble(
    metric = c("n_scored", "mean", "p5", "p25", "median", "p75", "p95"),
    value  = c(sdc_count(nrow(scored)),
               round(mean(scored$efi_score), 3),
               round(q[1], 3), round(q[2], 3), round(q[3], 3),
               round(q[4], 3), round(q[5], 3))
  )
} else {
  score_summary <- tibble(
    metric = "n_scored",
    value  = sdc_count(nrow(scored))
  )
}

# Clift category distribution across the WHOLE cohort (unknown = no score),
# using the released efi_category column.
cat_dist <- df %>%
  count(efi_category, name = "n") %>%
  mutate(
    n_sdc = sdc_count(n),
    pct   = sdc_pct(n, n_total)
  ) %>%
  select(efi_category, n = n_sdc, pct)

write_csv(score_summary, "output/tables/efi_score_distribution.csv")
write_csv(cat_dist,      "output/tables/efi_category_distribution.csv")
cat("  Saved efi_score_distribution.csv + efi_category_distribution.csv\n")

# ---------------------------------------------------------------------
# 3. COVERAGE BY AGE BAND
# ---------------------------------------------------------------------
# eFI is only computed/written for adults (typically >=65 in many systems);
# coverage by age band is the key signal for whether eFI is usable in the
# whole cohort or only an older subgroup.
ageband_col <- if ("age_band" %in% names(df)) "age_band" else NA_character_
if (!is.na(ageband_col)) {
  coverage_ageband <- df %>%
    group_by(age_band) %>%
    summarise(n = n(), n_with_efi = sum(has_efi), .groups = "drop") %>%
    transmute(
      age_band,
      n_total      = sdc_count(n),
      n_with_efi   = sdc_count(n_with_efi),
      pct_with_efi = sdc_pct(n_with_efi, n)
    ) %>%
    arrange(age_band)
  write_csv(coverage_ageband, "output/tables/efi_coverage_by_ageband.csv")
  cat("  Saved efi_coverage_by_ageband.csv\n")
} else {
  cat("  age_band column absent — skipped by-age-band coverage\n")
}

# ---------------------------------------------------------------------
# 4. COVERAGE BY INDEX YEAR
# ---------------------------------------------------------------------
# eFI roll-out is recent and uneven; coverage may rise sharply over
# calendar time. This decides whether eFI is usable across the full
# 2018-2026 window or only in later years.
year_col <- if ("index_year" %in% names(df)) "index_year" else NA_character_
if (!is.na(year_col)) {
  coverage_year <- df %>%
    group_by(index_year) %>%
    summarise(n = n(), n_with_efi = sum(has_efi), .groups = "drop") %>%
    transmute(
      index_year,
      n_total      = sdc_count(n),
      n_with_efi   = sdc_count(n_with_efi),
      pct_with_efi = sdc_pct(n_with_efi, n)
    ) %>%
    arrange(index_year)
  write_csv(coverage_year, "output/tables/efi_coverage_by_year.csv")
  cat("  Saved efi_coverage_by_year.csv\n")

  # Figure: coverage % by year (SDC-rounded inputs only).
  plot_year <- coverage_year %>% filter(!is.na(pct_with_efi))
  if (nrow(plot_year) > 0) {
    p_year <- ggplot(plot_year, aes(x = index_year, y = pct_with_efi)) +
      geom_col(fill = "#08519c") +
      geom_text(aes(label = sprintf("%.0f%%", pct_with_efi)),
                vjust = -0.4, size = 3) +
      scale_y_continuous(limits = c(0, 100)) +
      labs(
        title = "eFI score coverage by index year (BSI cohort)",
        subtitle = "% of patients with a recorded electronic Frailty Index score on/before index date",
        x = "Index year", y = "% with eFI score"
      ) +
      theme_minimal(base_size = 12) +
      theme(plot.title = element_text(face = "bold"),
            panel.grid.minor = element_blank())
    ggsave("output/figures/fig_efi_coverage_by_year.png", p_year,
           width = 9, height = 5, dpi = 300)
    cat("  Saved fig_efi_coverage_by_year.png\n")
  }
} else {
  cat("  index_year column absent — skipped by-year coverage\n")
}

# ---------------------------------------------------------------------
# 5. SCORE HISTOGRAM (SDC-safe)
# ---------------------------------------------------------------------
# Bin the recorded scores into 0.02-wide bins across 0-1, SDC-round each
# bin count, suppress bins with raw count 1-7, then plot the rounded
# counts. This shows the shape of the eFI distribution without disclosing
# small bins.
if (nrow(scored) >= 8) {
  hist_tbl <- scored %>%
    mutate(bin = cut(efi_score,
                     breaks = seq(0, 1, by = 0.02),
                     include.lowest = TRUE)) %>%
    count(bin, name = "n_raw") %>%
    mutate(
      n_sdc = sdc_count(n_raw),
      bin_mid = (as.numeric(sub("\\((.+),.*", "\\1", bin)) +
                 as.numeric(sub(".*,(.+)]", "\\1", bin))) / 2
    ) %>%
    filter(!is.na(n_sdc))

  # Persist the SDC-rounded histogram counts so the figure is fully
  # reproducible from a released table.
  write_csv(hist_tbl %>% select(bin, bin_mid, n = n_sdc),
            "output/tables/efi_score_hist_bins.csv")

  if (nrow(hist_tbl) > 0) {
    p_hist <- ggplot(hist_tbl, aes(x = bin_mid, y = n_sdc)) +
      geom_col(width = 0.018, fill = "#3182bd") +
      geom_vline(xintercept = c(0.12, 0.24, 0.36),
                 linetype = "dashed", colour = "grey40") +
      annotate("text", x = c(0.06, 0.18, 0.30, 0.5), y = Inf,
               label = c("fit", "mild", "moderate", "severe"),
               vjust = 1.5, size = 3, colour = "grey30") +
      labs(
        title = "Distribution of recorded eFI scores (BSI cohort)",
        subtitle = "SDC-rounded bin counts; dashed lines = Clift cutoffs (0.12 / 0.24 / 0.36)",
        x = "eFI score", y = "Number of patients (rounded to 5)"
      ) +
      theme_minimal(base_size = 12) +
      theme(plot.title = element_text(face = "bold"),
            panel.grid.minor = element_blank())
    ggsave("output/figures/fig_efi_score_hist.png", p_hist,
           width = 9, height = 5, dpi = 300)
    cat("  Saved fig_efi_score_hist.png\n")
  }
} else {
  cat("  <8 scored patients — histogram suppressed (SDC)\n")
}

# ---------------------------------------------------------------------
# DECISION HINT (printed to log, not released)
# ---------------------------------------------------------------------
overall_pct <- coverage_overall %>%
  filter(stratum == "all") %>% pull(pct_with_efi)
cat("\n=== eFI coverage check complete ===\n")
cat("Overall coverage (SDC %):", overall_pct, "\n")
cat("Guide: >~60% across age bands and years -> usable as PRIMARY frailty\n",
    "measure; patchy / age- or year-restricted -> SENSITIVITY only,\n",
    "retain get_frailty() NHSD severity refsets as primary.\n", sep = "")
