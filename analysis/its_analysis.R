######################################################################
# IDAIRE-BSI Study — Interrupted Time-Series (ITS) Analysis
#
# Segmented regression of monthly (resistance-coded) BSI rates across
# three pandemic periods, adapting the method of Mansfield et al. 2021
# (Lancet Digital Health, "COVID-Collateral";
#  github.com/johntaz/COVID-Collateral, code/its/).
#
# Outcomes (monthly counts weighted by the dynamic registered
# denominator from the OpenSAFELY measures framework):
#   PRIMARY   : resistance-coded BSI rate   (resistant_bsi_rate.csv)
#   SECONDARY : all BSI rate                (bsi_rate.csv)
#
# Model (quasi-Poisson GLM, COVID-Collateral style):
#   log(count) = offset(log(denominator))
#              + linear time (secular trend)
#              + categorical pandemic period (pre / during / post COVID)
#              + time x period interaction (slope change / recovery)
#              + calendar-month factor (seasonality)
#              + lag-1 residual (autocorrelation, two-stage refit)
#   standard errors scaled for overdispersion (Pearson dispersion).
#
# Our study has THREE periods (two breakpoints) whereas COVID-Collateral
# had one. We therefore model level shifts at BOTH Mar 2020 and Jan 2022
# and report the level change + slope change at each breakpoint.
#
# Q2 (deprivation gap): an IMD-quintile x period interaction model on
# resistant_bsi_rate_by_imd.csv formally tests whether the deprivation
# gap widened across periods (interaction terms + interaction p-value).
#
# OUTPUTS
#   output/tables_its/its_estimates.csv          (level + slope changes)
#   output/tables_its/its_imd_interaction.csv    (IMD x period terms)
#   output/tables_its/its_subgroup_estimates.csv (per-level reduction +
#                                                 recovery RRs, all factors)
#   output/figures_its/fig_its_resistant_rate.png
#   output/figures_its/fig_its_imd_interaction.png
#   output/figures_its/fig_its_by_{imd,region,age,sex}.png      (3A panels)
#   output/figures_its/fig_its_forest_{imd,region,age,sex}.png  (3B/3C forest)
#
# SDC NOTE
#   Every input numerator / denominator is ALREADY SDC-rounded (nearest
#   5, cells 1-7 redacted) by the OpenSAFELY measures framework. This
#   script consumes only those released/rounded values and never exposes
#   raw counts: it does NOT re-round (that would double-round) and the
#   output tables carry model coefficients / rate ratios, not counts.
#
# PACKAGES (all available in the OpenSAFELY r:v2 image)
#   tidyverse, broom            (already used elsewhere in this repo)
#   MASS, stats                 (base / recommended R; always present)
#   NB: deliberately NO Epi::ci.exp, sandwich, or lmtest dependency —
#       overdispersion-scaled CIs are computed in base R from the
#       quasi-Poisson summary, so nothing outside r:v2 is required.
######################################################################

library(tidyverse)
library(broom)


# =====================================================================
# CONFIG
# =====================================================================

# --- Period breakpoints (match measures_visualisation.R) ---
COVID_START <- as.Date("2020-03-01")   # pre  -> during   (breakpoint 1)
COVID_END   <- as.Date("2021-12-31")   # last month of "during" period
POST_START  <- as.Date("2022-01-01")   # during -> post   (breakpoint 2)

# --- Trend cutoff (match sepsis_trend_analysis.R / measures_visualisation.R) ---
# HES-APC coding/upload lag makes the final months under-count (the
# released series collapses Nov 2025 = 255 -> Dec 2025 = 0). Truncate.
TREND_END_DATE <- as.Date("2025-06-30")

# --- Data-coverage ramp-up exclusion (clearly-commented constant) ---
# Early OpenSAFELY/TPP coverage is immature: the 2017 series shows an
# artefactual ramp-up (e.g. all-BSI rises ~50% Jan 2017 -> mid-2017 as
# practices onboard) rather than a true rise in incidence. Exclude a
# 12-month burn-in before fitting. Default 2018-01-01 (conservative,
# drops the 2017 ramp). Widen to 2019-01-01 if a stricter coding-
# maturity window is preferred for sensitivity (ECDS reliable ~2019).
RAMPUP_EXCLUDE_BEFORE <- as.Date("2017-06-01")

# --- Annualise monthly per-person ratio to per-100,000 person-years ---
# OpenSAFELY measures emit ratio = numerator/denominator per monthly
# interval (cases per registered person per month). x12 -> person-year
# basis, x1e5 -> per 100,000 person-years. (Same factor as
# measures_visualisation.R.)
PER_100K_FACTOR <- 1e5 * 12

# --- IMD levels (least deprived is the reference, per project rule) ---
IMD_LEVELS    <- c("5 (least deprived)", "4", "3", "2", "1 (most deprived)")
IMD_REFERENCE <- "5 (least deprived)"
IMD_DROP      <- c("unknown")   # plus generic missing handled below

# --- Period factor (pre is the reference) ---
PERIOD_LEVELS <- c("pre_covid", "during_covid", "post_covid")

# --- IO paths ---
MEASURES_DIR <- "output/measures"
TABLE_DIR    <- "output/tables_its"
FIG_DIR      <- "output/figures_its"

dir.create(TABLE_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG_DIR,   showWarnings = FALSE, recursive = TRUE)


# =====================================================================
# IO + THEME HELPERS  (style consistent with measures_visualisation.R)
# =====================================================================

# Read an overall (ungrouped) monthly measure CSV and add ITS columns.
# Columns expected: interval_start, interval_end, ratio, numerator,
# denominator. (Confirmed against the released Round 3 CSVs.)
read_measure <- function(path) {
  read_csv(path, show_col_types = FALSE) %>%
    mutate(
      interval_start = as.Date(interval_start),
      ratio          = as.numeric(ratio),
      numerator      = as.numeric(numerator),
      denominator    = as.numeric(denominator),
      rate_per_100k_person_yr = ratio * PER_100K_FACTOR
    ) %>%
    filter(
      interval_start >= RAMPUP_EXCLUDE_BEFORE,
      interval_start <= TREND_END_DATE
    ) %>%
    arrange(interval_start)
}

# Read a grouped measure CSV (e.g. *_by_imd.csv) with an extra group col.
read_measure_grouped <- function(path, group_col) {
  df <- read_csv(path, show_col_types = FALSE) %>%
    mutate(
      interval_start = as.Date(interval_start),
      ratio          = as.numeric(ratio),
      numerator      = as.numeric(numerator),
      denominator    = as.numeric(denominator),
      rate_per_100k_person_yr = ratio * PER_100K_FACTOR
    ) %>%
    filter(
      interval_start >= RAMPUP_EXCLUDE_BEFORE,
      interval_start <= TREND_END_DATE
    )
  df[[group_col]] <- as.character(df[[group_col]])
  df %>% arrange(interval_start, .data[[group_col]])
}

# Add the segmented-regression design columns shared by every model.
#   period   : 3-level factor (pre / during / post), pre = reference
#   time     : continuous month index (1..n over kept months)
#   time_c   : time centred at the LAST pre-COVID month so the "level"
#              term reads as the step at the breakpoint (COVID-Collateral
#              centres time at the end of the pre-period / adjustment win)
#   months   : calendar-month factor for seasonality
add_its_design <- function(df) {
  df <- df %>%
    mutate(
      period = case_when(
        interval_start <  COVID_START ~ "pre_covid",
        interval_start <= COVID_END   ~ "during_covid",
        interval_start >= POST_START  ~ "post_covid"
      ),
      period = factor(period, levels = PERIOD_LEVELS),
      months = factor(lubridate::month(interval_start), levels = 1:12)
    )
  # Continuous time in months since the first kept interval (1-indexed).
  ordered_months <- sort(unique(df$interval_start))
  df$time <- match(df$interval_start, ordered_months)
  # Centre at the last pre-COVID month so coefficients read as breakpoint
  # steps. time_c = 0 at the final pre-COVID interval.
  ldn_centre <- max(df$time[df$period == "pre_covid"], na.rm = TRUE)
  df$time_c  <- df$time - ldn_centre
  attr(df, "ldn_centre") <- ldn_centre
  df
}

# Filter generic missing strings (case-insensitive) for grouped data.
drop_missing_levels <- function(df, group_col, extra_drop = character()) {
  drop_strings <- c("na", "n/a", "missing", "unknown", "", tolower(extra_drop))
  df %>% filter(
    !is.na(.data[[group_col]]),
    !tolower(as.character(.data[[group_col]])) %in% drop_strings
  )
}

theme_idaire <- theme_minimal(base_size = 12) +
  theme(
    plot.title    = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 11, colour = "grey40"),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

# Shade the during-COVID period (consistent with the other figures).
covid_shading <- function() {
  list(
    annotate("rect",
             xmin = COVID_START, xmax = COVID_END,
             ymin = -Inf,        ymax = Inf,
             fill = "red",       alpha = 0.06)
  )
}


# =====================================================================
# CORE: TWO-STAGE QUASI-POISSON ITS FIT  (COVID-Collateral method)
# =====================================================================
# Stage 1: quasi-Poisson GLM, rate via offset(log(denominator)).
# Stage 2: refit adding lag-1 Pearson... (deviance) residual to adjust
#          for first-order autocorrelation, then scale SEs for
#          overdispersion using the Pearson dispersion statistic.
#
# Returns a list with: model (stage 2), dispersion, the design data with
# fitted + counterfactual rates, and the per-period segmented summary.
fit_its_quasipoisson <- function(df) {

  # --- Stage 1: initial fit (no lag term) ---
  m1 <- glm(
    numerator ~ offset(log(denominator)) +
      time_c + period + time_c:period +
      months,
    family = quasipoisson,
    data   = df
  )

  # --- Lag-1 residual (deviance residuals, COVID-Collateral uses
  #     residuals(model) which default to deviance residuals) ---
  df$lagres <- dplyr::lag(residuals(m1)) %>% as.numeric()

  # --- Stage 2: refit including the lagged residual ---
  # Rows with NA lagres (the first month) are dropped by glm via the
  # na.action; keep an explicit complete-case frame so predict() aligns.
  df_fit <- df %>% filter(!is.na(lagres))

  m2 <- glm(
    numerator ~ offset(log(denominator)) +
      time_c + period + time_c:period +
      months + lagres,
    family = quasipoisson,
    data   = df_fit
  )

  # --- Overdispersion (Pearson dispersion) ---
  pearson_gof <- sum(residuals(m2, type = "pearson")^2)
  disp        <- pearson_gof / m2$df.residual

  # --- Fitted rate (per 100k person-years) on the offset scale ---
  # predict on link scale, then convert log-rate -> rate per person ->
  # per-100k person-years. Holding the lagged residual at 0 gives the
  # systematic (de-autocorrelated) fitted line.
  pred_df <- df_fit
  pred_df$lagres <- 0

  pred_df$fitted_log <- predict(m2, newdata = pred_df, type = "link")
  pred_df$fitted_rate_per_100k <- exp(pred_df$fitted_log - log(pred_df$denominator)) *
    PER_100K_FACTOR

  # --- Counterfactual: extrapolate the PRE-COVID trend forward ---
  # Set every interval to the pre-COVID regime (period = pre_covid) so
  # the level shifts and slope changes are switched off; the pre-COVID
  # secular trend + seasonality is projected across the whole window.
  cf_df <- pred_df
  cf_df$period <- factor("pre_covid", levels = PERIOD_LEVELS)
  cf_df$fitted_log_cf <- predict(m2, newdata = cf_df, type = "link")
  pred_df$counterfactual_rate_per_100k <-
    exp(cf_df$fitted_log_cf - log(cf_df$denominator)) * PER_100K_FACTOR

  list(
    model       = m2,
    dispersion  = disp,
    data        = pred_df,
    ldn_centre  = attr(df, "ldn_centre")
  )
}

# Overdispersion-scaled coefficient table with exponentiated estimates
# (rate ratios) + 95% Wald CIs. Base R only (no Epi::ci.exp).
# SEs are multiplied by sqrt(dispersion) to scale for overdispersion,
# matching predict(..., dispersion=) used for the fitted lines.
tidy_rr_scaled <- function(model, dispersion) {
  sm   <- summary(model)$coefficients
  est  <- sm[, "Estimate"]
  # For a quasi-Poisson fit, summary()$dispersion IS the Pearson
  # dispersion, so the summary SEs are already overdispersion-scaled.
  # We unscale by the model's own dispersion and rescale by the
  # explicitly-passed Pearson `dispersion` so the SE used here is
  # provably the same factor fed to predict(..., dispersion=) for the
  # fitted/counterfactual lines. (When dispersion == summary dispersion,
  # as in the standard run, this is an identity that makes the source
  # of the scaling explicit rather than implicit.)
  se_unscaled <- sm[, "Std. Error"] / sqrt(summary(model)$dispersion)
  se_scaled   <- se_unscaled * sqrt(dispersion)
  z <- qnorm(0.975)
  tibble(
    term      = rownames(sm),
    estimate  = est,
    std_error = se_scaled,
    rr        = exp(est),
    rr_low    = exp(est - z * se_scaled),
    rr_high   = exp(est + z * se_scaled),
    p_value   = 2 * pnorm(-abs(est / se_scaled))
  )
}

# Build the interpretable segmented summary: level change + slope change
# at each breakpoint, on the rate-ratio scale.
#   Level change @ Mar 2020 = exp(period during_covid)
#   Level change @ Jan 2022 = exp(period post_covid) relative to PRE.
#     (also report post vs during for the recovery step)
#   Slope (pre)             = exp(time_c)
#   Slope change @ Mar 2020 = exp(time_c:period during_covid)
#   Slope change @ Jan 2022 = exp(time_c:period post_covid) (vs pre slope)
segmented_summary <- function(rr_tab, outcome_label) {
  pick <- function(t) rr_tab %>% filter(term == t)

  rows <- bind_rows(
    pick("time_c") %>%
      mutate(parameter = "Pre-COVID monthly slope (RR per month)"),
    pick("periodduring_covid") %>%
      mutate(parameter = "Level change at Mar 2020 (during vs pre)"),
    pick("periodpost_covid") %>%
      mutate(parameter = "Level change at Jan 2022 (post vs pre)"),
    pick("time_c:periodduring_covid") %>%
      mutate(parameter = "Slope change during-COVID (vs pre slope)"),
    pick("time_c:periodpost_covid") %>%
      mutate(parameter = "Slope change post-COVID (vs pre slope)")
  )

  rows %>%
    transmute(
      outcome   = outcome_label,
      parameter,
      term,
      rr        = round(rr, 4),
      rr_low    = round(rr_low, 4),
      rr_high   = round(rr_high, 4),
      p_value   = signif(p_value, 3)
    )
}


# =====================================================================
# 1. PRIMARY + SECONDARY OVERALL ITS
# =====================================================================

run_overall_its <- function(measure_file, outcome_label) {
  cat("\n--- ITS:", outcome_label, "---\n")
  df  <- read_measure(file.path(MEASURES_DIR, measure_file)) %>% add_its_design()
  cat("  Months in model window:", nrow(df),
      "(", format(min(df$interval_start)), "to",
      format(max(df$interval_start)), ")\n")

  fit    <- fit_its_quasipoisson(df)
  rr_tab <- tidy_rr_scaled(fit$model, fit$dispersion)
  cat("  Overdispersion (Pearson dispersion):",
      round(fit$dispersion, 2), "\n")

  list(
    label   = outcome_label,
    fit     = fit,
    rr_tab  = rr_tab,
    summary = segmented_summary(rr_tab, outcome_label)
  )
}

its_resistant <- run_overall_its("resistant_bsi_rate.csv", "Resistant BSI (primary)")
its_allbsi    <- run_overall_its("bsi_rate.csv",           "All BSI (secondary)")

# --- Combined estimates table ---
its_estimates <- bind_rows(
  its_resistant$summary,
  its_allbsi$summary
)
write_csv(its_estimates, file.path(TABLE_DIR, "its_estimates.csv"))
cat("\nSaved", file.path(TABLE_DIR, "its_estimates.csv"), "\n")


# =====================================================================
# 2. ITS FIGURE — observed vs fitted vs counterfactual (PRIMARY outcome)
# =====================================================================

make_its_figure <- function(its_obj) {
  d <- its_obj$fit$data

  obs <- d %>%
    transmute(interval_start, value = rate_per_100k_person_yr, series = "Observed")
  fitd <- d %>%
    transmute(interval_start, value = fitted_rate_per_100k, series = "Fitted (model)")
  cf <- d %>%
    transmute(interval_start, value = counterfactual_rate_per_100k,
              series = "Counterfactual (pre-COVID trend)")

  plot_df <- bind_rows(obs, fitd, cf) %>%
    mutate(series = factor(series, levels = c(
      "Observed", "Fitted (model)", "Counterfactual (pre-COVID trend)"
    )))

  ggplot(plot_df, aes(x = interval_start, y = value,
                      colour = series, linetype = series)) +
    # observed as points + thin line, model lines as smooth lines
    geom_point(data = filter(plot_df, series == "Observed"),
               size = 1.1, alpha = 0.5) +
    geom_line(linewidth = 0.8) +
    covid_shading() +
    geom_vline(xintercept = as.numeric(COVID_START),
               linetype = "dotted", colour = "grey30") +
    geom_vline(xintercept = as.numeric(POST_START),
               linetype = "dotted", colour = "grey30") +
    annotate("text", x = COVID_START, y = Inf, label = " Mar 2020",
             hjust = 0, vjust = 1.4, size = 3, colour = "grey30") +
    annotate("text", x = POST_START, y = Inf, label = " Jan 2022",
             hjust = 0, vjust = 1.4, size = 3, colour = "grey30") +
    scale_colour_manual(values = c(
      "Observed"                          = "#666666",
      "Fitted (model)"                    = "#d95f02",
      "Counterfactual (pre-COVID trend)"  = "#2c7fb8"
    )) +
    scale_linetype_manual(values = c(
      "Observed"                          = "solid",
      "Fitted (model)"                    = "solid",
      "Counterfactual (pre-COVID trend)"  = "dashed"
    )) +
    scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
    labs(
      title    = "Interrupted time-series: resistance-coded BSI rate",
      subtitle = paste0(
        "Segmented quasi-Poisson GLM (denominator-weighted, seasonality + AR(1)) | ",
        "shaded = during-COVID | cutoff Jun 2025"
      ),
      x = "Month", y = "Rate per 100,000 person-years",
      colour = NULL, linetype = NULL
    ) +
    theme_idaire
}

p_its <- make_its_figure(its_resistant)
ggsave(file.path(FIG_DIR, "fig_its_resistant_rate.png"),
       p_its, width = 12, height = 6, dpi = 300)
cat("Saved", file.path(FIG_DIR, "fig_its_resistant_rate.png"), "\n")


# =====================================================================
# 3. IMD x PERIOD INTERACTION MODEL  (Study Q2 — did the gap widen?)
# =====================================================================
# Resistance-coded BSI rate by IMD quintile, quasi-Poisson GLM with
# IMD-quintile x period interaction. The interaction terms quantify how
# the deprivation gap (relative to the least-deprived reference) changed
# during- and post-COVID vs pre-COVID. An overall interaction p-value is
# obtained from a quasi-F drop-in-deviance test (anova, test = "F",
# appropriate for quasi-Poisson) comparing models with and without the
# IMD x period interaction.

cat("\n--- IMD x period interaction (Q2) ---\n")

imd_df <- read_measure_grouped(
  file.path(MEASURES_DIR, "resistant_bsi_rate_by_imd.csv"), "imd_quintile"
) %>%
  drop_missing_levels("imd_quintile", extra_drop = IMD_DROP) %>%
  add_its_design() %>%
  mutate(
    imd_quintile = factor(imd_quintile, levels = IMD_LEVELS)
  )
# Reference level explicitly least-deprived (relevel guards against
# accidental alphabetical default — project lesson #12).
imd_df$imd_quintile <- relevel(imd_df$imd_quintile, ref = IMD_REFERENCE)

cat("  Rows:", nrow(imd_df), "| IMD levels:",
    paste(levels(imd_df$imd_quintile), collapse = ", "), "\n")

# --- Full model: secular time + period + IMD + all two-way with period,
#     seasonality. (Time x period kept so each period has its own slope;
#     IMD x period is the term of interest for Q2.)
# NOTE (Codex round-4): unlike the main ITS fit above, this interaction
# model does NOT apply the two-stage lag-1 residual AR(1) adjustment.
# The quasi-F interaction p-value and the interaction RRs below are
# therefore autocorrelation-UNADJUSTED and should be read as indicative
# of the direction and magnitude of any change in the deprivation gap
# across periods, not as a definitive significance test. The manuscript
# must label the IMD x period interaction p accordingly; a future
# iteration can extend the two-stage AR(1) refit to this model. ---
imd_full <- glm(
  numerator ~ offset(log(denominator)) +
    time_c + period + imd_quintile +
    time_c:period +
    imd_quintile:period +
    months,
  family = quasipoisson,
  data   = imd_df
)

# --- Reduced model: drop the IMD x period interaction only ---
imd_reduced <- glm(
  numerator ~ offset(log(denominator)) +
    time_c + period + imd_quintile +
    time_c:period +
    months,
  family = quasipoisson,
  data   = imd_df
)

# --- Overall interaction p-value: quasi-F test (correct for quasi-Poisson) ---
anova_imd <- anova(imd_reduced, imd_full, test = "F")
interaction_p <- anova_imd$`Pr(>F)`[2]
cat("  IMD x period interaction p (quasi-F):",
    signif(interaction_p, 4), "\n")

# --- Overdispersion-scaled RRs for the interaction terms ---
imd_disp   <- sum(residuals(imd_full, type = "pearson")^2) / imd_full$df.residual
imd_rr_tab <- tidy_rr_scaled(imd_full, imd_disp)

# Keep the IMD-main-effect and IMD x period interaction terms; these
# carry the deprivation-gap story. Label readably.
imd_interaction <- imd_rr_tab %>%
  filter(str_detect(term, "imd_quintile")) %>%
  mutate(
    term_type = if_else(str_detect(term, ":"),
                        "IMD x period interaction",
                        "IMD main effect (pre-COVID gap)"),
    rr        = round(rr, 4),
    rr_low    = round(rr_low, 4),
    rr_high   = round(rr_high, 4),
    p_value   = signif(p_value, 3)
  ) %>%
  transmute(
    outcome = "Resistant BSI",
    term_type, term, rr, rr_low, rr_high, p_value
  )

# Append the overall interaction p-value as a labelled summary row.
imd_interaction <- bind_rows(
  imd_interaction,
  tibble(
    outcome   = "Resistant BSI",
    term_type = "Overall IMD x period interaction (quasi-F test)",
    term      = "imd_quintile:period (joint)",
    rr        = NA_real_, rr_low = NA_real_, rr_high = NA_real_,
    p_value   = signif(interaction_p, 3)
  )
)

write_csv(imd_interaction, file.path(TABLE_DIR, "its_imd_interaction.csv"))
cat("Saved", file.path(TABLE_DIR, "its_imd_interaction.csv"), "\n")


# =====================================================================
# 4. IMD INTERACTION FIGURE — deprivation gap by period
# =====================================================================
# Two complementary panels:
#  (A) observed monthly rate by IMD quintile with period shading
#  (B) modelled deprivation gap (RR vs least-deprived) by period, with
#      95% CI, showing whether the gap (most- vs least-deprived) widened.

# Panel A data
imd_plot_df <- imd_df %>%
  mutate(imd_quintile = factor(imd_quintile, levels = IMD_LEVELS))

p_imd_a <- ggplot(imd_plot_df,
                  aes(x = interval_start, y = rate_per_100k_person_yr,
                      colour = imd_quintile)) +
  geom_line(linewidth = 0.55, alpha = 0.85) +
  covid_shading() +
  geom_vline(xintercept = as.numeric(COVID_START),
             linetype = "dotted", colour = "grey40") +
  geom_vline(xintercept = as.numeric(POST_START),
             linetype = "dotted", colour = "grey40") +
  scale_colour_brewer(palette = "RdYlBu", direction = -1) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  labs(
    title    = "A) Resistance-coded BSI rate by IMD quintile",
    subtitle = "1 = most deprived, 5 = least deprived | shaded = during-COVID",
    x = "Month", y = "Rate per 100,000 person-years", colour = "IMD"
  ) +
  theme_idaire +
  theme(legend.position = "right")

# Panel B: modelled gap (RR vs least-deprived) for the MOST-deprived
# quintile, by period. Combine the IMD main effect (pre) with the
# IMD x period interaction (during / post) on the log scale.
gap_for_most_deprived <- function(rr_main_term, rr_int_during, rr_int_post,
                                  rr_tab) {
  # Return UNNAMED est/se so that arithmetic below does not create
  # nested names (e.g. "est.est"), which would break ["est"] indexing.
  getlog <- function(t) {
    r <- rr_tab %>% filter(term == t)
    if (nrow(r) == 0) return(c(est = NA_real_, se = NA_real_))
    c(est = unname(log(r$rr)),
      se  = unname((log(r$rr_high) - log(r$rr_low)) / (2 * qnorm(0.975))))
  }
  main <- getlog(rr_main_term)
  dur  <- getlog(rr_int_during)
  pos  <- getlog(rr_int_post)

  # Pre-COVID gap = main effect; during = main + interaction(during);
  # post = main + interaction(post). SEs combined assuming independence
  # is an approximation; for the figure (point + indicative CI) this is
  # acceptable, the formal test is the quasi-F interaction p-value.
  comb <- function(a, b) {
    if (any(is.na(b))) return(a)
    c(est = unname(a["est"] + b["est"]),
      se  = unname(sqrt(a["se"]^2 + b["se"]^2)))
  }
  pre   <- main
  durG  <- comb(main, dur)
  postG <- comb(main, pos)

  z <- qnorm(0.975)
  tibble(
    period = factor(c("pre_covid", "during_covid", "post_covid"),
                    levels = PERIOD_LEVELS),
    rr     = exp(c(pre["est"], durG["est"], postG["est"])),
    rr_low = exp(c(pre["est"] - z * pre["se"],
                   durG["est"] - z * durG["se"],
                   postG["est"] - z * postG["se"])),
    rr_high = exp(c(pre["est"] + z * pre["se"],
                    durG["est"] + z * durG["se"],
                    postG["est"] + z * postG["se"]))
  )
}

gap_df <- gap_for_most_deprived(
  rr_main_term  = "imd_quintile1 (most deprived)",
  rr_int_during = "periodduring_covid:imd_quintile1 (most deprived)",
  rr_int_post   = "periodpost_covid:imd_quintile1 (most deprived)",
  rr_tab        = imd_rr_tab
)

p_imd_b <- ggplot(gap_df, aes(x = period, y = rr)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(ymin = rr_low, ymax = rr_high),
                  colour = "#d7191c", linewidth = 0.8, size = 0.7) +
  geom_text(aes(label = sprintf("%.2f", rr)), vjust = -1.0, size = 3.2) +
  scale_x_discrete(labels = c(pre_covid = "Pre-COVID",
                              during_covid = "During-COVID",
                              post_covid = "Post-COVID")) +
  labs(
    title    = "B) Deprivation gap: most- vs least-deprived (RR)",
    subtitle = sprintf(
      "Rate ratio vs least-deprived | overall IMD x period interaction p = %s",
      signif(interaction_p, 3)
    ),
    x = NULL, y = "Rate ratio (most vs least deprived)"
  ) +
  theme_idaire

# Combine (use patchwork if available; else save panel A as the figure).
imd_fig <- tryCatch({
  library(patchwork)
  (p_imd_a / p_imd_b) +
    patchwork::plot_annotation(
      title = "Deprivation gap in resistance-coded BSI across pandemic periods",
      theme = theme(plot.title = element_text(face = "bold", size = 15))
    )
}, error = function(e) p_imd_a)

ggsave(file.path(FIG_DIR, "fig_its_imd_interaction.png"),
       imd_fig, width = 12, height = 10, dpi = 300)
cat("Saved", file.path(FIG_DIR, "fig_its_imd_interaction.png"), "\n")


# =====================================================================
# 5. BY-SUBGROUP ITS  (COVID-Collateral Figure 3 style)
# =====================================================================
# Figure 3 of Mansfield et al. 2021 (Lancet Digital Health) reports each
# clinical outcome with (3A) one ITS panel per subgroup level (observed
# monthly rate + fitted model + CI ribbon + period-break lines) and a
# pair of forest plots summarising (3B) a during-COVID "reduction" effect
# and (3C) a post-COVID "recovery" effect, one row per level.
#
# We reproduce that layout for FOUR stratifiers (IMD, region, age, sex)
# using EXACTLY the same segmented quasi-Poisson ITS machinery as the
# overall model above (add_its_design -> fit_its_quasipoisson ->
# tidy_rr_scaled), fitting an independent ITS per subgroup level.
#
# EFFECT DEFINITIONS (which model term each forest effect uses)
#   reduction RR = exp(coef of  period == during_covid)
#                  the during-COVID LEVEL shift relative to the projected
#                  pre-COVID trend; RR < 1 is a step DOWN at Mar 2020.
#                  (COVID-Collateral's "reduction" = the lockdown step.)
#   recovery RR  = exp(coef of  time_c:period == post_covid)
#                  the post-COVID SLOPE change (per month) relative to the
#                  pre-COVID slope; RR > 1 is an upward / recovering trend
#                  after Jan 2022. (COVID-Collateral's "recovery" = the
#                  post-restriction slope.)
# Both are overdispersion-scaled Wald estimates from tidy_rr_scaled(),
# identical scaling to the overall ITS and the IMD interaction model.
#
# Robustness: any level whose numerators are essentially all zero/tiny
# (e.g. sex == intersex, region blank, SDC-redacted cells) is SKIPPED
# with a flag rather than erroring, mirroring the male/female-only and
# drop-unknown conventions in measures_visualisation.R.

# Minimum signal a level must carry to be fitted. A segmented model with
# two breakpoints + seasonality needs a non-degenerate count series; if a
# level's numerators are (almost) all zero the quasi-Poisson fit is
# meaningless. Require a modest number of non-zero months and a positive
# total. These thresholds only exclude SDC-hollowed levels, never a real
# subgroup with signal.
SUBGROUP_MIN_NONZERO_MONTHS <- 12
SUBGROUP_MIN_TOTAL_NUMER    <- 50

# Fit the two-stage ITS for one level and pull the fitted line + CI plus
# the reduction / recovery rate ratios. Returns NULL on a degenerate fit
# (caught by tryCatch) so the caller can flag-and-skip.
fit_subgroup_level <- function(df_level, level_name) {

  fit <- fit_its_quasipoisson(df_level)
  m   <- fit$model
  disp <- fit$dispersion

  # --- Fitted rate + 95% CI ribbon on the per-100k scale ---
  # predict on the link scale with SEs, scale the SE for overdispersion
  # by sqrt(dispersion) (same factor tidy_rr_scaled uses), then convert
  # log-rate -> rate per person -> per-100k person-years. The lagged
  # residual is held at 0 (already set in fit$data) so this is the
  # systematic de-autocorrelated line, matching the fitted point estimate.
  pred_df <- fit$data
  link <- predict(m, newdata = pred_df, type = "link", se.fit = TRUE)
  se_scaled <- link$se.fit * sqrt(disp / summary(m)$dispersion)
  z <- qnorm(0.975)
  offs <- log(pred_df$denominator)
  pred_df$fit_rate    <- exp(link$fit             - offs) * PER_100K_FACTOR
  pred_df$fit_rate_lo <- exp(link$fit - z*se_scaled - offs) * PER_100K_FACTOR
  pred_df$fit_rate_hi <- exp(link$fit + z*se_scaled - offs) * PER_100K_FACTOR

  panel <- pred_df %>%
    transmute(
      level    = level_name,
      interval_start,
      observed = rate_per_100k_person_yr,
      fitted   = fit_rate,
      fit_lo   = fit_rate_lo,
      fit_hi   = fit_rate_hi
    )

  # --- Reduction + recovery rate ratios (overdispersion-scaled Wald) ---
  rr_tab <- tidy_rr_scaled(m, disp)
  pick <- function(t) {
    r <- rr_tab %>% filter(term == t)
    if (nrow(r) == 0) return(c(rr = NA_real_, lo = NA_real_, hi = NA_real_))
    # unname(): the rr / rr_low / rr_high columns inherit the coefficient
    # name from tidy_rr_scaled (exp() of a named coef vector), so without
    # unname() c(rr = r$rr) would become "rr.periodduring_covid" and the
    # downstream red["rr"] lookup would silently return NA.
    c(rr = unname(r$rr), lo = unname(r$rr_low), hi = unname(r$rr_high))
  }
  red <- pick("periodduring_covid")             # during-COVID LEVEL step
  rec <- pick("time_c:periodpost_covid")        # post-COVID SLOPE change

  # P1.1 (review): per-level stability flag. A thin but non-empty real
  # level (a small NHS region, the oldest age band) can pass the sparse-
  # count floor yet yield a degenerate two-breakpoint + 12-month-season +
  # AR(1) fit, giving a confident-looking but unreliable forest row. Record
  # the residual df and the non-zero month counts in the during/post
  # periods, and flag levels too thin for a trustworthy fit so downstream
  # use (and the manuscript) do not read them as solid estimates.
  resid_df    <- m$df.residual
  n_during_nz <- sum(df_level$period == "during_covid" & df_level$numerator > 0, na.rm = TRUE)
  n_post_nz   <- sum(df_level$period == "post_covid"   & df_level$numerator > 0, na.rm = TRUE)
  unstable    <- (resid_df < 10) || (n_during_nz < 6) || (n_post_nz < 6)

  effects <- tibble(
    level            = level_name,
    reduction_rr     = unname(red["rr"]),
    reduction_lci    = unname(red["lo"]),
    reduction_uci    = unname(red["hi"]),
    recovery_rr      = unname(rec["rr"]),
    recovery_lci     = unname(rec["lo"]),
    recovery_uci     = unname(rec["hi"]),
    dispersion       = disp,
    n_months         = nrow(df_level),
    resid_df         = resid_df,
    n_during_nonzero = n_during_nz,
    n_post_nonzero   = n_post_nz,
    unstable         = unstable
  )

  list(panel = panel, effects = effects)
}

# Drive the per-level ITS across all levels of one stratifier.
#   measure_file : grouped CSV name in MEASURES_DIR
#   group_col    : the stratifier column
#   factor_label : pretty label for titles
#   ref_level    : optional level to order first (e.g. IMD least-deprived);
#                  purely cosmetic ordering for the panels/forest, the per-
#                  level fits are independent so the reference does not
#                  change any estimate.
# Returns list(panel_df, effect_tab, skipped) — see section header.
run_subgroup_its <- function(measure_file, group_col, factor_label,
                             ref_level = NULL) {
  cat("\n--- Subgroup ITS:", factor_label, "(", group_col, ") ---\n")

  raw <- read_measure_grouped(file.path(MEASURES_DIR, measure_file), group_col) %>%
    drop_missing_levels(group_col)

  levels_present <- sort(unique(raw[[group_col]]))
  # Cosmetic ordering: ref_level first (if supplied + present), else the
  # natural sort. For IMD we prefer the canonical most->least order.
  if (group_col == "imd_quintile") {
    ord <- intersect(IMD_LEVELS, levels_present)
    if (length(ord) == length(levels_present)) levels_present <- ord
  }
  if (!is.null(ref_level) && ref_level %in% levels_present) {
    levels_present <- c(ref_level, setdiff(levels_present, ref_level))
  }

  panel_list  <- list()
  effect_list <- list()
  skipped     <- character()

  for (lv in levels_present) {
    df_lv <- raw %>%
      filter(.data[[group_col]] == lv) %>%
      arrange(interval_start)

    nonzero_months <- sum(df_lv$numerator > 0, na.rm = TRUE)
    total_numer    <- sum(df_lv$numerator,     na.rm = TRUE)
    if (nonzero_months < SUBGROUP_MIN_NONZERO_MONTHS ||
        total_numer    < SUBGROUP_MIN_TOTAL_NUMER) {
      cat(sprintf("  [skip] level '%s' — sparse (%d non-zero months, total numerator %g)\n",
                  lv, nonzero_months, total_numer))
      skipped <- c(skipped, lv)
      next
    }

    df_lv <- add_its_design(df_lv)

    res <- tryCatch(
      fit_subgroup_level(df_lv, lv),
      error = function(e) {
        cat(sprintf("  [skip] level '%s' — fit failed: %s\n", lv, conditionMessage(e)))
        NULL
      }
    )
    if (is.null(res)) { skipped <- c(skipped, lv); next }

    flag_txt <- if (isTRUE(res$effects$unstable))
      sprintf("  [UNSTABLE: thin fit, resid df %.0f]", res$effects$resid_df) else ""
    cat(sprintf("  [ok]   level '%s' — reduction RR %.3f (%.3f-%.3f), recovery RR %.3f (%.3f-%.3f)%s\n",
                lv,
                res$effects$reduction_rr, res$effects$reduction_lci, res$effects$reduction_uci,
                res$effects$recovery_rr,  res$effects$recovery_lci,  res$effects$recovery_uci,
                flag_txt))
    panel_list[[lv]]  <- res$panel
    effect_list[[lv]] <- res$effects
  }

  if (length(effect_list) == 0) {
    cat("  (no fittable levels for", factor_label, ")\n")
    return(list(
      factor_label = factor_label, group_col = group_col,
      panel_df = tibble(), effect_tab = tibble(), skipped = skipped,
      level_order = character()
    ))
  }

  # Keep a stable level order for the panels/forest (order they were fitted).
  level_order <- names(effect_list)

  panel_df <- bind_rows(panel_list) %>%
    mutate(level = factor(level, levels = level_order))
  effect_tab <- bind_rows(effect_list) %>%
    mutate(level = factor(level, levels = level_order)) %>%
    arrange(level)

  list(
    factor_label = factor_label,
    group_col    = group_col,
    panel_df     = panel_df,
    effect_tab   = effect_tab,
    skipped      = skipped,
    level_order  = level_order
  )
}

# ---------------------------------------------------------------------
# 5A. Panel figure (Fig 3A style): one ITS panel per subgroup level.
# ---------------------------------------------------------------------
make_subgroup_panels <- function(sg) {
  if (nrow(sg$panel_df) == 0) return(NULL)

  # Long observed (points) + fitted (line) + CI ribbon, faceted by level.
  ggplot(sg$panel_df, aes(x = interval_start)) +
    geom_ribbon(aes(ymin = fit_lo, ymax = fit_hi),
                fill = "#2c7fb8", alpha = 0.20) +
    geom_point(aes(y = observed), colour = "black", size = 0.6, alpha = 0.55) +
    geom_line(aes(y = observed), colour = "black", linewidth = 0.30, alpha = 0.55) +
    geom_line(aes(y = fitted),   colour = "#2c7fb8", linewidth = 0.80) +
    geom_vline(xintercept = as.numeric(COVID_START),
               linetype = "dashed", colour = "grey35") +
    geom_vline(xintercept = as.numeric(POST_START),
               linetype = "dashed", colour = "grey35") +
    facet_wrap(~ level, scales = "free_y") +
    scale_x_date(date_breaks = "2 years", date_labels = "%Y") +
    labs(
      title    = paste0("Interrupted time-series by ", sg$factor_label,
                        ": resistance-coded BSI rate"),
      subtitle = paste0(
        "Black = observed monthly rate; blue = fitted segmented quasi-Poisson ITS ",
        "with 95% CI; dashed lines = Mar 2020 and Jan 2022 breakpoints"
      ),
      x = "Month", y = "Rate per 100,000 person-years"
    ) +
    theme_idaire +
    theme(legend.position = "none",
          strip.text = element_text(face = "bold"))
}

# ---------------------------------------------------------------------
# 5B/5C. Forest figure (Fig 3B/3C style): reduction RR | recovery RR.
# ---------------------------------------------------------------------
make_subgroup_forest <- function(sg) {
  if (nrow(sg$effect_tab) == 0) return(NULL)

  # Reverse the level factor so the first level prints at the TOP of the
  # forest (ggplot draws the first factor level at the bottom otherwise).
  ord_rev <- rev(sg$level_order)

  red <- sg$effect_tab %>%
    transmute(level, panel = "Reduction (during-COVID level)",
              rr = reduction_rr, lo = reduction_lci, hi = reduction_uci, unstable)
  rec <- sg$effect_tab %>%
    transmute(level, panel = "Recovery (post-COVID slope)",
              rr = recovery_rr, lo = recovery_lci, hi = recovery_uci, unstable)

  forest_df <- bind_rows(red, rec) %>%
    mutate(
      level = factor(level, levels = ord_rev),
      panel = factor(panel, levels = c("Reduction (during-COVID level)",
                                       "Recovery (post-COVID slope)"))
    )

  ggplot(forest_df, aes(x = rr, y = level)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
    geom_pointrange(aes(xmin = lo, xmax = hi,
                        colour = unstable, shape = unstable),
                    linewidth = 0.7, size = 0.5) +
    geom_text(aes(label = ifelse(is.na(rr), "",
                                 sprintf("%.2f (%.2f-%.2f)", rr, lo, hi))),
              vjust = -0.9, size = 2.8, colour = "grey20") +
    facet_wrap(~ panel, scales = "free_x") +
    scale_x_log10() +
    scale_colour_manual(values = c("FALSE" = "#1b6ca8", "TRUE" = "grey55"),
                        labels = c("FALSE" = "adequate fit",
                                   "TRUE"  = "thin data, interpret with caution"),
                        name = NULL, drop = FALSE) +
    scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 21),
                       labels = c("FALSE" = "adequate fit",
                                  "TRUE"  = "thin data, interpret with caution"),
                       name = NULL, drop = FALSE) +
    labs(
      title    = paste0("ITS effect sizes by ", sg$factor_label,
                        ": resistance-coded BSI rate"),
      subtitle = paste0(
        "Reduction RR = during-COVID level step (vs projected pre-COVID trend); ",
        "Recovery RR = post-COVID slope change (vs pre-COVID slope). ",
        "Rate ratios, 95% CI; log scale; dashed line = no change (RR 1). ",
        "Hollow grey points = subgroup too thin for a reliable fit"
      ),
      x = "Rate ratio (log scale)", y = NULL
    ) +
    theme_idaire +
    theme(strip.text = element_text(face = "bold"),
          legend.position = "bottom")
}

# ---------------------------------------------------------------------
# 5D. Drive all four stratifiers, write figures + the combined table.
# ---------------------------------------------------------------------
SUBGROUP_SPECS <- list(
  list(file = "resistant_bsi_rate_by_imd.csv",    col = "imd_quintile",
       label = "IMD quintile", tag = "imd",    ref = IMD_REFERENCE),
  list(file = "resistant_bsi_rate_by_region.csv", col = "region",
       label = "NHS region",   tag = "region", ref = NULL),
  list(file = "resistant_bsi_rate_by_age.csv",    col = "age_band",
       label = "age band",     tag = "age",    ref = NULL),
  list(file = "resistant_bsi_rate_by_sex.csv",    col = "sex",
       label = "sex",          tag = "sex",    ref = NULL)
)

subgroup_estimates_all <- list()

for (spec in SUBGROUP_SPECS) {
  measure_path <- file.path(MEASURES_DIR, spec$file)
  if (!file.exists(measure_path)) {
    cat("\n--- Subgroup ITS:", spec$label,
        "— measure file not found, skipping:", spec$file, "---\n")
    next
  }

  sg <- run_subgroup_its(spec$file, spec$col, spec$label, ref_level = spec$ref)

  # Panels (Fig 3A). ALWAYS write the declared output. If no level was
  # fittable (e.g. a dummy run where resistant counts are too sparse once
  # split by this stratifier, so every level is skipped), write a
  # placeholder so the action finalises with all declared outputs; on real
  # server data the panels render normally.
  fp <- file.path(FIG_DIR, paste0("fig_its_by_", spec$tag, ".png"))
  p_panels <- make_subgroup_panels(sg)
  if (is.null(p_panels)) {
    ggsave(fp,
           ggplot() + theme_void() +
             annotate("text", x = 0.5, y = 0.5, size = 4, colour = "grey30",
                      label = paste0("Insufficient data for ITS by ", spec$label,
                                     "\n(no subgroup level fittable; expected on a ",
                                     "dummy run, not on real server data)")),
           width = 9, height = 5, dpi = 150)
    cat("Saved placeholder", fp, "\n")
  } else {
    n_lv <- length(sg$level_order)
    ncol <- ifelse(n_lv <= 3, n_lv, ifelse(n_lv <= 6, 3, 4))
    nrow_p <- ceiling(n_lv / ncol)
    ggsave(fp, p_panels,
           width = max(8, 3.6 * ncol),
           height = max(4, 3.0 * nrow_p), dpi = 300, limitsize = FALSE)
    cat("Saved", fp, "\n")
  }

  # Forest (Fig 3B/3C). Same placeholder guard.
  ff <- file.path(FIG_DIR, paste0("fig_its_forest_", spec$tag, ".png"))
  p_forest <- make_subgroup_forest(sg)
  if (is.null(p_forest)) {
    ggsave(ff,
           ggplot() + theme_void() +
             annotate("text", x = 0.5, y = 0.5, size = 4, colour = "grey30",
                      label = paste0("Insufficient data for ITS effect sizes by ",
                                     spec$label, "\n(no subgroup level fittable; ",
                                     "expected on a dummy run)")),
           width = 9, height = 5, dpi = 150)
    cat("Saved placeholder", ff, "\n")
  } else {
    n_lv <- length(sg$level_order)
    ggsave(ff, p_forest,
           width = 11, height = max(3.5, 0.55 * n_lv + 2.2),
           dpi = 300, limitsize = FALSE)
    cat("Saved", ff, "\n")
  }

  # Collect for the combined estimates table.
  if (nrow(sg$effect_tab) > 0) {
    subgroup_estimates_all[[spec$tag]] <- sg$effect_tab %>%
      transmute(
        factor       = spec$label,
        level        = as.character(level),
        reduction_rr  = round(reduction_rr, 4),
        reduction_lci = round(reduction_lci, 4),
        reduction_uci = round(reduction_uci, 4),
        recovery_rr   = round(recovery_rr, 4),
        recovery_lci  = round(recovery_lci, 4),
        recovery_uci  = round(recovery_uci, 4),
        # P1.1 (review): stability columns so a thin level is not read as a
        # solid estimate. unstable = TRUE if residual df < 10 or the
        # during/post period has < 6 non-zero months.
        resid_df         = resid_df,
        n_during_nonzero = n_during_nonzero,
        n_post_nonzero   = n_post_nonzero,
        unstable         = unstable
      )
  }
}

# --- Combined per-level reduction/recovery table across all factors ---
if (length(subgroup_estimates_all) > 0) {
  its_subgroup_estimates <- bind_rows(subgroup_estimates_all)
  write_csv(its_subgroup_estimates,
            file.path(TABLE_DIR, "its_subgroup_estimates.csv"))
  cat("\nSaved", file.path(TABLE_DIR, "its_subgroup_estimates.csv"),
      "(", nrow(its_subgroup_estimates), "level-rows )\n")
} else {
  cat("\n(no subgroup estimates produced — no fittable levels across any factor)\n")
}


cat("\n=== ITS analysis complete ===\n")
