######################################################################
# IDAIRE-BSI Study — Deprivation-gradient decomposition (Q3)
#
# QUESTION
#   The fully adjusted IMD Q1-vs-Q5 odds ratio for resistance-coded BSI
#   (1.49) is attenuated from the crude (1.88). Roughly 40% of the crude
#   log-odds gradient is accounted for by the 12 prespecified predictors
#   and roughly 60% is not. Q3 asks WHICH factor blocks drive that 40%.
#
# APPROACH — sequential-adjustment / difference-method decomposition
#   We start from an IMD-only conditional logistic model on the matched
#   1:6 case-control cohort and add prespecified mediator BLOCKS one at a
#   time, recording how the IMD "most deprived (Q1) vs least deprived (Q5)"
#   log-OR attenuates as each block enters. The proportion of the crude
#   log-OR explained by each block, and cumulatively, is reported.
#
#   Blocks (entered in this fixed, prespecified order):
#     B1  antibiotic exposure   : abx_prior_year_cat + abx_6w
#     B2  frailty               : frailty
#     B3  comorbidity           : diabetes + ckd35 + copd + cancer +
#                                 immunosuppression_dx
#     B4  care home             : care_home
#     B5  COVID (peri-index)    : covid_6w
#   (ethnicity6 is held in EVERY model from the baseline onward, as in the
#   M1 inequality-adjusted tier, so the decomposition isolates the
#   CLINICAL/EXPOSURE mediators rather than re-confounding by ethnicity.)
#
#   For each step we report:
#     - the IMD Q1 log-OR and OR (with 95% CI),
#     - the change in log-OR vs the previous step (the block's marginal
#       contribution),
#     - that change as a proportion of the TOTAL crude->full attenuation,
#     - the cumulative proportion of the crude log-OR explained.
#   Bootstrap (cluster-resampled on matched set) 95% CIs are attached to
#   the proportion-explained quantities.
#
# WHAT THIS IS NOT
#   This is a DESCRIPTIVE decomposition of attenuation, NOT formal causal
#   mediation. No counterfactual identification is claimed; there are no
#   natural direct/indirect effects, no sequential-ignorability assumption
#   invoked, and no mediator-outcome confounding control beyond the
#   covariates already in the model. Two technical caveats are documented
#   in the output and below:
#     (i)  ORDER DEPENDENCE — with correlated mediators, the share
#          attributed to each block depends on entry order; the order here
#          is prespecified (proximal healthcare-exposure pathway first),
#          and the TOTAL explained is order-invariant.
#     (ii) NON-COLLAPSIBILITY — the OR is non-collapsible, so part of the
#          change in the IMD OR on adding a covariate reflects the
#          mathematical non-collapsibility of the OR, not mediation. The
#          attenuation is therefore an upper bound on any mediated effect.
#   Interpret as "how much of the crude deprivation gradient co-travels
#   with each measured pathway", not "how much deprivation causes resistant
#   BSI through each pathway".
#
# INPUT  (same as step1_conditional_logistic.R)
#   output/matched/matched_combined_round3.csv.gz   patient_id, set_id, case
#   output/dataset.csv.gz                            case covariates @ index
#   output/dataset_controls_inherited.csv.gz         control covariates @ inherited index
#
# OUTPUT (moderately_sensitive)
#   output/tables/mediation_sequential.csv   step-by-step IMD Q1 OR + attenuation
#   output/tables/mediation_block_share.csv  per-block share of crude log-OR (+boot CI)
#   output/tables/mediation_n.csv            analysed N (cases/controls/sets, SDC)
#   output/figures/fig_mediation_waterfall.png  waterfall of IMD Q1 OR across steps
#
# PACKAGES (all present in OpenSAFELY r:v2 — confirmed against
#   opensafely-core/r-docker v2/packages.md):
#     survival 3.8-3, broom 1.0.7, tidyverse 2.0.0, boot 1.3-31
#   NO formal mediation package (CMAverse / mediation / regmedint) is in
#   r:v2; this script deliberately avoids them.
#
# SDC: analysed N rounded to 5 / redacted 1-7. Effect estimates are not
#   themselves disclosive; the IMD Q1 level is the most-deprived quintile
#   and is never sparse in this cohort, but a guard suppresses the whole
#   table if the Q1 case or control count is <=7.
######################################################################

library(survival)
library(broom)
library(tidyverse)
library(boot)

set.seed(20260610)

# =====================================================================
# CONFIG  (mirrors step1_conditional_logistic.R)
# =====================================================================
MATCHED_CSV  <- "output/matched/matched_combined_round3.csv.gz"
CASES_CSV    <- "output/dataset.csv.gz"
CONTROLS_CSV <- "output/dataset_controls_inherited.csv.gz"

N_BOOT <- 1000   # cluster bootstrap reps for proportion-explained CIs

dir.create("output/tables",  showWarnings = FALSE, recursive = TRUE)
dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)

round5    <- function(x) round(x / 5) * 5
sdc_count <- function(n) ifelse(n > 0 & n <= 7, NA_real_, round5(n))

# The IMD term of interest: most-deprived quintile vs reference (Q5).
# broom names this term from the factor level set in step1 (ref = Q5).
IMD_Q1_TERM <- "imd_quintile1 (most deprived)"

# Mediator blocks, in prespecified entry order. ethnicity6 is the held
# inequality covariate present from the baseline model onward.
HELD_COVARS <- c("ethnicity6")
BLOCKS <- list(
  abx        = c("abx_prior_year_cat", "abx_6w"),
  frailty    = c("frailty"),
  comorbid   = c("diabetes", "ckd35", "copd", "cancer", "immunosuppression_dx"),
  care_home  = c("care_home"),
  covid      = c("covid_6w")
)
BLOCK_LABELS <- c(
  baseline  = "IMD + ethnicity (baseline)",
  abx       = "+ antibiotic exposure",
  frailty   = "+ frailty",
  comorbid  = "+ comorbidity",
  care_home = "+ care home",
  covid     = "+ COVID (peri-index)"
)

BOOL_COLS <- c(
  "abx_6w", "covid_6w", "diabetes", "ckd35", "copd", "cancer",
  "immunosuppression_dx", "care_home", "has_amr"
)
CHR_COLS_HARMONISE <- c(
  "abx_prior_year_cat", "frailty", "imd_quintile", "ethnicity6",
  "smoking_status", "rural_urban", "region",
  "bsi_acquisition", "bsi_acquisition_proxy", "bsi_acquisition_basis",
  "multimorbidity_band"
)

# =====================================================================
# LOAD + HARMONISE  (identical handling to step1_conditional_logistic.R)
# =====================================================================
cat("Loading matched pairs...\n")
matched <- read_csv(MATCHED_CSV, show_col_types = FALSE) %>%
  mutate(case = as.integer(case == 1 | case == TRUE |
                           case == "True" | case == "1")) %>%
  select(patient_id, set_id, case)

cases    <- read_csv(CASES_CSV,    show_col_types = FALSE)
controls <- read_csv(CONTROLS_CSV, show_col_types = FALSE)

df_cases    <- matched %>% filter(case == 1) %>%
  inner_join(cases,    by = "patient_id")
df_controls <- matched %>% filter(case == 0) %>%
  inner_join(controls, by = c("patient_id", "set_id"))

chr_cols <- intersect(CHR_COLS_HARMONISE,
                      intersect(names(df_cases), names(df_controls)))
df_cases    <- df_cases    %>% mutate(across(all_of(chr_cols), as.character))
df_controls <- df_controls %>% mutate(across(all_of(chr_cols), as.character))

df <- bind_rows(df_cases, df_controls) %>%
  mutate(
    case = as.integer(case),
    # IMD ref = least deprived (Q5); identical level order to step1 so the
    # Q1 term name and sign match exactly.
    imd_quintile = factor(imd_quintile,
                          levels = c("5 (least deprived)", "4", "3", "2",
                                     "1 (most deprived)", "unknown")),
    ethnicity6   = factor(ethnicity6,
                          levels = c("White", "Asian or Asian British",
                                     "Black or Black British",
                                     "Chinese or Other Ethnic Groups",
                                     "Mixed", "Missing")),
    frailty      = factor(frailty,
                          levels = c("none", "mild", "moderate", "severe")),
    abx_prior_year_cat = factor(abx_prior_year_cat,
                                levels = c("0", "1", "2-3", "4+")),
    across(all_of(intersect(BOOL_COLS, names(.))),
           ~ . == "True" | . == "TRUE" | . == TRUE | . == "1")
  )

stopifnot("set_id" %in% names(df))

# Analytic study window (2017-06-01 to 2025-06-30); see step1_conditional_logistic.R.
# Whole matched sets kept/dropped by case index_date (controls inherit it).
stopifnot("index_date" %in% names(df))
df <- df %>% filter(as.Date(index_date) >= as.Date("2017-06-01"), as.Date(index_date) <= as.Date("2025-06-30"))

# Drop matched sets that lost their case (cannot contribute to a
# conditional likelihood) and sets with no surviving control.
valid_sets <- df %>%
  group_by(set_id) %>%
  summarise(has_case = any(case == 1), has_ctrl = any(case == 0),
            .groups = "drop") %>%
  filter(has_case, has_ctrl) %>% pull(set_id)
df <- df %>% filter(set_id %in% valid_sets)

# Complete-case on every variable used anywhere in the decomposition, so
# all nested models are fit on the SAME rows (a difference-method
# requirement — otherwise attenuation is confounded by changing N).
ALL_MED_VARS <- c("imd_quintile", HELD_COVARS, unlist(BLOCKS, use.names = FALSE))
ALL_MED_VARS <- intersect(unique(ALL_MED_VARS), names(df))
before_n <- nrow(df)
df <- df %>% drop_na(all_of(ALL_MED_VARS))
# Re-drop sets that became case-only or control-only after listwise deletion.
valid_sets2 <- df %>%
  group_by(set_id) %>%
  summarise(has_case = any(case == 1), has_ctrl = any(case == 0),
            .groups = "drop") %>%
  filter(has_case, has_ctrl) %>% pull(set_id)
df <- df %>% filter(set_id %in% valid_sets2)
cat("  Rows after complete-case + valid-set filter:", nrow(df),
    "(from", before_n, ")\n")

# =====================================================================
# N TABLE (SDC) + Q1 SPARSITY GUARD
# =====================================================================
n_q1_cases <- sum(df$case == 1 & df$imd_quintile == "1 (most deprived)",
                  na.rm = TRUE)
n_q1_ctrls <- sum(df$case == 0 & df$imd_quintile == "1 (most deprived)",
                  na.rm = TRUE)

n_tbl <- tibble(
  metric = c("n_cases", "n_controls", "n_sets",
             "n_q1_cases", "n_q1_controls"),
  value  = c(sdc_count(sum(df$case == 1)),
             sdc_count(sum(df$case == 0)),
             sdc_count(n_distinct(df$set_id)),
             sdc_count(n_q1_cases),
             sdc_count(n_q1_ctrls))
)
write_csv(n_tbl, "output/tables/mediation_n.csv")
cat("  Saved mediation_n.csv\n")

if (n_q1_cases <= 7 || n_q1_ctrls <= 7) {
  # Insufficient data for the decomposition: either a genuine SDC sparsity
  # (IMD Q1 stratum <=7) or, on a dummy run, complete-case deletion empties
  # the cohort. Write placeholder versions of ALL declared outputs so the
  # action finalises cleanly (no missing-output error) and exit 0. On real
  # server data the IMD Q1 stratum is large and this branch is not taken.
  dir.create("output/tables",  showWarnings = FALSE, recursive = TRUE)
  dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)
  msg <- paste0("Suppressed: IMD Q1 stratum <=7 cases/controls under SDC, ",
                "or insufficient complete-case data (e.g. dummy run).")
  warning(msg)
  placeholder <- tibble(note = msg)
  write_csv(placeholder, "output/tables/mediation_sequential.csv")
  write_csv(placeholder, "output/tables/mediation_block_share.csv")
  p_empty <- ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = msg, size = 3.5,
             colour = "grey30") +
    theme_void()
  ggsave("output/figures/fig_mediation_waterfall.png", p_empty,
         width = 8, height = 5, dpi = 150)
  cat("  Insufficient data; wrote placeholder outputs and exited 0.\n")
  quit(save = "no", status = 0)
}

# =====================================================================
# SEQUENTIAL FIT ENGINE
# =====================================================================
# Build the ordered list of model variable sets: baseline, then each block
# added cumulatively.
model_steps <- list()
model_steps[["baseline"]] <- c("imd_quintile", HELD_COVARS)
cum <- model_steps[["baseline"]]
for (bn in names(BLOCKS)) {
  cum <- c(cum, BLOCKS[[bn]])
  model_steps[[bn]] <- unique(cum)
}
# Keep only variables actually present in df.
model_steps <- lapply(model_steps, function(v) intersect(v, names(df)))

make_formula <- function(vars) {
  as.formula(paste("case ~", paste(unique(vars), collapse = " + "),
                   "+ strata(set_id)"))
}

# Return the IMD Q1 log-OR (and SE) from one clogit fit, or NA on failure.
fit_imd_logor <- function(data, vars) {
  f <- make_formula(vars)
  m <- tryCatch(clogit(f, data = data),
                error = function(e) NULL,
                warning = function(w) suppressWarnings(clogit(f, data = data)))
  if (is.null(m)) return(c(beta = NA_real_, se = NA_real_))
  co <- tryCatch(summary(m)$coefficients, error = function(e) NULL)
  if (is.null(co) || !(IMD_Q1_TERM %in% rownames(co)))
    return(c(beta = NA_real_, se = NA_real_))
  c(beta = unname(co[IMD_Q1_TERM, "coef"]),
    se   = unname(co[IMD_Q1_TERM, "se(coef)"]))
}

# Crude IMD-only model (no ethnicity, no mediators) for the reference
# gradient. This is the "total" gradient the decomposition explains.
crude_fit <- fit_imd_logor(df, c("imd_quintile"))
beta_crude <- crude_fit["beta"]

# Sequential betas across baseline -> +covid.
seq_betas <- map(model_steps, ~ fit_imd_logor(df, .x))
beta_vec  <- map_dbl(seq_betas, "beta")
se_vec    <- map_dbl(seq_betas, "se")
beta_full <- beta_vec[["covid"]]          # fully adjusted (all blocks)

# =====================================================================
# SEQUENTIAL TABLE: IMD Q1 OR at each step + attenuation
# =====================================================================
step_names <- c("crude", names(model_steps))
step_beta  <- c(beta_crude, beta_vec)
step_se    <- c(crude_fit["se"], se_vec)

seq_tbl <- tibble(
  step       = step_names,
  step_label = c("Crude (IMD only)", BLOCK_LABELS[names(model_steps)]),
  imd_q1_logor = round(step_beta, 4),
  imd_q1_or    = round(exp(step_beta), 3),
  ci_low       = round(exp(step_beta - 1.96 * step_se), 3),
  ci_high      = round(exp(step_beta + 1.96 * step_se), 3)
) %>%
  mutate(
    # Change in log-OR from the PREVIOUS step (block marginal effect).
    delta_logor_prev = round(imd_q1_logor - lag(imd_q1_logor), 4),
    # Cumulative attenuation from crude.
    cum_attenuation_logor = round(beta_crude - imd_q1_logor, 4)
  )
write_csv(seq_tbl, "output/tables/mediation_sequential.csv")
cat("  Saved mediation_sequential.csv\n")

# =====================================================================
# BLOCK SHARE OF THE CRUDE LOG-OR (+ cluster bootstrap CI)
# =====================================================================
# Total attenuation explained by the measured pathway set:
#   total_explained_logor = beta_crude - beta_full
# Each block's marginal share = (beta_{prev} - beta_{this}) / (beta_crude - beta_full)
# and a cumulative share of the crude gradient =
#   (beta_crude - beta_{this}) / beta_crude.
# Two interpretable denominators are reported:
#   share_of_total_attenuation  -> block / (crude-full); sums to ~100% over blocks
#   pct_of_crude_explained_cum  -> (crude-step)/crude; the headline "~40%" figure
total_atten <- as.numeric(beta_crude - beta_full)

# Point estimates per block (baseline absorbs the ethnicity contribution
# and is reported separately so the block shares are clinical/exposure only).
ordered_steps <- names(model_steps)              # baseline, abx, ..., covid
prev_beta <- c(beta_crude, beta_vec[ordered_steps][-length(ordered_steps)])
names(prev_beta) <- ordered_steps
block_delta <- prev_beta - beta_vec[ordered_steps]   # >0 = attenuation

block_share_pt <- tibble(
  block       = ordered_steps,
  block_label = BLOCK_LABELS[ordered_steps],
  delta_logor = round(as.numeric(block_delta), 4),
  share_of_total_attenuation = round(as.numeric(block_delta) / total_atten, 4),
  pct_of_crude_explained_cum =
    round(as.numeric(beta_crude - beta_vec[ordered_steps]) / beta_crude, 4)
)

# ---- cluster bootstrap (resample matched SETS with replacement) ----
# Statistic: vector of per-block share_of_total_attenuation + the overall
# pct_of_crude_explained (crude->full). Resampling at the set level keeps
# each 1:6 matched set intact, respecting the conditional design.
set_ids <- unique(df$set_id)
df_by_set <- split(df, factor(df$set_id, levels = set_ids))  # list keyed by set_id

boot_stat <- function(ids_idx) {
  picked <- set_ids[ids_idx]
  # Rebuild a dataset from resampled sets; give each draw a fresh set id so
  # repeated sets are treated as distinct strata in clogit.
  parts <- vector("list", length(picked))
  for (i in seq_along(picked)) {
    d <- df_by_set[[as.character(picked[i])]]
    d$set_id <- paste0(picked[i], "_b", i)
    parts[[i]] <- d
  }
  bd <- bind_rows(parts)

  bc <- fit_imd_logor(bd, c("imd_quintile"))["beta"]
  bb <- map_dbl(model_steps, ~ fit_imd_logor(bd, .x)["beta"])
  bfull <- bb[["covid"]]
  bprev <- c(bc, bb[ordered_steps][-length(ordered_steps)])
  bdelta <- bprev - bb[ordered_steps]
  btot <- bc - bfull
  c(setNames(as.numeric(bdelta / btot), ordered_steps),
    overall_pct_crude_explained = as.numeric((bc - bfull) / bc))
}

cat("  Running", N_BOOT, "cluster-bootstrap reps (resampling matched sets)...\n")
boot_idx <- function(data, idx) boot_stat(idx)
bt <- tryCatch(
  boot(data = seq_along(set_ids), statistic = boot_idx, R = N_BOOT),
  error = function(e) { message("bootstrap failed: ", conditionMessage(e)); NULL }
)

ci_from_boot <- function(bt, index) {
  if (is.null(bt)) return(c(NA_real_, NA_real_))
  vals <- bt$t[, index]
  vals <- vals[is.finite(vals)]
  if (length(vals) < 50) return(c(NA_real_, NA_real_))
  unname(quantile(vals, c(0.025, 0.975), na.rm = TRUE))
}

block_share <- block_share_pt %>%
  mutate(
    boot_lo = NA_real_, boot_hi = NA_real_
  )
if (!is.null(bt)) {
  for (i in seq_along(ordered_steps)) {
    ci <- ci_from_boot(bt, i)
    block_share$boot_lo[i] <- round(ci[1], 4)
    block_share$boot_hi[i] <- round(ci[2], 4)
  }
}

# Overall row: total pathway set explains this fraction of the crude log-OR.
overall_idx <- length(ordered_steps) + 1
overall_ci  <- ci_from_boot(bt, overall_idx)
overall_row <- tibble(
  block       = "ALL_BLOCKS",
  block_label = "All measured pathways (crude -> fully adjusted)",
  delta_logor = round(total_atten, 4),
  share_of_total_attenuation = 1,
  pct_of_crude_explained_cum =
    round(as.numeric((beta_crude - beta_full) / beta_crude), 4),
  boot_lo = round(overall_ci[1], 4),
  boot_hi = round(overall_ci[2], 4)
)

block_share_out <- bind_rows(block_share, overall_row)
write_csv(block_share_out, "output/tables/mediation_block_share.csv")
cat("  Saved mediation_block_share.csv\n")

# =====================================================================
# WATERFALL FIGURE: IMD Q1 OR across adjustment steps
# =====================================================================
wf <- seq_tbl %>%
  mutate(step_label = factor(step_label, levels = step_label))

p_wf <- ggplot(wf, aes(x = step_label, y = imd_q1_or)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.2,
                colour = "#08519c") +
  geom_point(size = 3, colour = "#08519c") +
  geom_text(aes(label = sprintf("%.2f", imd_q1_or)),
            vjust = -0.9, size = 3) +
  labs(
    title = "Attenuation of the IMD Q1-vs-Q5 odds ratio for resistance-coded BSI",
    subtitle = paste0("Sequential adjustment on the matched cohort; ",
                      "descriptive decomposition, not causal mediation"),
    x = NULL, y = "IMD most-deprived (Q1) odds ratio vs least-deprived (Q5)"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(colour = "grey40"),
        axis.text.x = element_text(angle = 25, hjust = 1),
        panel.grid.minor = element_blank())

ggsave("output/figures/fig_mediation_waterfall.png", p_wf,
       width = 10, height = 6, dpi = 300)
cat("  Saved fig_mediation_waterfall.png\n")

# =====================================================================
# LOG SUMMARY
# =====================================================================
cat("\n=== Deprivation-gradient decomposition complete ===\n")
cat("Crude IMD Q1 OR      :", round(exp(beta_crude), 3), "\n")
cat("Fully adjusted IMD Q1 OR:", round(exp(beta_full), 3), "\n")
cat("Crude log-OR explained by measured pathways:",
    round(100 * (beta_crude - beta_full) / beta_crude, 1), "%\n")
cat("NOTE: descriptive attenuation only; OR non-collapsibility means this\n",
    "is an upper bound on any mediated effect; block shares are order-dependent.\n",
    sep = "")
