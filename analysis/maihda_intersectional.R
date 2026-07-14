######################################################################
# IDAIRE-BSI — Intersectional MAIHDA (additional analysis, Jul 2026)
#
# Multilevel Analysis of Individual Heterogeneity and Discriminatory
# Accuracy on the primary matched case-control cohort. Answers the
# meeting's question: which combinations of high-risk factors sit
# highest for resistance-coded case status, and how much of the
# between-person variation is intersectional (between strata) rather
# than additive. Uses the existing step1 model frame; no re-matching.
#
# Strata (collapsed to keep expected cell sizes above the SDC threshold;
# final axes to be confirmed after a server-side cell-count check):
#   prior-year antibiotics  0-1 / 2-3 / 4+           (3)
#   frailty                 none / any               (2)
#   deprivation quintile    1..5                     (5)
#   ethnicity               White / Asian / Black / Other  (4)
#   -> up to 120 intersectional strata
#
# Models (two-level logistic, individuals nested in strata):
#   null      : case ~ 1 + (1 | stratum)
#   adjusted  : case ~ abx + frailty + imd + ethnicity + (1 | stratum)
#
# Estimands: VPC (share of variance between strata), PCV (variance
# explained by the additive main effects), stratum predicted
# probabilities (caterpillar), and discriminatory accuracy (AUC).
#
# CAVEAT: on a matched case-control frame the controls are not a simple
# random sample, so stratum predicted probabilities are not population
# risks; the VPC still describes the intersectional share of variation
# in being a resistance-coded case.
#
# Outputs (SDC: strata with <=7 cases or controls suppressed; counts
# rounded to 5; no raw small counts):
#   output/tables/maihda_variance.csv
#   output/tables/maihda_strata.csv
#   output/figures/fig_maihda_caterpillar.png
######################################################################

suppressMessages({
  library(dplyr); library(readr); library(tidyr); library(ggplot2)
  ok_lme4 <- requireNamespace("lme4", quietly = TRUE)
})

MATCHED_CSV  <- "output/matched/matched_combined_round3.csv.gz"
CASES_CSV    <- "output/dataset.csv.gz"
CONTROLS_CSV <- "output/dataset_controls_inherited.csv.gz"
dir.create("output/tables",  showWarnings = FALSE, recursive = TRUE)
dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)
round5    <- function(x) round(x / 5) * 5
sdc_count <- function(n) ifelse(n > 0 & n <= 7, NA_real_, round5(n))

# ---------- load step1 frame ----------
matched <- read_csv(MATCHED_CSV, show_col_types = FALSE) %>%
  mutate(case = as.integer(case == 1 | case == TRUE | case == "True" | case == "1")) %>%
  select(patient_id, set_id, case)
cases    <- read_csv(CASES_CSV,    show_col_types = FALSE)
controls <- read_csv(CONTROLS_CSV, show_col_types = FALSE)
keep <- c("patient_id", "imd_quintile", "ethnicity6", "frailty", "abx_prior_year_cat")
df <- bind_rows(
  matched %>% filter(case == 1) %>% inner_join(cases,    by = "patient_id"),
  matched %>% filter(case == 0) %>% inner_join(controls, by = c("patient_id", "set_id"))
) %>% select(any_of(c("case", keep)))

# ---------- build collapsed axes + stratum ----------
df <- df %>%
  mutate(
    abx3 = case_when(abx_prior_year_cat %in% c("0", "1") ~ "abx0-1",
                     abx_prior_year_cat == "2-3" ~ "abx2-3",
                     abx_prior_year_cat == "4+"  ~ "abx4+", TRUE ~ NA_character_),
    frailty2 = case_when(frailty == "none" ~ "frail-no",
                         frailty %in% c("mild", "moderate", "severe") ~ "frail-yes",
                         TRUE ~ NA_character_),
    imd5 = case_when(grepl("^1", imd_quintile) ~ "IMD1",
                     imd_quintile == "2" ~ "IMD2", imd_quintile == "3" ~ "IMD3",
                     imd_quintile == "4" ~ "IMD4",
                     grepl("^5", imd_quintile) ~ "IMD5", TRUE ~ NA_character_),
    eth4 = case_when(ethnicity6 == "White" ~ "White",
                     ethnicity6 == "Asian or Asian British" ~ "Asian",
                     ethnicity6 == "Black or Black British" ~ "Black",
                     ethnicity6 %in% c("Chinese or Other Ethnic Groups", "Mixed") ~ "Other",
                     TRUE ~ NA_character_)
  ) %>%
  filter(!is.na(abx3), !is.na(frailty2), !is.na(imd5), !is.na(eth4)) %>%
  mutate(stratum = paste(imd5, eth4, abx3, frailty2, sep = "|"))

# ---------- fit MAIHDA (null + adjusted) ----------
write_placeholder <- function(msg) {
  write_csv(tibble(note = msg), "output/tables/maihda_variance.csv")
  write_csv(tibble(note = msg), "output/tables/maihda_strata.csv")
  ggsave("output/figures/fig_maihda_caterpillar.png",
         ggplot() + annotate("text", 0, 0, label = msg) + theme_void(),
         width = 8, height = 5, dpi = 150)
  quit(save = "no", status = 0)
}
if (!ok_lme4) write_placeholder("lme4 not available in r:v2 image")

if (n_distinct(df$stratum) < 4 || sum(df$case == 1) < 40)
  write_placeholder("Too few strata or cases for MAIHDA (likely dummy/sparse data)")

safe_glmer <- function(form)
  # Catch hard errors only. glmer often emits benign warnings (singular
  # fit, convergence notes) while still returning a usable model, so a
  # warning must NOT discard the fit.
  tryCatch(
    lme4::glmer(form, data = df, family = binomial,
                control = lme4::glmerControl(optimizer = "bobyqa")),
    error = function(e) NULL)

m0 <- safe_glmer(case ~ 1 + (1 | stratum))
m1 <- safe_glmer(case ~ abx3 + frailty2 + imd5 + eth4 + (1 | stratum))
if (is.null(m0) || is.null(m1))
  write_placeholder("MAIHDA glmer did not converge (likely sparse dummy/real data)")

var0 <- as.numeric(lme4::VarCorr(m0)$stratum)
var1 <- as.numeric(lme4::VarCorr(m1)$stratum)
vpc  <- var0 / (var0 + pi^2 / 3)                 # latent-variable VPC (null)
pcv  <- (var0 - var1) / var0                     # proportional change in variance

# discriminatory accuracy: AUC of the null-model predicted probabilities.
# AUC = P(case pred > control pred) = the Mann-Whitney concordance,
# computed from ranks in O(n log n). The previous outer(p1, p0) version
# built a ~50k x ~300k (1.5e10-cell) matrix and ran the job out of memory
# on the full cohort; rank() uses average ranks, giving the exact 0.5 tie
# handling the outer() form had.
pr <- predict(m0, type = "response")
df$pr <- pr   # add as a df column so the per-stratum mean() below is grouped.
              # Referencing the free vector `pr` inside summarise() takes the
              # mean of the WHOLE vector for every stratum -> a flat caterpillar.
# Cast counts to numeric: at real cohort size (n1 ~50k) the integer products
# n1*(n1+1) and n1*n0 overflow 2^31 and return NA (the AUC = NA on the server).
auc  <- {
  n1 <- as.numeric(sum(df$case == 1)); n0 <- as.numeric(sum(df$case == 0))
  r  <- rank(df$pr)
  (sum(r[df$case == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
write_csv(tibble(
  statistic = c("between_stratum_variance_null", "between_stratum_variance_adjusted",
                "VPC_null", "PCV_adjusted", "AUC_discriminatory_accuracy", "n_strata"),
  value = round(c(var0, var1, vpc, pcv, auc, n_distinct(df$stratum)), 4)
), "output/tables/maihda_variance.csv")

# ---------- stratum table (SDC) + caterpillar ----------
strata_tab <- df %>%
  group_by(stratum) %>%
  summarise(cases = sum(case == 1), controls = sum(case == 0),
            pred_prob = mean(pr), .groups = "drop") %>%
  mutate(cases = sdc_count(cases), controls = sdc_count(controls),
         suppress = is.na(cases) | is.na(controls),
         pred_prob = ifelse(suppress, NA_real_, round(pred_prob, 3))) %>%
  arrange(desc(pred_prob))
write_csv(strata_tab %>% select(stratum, cases, controls, pred_prob),
          "output/tables/maihda_strata.csv")

cater <- strata_tab %>% filter(!suppress) %>%
  mutate(rank = row_number())
p <- ggplot(cater, aes(x = rank, y = pred_prob)) +
  geom_point(size = 0.9, colour = "#B41E3C") +
  labs(title = "Intersectional strata ranked by predicted case probability (MAIHDA)",
       subtitle = sprintf("VPC = %.1f%%  |  PCV (additive) = %.1f%%  |  AUC = %.3f  |  %d strata",
                          100 * vpc, 100 * pcv, auc, n_distinct(df$stratum)),
       x = "Stratum rank", y = "Predicted probability (matched frame)") +
  theme_minimal(base_size = 11)
ggsave("output/figures/fig_maihda_caterpillar.png", p, width = 9, height = 5, dpi = 300)

cat(sprintf("MAIHDA done. VPC=%.3f PCV=%.3f AUC=%.3f strata=%d\n",
            vpc, pcv, auc, n_distinct(df$stratum)))
