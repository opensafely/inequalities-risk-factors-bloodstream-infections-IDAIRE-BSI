# Synthetic-only checks. No access to real patient files.
# Rscript tests/test_within_bsi_full.R [fixture_directory]
source("analysis/lib/within_bsi_full_helpers.R")
spec <- wb_spec()
checks <- 0L
check <- function(ok, label) {
  if (!isTRUE(ok)) stop("FAIL: ", label)
  checks <<- checks + 1L
  cat("PASS: ", label, "\n")
}
fails <- function(expr) inherits(tryCatch(force(expr), error = identity), "error")
set.seed(20260909)
n <- 12000L
base <- data.frame(patient_id = paste0("synthetic_", seq_len(n)),
  index_date = as.Date("2017-06-01") + sample(0:2900, n, replace = TRUE),
  age = sample(0:95, n, replace = TRUE),
  sex = sample(c("female", "male"), n, replace = TRUE),
  bsi_acquisition = sample(c("CA", "HA"), n, replace = TRUE),
  stringsAsFactors = FALSE)
for (v in wb_history_sources(spec)) base[[v]] <- sample(c(FALSE, TRUE), n, TRUE, c(.7, .3))
for (v in unique(spec$variable)) {
  s <- spec[spec$variable == v, ]
  if (nrow(s) > 1L && v != "bmi_category") base[[v]] <- sample(s$raw_level, n, TRUE)
}
base$has_amr <- rbinom(n, 1, plogis(-1.3 + log(2) * base$abx_6w +
  .1 * (base$age - 60) / 10 + .1 * ((base$age - 60) / 10)^2 +
  .2 * (base$sex == "male"))) == 1
base$bmi <- sample(c(17, 22, 29, 37, 44, NA_real_), n, TRUE)
extra_cols <- c("bmi", "autoimmune_disease", "thyroid_disease", "activity_limitation",
                 "weight_loss_anorexia", "heart_valve_disease")
extra <- base[, c("patient_id", "index_date", extra_cols)]
base <- base[, setdiff(names(base), extra_cols)]
prep <- wb_prepare(base, extra, spec)
d <- prep$data
check(nrow(d) == n && !"patient_id" %in% names(d), "one-to-one cohort retained; modelling frame has no IDs")
check(all(is.na(d$bmi_category[d$age < 18])) &&
        all(!is.na(d$bmi_category[d$age >= 18])), "BMI adults only; adult missing remains a category")
check(identical(as.character(d$ethnicity6), base$ethnicity6), "ethnicity membership unchanged")
check(identical(as.character(d$autoimmune_disease_full),
  as.character(extra$autoimmune_disease | base$ra | base$connective_tissue_disorder |
                 base$ibd | base$multiple_sclerosis)), "established autoimmune union preserved")
check(fails(wb_prepare(base, extra[-1, ], spec)), "missing full-factor patient rejected")
check(fails(wb_prepare(base, rbind(extra, extra[1, ]), spec)), "duplicate patient rejected")
bad <- extra; bad$index_date[1] <- bad$index_date[1] + 1
check(fails(wb_prepare(base, bad, spec)), "index-date mismatch rejected")
bad <- extra; bad$activity_limitation[1] <- NA
check(fails(wb_prepare(base, bad, spec)), "missing history never becomes disease absence")
check(fails(wb_boolean(c("False", "unknown"), "test")), "invalid Boolean rejected")
bad <- base; bad$ethnicity6[1] <- "unmapped_category"
check(fails(wb_prepare(bad, extra, spec)), "unmapped ethnicity rejected")
bad <- base; bad$age[1] <- -1
check(fails(wb_prepare(bad, extra, spec)), "invalid age rejected")
bad <- base; bad$age[1] <- NA
check(nrow(wb_prepare(bad, extra, spec)$data) == n - 1L, "missing age excluded explicitly")
check(length(attr(terms(wb_formula("imd_quintile", "inequality_adj")), "term.labels")) == 5L,
      "IMD focal term not duplicated in adjustment")

# Compare new focal point estimates with the old raw quadratic age formula
# on the same data. Different centring and ethnicity level order are inert.
for (v in WB_KEY_FACTORS) for (model in c("age_sex_adj", "inequality_adj")) {
  result <- wb_fit(d, v, model, spec)
  adjust <- c("age", "I(age^2)", "sex")
  if (model == "inequality_adj") adjust <- c(adjust, "imd_quintile", "ethnicity6")
  old <- glm(reformulate(unique(c(v, adjust)), "has_amr_int"), family = binomial(), data = d)
  mm <- model.matrix(old)
  ix <- which(attr(mm, "assign") == 1L)
  terms <- setNames(colnames(mm)[ix], levels(d[[v]])[-1L])
  a <- result$estimates[result$estimates$status == "estimated", ]
  check(nrow(a) > 0 && max(abs(log(a$or) - coef(old)[terms[a$raw_level]])) < 1e-7,
        paste("legacy point-estimate equivalence", v, model))
}
result <- wb_fit(d, "abx_6w", "age_sex_adj", spec)
check(abs(log(result$estimates$or) - log(2)) < .12, "recovers simulated antibiotic log-OR")
result <- wb_fit(d, "bmi_category", "age_sex_adj", spec)
check(result$diagnostics$model_n == sum(d$adult), "BMI model denominator is adults")
bad <- d; bad$frailty[1] <- NA
check(wb_fit(bad, "frailty", "age_sex_adj", spec)$diagnostics$model_n == n - 1L &&
        wb_fit(bad, "abx_6w", "age_sex_adj", spec)$diagnostics$model_n == n,
      "missingness handled per model, not across all 70 factors")

# Exactly seven exposed outcome events must suppress both estimate and test.
bad <- d
bad$abx_6w <- factor("FALSE", levels = c("FALSE", "TRUE"))
bad$abx_6w[c(which(bad$has_amr_int == 1)[1:7], which(bad$has_amr_int == 0)[1:50])] <- "TRUE"
res <- wb_fit(bad, "abx_6w", "age_sex_adj", spec)
check(res$estimates$status == "unavailable" && is.na(res$estimates$or) &&
        is.na(res$estimates$factor_p_value), "seven-event cell and factor test suppressed")
bad <- d; bad$abx_6w <- factor(ifelse(bad$has_amr_int == 1, "TRUE", "FALSE"),
                              levels = c("FALSE", "TRUE"))
check(wb_fit(bad, "abx_6w", "age_sex_adj", spec)$diagnostics$fit_status == "zero_outcome_cell",
      "separated factor not reported")
bad <- d; bad$abx_6w <- factor("TRUE", levels = c("FALSE", "TRUE"))
check(wb_fit(bad, "abx_6w", "age_sex_adj", spec)$diagnostics$fit_status == "reference_absent",
      "absent reference is not silently changed")
bad <- d; bad$sex <- factor(ifelse(bad$abx_6w == "TRUE", "male", "female"),
                            levels = c("female", "male"))
check(wb_fit(bad, "abx_6w", "age_sex_adj", spec)$diagnostics$fit_status == "rank_deficient",
      "collinear model withheld")
bad <- d; bad$has_amr_int <- as.integer(bad$age >= 45)
check(wb_fit(bad, "abx_6w", "age_sex_adj", spec)$estimates$status == "unavailable",
      "continuous-age separation withheld")

atoms <- wb_counts(d)
counts <- wb_release_counts(atoms)
check(all(counts$n_total == counts$n_amr + counts$n_non_amr) &&
        all(counts$n_amr %% 5 == 0) && all(counts$n_non_amr %% 5 == 0),
      "counts rounded before totals and proportions")
bad_atoms <- atoms; bad_atoms$n[1] <- 3
check(all(is.na(wb_release_counts(bad_atoms)$n_total)),
      "complementary counts withheld across COVID, age and acquisition subsets")

# Confirm Holm correction covers all planned factors, including unavailable ones.
test_p <- data.frame(cohort = "all", subset = "main", model = "age_sex_adj",
  variable = unique(spec$variable), factor_p_value = c(.0001, .001, rep(NA_real_, 68)))
adjusted <- wb_multiplicity(test_p)
check(abs(adjusted$factor_p_holm[1] - .007) < 1e-10 &&
        abs(adjusted$factor_p_holm[2] - .069) < 1e-10 &&
        all(is.na(adjusted$factor_p_holm[3:70])), "multiplicity uses full 70-factor family")

args <- commandArgs(trailingOnly = TRUE)
if (length(args)) {
  root <- args[[1]]
  dir.create(file.path(root, "full_factors"), recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(base, file.path(root, "dataset.csv.gz"))
  readr::write_csv(extra, file.path(root, "full_factors/cases.csv.gz"))
  writeLines("SYNTHETIC TEST DATA ONLY", file.path(root, "SYNTHETIC.txt"))
}
cat("Completed", checks, "synthetic checks.\n")
