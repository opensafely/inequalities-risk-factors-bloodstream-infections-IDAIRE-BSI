# Combine the three completed cohorts. No patient-level inputs are read.
# Usage: Rscript analysis/within_bsi_full_release.R [input_root] [release_root]
suppressPackageStartupMessages(library(readr))
source("analysis/lib/within_bsi_full_helpers.R")
args <- commandArgs(trailingOnly = TRUE)
input_root <- if (length(args)) args[[1]] else "output/within_bsi_full"
release_root <- if (length(args) >= 2) args[[2]] else "output/release"
dir.create(release_root, recursive = TRUE, showWarnings = FALSE)
read_table <- function(path) as.data.frame(read_csv(path,
  col_types = cols(.default = col_guess(), raw_level = col_character(),
                   level = col_character()), show_col_types = FALSE))
estimates <- do.call(rbind, lapply(c("all", "CA", "HA"), function(cohort) {
  a <- read_table(file.path(input_root, cohort, "estimates.csv"))
  stopifnot(all(a$cohort == cohort))
  a
}))
spec <- wb_spec()
for (cohort in c("all", "CA", "HA")) for (subset in c("main", "no_pericovid")) {
  for (model in c("age_sex_adj", "inequality_adj")) {
    a <- estimates[estimates$cohort == cohort & estimates$subset == subset & estimates$model == model, ]
    expected <- if (subset == "main") spec else spec[spec$variable != "covid_6w", ]
    key <- function(z) paste(z$variable, z$raw_level, sep = ":")
    stopifnot(nrow(a) == nrow(expected), !anyDuplicated(key(a)),
              setequal(key(a), key(expected)))
  }
}
stopifnot(nrow(estimates) == 1158L,
          all(estimates$status %in% c("estimated", "reference", "unavailable")),
          all(is.na(estimates$or[estimates$status == "unavailable"])),
          all(is.na(estimates$ci_low[estimates$status == "unavailable"])),
          all(is.na(estimates$ci_high[estimates$status == "unavailable"])),
          all(is.na(estimates$p_value[estimates$status == "unavailable"])))
estimates <- wb_multiplicity(estimates)
estimates$analysis <- "within_BSI_complete_factors"
estimates$outcome <- "Resistance-coded BSI versus BSI with no resistance code"
estimates$selected_key_factor <- estimates$variable %in% WB_KEY_FACTORS
estimates$population <- ifelse(estimates$variable == "bmi_category", "adults", "all_ages")
estimates$comparison <- ifelse(estimates$reference, "Reference", "")
for (v in unique(estimates$variable)) {
  s <- spec[spec$variable == v, ]
  ix <- which(estimates$variable == v & !estimates$reference)
  estimates$comparison[ix] <- if (nrow(s) == 1L) {
    "Recorded versus no corresponding diagnosis, history, exposure or status"
  } else paste0(estimates$level[ix], " versus ", s$level[s$reference])
}
# Only the agreed six public ethnicity labels leave the secure output step.
# Raw category names remain internal so category membership is auditable.
estimates$raw_level <- NULL
estimates$ethnicity_code <- NA_integer_
ix <- estimates$variable == "ethnicity6"
estimates$ethnicity_code[ix] <- match(estimates$level[ix],
  c("White", "Mixed", "South Asian", "Black", "Other", "Not stated"))
for (col in c("or", "ci_low", "ci_high")) estimates[[col]] <- signif(estimates[[col]], 6)
for (col in c("p_value", "factor_p_value", "factor_p_holm")) {
  estimates[[col]] <- signif(estimates[[col]], 4)
}
write_csv(estimates, file.path(release_root, "within_bsi_full_or.csv"), na = "")
atoms <- as.data.frame(read_csv(file.path(input_root, "all", "count_atoms.csv"),
  col_types = cols(.default = col_character(), n = col_double())))
stopifnot(nrow(atoms) == 16L, !anyNA(atoms$n), all(atoms$n >= 0))
counts <- wb_release_counts(atoms)
counts$pct_amr <- round(counts$pct_amr, 2)
write_csv(counts, file.path(release_root, "within_bsi_full_cohort_n.csv"), na = "")
diagnostics <- do.call(rbind, lapply(c("all", "CA", "HA"), function(cohort) {
  as.data.frame(read_csv(file.path(input_root, cohort, "diagnostics.csv"),
    show_col_types = FALSE))
}))
stopifnot(nrow(diagnostics) == 834L,
          !anyDuplicated(diagnostics[c("cohort", "subset", "model", "variable")]))
review <- wb_release_diagnostics(diagnostics, atoms)
write_csv(review, file.path(release_root, "within_bsi_full_model_review.csv"), na = "")
message("Complete-factor aggregate outputs prepared for disclosure review.")
