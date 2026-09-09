# Audit the complete synthetic integration output and adversarial release cases.
# Rscript tests/check_within_bsi_full_outputs.R <synthetic_QA_directory>
suppressPackageStartupMessages(library(readr))
source("analysis/lib/within_bsi_full_helpers.R")
root <- commandArgs(trailingOnly = TRUE)[[1]]
stopifnot(file.exists(file.path(root, "synthetic_inputs/SYNTHETIC.txt")))
read <- function(path) as.data.frame(read_csv(path, show_col_types = FALSE))
est <- read(file.path(root, "synthetic_release/within_bsi_full_or.csv"))
review <- read(file.path(root, "synthetic_release/within_bsi_full_model_review.csv"))
counts <- read(file.path(root, "synthetic_release/within_bsi_full_cohort_n.csv"))
diag <- do.call(rbind, lapply(c("all", "CA", "HA"), function(cohort) {
  read(file.path(root, "synthetic_outputs", cohort, "diagnostics.csv"))
}))
atoms <- as.data.frame(read_csv(file.path(root, "synthetic_outputs/all/count_atoms.csv"),
  col_types = cols(.default = col_character(), n = col_double())))
stopifnot(nrow(est) == 1158L, nrow(review) == 834L, nrow(counts) == 12L,
  all(est$status %in% c("estimated", "reference")), all(review$model_status == "fit_passed"),
  !anyDuplicated(review[c("cohort", "subset", "model", "variable")]),
  all(review$n_model == review$n_amr + review$n_non_amr),
  all(review$n_model %% 5 == 0), all(counts$n_total %% 5 == 0),
  all(counts$n_total == counts$n_amr + counts$n_non_amr),
  !any(c("patient_id", "index_date", "raw_level", "warning") %in% names(est)))
for (subset in c("main", "no_pericovid")) {
  a <- est[est$subset == subset, ]
  stopifnot(length(unique(a$variable)) == if (subset == "main") 70L else 69L,
            !any(a$variable == "covid_6w" & subset == "no_pericovid"))
}
eth <- unique(est[est$variable == "ethnicity6", c("ethnicity_code", "level")])
stopifnot(identical(eth$level[order(eth$ethnicity_code)],
  c("White", "Mixed", "South Asian", "Black", "Other", "Not stated")))
stopifnot(all(est$ci_low[est$status == "estimated"] < est$or[est$status == "estimated"]),
          all(est$ci_high[est$status == "estimated"] > est$or[est$status == "estimated"]))

# A small missing-data exclusion must not be recoverable from model N.
bad <- diag
ix <- bad$variable == "abx_6w" & bad$cohort %in% c("all", "CA") &
  bad$subset == "main" & bad$model == "inequality_adj"
bad$n_amr[ix] <- bad$n_amr[ix] - 3
out <- wb_release_diagnostics(bad, atoms)
stopifnot(all(is.na(out$n_model[out$variable == "abx_6w"])),
          all(!is.na(out$n_model[out$variable == "frailty"])))
# A failure is visible without releasing its exact reason or small cell.
bad <- diag; bad$fit_status[1] <- "zero_outcome_cell"
out <- wb_release_diagnostics(bad, atoms)
stopifnot(out$model_status[1] == "needs_review", !"fit_status" %in% names(out))
# All cohort count families must be withheld when an atomic cell is small.
bad_atoms <- atoms; bad_atoms$n[1] <- 3
stopifnot(all(is.na(wb_release_counts(bad_atoms)$n_total)))
cat("PASS: complete integration, references, 70/69-factor coverage, all 834 fits,\n")
cat("ethnicity labels, CI bounds, model counts and adversarial disclosure checks.\n")
