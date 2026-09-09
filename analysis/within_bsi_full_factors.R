# Run one acquisition cohort, reusing the established BSI and extra-factor
# extracts. Only the dedicated release action writes moderately_sensitive files.
# Usage: Rscript analysis/within_bsi_full_factors.R all [input_root] [output_root]
suppressPackageStartupMessages(library(readr))
source("analysis/lib/within_bsi_full_helpers.R")
args <- commandArgs(trailingOnly = TRUE)
cohort <- if (length(args)) args[[1]] else "all"
input_root <- if (length(args) >= 2) args[[2]] else "output"
output_root <- if (length(args) >= 3) args[[3]] else "output/within_bsi_full"
stopifnot(cohort %in% c("all", "CA", "HA"))
dest <- file.path(output_root, cohort)
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
spec <- wb_spec()
needed <- unique(c("patient_id", "index_date", "age", "sex", "has_amr",
                    "bsi_acquisition", "bmi", wb_history_sources(spec),
                    setdiff(spec$variable, c("bmi_category", "autoimmune_disease_full",
                      "ra_connective_tissue", "thyroid_disease_full"))))
read_input <- function(path) {
  # Read just required fields, as strings, to avoid date/Boolean guessing
  # differences between extraction versions. Explicit conversion is validated.
  header <- names(read_csv(path, n_max = 0, show_col_types = FALSE))
  columns <- intersect(needed, header)
  d <- read_csv(path, col_select = all_of(columns),
                col_types = cols(.default = col_character()),
                name_repair = "check_unique", progress = FALSE)
  if (nrow(problems(d))) stop("CSV parsing problem; inspect inputs in the secure environment.")
  as.data.frame(d)
}
prepared <- wb_prepare(
  read_input(file.path(input_root, "dataset.csv.gz")),
  read_input(file.path(input_root, "full_factors/cases.csv.gz")), spec
)
d <- prepared$data
if (cohort == "all") {
  write_csv(wb_counts(d), file.path(dest, "count_atoms.csv"))
}
write_csv(prepared$flow, file.path(dest, "flow.csv"))
rm(prepared)
if (cohort != "all") d <- d[d$bsi_acquisition == cohort, , drop = FALSE]
results <- diagnostics <- supports <- list()
for (subset in c("main", "no_pericovid")) {
  a <- if (subset == "main") d else d[d$covid_6w == "FALSE", , drop = FALSE]
  variables <- unique(spec$variable)
  if (subset == "no_pericovid") variables <- setdiff(variables, "covid_6w")
  for (model in c("age_sex_adj", "inequality_adj")) {
    for (variable in variables) {
      # No patient counts, coefficient dumps, or warnings in the job log.
      message("Within-BSI: ", cohort, "; ", subset, "; ", model, "; ", variable)
      fitted <- wb_fit(a, variable, model, spec)
      k <- length(results) + 1L
      results[[k]] <- cbind(cohort = cohort, subset = subset, fitted$estimates)
      diagnostics[[k]] <- cbind(cohort = cohort, subset = subset, fitted$diagnostics)
      supports[[k]] <- cbind(cohort = cohort, subset = subset, variable = variable,
                             model = model, fitted$support)
    }
  }
}
write_csv(do.call(rbind, results), file.path(dest, "estimates.csv"), na = "")
write_csv(do.call(rbind, diagnostics), file.path(dest, "diagnostics.csv"), na = "")
write_csv(do.call(rbind, supports), file.path(dest, "support.csv"), na = "")
writeLines(c("Specification: 70 factors in main; 69 after peri-index COVID exclusion.",
  "Outcome: resistance-coded versus no-resistance-code BSI.",
  "Age/sex and additional IMD/ethnicity models are separate factor models.",
  "No all-factor joint model. Existing selected-factor joint models are retained.",
  "CI: two-sided 95% pointwise Wald. Review the SDC-controlled model review table before release.",
  capture.output(sessionInfo())), file.path(dest, "run_info.txt"))
message("Complete. Exact diagnostics remain highly_sensitive.")
