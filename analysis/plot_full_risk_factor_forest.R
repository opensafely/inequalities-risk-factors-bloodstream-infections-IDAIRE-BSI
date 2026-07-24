#!/usr/bin/env Rscript
######################################################################
# IDAIRE-BSI: local full risk-factor forest plot
#
# Run outside the SDE after the aggregate OR table has been released.
# No patient-level data are read. The layout and colours follow the
# manuscript Figure 1 forest style.
######################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(forestploter)
  library(grid)
  library(readr)
  library(stringr)
})

args <- commandArgs(trailingOnly = TRUE)
INPUT_CSV <- if (length(args) >= 1) {
  args[[1]]
} else {
  "output/tables/full_risk_factor_or_table.csv"
}
OUTPUT_STEM <- if (length(args) >= 2) {
  args[[2]]
} else {
  "output/local_figures/fig_full_risk_factor_forest"
}

OUT_PNG <- paste0(OUTPUT_STEM, ".png")
OUT_PDF <- paste0(OUTPUT_STEM, ".pdf")
dir.create(dirname(OUT_PNG), showWarnings = FALSE, recursive = TRUE)

PAL <- c(
  Q1 = "#f26419",
  Q2 = "#f6ae2d",
  Q3 = "#86bbd8",
  Q4 = "#33658a",
  Q5 = "#2f4858"
)
DEFAULT_COL <- unname(PAL[["Q4"]])
REFERENCE_COL <- unname(PAL[["Q5"]])

released <- read_csv(INPUT_CSV, show_col_types = FALSE) |>
  filter(cohort == "all", model == "crude_matched") |>
  arrange(display_order)

if (nrow(released) == 0) {
  stop("No full risk-factor rows were found in ", INPUT_CSV)
}

released <- released |>
  group_by(variable) |>
  mutate(
    variable_n = n(),
    factor_text = if_else(row_number() == 1, label, ""),
    category_text = if_else(variable_n > 1, paste0("  ", level), "")
  ) |>
  ungroup() |>
  mutate(
    plot_or = case_when(
      reference & status == "reference" ~ 1,
      status == "estimated" ~ or,
      TRUE ~ NA_real_
    ),
    plot_low = case_when(
      reference & status == "reference" ~ 1,
      status == "estimated" ~ ci_low,
      TRUE ~ NA_real_
    ),
    plot_high = case_when(
      reference & status == "reference" ~ 1,
      status == "estimated" ~ ci_high,
      TRUE ~ NA_real_
    ),
    estimate_text = case_when(
      status == "reference" ~ "1.00 (reference)",
      status == "suppressed" ~ "Suppressed",
      status == "not_estimable" ~ "Not estimable",
      TRUE ~ sprintf("%.2f (%.2f to %.2f)", or, ci_low, ci_high)
    ),
    colour = case_when(
      variable == "imd_quintile" & str_detect(level, "^1") ~ PAL[["Q1"]],
      variable == "imd_quintile" & level == "2" ~ PAL[["Q2"]],
      variable == "imd_quintile" & level == "3" ~ PAL[["Q3"]],
      variable == "imd_quintile" & level == "4" ~ PAL[["Q4"]],
      variable == "imd_quintile" & str_detect(level, "^5") ~ PAL[["Q5"]],
      reference ~ REFERENCE_COL,
      TRUE ~ DEFAULT_COL
    ),
    is_header = FALSE
  )

section_rows <- released |>
  distinct(section) |>
  mutate(
    display_order = if_else(
      section == "Patient characteristics",
      0,
      100
    ),
    factor_text = section,
    category_text = "",
    estimate_text = "",
    plot_or = NA_real_,
    plot_low = NA_real_,
    plot_high = NA_real_,
    colour = NA_character_,
    is_header = TRUE
  )

plot_df <- bind_rows(
  released |>
    select(
      section, display_order, factor_text, category_text, estimate_text,
      plot_or, plot_low, plot_high, colour, is_header
    ),
  section_rows |>
    select(
      section, display_order, factor_text, category_text, estimate_text,
      plot_or, plot_low, plot_high, colour, is_header
    )
) |>
  arrange(display_order) |>
  mutate(` ` = strrep(" ", 32)) |>
  rename(
    `Risk factor` = factor_text,
    Category = category_text,
    `Crude OR (95% CI)` = estimate_text
  )

finite_high <- plot_df$plot_high[is.finite(plot_df$plot_high)]
xmax <- if (length(finite_high) == 0) {
  4
} else {
  max(4, min(32, max(finite_high) * 1.1))
}
tick_candidates <- c(0.25, 0.5, 1, 2, 4, 8, 16, 32)
ticks <- tick_candidates[tick_candidates >= 0.2 & tick_candidates <= xmax]
if (!1 %in% ticks) {
  ticks <- sort(unique(c(ticks, 1)))
}

theme_idaire <- forest_theme(
  base_size = 9.5,
  base_family = "sans",
  ci_pch = 16,
  ci_col = DEFAULT_COL,
  ci_fill = DEFAULT_COL,
  ci_lwd = 1.5,
  refline_gp = gpar(col = "grey58", lty = "dashed", lwd = 1),
  xaxis_gp = gpar(fontfamily = "sans", fontsize = 8.5, col = "grey20"),
  xlab_gp = gpar(fontfamily = "sans", fontsize = 9.5, col = "grey20"),
  core = list(
    fg_params = list(
      hjust = 0,
      x = 0.02,
      fontfamily = "sans"
    ),
    bg_params = list(fill = "white", col = NA)
  ),
  colhead = list(
    fg_params = list(
      hjust = 0,
      x = 0.02,
      fontfamily = "sans",
      fontface = "bold"
    ),
    bg_params = list(fill = "white", col = NA)
  )
)

p <- forest(
  plot_df[, c("Risk factor", "Category", " ", "Crude OR (95% CI)")],
  est = plot_df$plot_or,
  lower = plot_df$plot_low,
  upper = plot_df$plot_high,
  sizes = ifelse(
    !is.na(plot_df$plot_low) & plot_df$plot_low == plot_df$plot_high,
    0.50,
    0.40
  ),
  ci_column = 3,
  ref_line = 1,
  xlim = c(0.2, xmax),
  ticks_at = ticks,
  x_trans = "log",
  xlab = "Crude matched odds ratio (log scale)",
  theme = theme_idaire
)

estimate_rows <- which(!plot_df$is_header & !is.na(plot_df$plot_or))
for (i in estimate_rows) {
  p <- edit_plot(
    p,
    row = i,
    col = 3,
    which = "ci",
    gp = gpar(
      col = plot_df$colour[[i]],
      fill = plot_df$colour[[i]],
      lwd = 1.5
    )
  )
}

header_rows <- which(plot_df$is_header)
for (i in header_rows) {
  p <- edit_plot(
    p,
    row = i,
    which = "background",
    gp = gpar(fill = "#eef3f5", col = NA)
  )
  p <- edit_plot(
    p,
    row = i,
    which = "text",
    gp = gpar(
      fontfamily = "sans",
      fontface = "bold",
      col = PAL[["Q5"]]
    )
  )
}

p <- add_border(
  p,
  part = "header",
  where = "bottom",
  gp = gpar(col = "grey45", lwd = 1)
)

figure_height <- min(30, max(12, 1.8 + nrow(plot_df) * 0.28))

ggplot2::ggsave(
  OUT_PNG,
  plot = p,
  width = 9.0,
  height = figure_height,
  dpi = 300,
  bg = "white",
  limitsize = FALSE
)

ggplot2::ggsave(
  OUT_PDF,
  plot = p,
  width = 9.0,
  height = figure_height,
  device = grDevices::pdf,
  useDingbats = FALSE,
  bg = "white",
  limitsize = FALSE
)

cat("saved", OUT_PNG, "\n")
cat("saved", OUT_PDF, "\n")
