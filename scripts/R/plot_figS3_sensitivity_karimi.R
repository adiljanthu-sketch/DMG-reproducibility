dir.create("figures_out", showWarnings = FALSE, recursive = TRUE)
#!/usr/bin/env Rscript
# ==============================================================================
# Redesigned Supplementary Figure S3 — GSE227983 10-Variant Sensitivity Benchmark
# Vertical Ranked Bar + 95% CI Chart (replaces repetitive horizontal forest plot)
# Unified Nature 2023 (Karimi et al.) Palette & Uniform Typography
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

RESULTS   <- "data/plot_inputs"
OUT_STUDY <- "figures_out"
OUT_SUPP  <- "figures_out"
OUT_1225  <- "figures_out"

K_DEEP_BLUE <- "#0F539C"
K_BLUE      <- "#1E76B5"
K_SAND_LINE <- "#C49A3A"
K_CORAL     <- "#E07761"
K_BERRY     <- "#CE1357"
COL_INK     <- "#1F2937"
COL_MUTED   <- "#5B6777"
COL_GRID    <- "#E5E7EB"

val_m  <- read.delim(file.path(RESULTS, "validation_metrics.tsv"), stringsAsFactors = FALSE)
sens_m <- read.delim(file.path(RESULTS, "cross_study_sensitivity.tsv"), stringsAsFactors = FALSE)

m10 <- val_m %>% filter(evaluation == "cross_study_10_markers_per_state")
m40 <- val_m %>% filter(evaluation == "cross_study_40_markers_per_state")
m20 <- val_m %>% filter(evaluation == "cross_study_at_least_20")

all_s <- bind_rows(
  sens_m %>% select(evaluation, patient_weighted_macro_f1, macro_f1_lower, macro_f1_upper),
  m10    %>% select(evaluation, patient_weighted_macro_f1, macro_f1_lower, macro_f1_upper),
  m40    %>% select(evaluation, patient_weighted_macro_f1, macro_f1_lower, macro_f1_upper),
  m20    %>% select(evaluation, patient_weighted_macro_f1, macro_f1_lower, macro_f1_upper)
)

name_map <- c(
  "negative_control_file_scales_mixed"         = "Mixed-scale\ncontrol",
  "cross_study_10_markers_per_state"           = "10 markers\n/ state",
  "unlabelled_cohort_gene_standardization"     = "Cohort gene\nz-score",
  "primary_scale_corrected"                    = "Primary\n(20 / state)",
  "within_cell_rank"                           = "Within-cell\nrank",
  "cross_study_at_least_20"                    = ">=20 cells\n/ group",
  "cross_study_40_markers_per_state"           = "40 markers\n/ state",
  "unlabelled_within_sample_centering"         = "Within-sample\ncentering",
  "within_cell_marker_rank_argmax"             = "Marker rank\nargmax",
  "only_fresh_pediatric_intracranial_training" = "Fresh ped.\ncranial train"
)

df <- all_s %>%
  filter(evaluation %in% names(name_map)) %>%
  mutate(
    label = unname(name_map[evaluation]),
    col = case_when(
      evaluation == "negative_control_file_scales_mixed" ~ K_BERRY,
      evaluation == "primary_scale_corrected"            ~ K_CORAL,
      patient_weighted_macro_f1 >= 0.69                  ~ K_DEEP_BLUE,
      patient_weighted_macro_f1 >= 0.65                  ~ K_BLUE,
      TRUE                                               ~ "#8C9CB0"
    ),
    is_bold = evaluation %in% c("primary_scale_corrected", "only_fresh_pediatric_intracranial_training", "negative_control_file_scales_mixed")
  ) %>%
  arrange(patient_weighted_macro_f1) %>%
  mutate(label = factor(label, levels = label))

p <- ggplot(df, aes(x = label, y = patient_weighted_macro_f1)) +
  geom_hline(yintercept = 0.6648, linetype = "dashed", color = K_CORAL, linewidth = 0.6) +
  annotate("text", x = "Mixed-scale\ncontrol", y = 0.855, label = "Dashed line: Primary harmonized F1 = 0.665",
           hjust = 0.05, vjust = 0, size = 2.40, color = K_CORAL, fontface = "italic") +
  geom_col(aes(fill = col), width = 0.62, color = "white", linewidth = 0.35) +
  geom_errorbar(aes(ymin = macro_f1_lower, ymax = macro_f1_upper), width = 0.18, linewidth = 0.65, color = COL_INK) +
  geom_text(aes(y = macro_f1_upper + 0.022, label = sprintf("%.3f", patient_weighted_macro_f1),
                fontface = ifelse(is_bold, "bold", "plain")),
            size = 2.40, color = COL_INK, vjust = 0) +
  scale_fill_identity() +
  scale_y_continuous(limits = c(0, 0.92), breaks = seq(0, 0.8, 0.2), expand = c(0, 0)) +
  labs(
    title = "Supplementary Fig. S3 | GSE227983 sensitivity benchmark across 10 analytical variants (n = 780 cells, 8 tumors)",
    x = NULL,
    y = "Group-weighted macro F1 (95% group-bootstrap CI)"
  ) +
  theme_minimal(base_size = 8.5, base_family = "sans") +
  theme(
    text               = element_text(color = COL_INK, family = "sans"),
    axis.text.x        = element_text(color = COL_INK, size = 7.3, lineheight = 1.05, margin = margin(t = 4)),
    axis.text.y        = element_text(color = COL_INK, size = 7.5),
    axis.title         = element_text(color = COL_INK, size = 8.0),
    plot.title         = element_text(color = COL_INK, size = 9.2, face = "bold", hjust = 0, margin = margin(b = 8)),
    panel.grid         = element_blank(),
    panel.grid.major.y = element_line(color = COL_GRID, linewidth = 0.35),
    axis.line          = element_line(color = COL_INK, linewidth = 0.45),
    plot.background    = element_rect(fill = "white", color = NA),
    plot.margin        = margin(10, 12, 10, 10)
  )

for (d in c(OUT_STUDY, OUT_SUPP, OUT_1225)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(d, "Supplementary_Figure_S3.pdf"), p, width = 10.4, height = 4.6, units = "in", device = cairo_pdf)
  ggsave(file.path(d, "Supplementary_Figure_S3.png"), p, width = 10.4, height = 4.6, units = "in", dpi = 300, bg = "white")
}
cat("Rendered redesigned Karimi Supplementary Figure S3!\n")
