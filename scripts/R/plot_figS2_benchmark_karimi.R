dir.create("figures_out", showWarnings = FALSE, recursive = TRUE)
#!/usr/bin/env Rscript
# ==============================================================================
# Redesigned Supplementary Figure S2 — 5-Paradigm Cross-Method Benchmark
# Unified Nature 2023 (Karimi et al.) Palette & Uniform Typography (Figs. 1-4)
#
# Panels ((a | b) / c):
#   a (Top-left):  Nested bullet bar chart (Unharmonized outer vs Harmonized
#                  inner Macro F1 + paired delta callouts on GSE227983)
#   b (Top-right): Vertical grouped bar + 95% CI errorbar chart for 10x
#                  cross-platform F1 across the 5 paradigms (aligned with a!)
#   c (Bottom):    Five compact Karimi blush-coral-berry-plum 3x3 confusion
#                  matrices on 41,927 strict 10x cells (GSE210567)
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(tidyr)
  library(scales)
})

RESULTS   <- "data/plot_inputs"
OUT_STUDY <- "figures_out"
OUT_SUPP  <- "figures_out"
OUT_1225  <- "figures_out"

K_DEEP_BLUE <- "#0F539C"
K_BLUE      <- "#1E76B5"
K_SAND      <- "#E1C99B"
K_SAND_LINE <- "#C49A3A"
K_BLUSH     <- "#F7C7B9"
K_CORAL     <- "#E07761"
K_BERRY     <- "#CE1357"
K_PLUM      <- "#8A2060"
COL_INK     <- "#1F2937"
COL_MUTED   <- "#5B6777"
COL_GRID    <- "#E5E7EB"

base_theme <- theme_minimal(base_size = 8.5, base_family = "sans") +
  theme(
    text            = element_text(color = COL_INK, family = "sans"),
    axis.text       = element_text(color = COL_INK, size = 7.4),
    axis.title      = element_text(color = COL_INK, size = 8.0),
    plot.title      = element_text(color = COL_INK, size = 9.0, face = "bold", hjust = 0, margin = margin(b = 6)),
    panel.grid      = element_blank(),
    legend.title    = element_text(size = 7.2, face = "bold", color = COL_INK),
    legend.text     = element_text(size = 7.0, color = COL_INK),
    plot.margin     = margin(6, 10, 6, 8)
  )

s7  <- read.delim(file.path(RESULTS, "Table_S7_Benchmark_Scale.tsv"), stringsAsFactors = FALSE)
s8  <- read.delim(file.path(RESULTS, "Table_S8_Benchmark_10x.tsv"), stringsAsFactors = FALSE)
bcm <- read.delim(file.path(RESULTS, "benchmark_confusion_matrices.tsv"), stringsAsFactors = FALSE)
jcm <- read.delim(file.path(RESULTS, "jessa_confusion.tsv"), stringsAsFactors = FALSE)

# ==============================================================================
# PANEL A: Paired Vertical Grouped Bar + Delta Callouts (GSE227983 Scale Audit)
# ==============================================================================
make_s2a <- function() {
  short_map <- c(
    "Primary L2-LR (60-gene, mixed log)"   = "L2-LR\n(mixed)",
    "Primary L2-LR (60-gene, naive CP10K)" = "L2-LR\n(CP10K)",
    "CellTypist (710 genes)"               = "CellTypist\n(710g)",
    "Scanpy ingest (2,000 HVGs)"           = "Scanpy\ningest",
    "Harmony-kNN (2,000 HVGs)"             = "Harmony\nkNN",
    "Spearman centroid (2,000 HVGs)"       = "Spearman\nctrl"
  )

  df_a <- s7 %>%
    mutate(
      short = factor(unname(short_map[method]), levels = unname(short_map)),
      xidx  = as.numeric(short),
      sig   = ifelse(paired_delta_ci_lower > 0, "*", ""),
      d_lbl = ifelse(abs(paired_delta_f1) < 1e-4, "0.000", sprintf("%+.3f%s", paired_delta_f1, sig)),
      d_col = ifelse(paired_delta_f1 >= 0.10, K_CORAL, ifelse(sig == "*", K_DEEP_BLUE, COL_MUTED)),
      d_y   = pmax(unharmonized_macro_f1, harmonized_macro_f1) + 0.032
    )

  long_a <- df_a %>%
    select(short, xidx, Unharmonized = unharmonized_macro_f1, Harmonized = harmonized_macro_f1) %>%
    pivot_longer(cols = c(Unharmonized, Harmonized), names_to = "cond", values_to = "f1") %>%
    mutate(
      cond = factor(cond, levels = c("Unharmonized", "Harmonized")),
      xnum = xidx + ifelse(cond == "Unharmonized", -0.18, 0.18)
    )

  ggplot() +
    geom_col(data = long_a, aes(x = xnum, y = f1, fill = cond),
             width = 0.32, color = "white", linewidth = 0.3) +
    geom_text(data = long_a, aes(x = xnum, y = f1 - 0.03, label = sprintf("%.2f", f1)),
              size = 2.05, color = "white", fontface = "bold", vjust = 1) +
    geom_text(data = df_a, aes(x = xidx, y = d_y, label = d_lbl, color = d_col,
                               fontface = ifelse(paired_delta_f1 >= 0.10 | sig == "*", "bold", "plain")),
              size = 2.30, vjust = 0) +
    scale_fill_manual(
      values = c("Unharmonized" = K_BERRY, "Harmonized" = K_DEEP_BLUE),
      labels = c("Unharmonized (naive)", "Scale-harmonized"),
      name   = NULL
    ) +
    scale_color_identity() +
    scale_x_continuous(breaks = 1:6, labels = levels(df_a$short), expand = expansion(add = c(0.45, 0.45))) +
    scale_y_continuous(limits = c(0, 0.88), breaks = seq(0, 0.8, 0.2), expand = c(0, 0)) +
    labs(
      title = "GSE227983 scale-mismatch audit across 5 paradigms",
      x = NULL,
      y = "Group-weighted macro F1"
    ) +
    base_theme +
    theme(
      panel.grid.major.y = element_line(color = COL_GRID, linewidth = 0.35),
      axis.line          = element_line(color = COL_INK, linewidth = 0.45),
      axis.text.x        = element_text(size = 7.0, color = COL_INK, lineheight = 1.05, margin = margin(t = 4)),
      legend.position    = c(0.50, 0.94),
      legend.direction   = "horizontal",
      legend.background  = element_rect(fill = alpha("white", 0.9), color = NA),
      legend.key.size    = unit(0.24, "cm")
    )
}

# ==============================================================================
# PANEL B: Vertical Bar + 95% CI Chart for GSE210567 (10x) Cross-Platform F1
# ==============================================================================
make_s2b <- function() {
  short_map <- c(
    "Primary L2-LR (60-gene locked panel)" = "L2-LR\n(60g)",
    "CellTypist (705 genes)"               = "CellTypist\n(705g)",
    "Spearman centroid (2,000 HVGs)"       = "Spearman\n(2k)",
    "Scanpy ingest (2,000 HVGs)"           = "Scanpy\ningest",
    "Harmony-kNN (2,000 HVGs)"             = "Harmony\nkNN"
  )

  df_b <- s8 %>%
    mutate(
      short = factor(unname(short_map[method]), levels = unname(short_map)),
      col   = c(K_CORAL, K_PLUM, K_SAND_LINE, K_BLUE, K_DEEP_BLUE)
    )

  ggplot(df_b, aes(x = short, y = group_weighted_macro_f1)) +
    geom_col(aes(fill = col), width = 0.56, color = "white", linewidth = 0.35) +
    geom_errorbar(aes(ymin = ci_lower_95, ymax = ci_upper_95), width = 0.16, linewidth = 0.65, color = COL_INK) +
    geom_text(aes(y = ci_upper_95 + 0.022, label = sprintf("%.3f", group_weighted_macro_f1)),
              size = 2.35, fontface = "bold", color = COL_INK, vjust = 0) +
    scale_fill_identity() +
    scale_y_continuous(limits = c(0, 0.88), breaks = seq(0, 0.8, 0.2), expand = c(0, 0)) +
    labs(
      title = "GSE210567 (10x) cross-platform macro F1 (n = 41,927)",
      x = NULL,
      y = "Group-weighted macro F1 (95% CI)"
    ) +
    base_theme +
    theme(
      panel.grid.major.y = element_line(color = COL_GRID, linewidth = 0.35),
      axis.line          = element_line(color = COL_INK, linewidth = 0.45),
      axis.text.x        = element_text(size = 7.1, color = COL_INK, lineheight = 1.05, margin = margin(t = 4))
    )
}

# ==============================================================================
# PANEL C: 5 Compact Karimi Blush -> Coral -> Berry -> Plum 3x3 Confusion Matrices
# ==============================================================================
make_s2c <- function() {
  cm_primary <- jcm %>%
    filter(evaluation == "strict") %>%
    mutate(method = "Primary L2-LR\n(60-gene)") %>%
    select(method, true_state, prediction, cells)

  m_map <- c(
    "CellTypist"            = "CellTypist\n(705 genes)",
    "Spearman_centroid_HVG" = "Spearman\ncentroid",
    "Scanpy_ingest"         = "Scanpy\ningest",
    "Harmony_kNN"           = "Harmony-\nkNN"
  )

  cm_other <- bcm %>%
    filter(cohort == "GSE210567", method %in% names(m_map)) %>%
    mutate(method = unname(m_map[method])) %>%
    select(method, true_state, prediction, cells)

  cm_all <- bind_rows(cm_primary, cm_other) %>%
    group_by(method, true_state) %>%
    mutate(total = sum(cells), pct = cells / total * 100) %>%
    ungroup() %>%
    mutate(
      method_f = factor(method, levels = c(
        "Primary L2-LR\n(60-gene)", "CellTypist\n(705 genes)",
        "Spearman\ncentroid", "Scanpy\ningest", "Harmony-\nkNN"
      )),
      true_f   = factor(true_state, levels = c("OPC", "OC", "AC")),
      pred_f   = factor(prediction, levels = c("AC", "OC", "OPC")),
      lbl      = ifelse(pct < 10, sprintf("%.1f%%", pct), sprintf("%.0f%%", pct)),
      txt_col  = ifelse(pct > 48, "white", COL_INK)
    )

  ggplot(cm_all, aes(x = pred_f, y = true_f, fill = pct)) +
    geom_tile(color = "white", linewidth = 1.4) +
    geom_text(aes(label = lbl, color = txt_col,
                  fontface = ifelse(true_state == prediction, "bold", "plain")),
              size = 2.45) +
    facet_wrap(~ method_f, nrow = 1) +
    scale_fill_gradientn(
      colors = c("#FFF8F6", K_BLUSH, K_CORAL, K_BERRY, K_PLUM),
      values = rescale(c(0, 20, 50, 78, 100)),
      limits = c(0, 100),
      breaks = c(0, 50, 100),
      labels = c("0%", "50%", "100%"),
      name   = "Row\nshare"
    ) +
    scale_color_identity() +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    coord_fixed(ratio = 1) +
    labs(
      title = "GSE210567 row-normalized confusion matrices across all 5 paradigms (n = 41,927 strict 10x cells)",
      x = "Predicted state",
      y = "Published label"
    ) +
    base_theme +
    theme(
      axis.text.x       = element_text(size = 7.3, face = "bold", color = c(K_CORAL, K_SAND_LINE, K_DEEP_BLUE)),
      axis.text.y       = element_text(size = 7.3, face = "bold", color = c(K_DEEP_BLUE, K_SAND_LINE, K_CORAL)),
      strip.text        = element_text(size = 7.6, face = "bold", color = COL_INK, margin = margin(b = 4)),
      panel.spacing     = unit(0.45, "cm"),
      panel.border      = element_rect(color = "#D8C8CE", fill = NA, linewidth = 0.45),
      legend.position   = "right",
      legend.key.height = unit(0.75, "cm"),
      legend.key.width  = unit(0.24, "cm")
    )
}

pa <- make_s2a()
pb <- make_s2b()
pc <- make_s2c()

fig_s2 <- ((pa | pb) + plot_layout(widths = c(1.22, 0.95))) / pc +
  plot_layout(heights = c(1.18, 0.92)) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(
      plot.background = element_rect(fill = "white", color = NA),
      plot.margin     = margin(8, 10, 8, 8)
    )
  ) &
  theme(
    plot.tag          = element_text(size = 11.5, face = "bold", color = COL_INK),
    plot.tag.position = c(0, 1)
  )

for (d in c(OUT_STUDY, OUT_SUPP, OUT_1225)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(d, "Supplementary_Figure_S2.pdf"), fig_s2, width = 10.6, height = 6.8, units = "in", device = cairo_pdf)
  ggsave(file.path(d, "Supplementary_Figure_S2.png"), fig_s2, width = 10.6, height = 6.8, units = "in", dpi = 300, bg = "white")
}
cat("Rendered redesigned Karimi Supplementary Figure S2!\n")
