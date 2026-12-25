dir.create("figures_out", showWarnings = FALSE, recursive = TRUE)
#!/usr/bin/env Rscript
# ==============================================================================
# Redesigned Figure 2 — 4 Distinct Visual Forms in a Strictly Aligned 2x2 Grid
# Unified Nature 2023 (Karimi et al.) Palette & Uniform Typography with Figure 1
#
# Panels (2x2 aligned grid, zero repeated chart forms):
#   a (Top-left):     Paired slope-dumbbell + 95% CI plot (Point-line shift)
#   b (Top-right):    Compact vibrant Karimi blush-coral-berry-plum 3x3 heatmap
#   c (Bottom-left):  Multi-state GSE227983 ROC curves (real 780-cell curves)
#   d (Bottom-right): Per-specimen GSE227983 stacked barplot + Age/Tx strip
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
OUT_SUBM  <- "figures_out"

# ---- Nature 2023 (Karimi et al.) Palette (identical to Figure 1) -------------
K_DEEP_BLUE <- "#0F539C"  # OPC-like / Tumor holdout / Frozen->Fresh
K_BLUE      <- "#1E76B5"  # Random split / Fresh->Frozen
K_SAND      <- "#E1C99B"  # OC-like fill
K_SAND_LINE <- "#C49A3A"  # Crisp legible gold for OC curve & text on white
K_BLUSH     <- "#F7C7B9"  # Heatmap low-mid blush
K_CORAL     <- "#E07761"  # AC-like / Scale-harmonized / Heatmap mid
K_BERRY     <- "#CE1357"  # Leakage / Mixed-scale / Heatmap mid-high
K_PLUM      <- "#8A2060"  # Prior RT/CT / Donor-excluded / Heatmap high

COL_INK     <- "#1F2937"
COL_MUTED   <- "#5B6777"
COL_GRID    <- "#E5E7EB"

# ---- Unified Typography (identical hierarchy to Figure 1) --------------------
base_theme <- theme_minimal(base_size = 8.5, base_family = "sans") +
  theme(
    text            = element_text(color = COL_INK, family = "sans"),
    axis.text       = element_text(color = COL_INK, size = 7.5),
    axis.title      = element_text(color = COL_INK, size = 8.0),
    plot.title      = element_text(color = COL_INK, size = 9.2, face = "bold", hjust = 0, margin = margin(b = 6)),
    panel.grid      = element_blank(),
    legend.title    = element_text(size = 7.3, face = "bold", color = COL_INK),
    legend.text     = element_text(size = 7.1, color = COL_INK),
    legend.key.size = unit(0.30, "cm"),
    plot.margin     = margin(8, 10, 8, 8)
  )

# Read real tables
val_m  <- read.delim(file.path(RESULTS, "validation_metrics.tsv"), stringsAsFactors = FALSE)
sens_m <- read.delim(file.path(RESULTS, "cross_study_sensitivity.tsv"), stringsAsFactors = FALSE)
boot_a <- read.delim(file.path(RESULTS, "fig2a_bootstrap_dists.tsv"), stringsAsFactors = FALSE)
cm_all <- read.delim(file.path(RESULTS, "confusion_matrices.tsv"), stringsAsFactors = FALSE)
roc_df <- read.delim(file.path(RESULTS, "fig2c_roc_curves.tsv"), stringsAsFactors = FALSE)
t_ann  <- read.delim(file.path(RESULTS, "transfer_sample_annotations.tsv"), stringsAsFactors = FALSE)
comp_m <- read.delim(file.path(RESULTS, "sample_composition.tsv"), stringsAsFactors = FALSE)

# ==============================================================================
# PANEL A: Paired Group-Bootstrap Violin + 95% CI Plot (2,000 resamples each)
# ==============================================================================
make_panel_a <- function() {
  get_row <- function(df, key) df[df$evaluation == key, ][1, ]

  specs <- list(
    list(df = val_m,  key = "random_cells",                                  grp = "Internal CV\n(35 groups)",   slot = "A", sub = "Random",   col = K_BLUE),
    list(df = val_m,  key = "held_out_groups",                               grp = "Internal CV\n(35 groups)",   slot = "B", sub = "Holdout",  col = K_DEEP_BLUE),
    list(df = val_m,  key = "reused_cells_training_includes_same_donors",    grp = "Donor reuse\n(6 groups)",    slot = "A", sub = "Kept",     col = K_BERRY),
    list(df = val_m,  key = "reused_cells_training_excludes_all_six_donors", grp = "Donor reuse\n(6 groups)",    slot = "B", sub = "Held out", col = K_PLUM),
    list(df = val_m,  key = "fresh_to_frozen",                               grp = "Prep. transfer\n(17 vs 18g)",slot = "A", sub = "Fr -> Fz", col = K_BLUE),
    list(df = val_m,  key = "frozen_to_fresh",                               grp = "Prep. transfer\n(17 vs 18g)",slot = "B", sub = "Fz -> Fr", col = K_DEEP_BLUE),
    list(df = sens_m, key = "negative_control_file_scales_mixed",            grp = "GSE227983 scale\n(8 groups)",slot = "A", sub = "Mixed",    col = K_BERRY),
    list(df = sens_m, key = "primary_scale_corrected",                       grp = "GSE227983 scale\n(8 groups)",slot = "B", sub = "Harm.",    col = K_CORAL)
  )

  df_a <- do.call(rbind, lapply(specs, function(s) {
    r <- get_row(s$df, s$key)
    data.frame(
      evaluation = s$key,
      grp  = s$grp,
      slot = s$slot,
      sub  = s$sub,
      f1   = r$patient_weighted_macro_f1,
      lo   = r$macro_f1_lower,
      hi   = r$macro_f1_upper,
      col  = s$col,
      stringsAsFactors = FALSE
    )
  }))

  grp_levels <- c(
    "Internal CV\n(35 groups)",
    "Donor reuse\n(6 groups)",
    "Prep. transfer\n(17 vs 18g)",
    "GSE227983 scale\n(8 groups)"
  )
  df_a$grp  <- factor(df_a$grp, levels = grp_levels)
  df_a$gidx <- as.numeric(df_a$grp)
  df_a$xnum <- df_a$gidx + ifelse(df_a$slot == "A", -0.20, 0.20)

  # Trim extreme 0.5% tails solely for clean violin silhouette (exact 95% CI shown inside)
  boot_plot <- boot_a %>%
    inner_join(df_a %>% select(evaluation, xnum, col), by = "evaluation") %>%
    group_by(evaluation) %>%
    filter(macro_f1 >= quantile(macro_f1, 0.005), macro_f1 <= quantile(macro_f1, 0.995)) %>%
    ungroup()

  # Per-violin top y for exact value labels
  v_tops <- boot_plot %>%
    group_by(evaluation) %>%
    summarise(vmax = max(macro_f1), .groups = "drop")
  df_a <- df_a %>% left_join(v_tops, by = "evaluation")

  # Paired delta brackets above each pair
  brackets <- df_a %>%
    group_by(gidx) %>%
    summarise(y_top = max(vmax) + 0.072, .groups = "drop") %>%
    mutate(
      x1   = gidx - 0.20,
      x2   = gidx + 0.20,
      lbl  = c("Δ = -0.029", "Δ = -0.027", "Δ = +0.099", "Δ = +0.219"),
      col  = c(K_DEEP_BLUE, K_PLUM, K_BLUE, K_CORAL),
      face = c("plain", "plain", "plain", "bold")
    )

  ggplot() +
    # Subtle vertical divider lines between the 4 contrast pairs
    geom_vline(xintercept = c(1.5, 2.5, 3.5), color = "#E8EDF3", linewidth = 0.45, linetype = "dashed") +
    # Paired bootstrap violins
    geom_violin(
      data = boot_plot,
      aes(x = xnum, y = macro_f1, group = xnum, fill = col, color = col),
      width = 0.34, trim = TRUE, scale = "width", alpha = 0.42, linewidth = 0.45
    ) +
    # Exact 95% group-bootstrap CI bar inside each violin
    geom_segment(
      data = df_a,
      aes(x = xnum, xend = xnum, y = lo, yend = hi),
      linewidth = 1.05, color = COL_INK, lineend = "round"
    ) +
    # Exact point estimate dot inside each violin
    geom_point(
      data = df_a,
      aes(x = xnum, y = f1),
      shape = 21, size = 2.4, fill = "white", color = COL_INK, stroke = 0.9
    ) +
    # Exact point estimate text above each violin
    geom_text(
      data = df_a,
      aes(x = xnum, y = vmax + 0.018, label = sprintf("%.3f", f1)),
      size = 2.25, fontface = "bold", color = COL_INK, vjust = 0
    ) +
    # Cleanly aligned condition sub-labels along the bottom
    geom_text(
      data = df_a,
      aes(x = xnum, y = 0.145, label = sub),
      size = 2.15, color = COL_MUTED, vjust = 0
    ) +
    # Paired delta brackets
    geom_segment(data = brackets, aes(x = x1, xend = x2, y = y_top, yend = y_top, color = col), linewidth = 0.55) +
    geom_segment(data = brackets, aes(x = x1, xend = x1, y = y_top, yend = y_top - 0.018, color = col), linewidth = 0.55) +
    geom_segment(data = brackets, aes(x = x2, xend = x2, y = y_top, yend = y_top - 0.018, color = col), linewidth = 0.55) +
    geom_text(
      data = brackets,
      aes(x = gidx, y = y_top + 0.016, label = lbl, color = col, fontface = face),
      size = 2.40, vjust = 0
    ) +
    scale_fill_identity() +
    scale_color_identity() +
    scale_x_continuous(breaks = 1:4, labels = grp_levels, expand = expansion(add = c(0.45, 0.45))) +
    scale_y_continuous(limits = c(0.11, 1.02), breaks = seq(0.2, 1.0, 0.2), expand = c(0, 0)) +
    labs(
      title = "Validation design, donor reuse, preparation & matrix scale",
      x = NULL,
      y = "Group-weighted macro F1 (bootstrap dist.)"
    ) +
    base_theme +
    theme(
      panel.grid.major.y = element_line(color = COL_GRID, linewidth = 0.4),
      axis.line          = element_line(color = COL_INK, linewidth = 0.45),
      axis.text.x        = element_text(size = 7.5, color = COL_INK, lineheight = 1.05, margin = margin(t = 4))
    )
}

# ==============================================================================
# PANEL B: Compact Vibrant Karimi Blush -> Coral -> Berry -> Plum 3x3 Heatmap
# ==============================================================================
make_panel_b <- function() {
  cm <- cm_all %>%
    filter(evaluation == "cross_study_all") %>%
    group_by(true_state) %>%
    mutate(total = sum(cells), pct = cells / total * 100) %>%
    ungroup() %>%
    mutate(
      true_f  = factor(true_state, levels = c("OPC", "OC", "AC")),
      pred_f  = factor(prediction, levels = c("AC", "OC", "OPC")),
      lbl     = sprintf("%.1f%%\n(n=%d)", pct, cells),
      txt_col = ifelse(pct > 48, "white", COL_INK)
    )

  y_labs <- cm %>%
    distinct(true_state, total) %>%
    mutate(lbl = sprintf("%s\n(n=%d)", true_state, total)) %>%
    { setNames(.$lbl, .$true_state) }

  ggplot(cm, aes(x = pred_f, y = true_f, fill = pct)) +
    geom_tile(color = "white", linewidth = 2.0) +
    geom_text(aes(label = lbl, color = txt_col,
                  fontface = ifelse(true_state == prediction, "bold", "plain")),
              size = 2.65, lineheight = 1.08) +
    # Vibrant warm-to-berry-to-plum gradient drawn directly from Karimi 2023 palette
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
    scale_y_discrete(labels = y_labs, expand = c(0, 0)) +
    labs(
      title = "GSE227983 harmonized confusion (n = 780)",
      x = "Reference classifier prediction",
      y = "Published GSE227983 label"
    ) +
    base_theme +
    theme(
      axis.text.x       = element_text(size = 7.6, face = "bold", color = c(K_CORAL, K_SAND_LINE, K_DEEP_BLUE), margin = margin(t = 4)),
      axis.text.y       = element_text(size = 7.5, face = "bold", color = c(K_DEEP_BLUE, K_SAND_LINE, K_CORAL), margin = margin(r = 4)),
      panel.border      = element_rect(color = "#D8C8CE", fill = NA, linewidth = 0.55),
      legend.position   = "right",
      legend.key.height = unit(0.85, "cm"),
      legend.key.width  = unit(0.28, "cm"),
      legend.margin     = margin(l = 2)
    )
}

# ==============================================================================
# PANEL C: Real Multi-State ROC Curves (GSE227983, n = 780 cells)
# ==============================================================================
make_panel_c <- function() {
  roc_plot <- roc_df %>%
    mutate(
      state_lbl = factor(
        state,
        levels = c("OC", "AC", "OPC"),
        labels = c(
          "OC-like  (AUROC = 0.997, n = 36)",
          "AC-like  (AUROC = 0.925, n = 142)",
          "OPC-like (AUROC = 0.890, n = 602)"
        )
      )
    )

  curve_cols <- c(
    "OC-like  (AUROC = 0.997, n = 36)"  = K_SAND_LINE,
    "AC-like  (AUROC = 0.925, n = 142)" = K_CORAL,
    "OPC-like (AUROC = 0.890, n = 602)" = K_DEEP_BLUE
  )

  ggplot(roc_plot, aes(x = fpr, y = tpr, color = state_lbl, fill = state_lbl)) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#B8C2CC", linewidth = 0.55) +
    geom_ribbon(aes(ymin = 0, ymax = tpr), alpha = 0.06, color = NA) +
    geom_path(linewidth = 1.15, lineend = "round") +
    annotate("text", x = 0.62, y = 0.54, label = "Chance (AUROC = 0.50)",
             angle = 36, size = 2.25, color = "#8A95A5") +
    scale_color_manual(values = curve_cols, name = "20-gene panel rank score") +
    scale_fill_manual(values = curve_cols, guide = "none") +
    scale_x_continuous(limits = c(0, 1.0), breaks = seq(0, 1.0, 0.2), expand = c(0.01, 0.01)) +
    scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1.0, 0.2), expand = c(0.01, 0.01)) +
    labs(
      title = "GSE227983 marker-panel ROC curves (n = 780)",
      x = "False positive rate (1 - specificity)",
      y = "True positive rate (sensitivity)"
    ) +
    base_theme +
    theme(
      panel.grid.major    = element_line(color = COL_GRID, linewidth = 0.35),
      axis.line           = element_line(color = COL_INK, linewidth = 0.45),
      legend.position     = c(0.64, 0.22),
      legend.background   = element_rect(fill = alpha("white", 0.92), color = "#E2E8F0", linewidth = 0.4),
      legend.margin       = margin(4, 6, 4, 6),
      legend.key.width    = unit(0.45, "cm"),
      legend.key.height   = unit(0.32, "cm"),
      legend.title        = element_text(size = 7.2, face = "bold", color = COL_INK),
      legend.text         = element_text(size = 7.0, color = COL_INK)
    )
}

# ==============================================================================
# PANEL D: Per-Specimen GSE227983 State Composition + Integrated Age / Tx Strip
# ==============================================================================
make_panel_d <- function() {
  meta_d <- t_ann %>%
    distinct(sampleid, Age, RadioChemoTreatBeforeSurgery) %>%
    mutate(short = sub("^H3K27M_", "", sampleid))

  df_d <- comp_m %>%
    filter(cohort == "GSE227983") %>%
    left_join(meta_d, by = c("sample" = "sampleid")) %>%
    mutate(
      short   = factor(short, levels = paste0("P", 1:8)),
      tx_fill = ifelse(RadioChemoTreatBeforeSurgery == "Yes", "Prior RT/CT", "Tx-naive"),
      tx_col  = ifelse(RadioChemoTreatBeforeSurgery == "Yes", "white", COL_INK)
    )

  bars <- df_d %>%
    select(short, three_state_cells, AC, OC, OPC) %>%
    pivot_longer(cols = c(AC, OC, OPC), names_to = "state", values_to = "n") %>%
    group_by(short) %>%
    mutate(prop = n / sum(n) * 100) %>%
    ungroup() %>%
    mutate(fill_key = factor(state, levels = c("OPC", "OC", "AC")))

  fill_vals <- c(
    "AC"          = K_CORAL,
    "OC"          = K_SAND,
    "OPC"         = K_DEEP_BLUE,
    "Prior RT/CT" = K_PLUM,
    "Tx-naive"    = "#E6EDF5"
  )

  ggplot() +
    geom_col(data = bars, aes(x = short, y = prop, fill = fill_key),
             width = 0.72, color = "white", linewidth = 0.3) +
    geom_text(data = df_d, aes(x = short, y = 104.5, label = paste0("n=", three_state_cells)),
              size = 2.25, color = COL_MUTED) +
    geom_tile(data = df_d, aes(x = short, y = 118, fill = tx_fill),
              width = 0.78, height = 13, color = "white", linewidth = 0.8) +
    geom_text(data = df_d, aes(x = short, y = 118, label = paste0(Age, "y"), color = tx_col),
              size = 2.40, fontface = "bold") +
    scale_fill_manual(
      values = fill_vals,
      breaks = c("AC", "OC", "OPC", "Prior RT/CT"),
      labels = c("AC-like", "OC-like", "OPC-like", "Prior RT/CT"),
      name   = NULL
    ) +
    scale_color_identity() +
    scale_y_continuous(
      limits = c(0, 128),
      breaks = c(0, 25, 50, 75, 100, 118),
      labels = c("0", "25", "50", "75", "100", "Age"),
      expand = c(0, 0)
    ) +
    labs(
      title = "GSE227983 per-specimen state share & clinical annotation",
      x = "Tumor specimen (top strip: patient age & prior RT/CT)",
      y = "Published state share (%)"
    ) +
    base_theme +
    theme(
      panel.grid.major.y = element_line(color = COL_GRID, linewidth = 0.4),
      axis.line          = element_line(color = COL_INK, linewidth = 0.45),
      axis.text.x        = element_text(size = 7.5, face = "bold", color = COL_INK, margin = margin(t = 4)),
      legend.position    = "bottom",
      legend.margin      = margin(t = 2),
      legend.key.size    = unit(0.28, "cm"),
      legend.text        = element_text(size = 7.1)
    )
}

# ==============================================================================
# ASSEMBLE STRICTLY ALIGNED 2x2 FIGURE 2 (Compact right column for crisp 2b)
# ==============================================================================
pa <- make_panel_a()
pb <- make_panel_b()
pc <- make_panel_c()
pd <- make_panel_d()

fig2 <- (pa | pb) / (pc | pd) +
  plot_layout(widths = c(1.16, 0.96), heights = c(1.0, 1.0)) +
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

dir.create(OUT_STUDY, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT_SUBM, showWarnings = FALSE, recursive = TRUE)

W <- 10.6
H <- 7.5

ggsave(file.path(OUT_STUDY, "Fig2_Nature_Karimi.pdf"), fig2, width = W, height = H, units = "in", device = cairo_pdf)
ggsave(file.path(OUT_STUDY, "Fig2_Nature_Karimi.png"), fig2, width = W, height = H, units = "in", dpi = 300, bg = "white")
ggsave(file.path(OUT_SUBM,  "Fig2_Nature_Karimi.pdf"), fig2, width = W, height = H, units = "in", device = cairo_pdf)
ggsave(file.path(OUT_SUBM,  "Fig2_Nature_Karimi.png"), fig2, width = W, height = H, units = "in", dpi = 300, bg = "white")

cat("Successfully rendered 4-form diverse 2x2 Figure 2!\n")
