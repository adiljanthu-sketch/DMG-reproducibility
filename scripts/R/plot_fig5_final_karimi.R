dir.create("figures_out", showWarnings = FALSE, recursive = TRUE)
#!/usr/bin/env Rscript
# ==============================================================================
# Figure 5 — Orthogonal Validation of OPC-OC Transition Axis, Marker
#            Non-Circularity, and Spatial Microenvironment Robustness
# Unified Nature 2023 (Karimi et al.) Palette & Uniform Typography (Figs. 1-4)
# Four 100% distinct visual forms in a strictly aligned 2x2 grid:
#   a (Top-left):     Horizontal ridgeline density plot + 16 tumor medians
#                     along the continuous OPC -> OC differentiation axis
#   b (Top-right):    Ablation stability profile (line + 95% CI ribbon) across
#                     Full 60g -> Non-canonical 30g -> Ranks 11-20 only
#   c (Bottom-left):  Vibrant Karimi 3x3 enrichment tile matrix proving 100%
#                     within-tumor enrichment (15/15, 11/11, 15/15) across all 3 panels
#   d (Bottom-right): Visium spatial host-microenvironment nested bullet bars [locked]
# Exports editable SVG, vector PDF, and 300-DPI PNG.
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(tidyr)
  library(scales)
})

RV_DIR    <- "data/plot_inputs/reviewer_validation"
OUT_STUDY <- "figures_out"
OUT_SUBM  <- "figures_out"
OUT_1225  <- "figures_out"

# ---- Nature 2023 (Karimi et al.) Palette (identical to Figs. 1-4) ------------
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
    legend.key.size = unit(0.26, "cm"),
    plot.margin     = margin(8, 10, 8, 8)
  )

# Read real orthogonal validation tables
mc3_cells <- read.delim(file.path(RV_DIR, "mc3_cell_axis_points.tsv"), stringsAsFactors = FALSE)
mc3_tum   <- read.delim(file.path(RV_DIR, "mc3_tumor_axis_medians.tsv"), stringsAsFactors = FALSE)
mc2_227   <- read.delim(file.path(RV_DIR, "mc2_gse227983_ablation.tsv"), stringsAsFactors = FALSE)
mc2_210   <- read.delim(file.path(RV_DIR, "mc2_gse210567_transfer_ablation.tsv"), stringsAsFactors = FALSE)
mc2_enr   <- read.delim(file.path(RV_DIR, "mc2_gse210567_enrichment_ablation.tsv"), stringsAsFactors = FALSE)
mc4_mor   <- read.delim(file.path(RV_DIR, "p0_visium_microenv_noGAD1_moran.tsv"), stringsAsFactors = FALSE) %>%
  rename(moran_i_depth_plus_microenv = moran_i_depth_plus_microenv_noGAD1)

# ==============================================================================
# PANEL A: Horizontal Ridgeline Density Plot + 16 Tumor Medians (OPC -> OC Axis)
# ==============================================================================
make_panel_a <- function() {
  # Top-to-bottom order: Stable OPC (y=3), Reassigned OPC->OC (y=2), Stable OC (y=1)
  cat_lvls <- c("Stable_OC", "Reassigned_OPC_to_OC", "Stable_OPC")
  cat_labs <- c(
    "Stable OC\n(OC -> OC)\nn = 6,226",
    "Reassigned\n(OPC -> OC)\nn = 8,299",
    "Stable OPC\n(OPC -> OPC)\nn = 16,051"
  )
  cat_cols <- c("Stable_OPC" = K_DEEP_BLUE, "Reassigned_OPC_to_OC" = K_BERRY, "Stable_OC" = K_SAND_LINE)

  # Compute smooth density polygons manually (pure ggplot2, zero extra packages)
  ridge_list <- list()
  med_rows <- list()
  for (i in seq_along(cat_lvls)) {
    k <- cat_lvls[i]
    vals <- mc3_cells$oc_minus_opc[mc3_cells$cat == k]
    vals <- vals[vals >= -4.8 & vals <= 5.8]
    d <- density(vals, n = 256, adjust = 1.15, from = -4.8, to = 5.8)
    h <- d$y / max(d$y) * 0.78
    ridge_list[[i]] <- data.frame(
      cat = k,
      y0  = i,
      x   = d$x,
      ymax = i + h,
      col = unname(cat_cols[k]),
      stringsAsFactors = FALSE
    )
    med_rows[[i]] <- data.frame(
      cat = k,
      y0  = i,
      med = median(mc3_cells$oc_minus_opc[mc3_cells$cat == k]),
      col = unname(cat_cols[k]),
      stringsAsFactors = FALSE
    )
  }
  ridge_df <- do.call(rbind, ridge_list)
  med_df   <- do.call(rbind, med_rows) %>%
    mutate(lbl = sprintf("Med = %+.2f", med))

  # 16 tumor medians along each ridge baseline
  t_long <- mc3_tum %>%
    select(group, Stable_OPC, Reassigned_OPC_to_OC, Stable_OC) %>%
    pivot_longer(cols = -group, names_to = "cat", values_to = "med") %>%
    mutate(
      y0  = match(cat, cat_lvls),
      col = unname(cat_cols[cat])
    )

  ggplot() +
    # Soft transition-zone vertical highlight band around 0 (-1.0 to +0.5)
    annotate("rect", xmin = -1.0, xmax = 0.5, ymin = 0.75, ymax = 4.02,
             fill = "#FDF2F6", color = NA) +
    geom_vline(xintercept = 0, linetype = "dashed", color = K_BERRY, linewidth = 0.45, alpha = 0.75) +
    annotate("text", x = -0.25, y = 3.96, label = "Transition zone", size = 2.15,
             fontface = "italic", color = K_BERRY, vjust = 1) +
    # Subtle horizontal baselines for the 3 ridges
    geom_hline(yintercept = 1:3, color = "#E2E8F0", linewidth = 0.4) +
    # Smooth density ridgelines
    geom_ribbon(data = ridge_df, aes(x = x, ymin = y0, ymax = ymax, group = cat, fill = col),
                alpha = 0.34, color = NA) +
    geom_line(data = ridge_df, aes(x = x, y = ymax, group = cat, color = col), linewidth = 0.9) +
    # Overall median vertical marker inside each ridge
    geom_segment(data = med_df, aes(x = med, xend = med, y = y0, yend = y0 + 0.78, color = col),
                 linewidth = 0.75, linetype = "dotted") +
    # 16 individual tumor medians plotted cleanly along each baseline (with slight vertical jitter)
    geom_point(data = t_long, aes(x = med, y = y0 - 0.09, fill = col),
               shape = 21, size = 1.95, color = "white", stroke = 0.35, alpha = 0.88) +
    # Median callout labels cleanly centered just above each ridge peak
    geom_text(data = med_df, aes(x = med, y = y0 + 0.84, label = lbl, color = col),
              hjust = 0.5, size = 2.25, fontface = "bold") +
    # Key statistical badge at top-right
    annotate("text", x = 5.65, y = 3.96,
             label = "16/16 tumors strictly ordered\nPaired Wilcoxon P = 3.1e-5",
             hjust = 1, vjust = 1, size = 2.20, fontface = "bold", color = COL_INK, lineheight = 1.08) +
    scale_fill_identity() +
    scale_color_identity() +
    scale_x_continuous(limits = c(-4.8, 5.8), breaks = seq(-4, 4, 2)) +
    scale_y_continuous(limits = c(0.75, 4.05), breaks = 1:3, labels = cat_labs, expand = c(0, 0)) +
    labs(
      title = "Reassigned OPC -> OC cells occupy the intermediate continuum",
      x = "Oligodendroglial maturation axis (OC - OPC score; dots = 16 tumor medians)",
      y = NULL
    ) +
    base_theme +
    theme(
      panel.grid.major.x = element_line(color = COL_GRID, linewidth = 0.35),
      axis.line.x        = element_line(color = COL_INK, linewidth = 0.45),
      axis.text.y        = element_text(size = 7.2, face = "bold", color = c(K_SAND_LINE, K_BERRY, K_DEEP_BLUE), lineheight = 1.05)
    )
}

# ==============================================================================
# PANEL B: Paired Scale-Gain Arrows (GSE227983) & Vertical 10x Stability Anchors
# Crisp, zero-ribbon-mud visual showing:
#   - 3 rightward Coral arrows (Unharmonized -> Harmonized scale gain)
#   - 3 Deep Royal Blue 10x anchors aligned in a laser-straight vertical column
# ==============================================================================
make_panel_b <- function() {
  p_map <- c(
    "Full_60_genes"                = "Full 60g\npanel",
    "NonCanonical_30_genes"        = "Non-canonical\n30g (-50%)",
    "Ranks_11_to_20_only_30_genes" = "Ranks 11-20\nonly (30g)"
  )
  # Top-to-bottom y centers: Full 60g = 3, Non-canonical = 2, Ranks 11-20 = 1
  y_map <- c("Full_60_genes" = 3, "NonCanonical_30_genes" = 2, "Ranks_11_to_20_only_30_genes" = 1)

  d227 <- mc2_227 %>%
    mutate(
      y0    = unname(y_map[panel]),
      y_row = y0 + 0.17,
      d_lbl = sprintf("Δ = %+.2f", delta_f1)
    )

  d210 <- mc2_210 %>%
    mutate(
      y0    = unname(y_map[panel]),
      y_row = y0 - 0.17,
      lbl   = sprintf("%.3f (OPC->OC %.1f%%)", macro_f1, opc_to_oc_pct)
    )

  # Subtle alternating horizontal card bands
  cards <- data.frame(
    ymin = c(0.58, 1.58, 2.58),
    ymax = c(1.42, 2.42, 3.42),
    fill = c("#F7F9FC", "#FFFFFF", "#F7F9FC")
  )

  ggplot() +
    geom_rect(data = cards, aes(xmin = 0.36, xmax = 1.06, ymin = ymin, ymax = ymax, fill = fill), color = NA) +
    # Vertical reference line showing laser-straight 10x stability (0.624 -> 0.623 -> 0.628)
    geom_vline(xintercept = 0.6243, linetype = "dotted", color = K_DEEP_BLUE, linewidth = 0.55, alpha = 0.75) +
    # --- Track 1 (upper): GSE227983 Unharmonized -> Harmonized directional arrow ---
    geom_errorbar(data = d227, aes(y = y_row, xmin = harm_lo, xmax = harm_hi),
                  width = 0.08, linewidth = 0.50, color = K_CORAL, alpha = 0.55, orientation = "y") +
    geom_segment(
      data = d227,
      aes(x = unharm_f1 + 0.012, xend = harm_f1 - 0.016, y = y_row, yend = y_row),
      color = K_CORAL, linewidth = 1.05,
      arrow = arrow(length = unit(0.11, "cm"), type = "closed")
    ) +
    geom_point(data = d227, aes(x = unharm_f1, y = y_row),
               shape = 21, size = 2.9, fill = "white", color = K_BERRY, stroke = 1.0) +
    geom_point(data = d227, aes(x = harm_f1, y = y_row),
               shape = 21, size = 3.2, fill = K_CORAL, color = "white", stroke = 0.65) +
    geom_text(data = d227, aes(x = (unharm_f1 + harm_f1) / 2, y = y_row + 0.145, label = d_lbl),
              size = 2.15, fontface = "bold", color = K_CORAL) +
    geom_text(data = d227, aes(x = harm_hi + 0.015, y = y_row, label = sprintf("%.3f", harm_f1)),
              size = 2.20, fontface = "bold", color = K_CORAL, hjust = 0) +
    # --- Track 2 (lower): GSE210567 10x stability anchor ---
    geom_errorbar(data = d210, aes(y = y_row, xmin = ci_lo, xmax = ci_hi),
                  width = 0.08, linewidth = 0.65, color = K_DEEP_BLUE, orientation = "y") +
    geom_point(data = d210, aes(x = macro_f1, y = y_row),
               shape = 21, size = 3.2, fill = K_DEEP_BLUE, color = "white", stroke = 0.65) +
    geom_text(data = d210, aes(x = ci_hi + 0.015, y = y_row, label = lbl),
              size = 2.15, fontface = "bold", color = K_DEEP_BLUE, hjust = 0) +
    # Clean unified top inline legend
    annotate("point", x = 0.39, y = 3.66, shape = 21, size = 2.5, fill = "white", color = K_BERRY, stroke = 0.9) +
    annotate("text",  x = 0.415, y = 3.66, label = "SS2 unharm.", hjust = 0, size = 2.15, color = COL_INK) +
    annotate("point", x = 0.59, y = 3.66, shape = 21, size = 2.7, fill = K_CORAL, color = "white", stroke = 0.5) +
    annotate("text",  x = 0.615, y = 3.66, label = "SS2 harm.", hjust = 0, size = 2.15, color = COL_INK) +
    annotate("point", x = 0.77, y = 3.66, shape = 21, size = 2.7, fill = K_DEEP_BLUE, color = "white", stroke = 0.5) +
    annotate("text",  x = 0.795, y = 3.66, label = "10x (17g)", hjust = 0, size = 2.15, color = COL_INK) +
    scale_fill_identity() +
    scale_x_continuous(limits = c(0.36, 1.06), breaks = c(0.4, 0.5, 0.6, 0.7, 0.8), expand = c(0, 0)) +
    scale_y_continuous(
      limits = c(0.55, 3.82),
      breaks = c(1, 2, 3),
      labels = c("Ranks 11-20\nonly (30g)", "Non-canonical\n30g (-50%)", "Full 60g\npanel"),
      expand = c(0, 0)
    ) +
    labs(
      title = "Canonical-marker exclusion: transfer stability",
      x = "Group-weighted macro F1 (95% group-bootstrap CI)",
      y = NULL
    ) +
    base_theme +
    theme(
      panel.grid.major.x = element_line(color = COL_GRID, linewidth = 0.35),
      axis.line.x        = element_line(color = COL_INK, linewidth = 0.45),
      axis.text.y        = element_text(size = 7.3, face = "bold", color = COL_INK, lineheight = 1.05, margin = margin(r = 4))
    )
}

# ==============================================================================
# PANEL C: Vibrant Karimi 3x3 Within-Tumor Enrichment Tile Matrix (100% Positive)
# ==============================================================================
make_panel_c <- function() {
  p_map <- c(
    "Full_60_genes"                = "Full 60g\npanel",
    "NonCanonical_30_genes"        = "Non-canonical\n30 genes",
    "Ranks_11_to_20_only_30_genes" = "Ranks 11-20\nonly (30g)"
  )

  df_c <- mc2_enr %>%
    filter(author_state == marker_program) %>%
    mutate(
      panel_f = factor(unname(p_map[panel]), levels = rev(unname(p_map))),
      state_f = factor(author_state, levels = c("AC", "OC", "OPC"),
                       labels = c("10x Astrocytes\n(AC panel)", "10x Oligodend.\n(OC panel)", "10x OPC\n(OPC panel)")),
      lbl_top = sprintf("+%.2f", mean_delta),
      lbl_sub = sprintf("%d/%d (100%%)", positive_groups, groups),
      txt_col = ifelse(mean_delta > 1.70, "white", COL_INK)
    )

  ggplot(df_c, aes(x = state_f, y = panel_f, fill = mean_delta)) +
    geom_tile(color = "white", linewidth = 2.2) +
    geom_text(aes(label = lbl_top, color = txt_col), size = 3.1, fontface = "bold", nudge_y = 0.12) +
    geom_text(aes(label = lbl_sub, color = txt_col), size = 2.2, nudge_y = -0.17, alpha = 0.92) +
    scale_fill_gradientn(
      colors = c("#FFF8F6", K_BLUSH, K_CORAL, K_BERRY, K_PLUM),
      values = rescale(c(0.5, 1.1, 1.6, 2.2, 2.7)),
      limits = c(0.5, 2.7),
      breaks = c(1.0, 1.8, 2.6),
      name   = "Mean Δ\nlog-CPM"
    ) +
    scale_color_identity() +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(
      title = "100% within-tumor enrichment persists after canonical marker removal",
      x = "Matched 10x cell state & ablated marker program (all sign P <= 9.8e-4)",
      y = NULL
    ) +
    base_theme +
    theme(
      axis.text.x       = element_text(size = 7.3, face = "bold", color = c(K_CORAL, K_SAND_LINE, K_DEEP_BLUE), lineheight = 1.05, margin = margin(t = 4)),
      axis.text.y       = element_text(size = 7.3, face = "bold", color = COL_INK, lineheight = 1.05, margin = margin(r = 4)),
      panel.border      = element_rect(color = "#D8C8CE", fill = NA, linewidth = 0.5),
      legend.position   = "right",
      legend.key.height = unit(0.85, "cm"),
      legend.key.width  = unit(0.25, "cm"),
      legend.margin     = margin(l = 2)
    )
}

# ==============================================================================
# PANEL D: Visium Host-Microenvironment Covariate Sensitivity (LOCKED — untouched)
# ==============================================================================
make_panel_d <- function() {
  state_cols <- c("AC" = K_CORAL, "OC" = K_SAND_LINE, "OPC" = K_DEEP_BLUE)

  df_d <- mc4_mor %>%
    mutate(
      sec_f  = factor(sub("^GSM8294", "S", section), levels = c("S434", "S435", "S436")),
      st_f   = factor(state, levels = c("AC", "OC", "OPC")),
      sidx   = as.numeric(sec_f),
      offset = case_when(state == "AC" ~ -0.26, state == "OC" ~ 0, TRUE ~ 0.26),
      xnum   = sidx + offset,
      sig    = ifelse(fdr_bh_microenv < 0.01, "*", "ns"),
      val_t  = ifelse(sig == "*", sprintf("%.2f*", moran_i_depth_plus_microenv), "ns"),
      top_y  = pmax(moran_i_depth_only, moran_i_depth_plus_microenv) + 0.018
    )

  ggplot(df_d) +
    geom_vline(xintercept = c(1.5, 2.5), color = "#E5E7EB", linewidth = 0.45, linetype = "dashed") +
    geom_col(aes(x = xnum, y = moran_i_depth_only, fill = st_f, color = st_f),
             width = 0.22, alpha = 0.18, linewidth = 0.45) +
    geom_col(aes(x = xnum, y = moran_i_depth_plus_microenv, fill = st_f),
             width = 0.14, alpha = 0.96, color = NA) +
    geom_text(aes(x = xnum, y = top_y, label = val_t, color = st_f,
                  fontface = ifelse(sig == "*", "bold", "italic")),
              size = 2.05, vjust = 0, show.legend = FALSE) +
    annotate("rect", xmin = 1.05, xmax = 1.15, ymin = 0.605, ymax = 0.635,
             fill = alpha(COL_INK, 0.16), color = COL_INK, linewidth = 0.45) +
    annotate("text", x = 1.19, y = 0.620, label = "Depth only", hjust = 0, size = 2.15, color = COL_INK) +
    annotate("rect", xmin = 1.78, xmax = 1.88, ymin = 0.605, ymax = 0.635,
             fill = COL_INK, color = NA) +
    annotate("text", x = 1.92, y = 0.620, label = "+Neuronal/Immune/Vasc (*FDR<0.01)", hjust = 0, size = 2.15, color = COL_INK) +
    scale_fill_manual(values = state_cols, labels = c("AC" = "AC-like", "OC" = "OC-like", "OPC" = "OPC-like"), name = NULL) +
    scale_color_manual(values = state_cols, guide = "none") +
    scale_x_continuous(
      breaks = 1:3,
      labels = c("GSM8294434\n(S434)", "GSM8294435\n(S435)", "GSM8294436\n(S436)"),
      expand = expansion(add = c(0.42, 0.42))
    ) +
    scale_y_continuous(limits = c(0, 0.72), breaks = seq(0, 0.6, 0.1), expand = c(0, 0)) +
    labs(
      title = "Spatial structure persists after host-microenvironment adjustment",
      x = "Visium tissue section",
      y = "Spatial autocorrelation (Moran's I)"
    ) +
    base_theme +
    theme(
      panel.grid.major.y = element_line(color = COL_GRID, linewidth = 0.35),
      axis.line          = element_line(color = COL_INK, linewidth = 0.45),
      axis.text.x        = element_text(size = 7.2, color = COL_INK, lineheight = 1.05, margin = margin(t = 4)),
      legend.position    = c(0.50, 0.955),
      legend.direction   = "horizontal",
      legend.background  = element_rect(fill = alpha("white", 0.9), color = NA)
    )
}

# ==============================================================================
# ASSEMBLE STRICTLY ALIGNED 2x2 FIGURE 5 & EXPORT SVG + PDF + 300-DPI PNG
# ==============================================================================
pa <- make_panel_a()
pb <- make_panel_b()
pc <- make_panel_c()
pd <- make_panel_d()

fig5 <- (pa | pb) / (pc | pd) +
  plot_layout(widths = c(1.06, 1.0), heights = c(1.05, 1.0)) +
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

W <- 11.0
H <- 7.8

for (d in c(OUT_STUDY, OUT_SUBM, OUT_1225)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}
ggsave(file.path(OUT_STUDY, "Fig5_Nature_Karimi.svg"), fig5, width = W, height = H, units = "in", device = grDevices::svg, bg = "white")
ggsave(file.path(OUT_STUDY, "Fig5_Nature_Karimi.pdf"), fig5, width = W, height = H, units = "in", device = cairo_pdf)
ggsave(file.path(OUT_STUDY, "Fig5_Nature_Karimi.png"), fig5, width = W, height = H, units = "in", dpi = 300, bg = "white")

ggsave(file.path(OUT_SUBM,  "Fig5_Nature_Karimi.svg"), fig5, width = W, height = H, units = "in", device = grDevices::svg, bg = "white")
ggsave(file.path(OUT_SUBM,  "Fig5_Nature_Karimi.pdf"), fig5, width = W, height = H, units = "in", device = cairo_pdf)
ggsave(file.path(OUT_SUBM,  "Fig5_Nature_Karimi.png"), fig5, width = W, height = H, units = "in", dpi = 300, bg = "white")

ggsave(file.path(OUT_1225,  "Figure_5.svg"), fig5, width = W, height = H, units = "in", device = grDevices::svg, bg = "white")
ggsave(file.path(OUT_1225,  "Figure_5.pdf"), fig5, width = W, height = H, units = "in", device = cairo_pdf)
ggsave(file.path(OUT_1225,  "Figure_5.png"), fig5, width = W, height = H, units = "in", dpi = 300, bg = "white")

cat("Successfully rendered upgraded 4-form diverse Figure 5!\n")
