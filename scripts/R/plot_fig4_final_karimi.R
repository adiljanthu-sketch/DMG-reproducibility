dir.create("figures_out", showWarnings = FALSE, recursive = TRUE)
#!/usr/bin/env Rscript
# ==============================================================================
# Final Figure 4 — Visium Spatial Organization of DMG Lineage Programs
# Unified Nature 2023 (Karimi et al.) Palette & Uniform Typography (Figs. 1-3)
#
# Panels (3-column aligned layout: (a1 | a2 | a3) / (b | c | d)):
#   a (Top 3-col):    Smooth Gaussian-interpolated spatial lineage-axis maps
#                     (original manuscript smooth contour aesthetic, upgraded to
#                     Karimi Berry-Coral <-> White <-> Deep Royal Blue palette,
#                     spaced cleanly above b, c, d)
#   b (Bottom-left):  Polished nested bullet bar chart (Raw vs Depth-Adjusted
#                     Moran's I) with complete Program Color + Bar-Type legend
#   c (Bottom-mid):   Hexagonal spatial lag-ring correlogram (100-600 um) [locked]
#   d (Bottom-right): First-order hexagonal neighborhood enrichment Z heatmap [locked]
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

# ---- Nature 2023 (Karimi et al.) Palette (identical to Figs. 1-3) ------------
K_DEEP_BLUE <- "#0F539C"  # OPC-like / OC+OPC-enriched end
K_BLUE      <- "#1E76B5"  # Secondary blue / mid-cool
K_SAND      <- "#E1C99B"  # OC-like fill
K_SAND_LINE <- "#C49A3A"  # Crisp legible gold for OC lines & bars
K_BLUSH     <- "#F7C7B9"  # Light warm end
K_CORAL     <- "#E07761"  # AC-like / warm mid
K_BERRY     <- "#CE1357"  # AC-enriched vibrant berry end
K_PLUM      <- "#8A2060"  # Deep plum accent

COL_INK     <- "#1F2937"
COL_MUTED   <- "#5B6777"
COL_GRID    <- "#E5E7EB"

# ---- Unified Typography (identical to Figs. 1-3) -----------------------------
base_theme <- theme_minimal(base_size = 8.5, base_family = "sans") +
  theme(
    text            = element_text(color = COL_INK, family = "sans"),
    axis.text       = element_text(color = COL_INK, size = 7.5),
    axis.title      = element_text(color = COL_INK, size = 8.0),
    plot.title      = element_text(color = COL_INK, size = 9.2, face = "bold", hjust = 0, margin = margin(b = 5)),
    panel.grid      = element_blank(),
    legend.title    = element_text(size = 7.2, face = "bold", color = COL_INK),
    legend.text     = element_text(size = 7.0, color = COL_INK),
    legend.key.size = unit(0.28, "cm"),
    plot.margin     = margin(6, 10, 6, 8)
  )

# Read real spatial tables
grids  <- read.delim(file.path(RESULTS, "fig4a_spatial_grids.tsv"), stringsAsFactors = FALSE)
secs   <- read.delim(file.path(RESULTS, "spatial_sections.tsv"), stringsAsFactors = FALSE)
corr_d <- read.delim(file.path(RESULTS, "fig4c_correlogram.tsv"), stringsAsFactors = FALSE)
nb_d   <- read.delim(file.path(RESULTS, "fig4d_neighborhood.tsv"), stringsAsFactors = FALSE)

# ==============================================================================
# PANEL A: Smooth Gaussian-Interpolated Spatial Maps (Original Aesthetic,
#          Upgraded to Karimi Palette & Cleanly Spaced Above Columns b, c, d)
# ==============================================================================
make_one_map <- function(sec_id, title_txt, sub_txt, foot_txt) {
  df <- grids %>%
    filter(section == sec_id) %>%
    mutate(axis_clamped = pmax(pmin(axis, 1.8), -1.8))

  xr <- range(df$x)
  yr <- range(df$y)
  dx <- diff(xr)
  dy <- diff(yr)

  # 500 um scale bar = 190 px (exact 38 px = 100 um Visium pitch)
  sb_x2 <- xr[2] - 0.02 * dx
  sb_x1 <- sb_x2 - 190
  sb_y  <- yr[1] + 0.01 * dy

  ggplot(df, aes(x = x, y = y, fill = axis_clamped)) +
    geom_tile(width = (dx / 172) * 1.18, height = (dy / 172) * 1.18) +
    stat_contour(aes(z = axis_clamped), breaks = c(-0.8, 0.8),
                 color = "white", linewidth = 0.38, linetype = "dashed", alpha = 0.88) +
    # 500 um scale bar
    annotate("segment", x = sb_x1, xend = sb_x2, y = sb_y, yend = sb_y,
             color = COL_INK, linewidth = 1.05, lineend = "butt") +
    annotate("text", x = (sb_x1 + sb_x2) / 2, y = sb_y + 0.032 * dy,
             label = "500 \u03bcm", size = 2.25, fontface = "bold", color = COL_INK, vjust = 0) +
    # Correlation stats cleanly centered under each tissue
    annotate("text", x = mean(xr), y = yr[1] - 0.095 * dy,
             label = foot_txt, size = 2.30, fontface = "bold", color = COL_INK, vjust = 1) +
    # Karimi diverging palette: Berry-Coral (AC-enriched) <-> White <-> Ocean-Deep Royal Blue (OC/OPC-enriched)
    scale_fill_gradientn(
      colors = c(K_BERRY, K_CORAL, K_BLUSH, "#FFFFFF", "#B7D6EC", K_BLUE, K_DEEP_BLUE),
      values = rescale(c(-1.8, -1.1, -0.45, 0, 0.45, 1.1, 1.8)),
      limits = c(-1.8, 1.8),
      breaks = c(-1.8, -0.9, 0, 0.9, 1.8),
      labels = c("-1.8\n(AC-enriched)", "-0.9", "0\n(Balanced)", "+0.9", "+1.8\n(OC/OPC-enriched)"),
      name   = "Lineage spatial axis: (OC + OPC)/2 - AC (depth-adjusted residual z)"
    ) +
    coord_fixed(
      ratio = 1,
      xlim  = c(xr[1] - 0.04 * dx, xr[2] + 0.04 * dx),
      ylim  = c(yr[1] - 0.15 * dy, yr[2] + 0.03 * dy),
      clip  = "off"
    ) +
    labs(title = title_txt, subtitle = sub_txt) +
    theme_void(base_size = 8.5, base_family = "sans") +
    theme(
      plot.title            = element_text(size = 8.8, face = "bold", color = COL_INK, hjust = 0.5, margin = margin(b = 2)),
      plot.subtitle         = element_text(size = 7.3, color = COL_MUTED, hjust = 0.5, margin = margin(b = 4)),
      legend.position       = "bottom",
      legend.title.position = "top",
      legend.title          = element_text(size = 7.5, face = "bold", color = COL_INK, hjust = 0.5, margin = margin(b = 3)),
      legend.text           = element_text(size = 7.0, color = COL_INK, lineheight = 1.0),
      legend.key.width      = unit(2.8, "cm"),
      legend.key.height     = unit(0.25, "cm"),
      legend.margin         = margin(t = 2, b = 4),
      plot.margin           = margin(4, 18, 2, 18)
    )
}

p_s1 <- make_one_map(
  "GSM8294434",
  "GSM8294434 (n = 577 spots)",
  "Adjusted I: AC 0.37*, OC 0.25*, OPC 0.29*",
  "OC-OPC r = +0.34**  |  AC-OPC r = -0.25**"
)
p_s2 <- make_one_map(
  "GSM8294435",
  "GSM8294435 (n = 856 spots)",
  "Adjusted I: AC 0.11*, OC 0.06*, OPC 0.02",
  "OC-OPC r = -0.09*  |  AC-OPC r = -0.08*"
)
p_s3 <- make_one_map(
  "GSM8294436",
  "GSM8294436 (n = 216 spots)",
  "Adjusted I: AC 0.34*, OC 0.31*, OPC 0.54*",
  "OC-OPC r = +0.22**  |  AC-OPC r = -0.21*"
)

pa_row <- (p_s1 | p_s2 | p_s3) +
  plot_layout(widths = c(1.0, 1.0, 1.0), guides = "collect") &
  theme(legend.position = "bottom")

# ==============================================================================
# PANEL B: Polished Nested Bullet Bar Chart with COMPLETE Color & Bar-Type Legend
# ==============================================================================
make_panel_b <- function() {
  state_cols <- c("AC" = K_CORAL, "OC" = K_SAND_LINE, "OPC" = K_DEEP_BLUE)

  df_b <- secs %>%
    mutate(
      sec_f  = factor(sub("^GSM8294", "S", section), levels = c("S434", "S435", "S436")),
      st_f   = factor(state, levels = c("AC", "OC", "OPC")),
      sidx   = as.numeric(sec_f),
      offset = case_when(state == "AC" ~ -0.26, state == "OC" ~ 0, TRUE ~ 0.26),
      xnum   = sidx + offset,
      col    = unname(state_cols[state]),
      sig    = ifelse(permutation_fdr_bh < 0.01, "*", "ns"),
      val_t  = ifelse(sig == "*", sprintf("%.2f*", moran_i_adjusted), "ns"),
      top_y  = pmax(moran_i_raw, moran_i_adjusted) + 0.018
    )

  ggplot(df_b) +
    geom_vline(xintercept = c(1.5, 2.5), color = "#E5E7EB", linewidth = 0.45, linetype = "dashed") +
    # Background ghost bar = Raw Moran's I (translucent + crisp colored border)
    geom_col(
      aes(x = xnum, y = moran_i_raw, fill = st_f, color = st_f),
      width = 0.22, alpha = 0.18, linewidth = 0.45
    ) +
    # Foreground solid bar = Depth-adjusted Moran's I
    geom_col(
      aes(x = xnum, y = moran_i_adjusted, fill = st_f),
      width = 0.14, alpha = 0.96, color = NA
    ) +
    # Exact adjusted value + significance above each bar
    geom_text(
      aes(x = xnum, y = top_y, label = val_t,
          color = st_f,
          fontface = ifelse(sig == "*", "bold", "italic")),
      size = 2.05, vjust = 0, show.legend = FALSE
    ) +
    # Unified clean 2-row legend neatly centered in the top whitespace (no floating middle box)
    # Row 2 (right below AC/OC/OPC): Outer Raw I vs Inner Adj. I in a single sleek horizontal line
    annotate("rect", xmin = 1.24, xmax = 1.35, ymin = 0.688, ymax = 0.722,
             fill = alpha(COL_INK, 0.16), color = COL_INK, linewidth = 0.45) +
    annotate("text", x = 1.39, y = 0.705, label = "Raw I", hjust = 0, size = 2.20, color = COL_INK) +
    annotate("rect", xmin = 1.88, xmax = 1.99, ymin = 0.688, ymax = 0.722,
             fill = COL_INK, color = NA) +
    annotate("text", x = 2.03, y = 0.705, label = "Adj. I (*FDR < 0.01)", hjust = 0, size = 2.20, color = COL_INK) +
    # Row 1 (top): AC-like / OC-like / OPC-like standard horizontal legend
    scale_fill_manual(
      values = state_cols,
      labels = c("AC" = "AC-like", "OC" = "OC-like", "OPC" = "OPC-like"),
      name   = NULL
    ) +
    scale_color_manual(values = state_cols, guide = "none") +
    scale_x_continuous(
      breaks = 1:3,
      labels = c("GSM8294434\n(S434)", "GSM8294435\n(S435)", "GSM8294436\n(S436)"),
      expand = expansion(add = c(0.42, 0.42))
    ) +
    scale_y_continuous(limits = c(0, 0.82), breaks = seq(0, 0.7, 0.1), expand = c(0, 0)) +
    labs(
      title = "Depth adjustment & permutation FDR",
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
      legend.background  = element_rect(fill = alpha("white", 0.9), color = NA),
      legend.key.size    = unit(0.24, "cm"),
      legend.text        = element_text(size = 7.0)
    )
}

# ==============================================================================
# PANEL C: Spatial Distance-Decay Correlogram (LOCKED — untouched)
# ==============================================================================
make_panel_c <- function() {
  sum_c <- corr_d %>%
    group_by(state, ring, um) %>%
    summarise(
      mean_i = mean(moran_i),
      min_i  = min(moran_i),
      max_i  = max(moran_i),
      .groups = "drop"
    ) %>%
    mutate(
      state_f = factor(state, levels = c("AC", "OC", "OPC"),
                       labels = c("AC-like (mean & range)", "OC-like (mean & range)", "OPC-like (mean & range)"))
    )

  line_cols <- c(
    "AC-like (mean & range)"  = K_CORAL,
    "OC-like (mean & range)"  = K_SAND_LINE,
    "OPC-like (mean & range)" = K_DEEP_BLUE
  )

  x_labs <- paste0("R", 1:6, "\n", (1:6) * 100, " \u03bcm")

  ggplot(sum_c, aes(x = ring, y = mean_i, color = state_f, fill = state_f)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#94A3B8", linewidth = 0.45) +
    geom_ribbon(aes(ymin = min_i, ymax = max_i), alpha = 0.13, color = NA) +
    geom_line(linewidth = 1.05) +
    geom_point(shape = 21, size = 2.4, color = "white", stroke = 0.55) +
    scale_color_manual(values = line_cols, name = NULL) +
    scale_fill_manual(values = line_cols, guide = "none") +
    scale_x_continuous(breaks = 1:6, labels = x_labs, expand = expansion(add = c(0.25, 0.25))) +
    scale_y_continuous(limits = c(-0.12, 0.58), breaks = seq(-0.1, 0.5, 0.1)) +
    labs(
      title = "Spatial distance-decay correlogram",
      x = "Hexagonal spatial lag distance",
      y = "Spatial autocorrelation (Moran's I)"
    ) +
    base_theme +
    theme(
      panel.grid.major.y = element_line(color = COL_GRID, linewidth = 0.35),
      axis.line          = element_line(color = COL_INK, linewidth = 0.45),
      axis.text.x        = element_text(size = 7.1, color = COL_INK, lineheight = 1.05),
      legend.position    = c(0.67, 0.84),
      legend.background  = element_rect(fill = alpha("white", 0.88), color = NA),
      legend.key.height  = unit(0.30, "cm"),
      legend.key.width   = unit(0.42, "cm")
    )
}

# ==============================================================================
# PANEL D: First-Order Neighborhood Enrichment Z-Score Heatmap (LOCKED)
# ==============================================================================
make_panel_d <- function() {
  df_d <- nb_d %>%
    mutate(
      idx_f   = factor(index_state, levels = c("OPC", "OC", "AC")),
      nb_f    = factor(neighbor_state, levels = c("AC", "OC", "OPC")),
      z_clamp = pmax(pmin(mean_z, 5.5), -5.5),
      lbl_top = sprintf("%+.2f", mean_z),
      lbl_rng = sprintf("[%+.1f, %+.1f]", min_z, max_z),
      txt_col = ifelse(abs(mean_z) > 3.2, "white", COL_INK)
    )

  ggplot(df_d, aes(x = nb_f, y = idx_f, fill = z_clamp)) +
    geom_tile(color = "white", linewidth = 2.0) +
    geom_text(aes(label = lbl_top, color = txt_col), size = 2.95, fontface = "bold", nudge_y = 0.11) +
    geom_text(aes(label = lbl_rng, color = txt_col), size = 2.15, nudge_y = -0.17, alpha = 0.90) +
    scale_fill_gradientn(
      colors = c(K_BERRY, K_CORAL, K_BLUSH, "#FFFFFF", "#B7D6EC", K_BLUE, K_DEEP_BLUE),
      values = rescale(c(-5.5, -3.2, -1.2, 0, 1.2, 3.2, 5.5)),
      limits = c(-5.5, 5.5),
      breaks = c(-4, -2, 0, 2, 4),
      name   = "Enrichment Z\n(999 perms)"
    ) +
    scale_color_identity() +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(
      title = "Neighborhood enrichment (mean Z)",
      x = "Neighbor spot dominant state",
      y = "Index spot dominant state"
    ) +
    base_theme +
    theme(
      axis.text.x       = element_text(size = 7.6, face = "bold", color = c(K_CORAL, K_SAND_LINE, K_DEEP_BLUE), margin = margin(t = 4)),
      axis.text.y       = element_text(size = 7.6, face = "bold", color = c(K_DEEP_BLUE, K_SAND_LINE, K_CORAL), margin = margin(r = 4)),
      panel.border      = element_rect(color = "#D1D9E6", fill = NA, linewidth = 0.5),
      legend.position   = "right",
      legend.key.height = unit(0.82, "cm"),
      legend.key.width  = unit(0.25, "cm"),
      legend.margin     = margin(l = 2)
    )
}

# ==============================================================================
# ASSEMBLE STRICTLY ALIGNED 3-COLUMN FIGURE 4 ((a1 | a2 | a3) / (b | c | d))
# ==============================================================================
pb <- make_panel_b()
pc <- make_panel_c()
pd <- make_panel_d()

bot_row <- (pb | pc | pd) + plot_layout(widths = c(1.0, 1.0, 1.0))

fig4 <- (pa_row / bot_row) +
  plot_layout(heights = c(1.36, 1.0)) +
  plot_annotation(
    tag_levels = list(c("A", "", "", "B", "C", "D")),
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

W <- 11.0
H <- 7.9

ggsave(file.path(OUT_STUDY, "Fig4_Nature_Karimi.pdf"), fig4, width = W, height = H, units = "in", device = cairo_pdf)
ggsave(file.path(OUT_STUDY, "Fig4_Nature_Karimi.png"), fig4, width = W, height = H, units = "in", dpi = 300, bg = "white")
ggsave(file.path(OUT_SUBM,  "Fig4_Nature_Karimi.pdf"), fig4, width = W, height = H, units = "in", device = cairo_pdf)
ggsave(file.path(OUT_SUBM,  "Fig4_Nature_Karimi.png"), fig4, width = W, height = H, units = "in", dpi = 300, bg = "white")

cat("Successfully rendered final polished Figure 4!\n")
