dir.create("figures_out", showWarnings = FALSE, recursive = TRUE)
#!/usr/bin/env Rscript
# ==============================================================================
# Final Redesigned Figure 1 (4-Panel Vertical Layout: a / b / (c | d))
# Palette: Nature 2023 (Karimi et al., Brain Tumour Spatial Atlas)
#   #0F539C, #1E76B5, #E1C99B, #F7C7B9, #E07761, #CE1357, #8A2060
# - Left CNS anatomy in Panel a kept strictly untouched in 1:1 original aspect
# - Pure R (ggplot2 + patchwork + dplyr + tidyr + scales + grid + png)
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(grid)
  library(png)
})

# ---- Paths -------------------------------------------------------------------
USER_CNS  <- "assets/cns_sagittal_anatomy.png"
DATA_DIR  <- "data/plot_inputs/fig1_data"
OUT_STUDY <- "figures_out"
OUT_SUBM  <- "figures_out"

# ---- Nature 2023 (Karimi et al.) Palette Mapping -----------------------------
K_DEEP_BLUE <- "#0F539C"  # OPC-like / Pons / Retained ID / Holdout
K_BLUE      <- "#1E76B5"  # Reference / Thalamus / Mid-blue
K_SAND      <- "#E1C99B"  # OC-like / Pediatric
K_BLUSH     <- "#F7C7B9"  # Soft pink accent / Fresh cells
K_CORAL     <- "#E07761"  # AC-like / Spinal cord
K_BERRY     <- "#CE1357"  # Reused donors / Renamed aliases / Leakage alert
K_PLUM      <- "#8A2060"  # Adult / External accent

COL_OTHER   <- "#E5EAF0"
COL_INK     <- "#1F2937"
COL_MUTED   <- "#5B6777"
COL_GRID    <- "#E5E7EB"
COL_PANEL   <- "#F4F7FB"
COL_BORDER  <- "#C2CEDD"
COL_TUMOR   <- "#D75D57"  # Kept strictly consistent on untouched CNS anatomy

base_theme <- theme_minimal(base_size = 8.5, base_family = "sans") +
  theme(
    text = element_text(color = COL_INK),
    axis.text = element_text(color = COL_INK, size = 7.5),
    axis.title = element_text(color = COL_INK, size = 8),
    plot.title = element_text(color = COL_INK, size = 9.2, face = "bold", hjust = 0, margin = margin(b = 4)),
    panel.grid = element_blank(),
    legend.title = element_text(size = 7.3, face = "bold", color = COL_INK),
    legend.text = element_text(size = 7.1, color = COL_INK),
    legend.key.size = unit(0.32, "cm"),
    plot.margin = margin(4, 6, 4, 6)
  )

# ---- Geometric helpers -------------------------------------------------------
make_round_rect <- function(xmin, xmax, ymin, ymax, r = 0.22, n = 16) {
  a1 <- seq(pi, 1.5 * pi, length.out = n)
  a2 <- seq(1.5 * pi, 2 * pi, length.out = n)
  a3 <- seq(0, 0.5 * pi, length.out = n)
  a4 <- seq(0.5 * pi, pi, length.out = n)
  data.frame(
    x = c(xmin + r + r * cos(a1), xmax - r + r * cos(a2), xmax - r + r * cos(a3), xmin + r + r * cos(a4)),
    y = c(ymin + r + r * sin(a1), ymin + r + r * sin(a2), ymax - r + r * sin(a3), ymax - r + r * sin(a4))
  )
}

make_circle <- function(cx, cy, r, n = 36) {
  t <- seq(0, 2 * pi, length.out = n)
  data.frame(x = cx + r * cos(t), y = cy + r * sin(t))
}

make_dome_person <- function(cx, cy, s = 1.0) {
  t_arc <- seq(0, pi, length.out = 36)
  body <- data.frame(
    x = c(cx - 0.25 * s, cx + 0.25 * s * cos(rev(t_arc)), cx + 0.25 * s),
    y = c(cy - 0.22 * s, cy - 0.18 * s + 0.23 * s * sin(rev(t_arc)), cy - 0.22 * s)
  )
  head <- make_circle(cx, cy + 0.20 * s, 0.145 * s)
  list(head = head, body = body)
}

add_person_group <- function(p, cx, cy, s = 1.0, col_front = K_BLUE, col_back = "#9CC2E0") {
  pL <- make_dome_person(cx - 0.28 * s, cy + 0.07 * s, 0.82 * s)
  pR <- make_dome_person(cx + 0.28 * s, cy + 0.07 * s, 0.82 * s)
  pC <- make_dome_person(cx,            cy - 0.02 * s, 1.00 * s)
  p +
    geom_polygon(data = pL$body, aes(x, y), fill = col_back,  color = COL_PANEL, linewidth = 0.45) +
    geom_polygon(data = pL$head, aes(x, y), fill = col_back,  color = COL_PANEL, linewidth = 0.45) +
    geom_polygon(data = pR$body, aes(x, y), fill = col_back,  color = COL_PANEL, linewidth = 0.45) +
    geom_polygon(data = pR$head, aes(x, y), fill = col_back,  color = COL_PANEL, linewidth = 0.45) +
    geom_polygon(data = pC$body, aes(x, y), fill = col_front, color = COL_PANEL, linewidth = 0.75) +
    geom_polygon(data = pC$head, aes(x, y), fill = col_front, color = COL_PANEL, linewidth = 0.75)
}

make_curve <- function(x0, y0, x1, y1, n = 40) {
  t <- seq(0, 1, length.out = n)
  mx <- (x0 + x1) / 2
  data.frame(
    x = (1 - t)^3 * x0 + 3 * (1 - t)^2 * t * mx + 3 * (1 - t) * t^2 * mx + t^3 * x1,
    y = (1 - t)^3 * y0 + 3 * (1 - t)^2 * t * y0 + 3 * (1 - t) * t^2 * y1 + t^3 * y1
  )
}

# ==============================================================================
# PANEL A: Untouched 1:1 CNS anatomy + clean single-container Karimi workflow
# ==============================================================================
make_panel_a <- function() {
  SZ_MAIN <- 2.55
  SZ_SUB  <- 2.10

  cns_img    <- readPNG(USER_CNS)
  img_aspect <- ncol(cns_img) / nrow(cns_img)
  img_ymin   <- 0.48
  img_ymax   <- 4.48
  img_h      <- img_ymax - img_ymin
  img_w      <- img_h * img_aspect
  img_xmin   <- 1.70
  img_xmax   <- img_xmin + img_w

  px <- function(u) img_xmin + u * img_w
  py <- function(v) img_ymin + v * img_h

  sites_df <- data.frame(
    name  = c("Thalamus (n = 17)", "Pons (n = 24)", "Spinal cord (n = 2)"),
    tx    = c(px(0.515), px(0.505), px(0.598)),
    ty    = c(py(0.685), py(0.520), py(0.175)),
    lx    = c(1.56,      1.56,      1.56),
    ly    = c(py(0.720), py(0.520), py(0.175)),
    r_out = c(0.18,      0.22,      0.12),
    stringsAsFactors = FALSE
  )

  halo_polys <- do.call(rbind, lapply(seq_len(nrow(sites_df)), function(i) {
    d <- make_circle(sites_df$tx[i], sites_df$ty[i], sites_df$r_out[i]); d$id <- i; d
  }))
  core_polys <- do.call(rbind, lapply(seq_len(nrow(sites_df)), function(i) {
    d <- make_circle(sites_df$tx[i], sites_df$ty[i], 0.055); d$id <- i; d
  }))

  main_panel <- make_round_rect(5.50, 17.65, 0.48, 4.52, r = 0.28)

  # Monitor icon
  mon_frame  <- make_round_rect(9.40, 11.50, 2.32, 3.68, r = 0.09)
  mon_screen <- make_round_rect(9.51, 11.39, 2.44, 3.57, r = 0.05)
  mon_stand  <- data.frame(x = c(10.27, 10.63, 10.70, 10.20), y = c(2.32, 2.32, 2.04, 2.04))
  mon_base   <- make_round_rect(9.97, 10.93, 1.96, 2.06, r = 0.04)

  scr_hm <- expand.grid(col = 0:3, row = 0:2) %>%
    mutate(
      xmin = 9.65 + col * 0.165, xmax = 9.79 + col * 0.165,
      ymin = 2.66 + row * 0.22,  ymax = 2.84 + row * 0.22,
      fill = c(
        "#E5EAF0", "#E5EAF0", K_DEEP_BLUE, K_BLUE,
        "#E5EAF0", K_SAND,    "#EFE0C0",   "#E5EAF0",
        K_CORAL,   K_BLUSH,   "#E5EAF0",   "#E5EAF0"
      )
    )
  x_c <- seq(-1, 1, length.out = 30)
  scr_c1 <- data.frame(x = 10.47 + (x_c + 1) * 0.40, y = 2.66 + dnorm(x_c, -0.28, 0.36) * 0.62)
  scr_c2 <- data.frame(x = 10.47 + (x_c + 1) * 0.40, y = 2.66 + dnorm(x_c,  0.22, 0.36) * 0.62)

  # Assay icons in Karimi palette
  plate_box <- make_round_rect(13.25, 14.17, 3.42, 4.10, r = 0.08)
  plate_wells <- expand.grid(c = 0:5, r = 0:3) %>%
    mutate(
      x = 13.36 + c * 0.140, y = 3.53 + r * 0.155,
      col = rep(c(K_DEEP_BLUE, K_BLUE, K_SAND, K_CORAL, K_BLUSH, K_PLUM), 4)
    )

  cell_specs <- data.frame(
    cx = c(13.43, 13.77, 14.01, 13.50, 13.83),
    cy = c(2.74,  2.82,  2.54,  2.36,  2.38),
    r  = c(0.145, 0.135, 0.130, 0.135, 0.140),
    col = c(K_BLUE, K_DEEP_BLUE, K_CORAL, K_PLUM, K_BERRY)
  )
  cells_outer <- do.call(rbind, lapply(seq_len(nrow(cell_specs)), function(i) {
    d <- make_circle(cell_specs$cx[i], cell_specs$cy[i], cell_specs$r[i]); d$id <- i; d$col <- cell_specs$col[i]; d
  }))
  cells_nuc <- do.call(rbind, lapply(seq_len(nrow(cell_specs)), function(i) {
    d <- make_circle(cell_specs$cx[i], cell_specs$cy[i], cell_specs$r[i] * 0.44); d$id <- i; d$col <- cell_specs$col[i]; d
  }))

  vis_outline <- make_circle(13.71, 1.38, 0.46)
  vis_grid <- expand.grid(c = -3:3, r = -3:3) %>%
    mutate(
      x = 13.71 + (c + ifelse(r %% 2 != 0, 0.5, 0)) * 0.130,
      y = 1.38  + r * 0.114,
      dist = sqrt((x - 13.71)^2 + (y - 1.38)^2)
    ) %>%
    filter(dist <= 0.41) %>%
    mutate(
      col = case_when(
        (x - 13.71) < -0.06 & (y - 1.38) > -0.05 ~ K_DEEP_BLUE,
        (x - 13.71) >  0.05 & (y - 1.38) <  0.08 ~ K_CORAL,
        (y - 13.71 + 12.33) > 0.14               ~ K_BLUE,
        TRUE                                     ~ K_SAND
      )
    )

  cv_cns_top <- make_curve(4.87, 2.86, 5.47, 3.45)
  cv_cns_bot <- make_curve(4.87, 2.18, 5.47, 1.70)
  cv_s2_v1   <- make_curve(11.80, 2.62, 13.00, 3.76)
  cv_s2_v2   <- make_curve(11.80, 2.62, 13.00, 2.58)
  cv_s2_v3   <- make_curve(11.80, 2.62, 13.00, 1.38)

  p <- ggplot() +
    annotation_raster(cns_img, xmin = img_xmin, xmax = img_xmax, ymin = img_ymin, ymax = img_ymax, interpolate = TRUE) +
    geom_polygon(data = halo_polys, aes(x, y, group = id), fill = COL_TUMOR, alpha = 0.34, color = NA) +
    geom_polygon(data = core_polys, aes(x, y, group = id), fill = COL_TUMOR, alpha = 0.92, color = "white", linewidth = 0.25) +
    geom_segment(data = sites_df, aes(x = lx + 0.06, xend = tx - 0.08, y = ly, yend = ty),
                 color = COL_TUMOR, linewidth = 0.42, alpha = 0.85) +
    geom_text(data = sites_df, aes(x = lx, y = ly, label = name),
              hjust = 1, size = 2.35, color = COL_INK, fontface = "bold") +
    annotate("text", x = 3.30, y = 4.86, label = "Midline H3 K27M DMG", size = 2.75, fontface = "bold", color = COL_INK) +

    geom_path(data = cv_cns_top, aes(x, y), color = K_BLUE,  linewidth = 0.70, arrow = arrow(length = unit(0.11, "cm"), type = "closed")) +
    geom_path(data = cv_cns_bot, aes(x, y), color = K_BERRY, linewidth = 0.70, arrow = arrow(length = unit(0.11, "cm"), type = "closed")) +

    geom_polygon(data = main_panel, aes(x, y), fill = COL_PANEL, color = COL_BORDER, linewidth = 0.58) +
    annotate("text", x = 11.58, y = 4.86, label = "Secondary reanalysis of 5 public GEO cohorts (82,065 cells/nuclei · 1,649 spatial spots)",
             size = 2.75, fontface = "bold", color = COL_INK)

  p <- add_person_group(p, cx = 7.05, cy = 3.55, s = 1.04, col_front = K_BLUE,  col_back = "#9EC4E4")
  p <- add_person_group(p, cx = 7.05, cy = 1.85, s = 1.04, col_front = K_BERRY, col_back = K_BLUSH)

  p +
    annotate("text", x = 7.05, y = 2.98, label = "GSE184357", size = SZ_MAIN, fontface = "bold", color = COL_INK) +
    annotate("text", x = 7.05, y = 2.66, label = "43 specimens · 9,248 cells", size = SZ_SUB, color = COL_MUTED) +
    annotate("text", x = 7.05, y = 1.28, label = "GSE102130", size = SZ_MAIN, fontface = "bold", color = COL_INK) +
    annotate("text", x = 7.05, y = 0.96, label = "6 shared · 2,449 reused", size = SZ_SUB, color = K_BERRY, fontface = "bold") +

    annotate("segment", x = 8.37, xend = 9.10, y = 2.62, yend = 2.62,
             color = COL_INK, linewidth = 0.72, arrow = arrow(length = unit(0.12, "cm"), type = "closed")) +

    geom_polygon(data = mon_stand,  aes(x, y), fill = "#94A3B8", color = NA) +
    geom_polygon(data = mon_base,   aes(x, y), fill = "#64748B", color = NA) +
    geom_polygon(data = mon_frame,  aes(x, y), fill = "#273449", color = NA) +
    geom_polygon(data = mon_screen, aes(x, y), fill = "white",   color = NA) +
    geom_rect(data = scr_hm, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill), color = "white", linewidth = 0.2) +
    geom_line(data = scr_c1, aes(x, y), color = K_BERRY,     linewidth = 0.65, linetype = "dashed") +
    geom_line(data = scr_c2, aes(x, y), color = K_DEEP_BLUE, linewidth = 0.75) +
    annotate("text", x = 10.45, y = 1.62, label = "Provenance & scale audit", size = SZ_MAIN, fontface = "bold", color = COL_INK) +
    annotate("text", x = 10.45, y = 1.28, label = "60-gene lock · 5 methods", size = SZ_SUB, color = COL_MUTED) +
    annotate("text", x = 10.45, y = 0.96, label = "Tumor-level holdout", size = SZ_SUB, color = COL_MUTED) +

    geom_path(data = cv_s2_v1, aes(x, y), color = COL_INK, linewidth = 0.65, arrow = arrow(length = unit(0.11, "cm"), type = "closed")) +
    geom_path(data = cv_s2_v2, aes(x, y), color = COL_INK, linewidth = 0.65, arrow = arrow(length = unit(0.11, "cm"), type = "closed")) +
    geom_path(data = cv_s2_v3, aes(x, y), color = COL_INK, linewidth = 0.65, arrow = arrow(length = unit(0.11, "cm"), type = "closed")) +

    geom_polygon(data = plate_box, aes(x, y), fill = "white", color = "#475569", linewidth = 0.55) +
    geom_point(data = plate_wells, aes(x, y, color = col), size = 1.25, shape = 16) +
    annotate("text", x = 14.43, y = 3.92, label = "Smart-seq2 (GSE227983)", hjust = 0, size = SZ_MAIN, fontface = "bold", color = COL_INK) +
    annotate("text", x = 14.43, y = 3.58, label = "8 tumors · scale harmonization", hjust = 0, size = SZ_SUB, color = COL_MUTED) +

    geom_polygon(data = cells_outer, aes(x, y, group = id, color = col), fill = "white", linewidth = 0.65) +
    geom_polygon(data = cells_nuc,   aes(x, y, group = id, fill = col), color = NA) +
    annotate("text", x = 14.43, y = 2.74, label = "10x sc/snRNA (GSE210567)", hjust = 0, size = SZ_MAIN, fontface = "bold", color = COL_INK) +
    annotate("text", x = 14.43, y = 2.40, label = "17 tumors · cross-platform transfer", hjust = 0, size = SZ_SUB, color = COL_MUTED) +

    geom_polygon(data = vis_outline, aes(x, y), fill = "white", color = "#94A3B8", linewidth = 0.45) +
    geom_point(data = vis_grid, aes(x, y, color = col), size = 1.30, shape = 16) +
    annotate("text", x = 14.43, y = 1.54, label = "Visium (GSE268577)", hjust = 0, size = SZ_MAIN, fontface = "bold", color = COL_INK) +
    annotate("text", x = 14.43, y = 1.20, label = "3 sections · spatial niches", hjust = 0, size = SZ_SUB, color = COL_MUTED) +

    scale_fill_identity() +
    scale_color_identity() +
    coord_fixed(ratio = 1, xlim = c(-0.35, 17.90), ylim = c(0.18, 5.15), clip = "off") +
    labs(title = "Study design and multi-cohort DMG provenance framework") +
    base_theme +
    theme(
      axis.text = element_blank(),
      axis.title = element_blank(),
      plot.title = element_text(margin = margin(l = 14, b = 4)),
      plot.margin = margin(2, 4, 2, 4)
    )
}

# ==============================================================================
# PANEL B: Specimen-level clinical & state matrix (GSE184357, n = 43)
# ==============================================================================
make_panel_b <- function() {
  df <- read.delim(file.path(DATA_DIR, "fig1b_sample_matrix.tsv"), stringsAsFactors = FALSE) %>%
    mutate(
      location     = factor(location, levels = c("pontine", "thalamic", "spinal"), labels = c("Pons", "Thalamus", "Spinal")),
      age          = factor(age, levels = c("pediatric", "adult"), labels = c("Pediatric", "Adult")),
      preparation  = factor(preparation, levels = c("frozen", "fresh"), labels = c("Frozen nuclei", "Fresh cells")),
      donor_reused = factor(donor_reused, levels = c("Yes", "No")),
      opc_frac     = OPC / total_cells
    ) %>%
    arrange(location, donor_reused, preparation, desc(opc_frac)) %>%
    mutate(sample_id = factor(sample, levels = sample))

  tracks <- df %>%
    select(sample_id, location, age, preparation, donor_reused) %>%
    pivot_longer(-sample_id, names_to = "track", values_to = "val") %>%
    mutate(
      track = factor(track,
                     levels = c("donor_reused", "preparation", "age", "location"),
                     labels = c("Donor reuse", "Preparation", "Age group", "Anatomical site"))
    )

  track_cols <- c(
    "Pons" = K_DEEP_BLUE, "Thalamus" = K_BLUE, "Spinal" = K_CORAL,
    "Pediatric" = K_SAND, "Adult" = K_PLUM,
    "Fresh cells" = K_BLUSH, "Frozen nuclei" = "#7D95B0",
    "Yes" = K_BERRY, "No" = "#EDF1F6"
  )

  p_top <- ggplot(tracks, aes(x = sample_id, y = track, fill = val)) +
    geom_tile(color = "white", linewidth = 0.35) +
    scale_fill_manual(values = track_cols, guide = "none") +
    labs(title = "Specimen-level clinical annotation and malignant state composition (GSE184357, n = 43 specimens)") +
    base_theme +
    theme(
      axis.title = element_blank(),
      axis.text.x = element_blank(),
      axis.text.y = element_text(size = 7.2, face = "bold", color = COL_INK),
      plot.margin = margin(2, 6, 0, 6)
    )

  comp <- df %>%
    select(sample_id, AC, OC, OPC, Other) %>%
    pivot_longer(-sample_id, names_to = "state", values_to = "n") %>%
    group_by(sample_id) %>%
    mutate(prop = n / sum(n)) %>%
    ungroup() %>%
    mutate(state = factor(state, levels = c("Other", "OPC", "OC", "AC")))

  p_bar <- ggplot(comp, aes(x = sample_id, y = prop, fill = state)) +
    geom_col(width = 0.84, color = "white", linewidth = 0.16) +
    scale_fill_manual(
      values = c("AC" = K_CORAL, "OC" = K_SAND, "OPC" = K_DEEP_BLUE, "Other" = COL_OTHER),
      breaks = c("AC", "OC", "OPC", "Other"),
      name = "State"
    ) +
    scale_y_continuous(labels = percent_format(accuracy = 1), breaks = c(0, 0.5, 1), expand = c(0, 0)) +
    labs(x = "GSE184357 specimens (ordered by anatomical site, reuse status, preparation, and OPC fraction)", y = "Cell fraction") +
    base_theme +
    theme(
      axis.text.x = element_text(angle = 55, hjust = 1, vjust = 1, size = 5.8, color = COL_MUTED),
      axis.title.x = element_text(size = 7.5, margin = margin(t = 2)),
      axis.title.y = element_text(size = 7.6),
      legend.position = "right",
      legend.margin = margin(l = 2),
      plot.margin = margin(1, 6, 2, 6)
    )

  key_df <- data.frame(
    x      = c(0.0, 0.92, 2.15, 3.20, 4.42, 5.42, 6.78, 8.38, 10.05),
    label  = c("Pons", "Thalamus", "Spinal", "Pediatric", "Adult", "Fresh cells", "Frozen nuclei", "Reused (n=6)", "Unique"),
    col    = c(K_DEEP_BLUE, K_BLUE, K_CORAL, K_SAND, K_PLUM, K_BLUSH, "#7D95B0", K_BERRY, "#EDF1F6"),
    border = c(rep(NA, 8), "#CBD5E1"),
    stringsAsFactors = FALSE
  )
  p_key <- ggplot(key_df) +
    geom_rect(aes(xmin = x, xmax = x + 0.19, ymin = 0.2, ymax = 0.8, fill = col, color = border), linewidth = 0.3) +
    geom_text(aes(x = x + 0.26, y = 0.5, label = label), hjust = 0, size = 2.25, color = COL_INK) +
    scale_fill_identity() +
    scale_color_identity() +
    coord_cartesian(xlim = c(-0.05, 11.15), ylim = c(0, 1), clip = "off") +
    theme_void() +
    theme(plot.margin = margin(0, 6, 2, 20))

  (p_top / p_bar / p_key) + plot_layout(heights = c(0.85, 1.65, 0.28))
}

# ==============================================================================
# PANEL C: Dual-column Alluvial provenance flow (Karimi Berry vs Deep Blue)
# ==============================================================================
bezier_ribbon <- function(y0_bot, y0_top, y1_bot, y1_top, x0 = 0.22, x1 = 0.78, n = 50) {
  t <- seq(0, 1, length.out = n)
  cx0 <- x0 + (x1 - x0) * 0.45
  cx1 <- x0 + (x1 - x0) * 0.55
  bx <- (1 - t)^3 * x0 + 3 * (1 - t)^2 * t * cx0 + 3 * (1 - t) * t^2 * cx1 + t^3 * x1
  y_top <- (1 - t)^3 * y0_top + 3 * (1 - t)^2 * t * y0_top + 3 * (1 - t) * t^2 * y1_top + t^3 * y1_top
  y_bot <- (1 - t)^3 * y0_bot + 3 * (1 - t)^2 * t * y0_bot + 3 * (1 - t) * t^2 * y1_bot + t^3 * y1_bot
  data.frame(x = c(bx, rev(bx)), y = c(y_top, rev(y_bot)))
}

make_panel_c <- function() {
  df <- read.delim(file.path(DATA_DIR, "fig1c_alluvial_reuse.tsv"), stringsAsFactors = FALSE) %>%
    arrange(desc(shared_cells))

  gap <- 90
  df <- df %>%
    mutate(
      y_top = cumsum(shared_cells + gap) - gap,
      y_bot = y_top - shared_cells,
      fill_col = ifelse(renamed, K_BERRY, K_DEEP_BLUE)
    )
  max_y <- max(df$y_top)
  df <- df %>%
    mutate(
      y_top_f = max_y - y_bot,
      y_bot_f = max_y - y_top,
      y_mid_f = (y_top_f + y_bot_f) / 2
    )

  ribbons <- do.call(rbind, lapply(seq_len(nrow(df)), function(i) {
    r <- bezier_ribbon(df$y_bot_f[i], df$y_top_f[i], df$y_bot_f[i], df$y_top_f[i], x0 = 0.22, x1 = 0.78)
    r$group <- df$reference_sample[i]
    r$fill_col <- df$fill_col[i]
    r
  }))

  ggplot() +
    geom_polygon(data = ribbons, aes(x = x, y = y, group = group, fill = fill_col), alpha = 0.25, color = NA) +
    geom_rect(data = df, aes(xmin = 0.14, xmax = 0.22, ymin = y_bot_f, ymax = y_top_f, fill = fill_col), color = "white", linewidth = 0.3) +
    geom_rect(data = df, aes(xmin = 0.78, xmax = 0.86, ymin = y_bot_f, ymax = y_top_f, fill = fill_col), color = "white", linewidth = 0.3) +
    scale_fill_identity() +
    geom_text(data = df, aes(x = 0.11, y = y_mid_f, label = earlier_sample, color = fill_col),
              hjust = 1, size = 2.55, fontface = "bold") +
    geom_text(data = df, aes(x = 0.89, y = y_mid_f, label = reference_sample, color = fill_col),
              hjust = 0, size = 2.55, fontface = "bold") +
    scale_color_identity() +
    geom_text(data = df, aes(x = 0.50, y = y_mid_f,
                             label = sprintf("%d cells (r = %.3f)", shared_cells, median_pearson)),
              size = 2.3, color = COL_INK) +
    annotate("text", x = 0.16, y = max_y + 230, label = "GSE102130\n(2018)", size = 2.5, fontface = "bold", color = COL_INK, lineheight = 1.05) +
    annotate("text", x = 0.50, y = max_y + 230, label = "n = 2,449\n(1,906 3-state)", size = 2.25, color = COL_MUTED, lineheight = 1.05) +
    annotate("text", x = 0.84, y = max_y + 230, label = "GSE184357\n(2022)", size = 2.5, fontface = "bold", color = COL_INK, lineheight = 1.05) +
    annotate("rect", xmin = -0.02, xmax = 0.04, ymin = -310, ymax = -180, fill = K_BERRY) +
    annotate("text", x = 0.06, y = -245, label = "Renamed alias (3 donors)", hjust = 0, size = 2.25, color = K_BERRY, fontface = "bold") +
    annotate("rect", xmin = 0.56, xmax = 0.62, ymin = -310, ymax = -180, fill = K_DEEP_BLUE) +
    annotate("text", x = 0.64, y = -245, label = "Retained ID (3 donors)", hjust = 0, size = 2.25, color = K_DEEP_BLUE, fontface = "bold") +
    coord_cartesian(xlim = c(-0.14, 1.14), ylim = c(-360, max_y + 390), clip = "off") +
    labs(title = "Cell-level provenance crosswalk") +
    base_theme +
    theme(
      axis.text = element_blank(),
      axis.title = element_blank(),
      plot.title = element_text(margin = margin(l = 14, b = 4)),
      plot.margin = margin(4, 10, 4, 6)
    )
}

# ==============================================================================
# PANEL D: Data leakage schematic + paired optimism forest plot (Karimi palette)
# ==============================================================================
make_panel_d <- function() {
  donor_cols <- c("D1" = K_DEEP_BLUE, "D2" = K_CORAL, "D3" = K_SAND, "D4" = K_PLUM)

  rand_pts <- data.frame(
    x = c(0.18, 0.30, 0.42, 0.54, 0.24, 0.36, 0.48, 0.60,   1.02, 1.14, 1.26, 1.38),
    y = c(1.62, 1.62, 1.62, 1.62, 1.36, 1.36, 1.36, 1.36,   1.62, 1.62, 1.36, 1.36),
    donor = c("D1","D2","D3","D4","D2","D3","D1","D4",      "D1","D2","D3","D4")
  )
  hold_pts <- data.frame(
    x = c(0.18, 0.30, 0.42, 0.54, 0.24, 0.36, 0.48, 0.60,   1.02, 1.14, 1.26, 1.38),
    y = c(0.62, 0.62, 0.62, 0.62, 0.36, 0.36, 0.36, 0.36,   0.62, 0.62, 0.36, 0.36),
    donor = c("D1","D1","D2","D2","D3","D3","D1","D2",      "D4","D4","D4","D4")
  )

  p_schem <- ggplot() +
    annotate("rect", xmin = 0.08, xmax = 0.72, ymin = 1.22, ymax = 1.78, fill = "#F8FAFC", color = "#CBD5E1", linewidth = 0.4) +
    annotate("rect", xmin = 0.90, xmax = 1.50, ymin = 1.22, ymax = 1.78, fill = "#FDF2F5", color = K_BERRY, linewidth = 0.48, linetype = "dashed") +
    annotate("text", x = 0.08, y = 1.91, label = "Random cell split (same donors in both splits)", hjust = 0, size = 2.35, fontface = "bold", color = K_BERRY) +
    annotate("text", x = 0.40, y = 1.10, label = "Train", size = 2.15, color = COL_MUTED) +
    annotate("text", x = 1.20, y = 1.10, label = "Test (shared donors)", size = 2.15, color = K_BERRY) +
    annotate("rect", xmin = 0.08, xmax = 0.72, ymin = 0.22, ymax = 0.78, fill = "#F8FAFC", color = "#CBD5E1", linewidth = 0.4) +
    annotate("rect", xmin = 0.90, xmax = 1.50, ymin = 0.22, ymax = 0.78, fill = "#EFF5FB", color = K_DEEP_BLUE, linewidth = 0.48) +
    annotate("text", x = 0.08, y = 0.91, label = "Tumor-level holdout (independent donors)", hjust = 0, size = 2.35, fontface = "bold", color = K_DEEP_BLUE) +
    annotate("text", x = 0.40, y = 0.10, label = "Train", size = 2.15, color = COL_MUTED) +
    annotate("text", x = 1.20, y = 0.10, label = "Test (unseen donor)", size = 2.15, color = K_DEEP_BLUE) +
    geom_point(data = rand_pts, aes(x, y, fill = donor), shape = 21, size = 2.7, color = "white", stroke = 0.35) +
    geom_point(data = hold_pts, aes(x, y, fill = donor), shape = 21, size = 2.7, color = "white", stroke = 0.35) +
    scale_fill_manual(values = donor_cols, guide = "none") +
    coord_cartesian(xlim = c(0.02, 1.56), ylim = c(0.00, 2.06), clip = "off") +
    labs(title = "Evaluation optimism from replicate overlap") +
    base_theme +
    theme(axis.text = element_blank(), axis.title = element_blank(), plot.margin = margin(4, 6, 0, 10))

  eff <- read.delim(file.path(DATA_DIR, "fig1d_leakage_effects.tsv"), stringsAsFactors = FALSE) %>%
    mutate(
      label = c("Random cell split\nvs tumor holdout\n(35 groups)", "Matched donors\nretained vs excluded\n(6 donors)"),
      label = factor(label, levels = rev(label)),
      col   = c(K_DEEP_BLUE, K_BERRY),
      txt   = sprintf("+%.3f [%.3f, %.3f]", delta_macro_f1, lower_95, upper_95)
    )

  p_forest <- ggplot(eff, aes(x = delta_macro_f1, y = label, color = col)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#9CA3AF", linewidth = 0.45) +
    geom_errorbar(aes(xmin = lower_95, xmax = upper_95), width = 0.16, linewidth = 0.9, orientation = "y") +
    geom_point(size = 3.0) +
    geom_text(aes(x = upper_95 + 0.004, label = txt), hjust = 0, size = 2.25, color = COL_INK) +
    scale_color_identity() +
    scale_x_continuous(breaks = c(0, 0.02, 0.04, 0.06, 0.08)) +
    coord_cartesian(xlim = c(-0.005, 0.132), clip = "off") +
    labs(x = "Paired macro F1 inflation (Δ, 95% group bootstrap CI)", y = NULL) +
    base_theme +
    theme(
      panel.grid.major.x = element_line(color = COL_GRID, linewidth = 0.4),
      axis.line.x = element_line(color = COL_INK, linewidth = 0.45),
      axis.text.y = element_text(size = 7.1, color = COL_INK, lineheight = 1.05),
      axis.title.x = element_text(size = 7.4, margin = margin(t = 3)),
      plot.margin = margin(2, 10, 4, 10)
    )

  (p_schem / p_forest) + plot_layout(heights = c(1.15, 1.0))
}

# ==============================================================================
# ASSEMBLE CLEAN 4-PANEL FIGURE 1 (a / b / (c | d))
# ==============================================================================
pa <- make_panel_a()
pb <- make_panel_b()
pc <- make_panel_c()
pd <- make_panel_d()

mid_row <- (free(pc) | free(pd)) + plot_layout(widths = c(1.02, 1.08))

fig1 <- (free(pa) / pb / mid_row) +
  plot_layout(heights = c(1.25, 1.15, 1.25)) +
  plot_annotation(
    tag_levels = list(c("A", "B", "", "", "C", "D", "")),
    theme = theme(
      plot.background = element_rect(fill = "white", color = NA),
      plot.margin = margin(8, 8, 8, 8)
    )
  ) &
  theme(
    plot.tag = element_text(size = 11.5, face = "bold", color = COL_INK),
    plot.tag.position = c(0, 1)
  )

dir.create(OUT_STUDY, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT_SUBM, showWarnings = FALSE, recursive = TRUE)

ggsave(file.path(OUT_STUDY, "Fig1_Nature_Karimi.pdf"), fig1, width = 9.4, height = 9.6, units = "in", device = cairo_pdf)
ggsave(file.path(OUT_STUDY, "Fig1_Nature_Karimi.png"), fig1, width = 9.4, height = 9.6, units = "in", dpi = 300, bg = "white")
ggsave(file.path(OUT_SUBM,  "Fig1_Nature_Karimi.pdf"), fig1, width = 9.4, height = 9.6, units = "in", device = cairo_pdf)
ggsave(file.path(OUT_SUBM,  "Fig1_Nature_Karimi.png"), fig1, width = 9.4, height = 9.6, units = "in", dpi = 300, bg = "white")

cat("Successfully rendered final 4-panel Figure 1 with Karimi Nature 2023 palette!\n")
