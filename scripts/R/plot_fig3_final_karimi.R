dir.create("figures_out", showWarnings = FALSE, recursive = TRUE)
#!/usr/bin/env Rscript
# ==============================================================================
# Redesigned Figure 3 — Cross-Platform Smart-seq2 to 10x Genomics Transfer
# Unified Nature 2023 (Karimi et al.) Palette & Uniform Typography (Figs. 1-2)
#
# Panels ((a | b) / c / d):
#   a (Top-left):     Compact vibrant Karimi blush-coral-berry-plum 10x 3x3
#                     confusion matrix (n = 41,927 strict cells)
#   b (Top-right):    Vertical stratified subgroup point-interval chart
#                     (Overall / Assay / Histone / Anatomical site)
#   c (Middle wide):  Within-tumor 3x3 marker panel enrichment (n = 15/11/15)
#   d (Bottom wide):  17-tumor GSE210567 mapped state composition with
#                     integrated Site / Histone / Assay tracks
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

# ---- Nature 2023 (Karimi et al.) Palette (identical to Figs. 1 & 2) ----------
K_DEEP_BLUE <- "#0F539C"  # OPC-like / Pons / Primary strict
K_BLUE      <- "#1E76B5"  # Thalamus / Nuclei / Secondary blue
K_SAND      <- "#E1C99B"  # OC-like fill / H3.1/2
K_SAND_LINE <- "#C49A3A"  # Legible gold text/points on white
K_BLUSH     <- "#F7C7B9"  # Heatmap low-mid / 10x Cells
K_CORAL     <- "#E07761"  # AC-like / Heatmap mid
K_BERRY     <- "#CE1357"  # Heatmap mid-high / Accent
K_PLUM      <- "#8A2060"  # H3.3 K27M / Heatmap high

COL_INK     <- "#1F2937"
COL_MUTED   <- "#5B6777"
COL_GRID    <- "#E5E7EB"

# ---- Unified Typography (identical to Figs. 1 & 2) ---------------------------
base_theme <- theme_minimal(base_size = 8.5, base_family = "sans") +
  theme(
    text            = element_text(color = COL_INK, family = "sans"),
    axis.text       = element_text(color = COL_INK, size = 7.5),
    axis.title      = element_text(color = COL_INK, size = 8.0),
    plot.title      = element_text(color = COL_INK, size = 9.2, face = "bold", hjust = 0, margin = margin(b = 6)),
    panel.grid      = element_blank(),
    legend.title    = element_text(size = 7.3, face = "bold", color = COL_INK),
    legend.text     = element_text(size = 7.1, color = COL_INK),
    legend.key.size = unit(0.28, "cm"),
    plot.margin     = margin(6, 10, 6, 8)
  )

# Read real tables
j_cm   <- read.delim(file.path(RESULTS, "jessa_confusion.tsv"), stringsAsFactors = FALSE)
j_val  <- read.delim(file.path(RESULTS, "jessa_validation.tsv"), stringsAsFactors = FALSE)
boot_b <- read.delim(file.path(RESULTS, "fig3b_bootstrap_dists.tsv"), stringsAsFactors = FALSE)
j_con  <- read.delim(file.path(RESULTS, "jessa_program_contrasts.tsv"), stringsAsFactors = FALSE)
j_sum  <- read.delim(file.path(RESULTS, "jessa_program_summary.tsv"), stringsAsFactors = FALSE)
j_aud  <- read.delim(file.path(RESULTS, "jessa_sample_audit.tsv"), stringsAsFactors = FALSE)
j_lbl  <- read.delim(file.path(RESULTS, "jessa_label_counts.tsv"), stringsAsFactors = FALSE)

# ==============================================================================
# PANEL A: Vibrant Karimi Blush -> Coral -> Berry -> Plum 10x 3x3 Heatmap
# ==============================================================================
make_panel_a <- function() {
  cm <- j_cm %>%
    filter(evaluation == "strict") %>%
    group_by(true_state) %>%
    mutate(total = sum(cells), pct = cells / total * 100) %>%
    ungroup() %>%
    mutate(
      true_f  = factor(true_state, levels = c("OPC", "OC", "AC")),
      pred_f  = factor(prediction, levels = c("AC", "OC", "OPC")),
      lbl     = sprintf("%.1f%%\n(%s)", pct, comma(cells)),
      txt_col = ifelse(pct > 48, "white", COL_INK)
    )

  y_labs <- c(
    "AC"  = "Astrocytes\n(9,337)",
    "OC"  = "Oligodend.\n(6,358)",
    "OPC" = "OPC\n(26,232)"
  )

  # Highlight tile for the OPC -> OC boundary shift (31.6%)
  hi_tile <- cm %>% filter(true_state == "OPC", prediction == "OC")

  ggplot(cm, aes(x = pred_f, y = true_f, fill = pct)) +
    geom_tile(color = "white", linewidth = 2.0) +
    geom_tile(data = hi_tile, aes(x = pred_f, y = true_f),
              fill = NA, color = K_DEEP_BLUE, linewidth = 1.05, linetype = "dashed",
              width = 0.94, height = 0.94) +
    geom_text(aes(label = lbl, color = txt_col,
                  fontface = ifelse(true_state == prediction | (true_state == "OPC" & prediction == "OC"), "bold", "plain")),
              size = 2.55, lineheight = 1.08) +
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
      title = "10x strict confusion (n = 41,927 cells)",
      x = "Reference classifier prediction",
      y = "Published 10x author label"
    ) +
    base_theme +
    theme(
      axis.text.x       = element_text(size = 7.6, face = "bold", color = c(K_CORAL, K_SAND_LINE, K_DEEP_BLUE), margin = margin(t = 4)),
      axis.text.y       = element_text(size = 7.4, face = "bold", color = c(K_DEEP_BLUE, K_SAND_LINE, K_CORAL), margin = margin(r = 4)),
      panel.border      = element_rect(color = "#D8C8CE", fill = NA, linewidth = 0.55),
      legend.position   = "right",
      legend.key.height = unit(0.80, "cm"),
      legend.key.width  = unit(0.26, "cm"),
      legend.margin     = margin(l = 2)
    )
}

# ==============================================================================
# PANEL B: Paired Group-Bootstrap Violin + Overall 95% CI Stability Band
# Matches Figure 2a violin aesthetic with 4 paired clinical & assay strata
# ==============================================================================
make_panel_b <- function() {
  specs <- list(
    list(key = "strict",      grp = "Overall\n(17 tumors)", slot = "A", sub = "Strict",   col = K_DEEP_BLUE),
    list(key = "cycling_opc", grp = "Overall\n(17 tumors)", slot = "B", sub = "+Cycling", col = K_BLUE),
    list(key = "nuclei",      grp = "Assay\n(13 vs 4)",     slot = "A", sub = "Nuclei",   col = "#5B6777"),
    list(key = "cells",       grp = "Assay\n(13 vs 4)",     slot = "B", sub = "Cells",    col = K_CORAL),
    list(key = "H3.3",        grp = "Histone\n(10 vs 7)",   slot = "A", sub = "H3.3",     col = K_PLUM),
    list(key = "H3.1/2",      grp = "Histone\n(10 vs 7)",   slot = "B", sub = "H3.1/2",   col = K_SAND_LINE),
    list(key = "pons",        grp = "Site\n(13 vs 4)",      slot = "A", sub = "Pons",     col = K_DEEP_BLUE),
    list(key = "thalamus",    grp = "Site\n(13 vs 4)",      slot = "B", sub = "Thal.",    col = K_BERRY)
  )

  df_b <- do.call(rbind, lapply(specs, function(s) {
    r <- j_val[j_val$evaluation == s$key, ][1, ]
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

  grp_levels <- c("Overall\n(17 tumors)", "Assay\n(13 vs 4)", "Histone\n(10 vs 7)", "Site\n(13 vs 4)")
  df_b$grp  <- factor(df_b$grp, levels = grp_levels)
  df_b$gidx <- as.numeric(df_b$grp)
  df_b$xnum <- df_b$gidx + ifelse(df_b$slot == "A", -0.20, 0.20)

  boot_plot <- boot_b %>%
    inner_join(df_b %>% select(evaluation, xnum, col), by = "evaluation") %>%
    group_by(evaluation) %>%
    filter(macro_f1 >= quantile(macro_f1, 0.01), macro_f1 <= quantile(macro_f1, 0.99)) %>%
    ungroup()

  v_tops <- boot_plot %>%
    group_by(evaluation) %>%
    summarise(vmax = max(macro_f1), .groups = "drop")
  df_b <- df_b %>%
    left_join(v_tops, by = "evaluation") %>%
    mutate(lbl_y = pmax(vmax, hi) + 0.012)

  ref_lo  <- 0.5664
  ref_hi  <- 0.6722
  ref_mid <- 0.6243

  ggplot() +
    # Horizontal shaded 95% CI stability band
    annotate("rect", xmin = 0.52, xmax = 4.48, ymin = ref_lo, ymax = ref_hi,
             fill = "#EEF3F9", alpha = 0.9) +
    geom_hline(yintercept = c(ref_lo, ref_hi), color = "#C5D4E6", linewidth = 0.38) +
    geom_hline(yintercept = ref_mid, color = K_DEEP_BLUE, linewidth = 0.5, linetype = "dashed") +
    geom_vline(xintercept = c(1.5, 2.5, 3.5), color = "#E5E7EB", linewidth = 0.45, linetype = "dashed") +
    # Paired bootstrap violins (matching Fig. 2a style; adjust=1.35 keeps n=4 strata smooth)
    geom_violin(
      data = boot_plot,
      aes(x = xnum, y = macro_f1, group = xnum, fill = col, color = col),
      width = 0.34, trim = TRUE, scale = "width", adjust = 1.35, alpha = 0.42, linewidth = 0.45
    ) +
    # Exact 95% group-bootstrap CI bar inside each violin
    geom_segment(
      data = df_b,
      aes(x = xnum, xend = xnum, y = lo, yend = hi),
      linewidth = 1.0, color = COL_INK, lineend = "round"
    ) +
    # Exact point estimate white dot inside each violin
    geom_point(
      data = df_b,
      aes(x = xnum, y = f1),
      shape = 21, size = 2.35, fill = "white", color = COL_INK, stroke = 0.85
    ) +
    # Exact F1 value above each violin
    geom_text(
      data = df_b,
      aes(x = xnum, y = lbl_y, label = sprintf("%.3f", f1)),
      size = 2.25, fontface = "bold", color = COL_INK, vjust = 0
    ) +
    # Aligned condition sub-labels near bottom
    geom_text(
      data = df_b,
      aes(x = xnum, y = 0.486, label = sub),
      size = 2.15, color = COL_MUTED, vjust = 0
    ) +
    annotate("text", x = 0.56, y = 0.746, label = "Shaded band: overall strict 95% CI (0.566–0.672)",
             hjust = 0, vjust = 0, size = 2.15, color = COL_MUTED, fontface = "italic") +
    scale_fill_identity() +
    scale_color_identity() +
    scale_x_continuous(breaks = 1:4, labels = grp_levels, expand = expansion(add = c(0.45, 0.45))) +
    scale_y_continuous(limits = c(0.47, 0.77), breaks = seq(0.50, 0.75, 0.05), expand = c(0, 0)) +
    labs(
      title = "Cross-platform transfer stability across clinical & assay strata",
      x = NULL,
      y = "Group-weighted macro F1 (bootstrap dist.)"
    ) +
    base_theme +
    theme(
      panel.grid.major.y = element_line(color = COL_GRID, linewidth = 0.35),
      axis.line          = element_line(color = COL_INK, linewidth = 0.45),
      axis.text.x        = element_text(size = 7.4, color = COL_INK, lineheight = 1.05, margin = margin(t = 4))
    )
}

# ==============================================================================
# PANEL C: Repeated-Measures Raincloud Plot (Half-Violin + Boxplot + Paired Lines)
# Inspired directly by user-liked BOX-4970D9919D & BOX-4BB5789A35
# ==============================================================================
make_panel_c <- function() {
  state_titles <- c(
    "AC"  = "10x Astrocytes (n = 15 tumors)",
    "OC"  = "10x Oligodendrocytes (n = 11 tumors)",
    "OPC" = "10x OPC (n = 15 tumors)"
  )
  prog_order  <- c("AC", "OC", "OPC")
  prog_labels <- c("AC" = "AC panel", "OC" = "OC panel", "OPC" = "OPC panel")
  prog_cols   <- c("AC" = K_CORAL, "OC" = K_SAND_LINE, "OPC" = K_DEEP_BLUE)

  df_pts <- j_con %>%
    mutate(
      auth_f = factor(author_state, levels = c("AC", "OC", "OPC"), labels = state_titles),
      prog_f = factor(marker_program, levels = prog_order, labels = prog_labels),
      xnum   = as.numeric(prog_f),
      col    = unname(prog_cols[marker_program])
    )

  # Deterministic small horizontal jitter for individual tumor points (left of boxplot)
  set.seed(207)
  df_pts <- df_pts %>%
    mutate(x_pt = xnum - 0.17 + runif(n(), -0.045, 0.045))

  # Compute smooth right-side half-violin density polygons per (auth_f, prog_f)
  v_list <- list()
  combos <- df_pts %>% distinct(auth_f, marker_program, xnum, col)
  for (i in seq_len(nrow(combos))) {
    sub <- df_pts %>% filter(auth_f == combos$auth_f[i], marker_program == combos$marker_program[i])
    vals <- sub$delta_mean_log_cpm
    dens <- density(vals, n = 128, adjust = 1.15, from = min(vals) - 0.25, to = max(vals) + 0.25)
    sc <- dens$y / max(dens$y) * 0.24
    v_list[[i]] <- data.frame(
      auth_f = combos$auth_f[i],
      grp_id = paste(combos$auth_f[i], combos$marker_program[i], sep = "__"),
      x      = c(combos$xnum[i] + 0.10, combos$xnum[i] + 0.10 + sc, combos$xnum[i] + 0.10),
      y      = c(dens$x[1], dens$x, dens$x[length(dens$x)]),
      col    = combos$col[i],
      stringsAsFactors = FALSE
    )
  }
  v_df <- do.call(rbind, v_list)
  v_df$auth_f <- factor(v_df$auth_f, levels = unname(state_titles))

  # Summary labels above each program
  df_sum <- j_sum %>%
    mutate(
      auth_f   = factor(author_state, levels = c("AC", "OC", "OPC"), labels = state_titles),
      prog_f   = factor(marker_program, levels = prog_order, labels = prog_labels),
      xnum     = as.numeric(prog_f),
      is_diag  = author_state == marker_program,
      stat_lbl = sprintf("%+.2f\n(%d/%d)", mean_delta, positive_groups, groups),
      txt_col  = ifelse(is_diag, unname(prog_cols[marker_program]), COL_MUTED)
    )

  # Subtle shaded vertical column on matched diagonal program
  diag_cols <- df_sum %>%
    filter(is_diag) %>%
    mutate(
      xmin = xnum - 0.38,
      xmax = xnum + 0.42,
      fill = c("AC" = "#FDF3F0", "OC" = "#FBF7EC", "OPC" = "#EFF4FA")[marker_program]
    )

  ggplot() +
    geom_rect(data = diag_cols, aes(xmin = xmin, xmax = xmax, ymin = -2.9, ymax = 5.10, fill = fill),
              color = NA) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.5) +
    # Repeated-measures pairing lines connecting the EXACT SAME tumor across AC -> OC -> OPC
    geom_line(
      data = df_pts %>% arrange(group, xnum),
      aes(x = x_pt, y = delta_mean_log_cpm, group = group),
      color = "#CBD5E1", linewidth = 0.35, alpha = 0.72
    ) +
    # Right-side half-violin density silhouette (BOX-4970D9919D style)
    geom_polygon(
      data = v_df,
      aes(x = x, y = y, group = grp_id, fill = col),
      alpha = 0.55, color = NA
    ) +
    # Slim crisp boxplot in center (BOX-4970D9919D style)
    geom_boxplot(
      data = df_pts,
      aes(x = xnum, y = delta_mean_log_cpm, group = xnum, fill = col),
      width = 0.11, outlier.shape = NA, alpha = 0.85, color = COL_INK, linewidth = 0.45
    ) +
    # Individual tumor points on the left
    geom_point(
      data = df_pts,
      aes(x = x_pt, y = delta_mean_log_cpm, fill = col),
      shape = 21, size = 1.75, color = "white", stroke = 0.35, alpha = 0.90
    ) +
    # Top summary labels (mean delta + positive tumors)
    geom_text(
      data = df_sum,
      aes(x = xnum, y = 5.02, label = stat_lbl, color = txt_col,
          fontface = ifelse(is_diag, "bold", "plain")),
      size = 2.25, lineheight = 0.95, vjust = 1
    ) +
    facet_wrap(~ auth_f, nrow = 1) +
    scale_color_identity() +
    scale_fill_identity() +
    scale_x_continuous(breaks = 1:3, labels = prog_labels, expand = expansion(add = c(0.45, 0.50))) +
    scale_y_continuous(limits = c(-2.9, 5.15), breaks = seq(-2, 4, 1), expand = c(0, 0)) +
    labs(
      title = "Within-tumor marker enrichment by published 10x cell state (repeated measures)",
      x = NULL,
      y = "Within-tumor Δ log-CPM\n(target minus others)"
    ) +
    base_theme +
    theme(
      panel.grid.major.y = element_line(color = COL_GRID, linewidth = 0.35),
      axis.line          = element_line(color = COL_INK, linewidth = 0.45),
      axis.text.x        = element_text(size = 7.6, face = "bold", color = c(K_CORAL, K_SAND_LINE, K_DEEP_BLUE), margin = margin(t = 4)),
      strip.text         = element_text(size = 8.0, face = "bold", color = COL_INK, margin = margin(b = 5)),
      panel.spacing      = unit(0.65, "cm")
    )
}

# ==============================================================================
# PANEL D: 17-Tumor GSE210567 Mapped Composition + Integrated Clinical Tracks
# ==============================================================================
make_panel_d <- function() {
  # Aggregate strict 3-state counts per tumor
  counts3 <- j_lbl %>%
    filter(author_label %in% c("Astrocytes", "Oligodendrocytes", "OPC")) %>%
    mutate(state = recode(author_label, "Astrocytes" = "AC", "Oligodendrocytes" = "OC", "OPC" = "OPC")) %>%
    left_join(j_aud %>% select(sample, group, location, histone, assay), by = "sample") %>%
    group_by(group, location, histone, assay, state) %>%
    summarise(n = sum(records), .groups = "drop") %>%
    group_by(group) %>%
    mutate(total = sum(n), prop = n / total * 100) %>%
    ungroup()

  # Clean deterministic ordering: Pons first then Thalamus; within Site by Histone (H3.3 then H3.1/2), then descending AC
  ord_df <- counts3 %>%
    select(group, location, histone, assay, state, prop) %>%
    pivot_wider(names_from = state, values_from = prop, values_fill = 0) %>%
    mutate(
      loc_clean = ifelse(grepl("Thal", location), "Thalamus", "Pons"),
      his_clean = ifelse(grepl("H3F3A", histone), "H3.3 K27M", "H3.1/2 K27M"),
      asy_clean = ifelse(grepl("Nuclei", assay), "10x Nuclei", "10x Cells")
    ) %>%
    arrange(loc_clean, his_clean, desc(AC))

  grp_ord <- ord_df$group
  counts3 <- counts3 %>%
    mutate(
      group = factor(group, levels = grp_ord),
      state = factor(state, levels = c("OPC", "OC", "AC"))
    )

  tracks <- ord_df %>%
    mutate(group = factor(group, levels = grp_ord)) %>%
    select(group, Site = loc_clean, Histone = his_clean, Assay = asy_clean) %>%
    pivot_longer(cols = c(Site, Histone, Assay), names_to = "track", values_to = "val") %>%
    mutate(
      y_pos = case_when(
        track == "Assay"   ~ 108,
        track == "Histone" ~ 118,
        track == "Site"    ~ 128
      )
    )

  fill_vals <- c(
    "AC"          = K_CORAL,
    "OC"          = K_SAND,
    "OPC"         = K_DEEP_BLUE,
    "Pons"        = K_DEEP_BLUE,
    "Thalamus"    = K_BLUE,
    "H3.3 K27M"   = K_PLUM,
    "H3.1/2 K27M" = K_BLUSH,
    "10x Nuclei"  = "#64748B",
    "10x Cells"   = K_BERRY
  )

  ggplot() +
    geom_col(data = counts3, aes(x = group, y = prop, fill = state),
             width = 0.74, color = "white", linewidth = 0.25) +
    geom_tile(data = tracks, aes(x = group, y = y_pos, fill = val),
              width = 0.76, height = 7.5, color = "white", linewidth = 0.65) +
    scale_fill_manual(
      values = fill_vals,
      breaks = c("AC", "OC", "OPC", "Pons", "Thalamus", "H3.3 K27M", "H3.1/2 K27M", "10x Nuclei", "10x Cells"),
      labels = c("AC / Astrocytes", "OC / Oligodend.", "OPC", "Pons", "Thalamus", "H3.3 K27M", "H3.1/2 K27M", "10x Nuclei", "10x Cells"),
      name   = NULL
    ) +
    scale_y_continuous(
      limits = c(0, 136),
      breaks = c(0, 25, 50, 75, 100, 108, 118, 128),
      labels = c("0", "25", "50", "75", "100", "Assay", "Histone", "Site"),
      expand = c(0, 0)
    ) +
    labs(
      title = "Per-tumor mapped malignant composition across 17 GSE210567 specimens",
      x = NULL,
      y = "Mapped cells (%)"
    ) +
    base_theme +
    theme(
      panel.grid.major.y = element_line(color = COL_GRID, linewidth = 0.35),
      axis.line          = element_line(color = COL_INK, linewidth = 0.45),
      axis.text.x        = element_text(size = 7.2, angle = 35, hjust = 1, color = COL_INK),
      axis.text.y        = element_text(size = 7.3, face = c(rep("plain", 5), rep("bold", 3)), color = COL_INK),
      legend.position    = "bottom",
      legend.margin      = margin(t = 2),
      legend.key.size    = unit(0.26, "cm"),
      legend.text        = element_text(size = 7.0)
    ) +
    guides(fill = guide_legend(nrow = 1, byrow = TRUE))
}

# ==============================================================================
# ASSEMBLE FULL FIGURE 3 ((a | b) / c / d)
# ==============================================================================
pa <- make_panel_a()
pb <- make_panel_b()
pc <- make_panel_c()
pd <- make_panel_d()

top_row <- (pa | pb) + plot_layout(widths = c(0.95, 1.25))

fig3 <- (top_row / pc / pd) +
  plot_layout(heights = c(1.08, 1.02, 1.05)) +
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
H <- 9.4

ggsave(file.path(OUT_STUDY, "Fig3_Nature_Karimi.pdf"), fig3, width = W, height = H, units = "in", device = cairo_pdf)
ggsave(file.path(OUT_STUDY, "Fig3_Nature_Karimi.png"), fig3, width = W, height = H, units = "in", dpi = 300, bg = "white")
ggsave(file.path(OUT_SUBM,  "Fig3_Nature_Karimi.pdf"), fig3, width = W, height = H, units = "in", device = cairo_pdf)
ggsave(file.path(OUT_SUBM,  "Fig3_Nature_Karimi.png"), fig3, width = W, height = H, units = "in", dpi = 300, bg = "white")

cat("Successfully rendered Karimi-palette Figure 3!\n")
