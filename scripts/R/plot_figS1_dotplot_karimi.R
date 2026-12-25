dir.create("figures_out", showWarnings = FALSE, recursive = TRUE)
#!/usr/bin/env Rscript
# ==============================================================================
# Supplementary Figure S1 — Top 24 Consensus Reference Markers DotPlot (GSE184357)
# Unified Nature 2023 (Karimi et al.) Palette & Uniform Typography
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(scales)
})

DATA_FILE <- "data/plot_inputs/fig1_data/fig1e_dotplot_markers.tsv"
OUT_STUDY <- "figures_out"
OUT_SUPP  <- "figures_out"
OUT_1225  <- "figures_out"

K_DEEP_BLUE <- "#0F539C"
K_BLUE      <- "#1E76B5"
K_SAND_LINE <- "#C49A3A"
K_BLUSH     <- "#F7C7B9"
K_CORAL     <- "#E07761"
K_BERRY     <- "#CE1357"
COL_INK     <- "#1F2937"
COL_MUTED   <- "#5B6777"
COL_GRID    <- "#E5E7EB"

df <- read.delim(DATA_FILE, stringsAsFactors = FALSE)

# Preserve ranked gene order grouped by marker_state (AC, OC, OPC)
gene_ord <- df %>%
  distinct(gene, marker_state, rank) %>%
  mutate(ms_ord = match(marker_state, c("AC", "OC", "OPC"))) %>%
  arrange(ms_ord, rank) %>%
  pull(gene)

df <- df %>%
  mutate(
    gene_f  = factor(gene, levels = gene_ord),
    state_f = factor(cell_state, levels = c("OPC", "OC", "AC"),
                     labels = c("OPC-like\n(n=3,925)", "OC-like\n(n=529)", "AC-like\n(n=1,171)"))
  )

# Top group highlight bars
grp_bars <- data.frame(
  xmin = c(0.6, 8.6, 16.6),
  xmax = c(8.4, 16.4, 24.4),
  xm   = c(4.5, 12.5, 20.5),
  lbl  = c("AC-like markers (top 8)", "OC-like markers (top 8)", "OPC-like markers (top 8)"),
  col  = c(K_CORAL, K_SAND_LINE, K_DEEP_BLUE)
)

p <- ggplot(df, aes(x = gene_f, y = state_f)) +
  geom_vline(xintercept = c(8.5, 16.5), color = "#E2E8F0", linetype = "dashed", linewidth = 0.5) +
  geom_point(aes(size = pct_expressed, fill = scaled_expr), shape = 21, color = "#334155", stroke = 0.35) +
  # Top group indicator bars
  geom_segment(data = grp_bars, aes(x = xmin, xend = xmax, y = 3.55, yend = 3.55, color = col),
               inherit.aes = FALSE, linewidth = 2.2, lineend = "round") +
  geom_text(data = grp_bars, aes(x = xm, y = 3.74, label = lbl, color = col),
            inherit.aes = FALSE, size = 2.75, fontface = "bold", vjust = 0) +
  scale_color_identity() +
  scale_fill_gradientn(
    colors = c(K_DEEP_BLUE, K_BLUE, "#F4F7FB", K_BLUSH, K_CORAL, K_BERRY),
    values = rescale(c(-1.0, -0.5, 0, 0.5, 1.0, 1.45)),
    limits = c(-1.0, 1.45),
    oob    = squish,
    breaks = c(-1, 0, 1),
    name   = "Scaled mean\nlog-CPM"
  ) +
  scale_size_continuous(range = c(1.2, 5.4), breaks = c(25, 50, 75, 100), name = "Expressing\ncells (%)") +
  coord_cartesian(ylim = c(0.6, 4.0), clip = "off") +
  labs(
    title = "Supplementary Fig. S1 | Single-cell expression specificity of top 24 consensus reference markers (GSE184357, n = 5,625)",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 8.5, base_family = "sans") +
  theme(
    text               = element_text(color = COL_INK, family = "sans"),
    plot.title         = element_text(size = 9.2, face = "bold", color = COL_INK, hjust = 0, margin = margin(b = 8)),
    panel.grid.major.y = element_line(color = COL_GRID, linewidth = 0.35),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.text.x        = element_text(size = 7.6, angle = 40, hjust = 1, face = "italic", color = COL_INK),
    axis.text.y        = element_text(size = 7.8, face = "bold", color = c(K_DEEP_BLUE, K_SAND_LINE, K_CORAL)),
    legend.position    = "right",
    legend.title       = element_text(size = 7.3, face = "bold", color = COL_INK),
    legend.text        = element_text(size = 7.0, color = COL_INK),
    plot.background    = element_rect(fill = "white", color = NA),
    plot.margin        = margin(10, 12, 10, 10)
  )

for (d in c(OUT_STUDY, OUT_SUPP, OUT_1225)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(d, "Supplementary_Figure_S1.pdf"), p, width = 10.6, height = 3.8, units = "in", device = cairo_pdf)
  ggsave(file.path(d, "Supplementary_Figure_S1.png"), p, width = 10.6, height = 3.8, units = "in", dpi = 300, bg = "white")
}
cat("Rendered Karimi Supplementary Figure S1!\n")
