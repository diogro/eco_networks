# Congress-presentation-grade figures for the ecoNetworks manuscript.
# Generates vector PDFs directly into the manuscript's src/figures/ folder and
# 300 dpi PNG copies into figures/slides/.
#
# Run from the repo root:
#   Rscript R/manuscript_figures.R

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

source("R/results.R")
source("R/network_plots.R")

ms_fig_dir <- "/Users/diogro/Library/CloudStorage/Dropbox/IB/articles/ecoNetworks-manuscript/src/figures"
slide_dir <- "figures/slides"
dir.create(ms_fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(slide_dir, showWarnings = FALSE, recursive = TRUE)

save_fig <- function(plot, name, width, height) {
  pdf_path <- file.path(ms_fig_dir, paste0(name, ".pdf"))
  png_path <- file.path(slide_dir, paste0(name, ".png"))
  cairo_pdf(pdf_path, width = width, height = height, bg = "white")
  print(plot)
  invisible(dev.off())
  ggsave(png_path, plot, width = width, height = height, dpi = 300, bg = "white")
  message(sprintf("wrote %s and %s (%.1f x %.1f in)", pdf_path, png_path, width, height))
}

# ---- Shared palette & theme -------------------------------------------------
pal_model <- c(
  `Recorded only`       = "#8c8c8c",
  `1. Pooled Beta`      = "#257de0",
  `2. Metaweb`          = "#f47230",
  `3. Metaweb + activity` = "#00b894",
  `4. Interaction rates`  = "#7a3e00",
  `5. Allocated rates`    = "#6a4ce2"
)
col_plant <- "#e64b35"
col_bee   <- "#00a087"
col_link_obs <- "#3c5488"
col_link_miss <- "#8491b4"
col_node_rim <- "#222222"

theme_pub <- function(base_size = 10.5) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#e8eaed", linewidth = 0.35),
      axis.text = element_text(colour = "#4a4a4a", size = rel(0.88)),
      axis.title = element_text(colour = "#222222", size = rel(0.95), face = "bold"),
      plot.title = element_text(colour = ink, face = "bold", size = rel(1.08),
                                margin = margin(b = 2)),
      plot.subtitle = element_text(colour = ink_2, size = rel(0.85), lineheight = 1.15,
                                   margin = margin(b = 6)),
      plot.tag = element_text(colour = ink, face = "bold", size = rel(1.25)),
      plot.margin = margin(8, 10, 8, 8),
      legend.position = "none"
    )
}

# =============================================================================
# FIGURE 1: Conceptual framework + 5-step incremental model ladder
# =============================================================================
build_fig1 <- function() {
  # ---- Panel A: Shared metaweb M with blocks & strength ----
  plants_A <- paste0("P", 1:6)
  bees_A   <- paste0("B", 1:7)
  lay_A <- bind_rows(
    tibble(name = plants_A, side = "Plant", x = seq(0.08, 0.92, length.out = 6), y = 0.16,
           grp = c(1, 1, 1, 2, 2, 2)),
    tibble(name = bees_A, side = "Bee", x = seq(0.05, 0.95, length.out = 7), y = 0.84,
           grp = c(1, 1, 1, 1, 2, 2, 2))
  )
  edges_A <- tribble(
    ~plant, ~bee, ~w, ~rec,
    "P1","B1", 3.2, TRUE,  "P1","B2", 2.0, TRUE,  "P1","B3", 0.9, FALSE,
    "P2","B1", 2.4, TRUE,  "P2","B2", 1.2, FALSE, "P2","B4", 0.6, FALSE,
    "P3","B2", 2.6, TRUE,  "P3","B3", 1.5, TRUE,  "P3","B4", 1.8, TRUE,
    "P3","B5", 0.5, FALSE,
    "P4","B4", 1.1, FALSE, "P4","B5", 2.8, TRUE,  "P4","B6", 1.6, TRUE,
    "P5","B5", 2.1, TRUE,  "P5","B6", 2.9, TRUE,  "P5","B7", 0.8, FALSE,
    "P6","B6", 1.3, FALSE, "P6","B7", 2.4, TRUE
  ) |>
    left_join(select(filter(lay_A, side == "Plant"), plant = name, x0 = x, y0 = y), by = "plant") |>
    left_join(select(filter(lay_A, side == "Bee"), bee = name, x1 = x, y1 = y), by = "bee")

  blocks_A <- tribble(
    ~xmin, ~xmax, ~ymin, ~ymax, ~lab,
    0.00, 0.50, 0.06, 0.26, "Plant block 1",
    0.52, 1.00, 0.06, 0.26, "Plant block 2",
    -0.01, 0.56, 0.74, 0.94, "Bee block 1",
    0.58, 1.01, 0.74, 0.94, "Bee block 2"
  )

  pA <- ggplot() +
    geom_rect(data = blocks_A, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = "#f2f4f7", colour = "#cfd6df", linewidth = 0.35, linetype = "solid") +
    geom_segment(data = edges_A, aes(x = x0, y = y0, xend = x1, yend = y1, linewidth = w,
                                     colour = I(if_else(rec, col_link_obs, "#9aa5be"))),
                 alpha = 0.82, lineend = "round") +
    scale_linewidth_continuous(range = c(0.45, 2.9), guide = "none") +
    geom_point(data = lay_A, aes(x = x, y = y, shape = side, fill = side),
               size = 4.5, colour = col_node_rim, stroke = 0.5) +
    scale_shape_manual(values = c(Plant = 21, Bee = 22), guide = "none") +
    scale_fill_manual(values = c(Plant = col_plant, Bee = col_bee), guide = "none") +
    geom_text(data = blocks_A, aes(x = (xmin + xmax) / 2, y = if_else(ymin < 0.5, 0.01, 0.99),
                                   label = lab),
              size = 2.6, colour = ink_2, fontface = "italic") +
    annotate("text", x = 0.50, y = 0.50, label = "thickness = pair strength\nexp(τη)",
             size = 2.65, colour = "#2b3d63", fontface = "bold",
             hjust = 0.5, vjust = 0.5,
             # clean translucent badge simulated via label below
             alpha = 0) +
    annotate("label", x = 0.50, y = 0.50, label = "edge width = pair strength",
             size = 2.4, colour = "#2b3d63", fill = alpha("white", 0.88),
             linewidth = 0.25, label.padding = unit(0.18, "lines")) +
    coord_cartesian(xlim = c(-0.04, 1.04), ylim = c(-0.04, 1.05), expand = FALSE) +
    labs(tag = "A", title = "Shared metaweb (M)",
         subtitle = "Nested SBM groups: who can interact,\nand how strongly across all site-years") +
    theme_void(base_size = 10.5) +
    theme(plot.title = element_text(colour = ink, face = "bold", size = 11.2, margin = margin(b = 2)),
          plot.subtitle = element_text(colour = ink_2, size = 8.6, lineheight = 1.15, margin = margin(b = 4)),
          plot.tag = element_text(colour = ink, face = "bold", size = 13),
          plot.margin = margin(6, 10, 4, 6))

  # ---- Panel B: Local phenology, overlap & plant activity share ----
  doy <- seq(100, 220, length.out = 200)
  dt <- c(120, 155, 195)
  curves <- tibble(
    doy = doy,
    `Bee j`    = 0.92 * dnorm(doy, 152, 22) / dnorm(152, 152, 22),
    `Plant i1` = 0.85 * dnorm(doy, 140, 20) / dnorm(140, 140, 20),
    `Plant i2` = 0.55 * dnorm(doy, 182, 18) / dnorm(182, 182, 18)
  ) |>
    pivot_longer(-doy, names_to = "sp", values_to = "act")

  ov_df <- tibble(
    doy = doy,
    ov = pmin(0.92 * dnorm(doy, 152, 22) / dnorm(152, 152, 22),
              0.85 * dnorm(doy, 140, 20) / dnorm(140, 140, 20))
  )

  pB <- ggplot() +
    geom_area(data = ov_df, aes(doy, ov), fill = alpha("#00b894", 0.18)) +
    geom_vline(xintercept = dt, colour = "#b0b8c4", linetype = "22", linewidth = 0.45) +
    geom_line(data = curves, aes(doy, act, colour = sp, linetype = sp), linewidth = 1.0) +
    scale_colour_manual(values = c(`Bee j` = col_bee, `Plant i1` = col_plant, `Plant i2` = "#f39b7f")) +
    scale_linetype_manual(values = c(`Bee j` = "solid", `Plant i1` = "solid", `Plant i2` = "22")) +
    annotate("text", x = dt, y = 1.09, label = c("italic(t)[1]", "italic(t)[2]", "italic(t)[3]"),
             parse = TRUE, size = 3.0, colour = "#333333") +
    annotate("text", x = 146, y = 0.25, label = "atop(bold('overlap'), bold(italic(O)[kij]))",
             parse = TRUE, size = 2.6, colour = "#007a62", lineheight = 0.95) +
    annotate("text", x = 197, y = 0.72, label = "atop(bold('share'), bold(italic(s)[kit]))",
             parse = TRUE, size = 2.6, colour = "#b8432e", lineheight = 0.95) +
    annotate("segment", x = 195, xend = 195, y = 0.08, yend = 0.44,
             colour = "#b8432e", linewidth = 0.9,
             arrow = arrow(ends = "both", length = unit(1.5, "mm"), type = "closed")) +
    annotate("text", x = 112, y = 0.87, label = "Plant i1", size = 2.5, colour = col_plant, fontface = "italic") +
    annotate("text", x = 152, y = 0.99, label = "Bee j", size = 2.5, colour = col_bee, fontface = "italic") +
    annotate("text", x = 183, y = 0.62, label = "Plant i2", size = 2.5, colour = "#c7684b", fontface = "italic") +
    scale_x_continuous(breaks = c(120, 155, 195), labels = c("Spring", "Peak", "Late"),
                       expand = expansion(mult = c(0.02, 0.08))) +
    scale_y_continuous(limits = c(0, 1.15), breaks = NULL) +
    labs(tag = "B", x = NULL, y = "Seasonal activity",
         title = "Local phenology & allocation",
         subtitle = "Activities set overlap (O), detection,\nand each plant's share (s) of a bee's rate") +
    theme_pub(base_size = 10.5) +
    theme(panel.grid.major = element_blank(),
          axis.line.x = element_line(colour = "#c0c5ce", linewidth = 0.4),
          axis.title.y = element_text(size = 8.5, colour = ink_2, face = "plain"),
          plot.title = element_text(size = 11.2),
          plot.subtitle = element_text(size = 8.6),
          plot.tag = element_text(size = 13),
          plot.margin = margin(6, 10, 4, 10))

  # ---- Panel C: Repeated netting snapshots pooling into observed + missed ----
  lay_C <- bind_rows(
    tibble(name = paste0("P", 1:4), side = "Plant", x = seq(0.12, 0.88, length.out = 4), y = 0.16),
    tibble(name = paste0("B", 1:4), side = "Bee",   x = seq(0.12, 0.88, length.out = 4), y = 0.84)
  )
  edges_C <- tribble(
    ~plant, ~bee, ~status, ~w, ~panel,
    "P1","B1","obs", 1.8, "Date t1", "P3","B3","obs", 1.4, "Date t1",
    "P1","B1","obs", 1.8, "Date t2", "P2","B1","obs", 1.4, "Date t2", "P4","B4","obs", 1.4, "Date t2",
    "P1","B2","obs", 1.2, "Date t3", "P3","B3","obs", 1.4, "Date t3", "P2","B3","obs", 1.1, "Date t3",
    "P1","B1","obs", 2.0, "Pooled\n(observed)", "P2","B1","obs", 1.5, "Pooled\n(observed)",
    "P3","B3","obs", 1.7, "Pooled\n(observed)", "P4","B4","obs", 1.4, "Pooled\n(observed)",
    "P1","B2","obs", 1.2, "Pooled\n(observed)", "P2","B3","obs", 1.1, "Pooled\n(observed)",
    "P1","B3","miss", 0.7, "Pooled\n(observed)", "P2","B2","miss", 0.7, "Pooled\n(observed)",
    "P3","B2","miss", 0.7, "Pooled\n(observed)", "P3","B4","miss", 0.7, "Pooled\n(observed)",
    "P4","B3","miss", 0.7, "Pooled\n(observed)"
  ) |>
    mutate(panel = factor(panel, levels = c("Date t1", "Date t2", "Date t3", "Pooled\n(observed)"))) |>
    left_join(select(filter(lay_C, side == "Plant"), plant = name, x0 = x, y0 = y), by = "plant") |>
    left_join(select(filter(lay_C, side == "Bee"), bee = name, x1 = x, y1 = y), by = "bee")

  nodes_C <- tidyr::crossing(panel = factor(c("Date t1", "Date t2", "Date t3", "Pooled\n(observed)"),
                                            levels = c("Date t1", "Date t2", "Date t3", "Pooled\n(observed)")),
                             lay_C)

  pC <- ggplot() +
    geom_segment(data = edges_C, aes(x = x0, y = y0, xend = x1, yend = y1,
                                     colour = status, linetype = status, linewidth = w),
                 lineend = "round") +
    geom_point(data = nodes_C, aes(x = x, y = y, shape = side, fill = side),
               size = 3.0, colour = col_node_rim, stroke = 0.4) +
    facet_wrap(~panel, nrow = 2) +
    scale_colour_manual(values = c(obs = col_link_obs, miss = col_link_miss),
                        labels = c(obs = "Recorded link", miss = "Weak link, missed"), name = NULL) +
    scale_linetype_manual(values = c(obs = "solid", miss = "22"),
                          labels = c(obs = "Recorded link", miss = "Weak link, missed"), name = NULL) +
    scale_linewidth_identity() +
    scale_shape_manual(values = c(Plant = 21, Bee = 22), guide = "none") +
    scale_fill_manual(values = c(Plant = col_plant, Bee = col_bee), guide = "none") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(tag = "C", title = "Incomplete observation",
         subtitle = "Each date samples a subset;\nweak links remain unrecorded") +
    theme_void(base_size = 10.5) +
    theme(plot.title = element_text(colour = ink, face = "bold", size = 11.2, margin = margin(b = 2)),
          plot.subtitle = element_text(colour = ink_2, size = 8.6, lineheight = 1.15, margin = margin(b = 4)),
          plot.tag = element_text(colour = ink, face = "bold", size = 13),
          strip.text = element_text(colour = "#333333", face = "bold", size = 7.8, margin = margin(b = 1)),
          legend.position = "bottom",
          legend.text = element_text(size = 8.0, colour = "#333333"),
          legend.key.width = unit(0.8, "cm"),
          legend.margin = margin(t = 2),
          panel.spacing = unit(0.35, "lines"),
          plot.margin = margin(6, 6, 4, 10))

  # ---- Panel D: 5-step incremental model ladder ----
  cards <- tibble(
    i = 1:5,
    x = seq(0.0, 9.2, length.out = 5),
    w = 1.92,
    col = unname(pal_model[c("1. Pooled Beta", "2. Metaweb", "3. Metaweb + activity",
                             "4. Interaction rates", "5. Allocated rates")]),
    title = c("1. Pooled Beta", "2. Metaweb", "3. Metaweb + activity",
              "4. Interaction rates", "5. Allocated rates"),
    adds = c("Independent SBMs;\nBeta missed-link rate",
             "Shared metaweb M;\nsite-year density u",
             "Activity detection +\noverlap O (Bhattacharyya)",
             "Pair strengths τη +\nNegBin specimen counts",
             "Plant activity share s;\nconserves bee rate"),
    badge = c("Binary  ·  P(link)", "Binary  ·  P(link)", "Binary  ·  P(link)",
              "Weighted  ·  rate", "Weighted  ·  rate")
  )
  arrows_D <- tibble(
    x0 = cards$x[-5] + cards$w[-5] / 2 + 0.04,
    x1 = cards$x[-1] - cards$w[-1] / 2 - 0.04,
    xm = (x0 + x1) / 2,
    note = c("no cross-site\npooling",
             "ignores daily\nphenology",
             "no counts or\npair strength",
             "totals grow w/\nplant richness")
  )

  pD <- ggplot() +
    # horizontal connector cards (fill = I(col) keeps exact validated model colours!)
    geom_rect(data = cards, aes(xmin = x - w/2, xmax = x + w/2, ymin = 0.34, ymax = 1.00,
                                fill = I(col)), colour = NA) +
    geom_rect(data = cards, aes(xmin = x - w/2, xmax = x + w/2, ymin = 0.12, ymax = 0.34),
              fill = "#f6f7f9", colour = "#d5dbe3", linewidth = 0.3) +
    geom_text(data = cards, aes(x = x, y = 0.85, label = title),
              colour = "white", fontface = "bold", size = 3.25) +
    geom_text(data = cards, aes(x = x, y = 0.56, label = adds),
              colour = alpha("white", 0.95), size = 2.6, lineheight = 1.15) +
    geom_text(data = cards, aes(x = x, y = 0.23, label = badge),
              colour = "#333333", fontface = "bold", size = 2.4) +
    geom_segment(data = arrows_D, aes(x = x0, xend = x1, y = 0.67, yend = 0.67),
                 colour = "#444444", linewidth = 0.75,
                 arrow = arrow(length = unit(2.2, "mm"), type = "closed")) +
    geom_text(data = arrows_D, aes(x = xm, y = 0.01, label = note),
              colour = "#a63a2b", size = 2.35, fontface = "italic", lineheight = 0.95, vjust = 1) +
    annotate("text", x = cards$x[5], y = 0.01, label = "rates & effort curves\nidentifiable",
             colour = "#4c32b3", size = 2.35, fontface = "bold", lineheight = 0.95, vjust = 1) +
    coord_cartesian(xlim = c(-1.05, 10.25), ylim = c(-0.22, 1.08), expand = FALSE) +
    labs(tag = "D", title = "Incremental model build: each step fixes a diagnostic failure of the previous model") +
    theme_void(base_size = 10.5) +
    theme(plot.title = element_text(colour = ink, face = "bold", size = 11.2, margin = margin(b = 4)),
          plot.tag = element_text(colour = ink, face = "bold", size = 13),
          plot.margin = margin(8, 6, 4, 6))

  top <- (pA | pB | pC) + plot_layout(widths = c(1.05, 1.15, 1.0))
  (top / pD) + plot_layout(heights = c(1.45, 0.92))
}

# =============================================================================
# FIGURE 2: Main 2x2 multipanel Results figure
# =============================================================================
build_fig2 <- function() {
  # ---- Panel A: Conditional held-out log score progression ----
  ho <- read.csv("data/holdout/summary_conditional.csv") |>
    filter(pair_class == "All pairs")
  map_m <- c(
    `Recorded only`               = "Recorded only",
    `Pooled Beta`                 = "1. Pooled Beta",
    `Metaweb Beta`                = "2. Metaweb",
    `Metaweb`                     = "3. Metaweb + activity",
    `Metaweb + counts`            = "4. Interaction rates",
    `Metaweb + counts, allocated` = "5. Allocated rates"
  )
  dfA <- ho |>
    filter(model %in% names(map_m)) |>
    mutate(label = factor(map_m[model], levels = rev(unname(map_m)))) |>
    arrange(desc(label)) |>
    mutate(ann = sprintf("%.3f  (AUC %.2f)", log_score, auc))

  # jump annotations (positioned cleanly to the left/between rows)
  jumps <- tribble(
    ~y, ~yend, ~x, ~txt, ~col,
    3.5, 4.5, -0.96, "+0.153\nactivity &\noverlap", "#00856b",
    2.5, 3.5, -0.96, "+0.035\npair\nstrengths",   "#7a3e00"
  )

  pA <- ggplot(dfA, aes(log_score, label, colour = label)) +
    geom_segment(aes(x = -1.45, xend = log_score, yend = label),
                 colour = "#e3e6ea", linewidth = 2.6, lineend = "round") +
    geom_point(size = 4.2) +
    geom_text(aes(label = ann), x = dfA$log_score + 0.048,
              hjust = 0, size = 2.8, fontface = "bold", colour = "#222222") +
    # Highlight the two key jumps on the right margin cleanly past the AUC text
    annotate("segment", x = -0.02, xend = -0.02, y = 3.05, yend = 3.95,
             colour = "#00856b", linewidth = 0.85,
             arrow = arrow(ends = "last", length = unit(1.8, "mm"), type = "closed")) +
    annotate("text", x = 0.02, y = 3.5, label = "+0.153\nactivity &\noverlap",
             hjust = 0, size = 2.5, colour = "#007a62", fontface = "bold", lineheight = 0.95) +
    annotate("segment", x = -0.02, xend = -0.02, y = 2.05, yend = 2.95,
             colour = "#7a3e00", linewidth = 0.85,
             arrow = arrow(ends = "last", length = unit(1.8, "mm"), type = "closed")) +
    annotate("text", x = 0.02, y = 2.5, label = "+0.035\npair\nstrengths",
             hjust = 0, size = 2.5, colour = "#7a3e00", fontface = "bold", lineheight = 0.95) +
    annotate("text", x = 0.02, y = 1.5, label = "+0.002\n(parity)",
             hjust = 0, size = 2.45, colour = "#6a4ce2", fontface = "bold", lineheight = 0.95) +
    scale_colour_manual(values = pal_model) +
    scale_x_continuous(limits = c(-1.46, 0.28), breaks = seq(-1.4, -0.4, 0.2)) +
    labs(tag = "A", x = "Conditional held-out log score (higher is better)", y = NULL,
         title = "Held-out predictive accuracy climbs with each step",
         subtitle = "552 pair-dates where both species were netted (all 292 predictable records)") +
    theme_pub(base_size = 10) +
    theme(panel.grid.major.y = element_blank(),
          axis.text.y = element_text(face = "bold", size = 8.8, colour = "#222222"))

  # ---- Panel B: Recorded strong core vs. weak unrecorded tail (Model 5) ----
  pr5 <- read_model("model_6")$pairs |>
    mutate(group = factor(if_else(n_detected > 0, "Recorded", "Not recorded"),
                          levels = c("Recorded", "Not recorded")))
  sumB <- pr5 |> group_by(group) |>
    summarise(n = n(), med = median(rate), link_sh = sum(prob), rate_sh = sum(rate), .groups = "drop") |>
    mutate(link_pct = 100 * link_sh / sum(link_sh), rate_pct = 100 * rate_sh / sum(rate_sh))
  med_rec <- sumB$med[sumB$group == "Recorded"]
  med_unr <- sumB$med[sumB$group == "Not recorded"]

  pB <- ggplot(pr5, aes(pmax(rate, 1e-4), fill = group, colour = group)) +
    geom_histogram(binwidth = 0.11, boundary = 0, position = "identity",
                   alpha = 0.50, linewidth = 0.22) +
    geom_vline(data = sumB, aes(xintercept = med, colour = group),
               linetype = "22", linewidth = 0.85) +
    annotate("label", x = 10^-2.95, y = 760,
             label = sprintf("Unrecorded pairs\n%.0f%% of latent links\nonly %.0f%% of expected rate\nmedian %.3f spec./date",
                             sumB$link_pct[sumB$group == "Not recorded"],
                             sumB$rate_pct[sumB$group == "Not recorded"], med_unr),
             hjust = 0, vjust = 1, size = 2.6, lineheight = 1.1,
             colour = "#b84a0b", fill = alpha("white", 0.92), linewidth = 0.35) +
    annotate("label", x = 10^-0.32, y = 760,
             label = sprintf("Recorded pairs\n%.0f%% of latent links\n%.0f%% of expected rate\nmedian %.2f spec./date",
                             sumB$link_pct[sumB$group == "Recorded"],
                             sumB$rate_pct[sumB$group == "Recorded"], med_rec),
             hjust = 0.5, vjust = 1, size = 2.6, lineheight = 1.1,
             colour = "#1757a6", fill = alpha("white", 0.92), linewidth = 0.35) +
    scale_x_log10(breaks = 10^(-4:1), labels = c("0.0001", "0.001", "0.01", "0.1", "1", "10")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
    scale_fill_manual(values = c(Recorded = "#257de0", `Not recorded` = "#f47230")) +
    scale_colour_manual(values = c(Recorded = "#1757a6", `Not recorded` = "#c2510f")) +
    labs(tag = "B", x = "Interaction weight: E[A λ̄] specimens per date (log scale)",
         y = "Local plant × bee pairs",
         title = "Unrecorded links are numerous but weak (Model 5)",
         subtitle = "Posterior mean expected specimens per sampling date across 11,462 pairs") +
    theme_pub(base_size = 10)

  # ---- Panel C: Specimen-total conservation PPC (Model 4 vs Model 5) ----
  e4 <- read.csv("figures/expected_specimens.csv") |> mutate(Model = "4. Interaction rates")
  e5 <- read.csv("figures/expected_specimens_model_6.csv") |> mutate(Model = "5. Allocated rates")
  e45 <- bind_rows(e4, e5) |> mutate(ratio = expected / recorded)
  stC <- e45 |> group_by(Model) |>
    summarise(r = cor(log(ratio), log(n_pairs)), inside = 100 * mean(inside), .groups = "drop")
  lbl_ex <- e45 |> filter(site_year %in% c("Tractor.2013", "CR101.2012"))

  pC <- ggplot(e45, aes(n_pairs, ratio, colour = Model)) +
    geom_hline(yintercept = 1, colour = "#333333", linetype = "22", linewidth = 0.6) +
    geom_point(size = 1.65, alpha = 0.55, stroke = 0) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 1.15) +
    geom_point(data = lbl_ex, size = 2.6, shape = 21, fill = "white", stroke = 1.0) +
    geom_text(data = filter(lbl_ex, site_year == "Tractor.2013", Model == "4. Interaction rates"),
              aes(label = "Tractor.2013\n(M4: 0.38×)"), hjust = -0.08, vjust = 0.4,
              size = 2.35, colour = "#7a3e00", fontface = "bold", lineheight = 0.9) +
    geom_text(data = filter(lbl_ex, site_year == "CR101.2012", Model == "4. Interaction rates"),
              aes(label = "CR101.2012\n(M4: 1.83×)"), hjust = 0.5, vjust = -0.35,
              size = 2.35, colour = "#7a3e00", fontface = "bold", lineheight = 0.9) +
    annotate("label", x = 35, y = 2.02,
             label = sprintf("Model 4:  r = %.2f  ·  %.0f%% in 90%% PI",
                             stC$r[stC$Model == "4. Interaction rates"],
                             stC$inside[stC$Model == "4. Interaction rates"]),
             hjust = 0, vjust = 1, size = 2.55, fontface = "bold",
             colour = "#7a3e00", fill = alpha("white", 0.92), linewidth = 0.3) +
    annotate("label", x = 35, y = 1.68,
             label = sprintf("Model 5:  r = %.2f  ·  %.0f%% in 90%% PI",
                             stC$r[stC$Model == "5. Allocated rates"],
                             stC$inside[stC$Model == "5. Allocated rates"]),
             hjust = 0, vjust = 1, size = 2.55, fontface = "bold",
             colour = "#6a4ce2", fill = alpha("white", 0.92), linewidth = 0.3) +
    scale_x_log10(breaks = c(30, 50, 100, 200, 400)) +
    scale_y_log10(breaks = c(0.4, 0.6, 0.8, 1.0, 1.4, 2.0), limits = c(0.35, 2.2)) +
    scale_colour_manual(values = pal_model[c("4. Interaction rates", "5. Allocated rates")]) +
    labs(tag = "C", x = "Plant × bee pairs in the site-year (log scale)",
         y = "Expected ÷ recorded specimens (log scale)",
         title = "Model 5 restores specimen-total conservation",
         subtitle = "129 site-years; dashed line = exact conservation (ratio = 1)") +
    theme_pub(base_size = 10)

  # ---- Panel D: Effort curves agree; binary latent connectance diverges ----
  ef4 <- read.csv("figures/realised_links_effort.csv") |>
    filter(curve == "dates", status == "all (pooled)") |> mutate(Model = "4. Interaction rates")
  ef5 <- read.csv("figures/realised_links_model_6_effort.csv") |>
    filter(curve == "dates", status == "all (pooled)") |> mutate(Model = "5. Allocated rates")
  ef <- bind_rows(ef4, ef5)
  rl4 <- read.csv("figures/realised_links.csv")

  pD_curve <- ggplot(ef, aes(effort, mean, colour = Model, fill = Model)) +
    geom_jitter(data = rl4, aes(n_dates, recorded_conn), inherit.aes = FALSE,
                width = 0.14, height = 0, size = 1.0, alpha = 0.28, colour = "#555555", stroke = 0) +
    geom_vline(xintercept = 3, colour = "#888888", linetype = "22", linewidth = 0.5) +
    geom_ribbon(aes(ymin = lo, ymax = hi), colour = NA, alpha = 0.16) +
    geom_line(aes(linetype = Model), linewidth = 1.15) +
    annotate("text", x = 4.1, y = 0.03, label = "m = 3 dates\n20.2% vs 20.0%",
             hjust = 0, vjust = 0, size = 2.4, colour = "#333333", fontface = "bold", lineheight = 0.95) +
    annotate("text", x = 22.0, y = 0.64, label = "Model 4 (solid)",
             size = 2.55, colour = "#7a3e00", fontface = "bold") +
    annotate("text", x = 22.0, y = 0.40, label = "Model 5 (dashed)",
             size = 2.55, colour = "#6a4ce2", fontface = "bold") +
    annotate("text", x = 1.5, y = 0.96, label = "log-rate agreement:\nr = 0.96",
             hjust = 0, vjust = 1, size = 2.5, colour = "#222222", fontface = "bold", lineheight = 0.95) +
    scale_colour_manual(values = pal_model[c("4. Interaction rates", "5. Allocated rates")]) +
    scale_fill_manual(values = pal_model[c("4. Interaction rates", "5. Allocated rates")]) +
    scale_linetype_manual(values = c(`4. Interaction rates` = "solid", `5. Allocated rates` = "22")) +
    scale_x_continuous(breaks = c(1, 3, 10, 20, 30)) +
    scale_y_continuous(limits = c(0, 1.0), labels = percent_format(accuracy = 1)) +
    labs(tag = "D", x = "Sampling effort (dates)", y = "Expected realised connectance",
         title = "Effort curves agree; binary connectance diverges",
         subtitle = "Dots: recorded site-years. Right: realised (m = 3) vs. latent") +
    theme_pub(base_size = 10) +
    theme(plot.margin = margin(8, 2, 8, 8))

  cmp_D <- tibble(
    metric = factor(rep(c("Realised\n(m = 3)", "Latent\n(binary)"), 2),
                    levels = c("Realised\n(m = 3)", "Latent\n(binary)")),
    Model = rep(c("4. Interaction rates", "5. Allocated rates"), each = 2),
    val = c(0.202, 0.866, 0.200, 0.954)
  ) |>
    mutate(Model = factor(Model, levels = c("4. Interaction rates", "5. Allocated rates")))

  pD_bar <- ggplot(cmp_D, aes(metric, val, fill = Model)) +
    geom_col(position = position_dodge(width = 0.78), width = 0.62) +
    geom_text(aes(label = sprintf("%.0f%%", 100 * val)),
              position = position_dodge(width = 0.78), vjust = -0.35,
              size = 2.3, fontface = "bold", colour = "#222222") +
    annotate("label", x = 2, y = 0.46, label = "+9 pts\n(prior)", size = 2.15,
             colour = "#a63a2b", fill = alpha("white", 0.92), linewidth = 0.25,
             fontface = "italic", lineheight = 0.9, label.padding = unit(0.14, "lines")) +
    scale_fill_manual(values = pal_model[c("4. Interaction rates", "5. Allocated rates")]) +
    scale_y_continuous(limits = c(0, 1.09), breaks = NULL) +
    labs(x = NULL, y = NULL) +
    theme_pub(base_size = 10) +
    theme(panel.grid.major = element_blank(),
          axis.text.x = element_text(size = 8.0, face = "bold", colour = "#222222"),
          plot.margin = margin(28, 8, 8, 2))

  pD <- pD_curve + pD_bar + plot_layout(widths = c(2.4, 1.05))
  ((wrap_elements(pA) | wrap_elements(pB)) / (wrap_elements(pC) | wrap_elements(pD))) +
    plot_layout(heights = c(1, 1))
}

# =============================================================================
# FIGURE 3: Occupancy layer & auxiliary data (floral bloom vs. pan traps)
# =============================================================================
build_fig3 <- function() {
  # ---- Panel A: Unconditional held-out log score (own vs + occupancy) ----
  u <- read.csv("data/occupancy/unconditional.csv")
  # Compute Model 5 (repo model_6) with the same calibrated+bloom Plackett layer
  r6 <- readRDS("data/model_6_holdout/results.rds")$score$pairs
  kk <- function(...) paste(..., sep = "\r")
  l0 <- log1p(-r6$p_rec)
  lA <- ave(l0, kk(r6$network, r6$date, r6$pollinator), FUN = sum) - l0
  lB <- ave(l0, kk(r6$network, r6$date, r6$plant), FUN = sum) - l0
  r6$p_cond <- r6$p_rec / (r6$p_rec + (1 - r6$p_rec) * (-expm1(lA)) * (-expm1(lB)))
  p4 <- readRDS("data/occupancy/pairs.rds") |> filter(model == "4. Interaction rates")
  m5 <- inner_join(select(r6, network, date, plant, pollinator, p_rec, p_cond, recorded),
                   select(p4, network, date, plant, pollinator,
                          bp = `both_plackett|Calibrated activity + bloom`),
                   by = c("network", "date", "plant", "pollinator"))
  y5 <- as.integer(m5$recorded)
  ls_fn <- function(p, y) { p <- pmin(pmax(p, 1e-9), 1 - 1e-9); mean(ifelse(y == 1, log(p), log1p(-p))) }

  m_map <- c(
    `1. Pooled Beta`         = "1. Pooled Beta",
    `2. Metaweb`             = "2. Metaweb",
    `3. Metaweb + abundance` = "3. Metaweb + activity",
    `4. Interaction rates`   = "4. Interaction rates"
  )
  df_occ <- bind_rows(
    u |> filter(model %in% names(m_map), dependence == "own") |>
      transmute(Model = m_map[model], kind = "own", ls = log_score),
    u |> filter(model %in% names(m_map), dependence == "Plackett",
                layer == "Calibrated activity + bloom") |>
      transmute(Model = m_map[model], kind = "occ", ls = log_score),
    tibble(Model = "5. Allocated rates", kind = c("own", "occ"),
           ls = c(ls_fn(m5$p_rec, y5), ls_fn(m5$p_cond * m5$bp, y5)))
  ) |>
    pivot_wider(names_from = kind, values_from = ls) |>
    mutate(Model = factor(Model, levels = rev(unname(c(m_map, "5. Allocated rates")))),
           gain = occ - own)

  oracle_m4 <- u |> filter(model == "4. Interaction rates", dependence == "oracle") |> pull(log_score)

  pA <- ggplot(df_occ, aes(y = Model)) +
    geom_vline(xintercept = oracle_m4, colour = "#222222", linetype = "22", linewidth = 0.7) +
    geom_segment(aes(x = own, xend = occ, yend = Model, colour = Model),
                 linewidth = 1.15, arrow = arrow(length = unit(2.0, "mm"), type = "closed")) +
    geom_point(aes(x = own), shape = 21, size = 3.6, fill = "white", colour = "#666666", stroke = 1.0) +
    geom_point(aes(x = occ, colour = Model), size = 3.8) +
    geom_text(aes(x = own, label = sprintf("%.3f", own)),
              vjust = -1.0, size = 2.5, colour = "#666666") +
    geom_text(aes(x = occ, label = sprintf("%.3f", occ)),
              vjust = 1.8, size = 2.55, fontface = "bold", colour = "#222222") +
    annotate("text", x = oracle_m4 - 0.004, y = 4.95,
             label = "Oracle ceiling:\nexact daily presence\n(−0.058)",
             hjust = 1, vjust = 1, size = 2.5, colour = "#222222", fontface = "bold", lineheight = 0.95) +
    annotate("segment", x = -0.123, xend = oracle_m4 - 0.002, y = 1.0, yend = 1.0,
             colour = "#a63a2b", linewidth = 0.7,
             arrow = arrow(ends = "both", length = unit(1.6, "mm"), type = "closed")) +
    annotate("text", x = (-0.124 + oracle_m4) / 2, y = 1.18,
             label = "unmodeled\ndaily turnover", size = 2.3, colour = "#a63a2b",
             fontface = "italic", lineheight = 0.9, vjust = 0) +
    annotate("point", x = -0.195, y = 0.56, shape = 21, size = 2.8, fill = "white",
             colour = "#666666", stroke = 0.9) +
    annotate("text", x = -0.190, y = 0.56, label = "Model's own unconditional",
             hjust = 0, size = 2.45, colour = "#555555") +
    annotate("point", x = -0.195, y = 0.30, size = 2.9, colour = "#7a3e00") +
    annotate("text", x = -0.190, y = 0.30, label = "+ Occupancy & bloom layer",
             hjust = 0, size = 2.45, colour = "#222222", fontface = "bold") +
    scale_colour_manual(values = pal_model) +
    scale_x_continuous(limits = c(-0.205, -0.048), breaks = seq(-0.20, -0.06, 0.04)) +
    coord_cartesian(ylim = c(0.18, 5.45), clip = "off") +
    labs(tag = "A", x = "Unconditional held-out log score (4,980 pair-dates)", y = NULL,
         title = "Occupancy fixes unconditional predictions\n—but a large gap to exact presence remains",
         subtitle = "Open: model's own prediction. Filled: conditional × Plackett layer") +
    theme_pub(base_size = 10) +
    theme(panel.grid.major.y = element_blank(),
          axis.text.y = element_text(face = "bold", size = 8.6, colour = "#222222"),
          plot.margin = margin(8, 12, 8, 8))

  # ---- Panel B1: Floral quadrats help plant occupancy ----
  fl <- read.csv("data/holdout_check/floral_status.csv") |>
    filter(status != "No survey") |>
    mutate(status = factor(status,
                           levels = c("Surveyed, in no quadrat", "In 1-2 quadrats",
                                      "In 3-9 quadrats", "In 10 or more quadrats"),
                           labels = c("0\nquadrats", "1–2\nquadrats", "3–9\nquadrats", "10+\nquadrats")))

  pB1 <- ggplot(fl, aes(status, recorded)) +
    geom_col(fill = col_plant, alpha = 0.85, width = 0.62) +
    geom_text(aes(label = sprintf("%.0f%%", 100 * recorded)),
              vjust = -0.4, size = 2.75, fontface = "bold", colour = "#222222") +
    scale_y_continuous(limits = c(0, 0.68), labels = percent_format(accuracy = 1)) +
    labs(tag = "B", x = NULL, y = "Known link-dates recorded",
         title = "Floral quadrats predict\nplant presence & visits",
         subtitle = "Bloom lifts plant occupancy\nlog score: −0.387 → −0.344") +
    theme_pub(base_size = 10) +
    theme(panel.grid.major.x = element_blank(),
          axis.text.x = element_text(size = 8.0, colour = "#222222"))

  # ---- Panel B2: Pan-trap completeness collapse after 2011 ----
  ps <- read.csv("data/independent/pan_samples.csv")
  pb <- read.csv("data/independent/pan_bees.csv") |>
    group_by(Year) |>
    summarise(bee_id = sum(count[identified]), bee_noid = sum(count[!identified]), .groups = "drop")
  pan_yr <- ps |>
    group_by(Year) |>
    summarise(specimens = sum(specimens), unsorted = sum(unsorted), .groups = "drop") |>
    left_join(pb, by = "Year") |>
    mutate(sorted_ident = pmax(specimens - unsorted, 0) * (bee_id / pmax(bee_id + bee_noid, 1)),
           sorted_unid  = pmax(specimens - unsorted, 0) - sorted_ident) |>
    select(Year, Identified = sorted_ident,
           `No species ID` = sorted_unid, Unsorted = unsorted) |>
    pivot_longer(-Year, names_to = "status", values_to = "n") |>
    mutate(status = factor(status, levels = c("Unsorted", "No species ID", "Identified")))

  pB2 <- ggplot(pan_yr, aes(factor(Year), n / 1000, fill = status)) +
    geom_col(width = 0.72) +
    annotate("label", x = 3.6, y = 46,
             label = "0 clean dates after 2011\nr(net, pan) = 0.00",
             hjust = 0.5, vjust = 1, size = 2.4, fontface = "bold",
             colour = "#a63a2b", fill = alpha("white", 0.94), linewidth = 0.3, lineheight = 1.0) +
    scale_fill_manual(values = c(Identified = col_bee,
                                 `No species ID` = "#f4a261",
                                 Unsorted = "#b8bcc4"),
                      name = NULL) +
    scale_x_discrete(labels = function(x) paste0("'", substr(x, 3, 4))) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
    labs(tag = "C", x = "Sampling year", y = "Pan-trap specimens (×1,000)",
         title = "Pan traps cannot replace\nnetted bee activity",
         subtitle = "Processing drops sharply in 2012–2014;\nwithin-species r = 0.16–0.29") +
    theme_pub(base_size = 10) +
    theme(panel.grid.major.x = element_blank(),
          legend.position = "bottom",
          legend.text = element_text(size = 7.4),
          legend.key.size = unit(0.32, "cm"),
          legend.margin = margin(t = 0),
          plot.margin = margin(8, 14, 8, 8))

  (pA | pB1 | pB2) + plot_layout(widths = c(1.65, 0.85, 1.05))
}

save_fig(build_fig1(), "fig1_conceptual", width = 11.6, height = 6.7)
save_fig(build_fig2(), "fig2_results",    width = 12.2, height = 8.4)
save_fig(build_fig3(), "fig3_occupancy",  width = 12.2, height = 4.8)
