# The report's style and its per-network figures, shared by
# reports/latent_networks.Rmd and R/network_figures.R.
#
#   theme_report()          the ggplot theme of the report
#   plot_matrix()           a site-year as a plant x pollinator matrix, cells
#                           shaded by the link probability, recorded pairs dotted
#   plot_bipartite_pair()   the recorded and the inferred network, side by side
#   plot_rate()             model 4's expected specimens per date as a matrix
#   plot_bipartite_weighted()  model 4's recorded and inferred weighted networks
#
# `pr` and `nwt` are the pairs and networks tables of read_model()
# (R/results.R). Their defaults are the report's model 1 tables. Needs
# dplyr, ggplot2 and patchwork attached. Source from the repo root.

# Palette: first three categorical slots (validated all-pairs for CVD) and a
# single-hue blue ramp for probabilities.
pal_link <- c(observed = "#257de0", inferred = "#f47230", reference = "#00b894")
ramp_blue <- c("#f4f8fd", "#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e")
ink <- "#191919"; ink_2 <- "#666666"; grid_col <- "#e6e6e6"
# viridis for interaction rates, light (weak) to dark (strong) so that weak
# links recede on white
rate_viridis <- rev(scales::viridis_pal(end = 0.95)(6))

theme_report <- function(base_size = 11) {
  theme_minimal(base_size = base_size) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = grid_col, linewidth = 0.3),
          axis.text = element_text(colour = ink_2),
          axis.title = element_text(colour = ink_2),
          plot.title = element_text(colour = ink, face = "bold"),
          plot.subtitle = element_text(colour = ink_2),
          strip.text = element_text(colour = ink, face = "bold", hjust = 0),
          legend.position = "top", legend.justification = "left",
          legend.title = element_blank())
}

# rows and columns ordered by inferred degree
plot_matrix <- function(sy, pr = pairs, nwt = networks) {
  d <- pr |> filter(site_year == sy)
  plant_ord <- d |> group_by(plant) |> summarise(k = sum(prob)) |> arrange(k) |> pull(plant)
  pol_ord <- d |> group_by(pollinator) |> summarise(k = sum(prob)) |> arrange(-k) |> pull(pollinator)
  nw <- nwt |> filter(site_year == sy)
  d |>
    mutate(plant = factor(plant, levels = plant_ord),
           pollinator = factor(pollinator, levels = pol_ord)) |>
    ggplot(aes(pollinator, plant)) +
    geom_tile(aes(fill = prob), colour = "white", linewidth = 0.4) +
    geom_point(data = ~ filter(.x, n_detected > 0), aes(size = n_detected),
               colour = ink, stroke = 0) +
    scale_fill_gradientn(colours = ramp_blue, limits = c(0, 1),
                         name = "P(real interaction)") +
    scale_size_area(max_size = 2.6, limits = c(0, 6), breaks = 1:5,
                    name = "Dates recorded") +
    labs(x = NULL, y = NULL,
         title = sprintf("%s (%s, %d dates)", sy, nw$status, nw$n_dates),
         subtitle = sprintf("%d recorded links, %.1f expected", nw$links_observed,
                            nw$links_expected)) +
    theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 6.5),
          axis.text.y = element_text(size = 7),
          panel.grid = element_blank(),
          legend.position = "right", legend.title = element_text(size = 9))
}

# plants on the left, pollinators on the right; the inferred network is every
# pair with link probability above `threshold`
# species of a site-year ordered by `k` (inferred degree or strength) and
# spread over [0, 1]: plants at x = 0, pollinators at x = 1
bip_layout <- function(d, k = d$prob) {
  d$k <- k
  pl <- d |> group_by(plant) |> summarise(k = sum(k)) |> arrange(k) |>
    mutate(y = seq(0, 1, length.out = n()))
  po <- d |> group_by(pollinator) |> summarise(k = sum(k)) |> arrange(k) |>
    mutate(y = seq(0, 1, length.out = n()))
  e <- d |>
    select(-k) |>
    left_join(select(pl, plant, y_plant = y), by = "plant") |>
    left_join(select(po, pollinator, y_pol = y), by = "pollinator") |>
    mutate(kind = ifelse(n_detected > 0, "observed", "inferred"))
  nodes <- bind_rows(tibble(x = 0, y = pl$y, label = pl$plant, hjust = 1),
                     tibble(x = 1, y = po$y, label = po$pollinator, hjust = 0))
  list(edges = e, nodes = nodes)
}

bip_nodes <- function(nodes) list(
  geom_point(data = nodes, aes(x, y), size = 1.6, colour = ink),
  geom_text(data = nodes, aes(x + ifelse(x == 0, -0.03, 0.03), y, label = label, hjust = hjust),
            size = 2.2, colour = ink_2),
  scale_x_continuous(limits = c(-0.75, 2.05)))

plot_bipartite_pair <- function(sy, threshold = 0.5, pr = pairs, nwt = networks) {
  lay <- bip_layout(pr |> filter(site_year == sy))
  e <- lay$edges; nodes <- lay$nodes
  panel <- function(edges, title, legend = TRUE) {
    ggplot() +
      geom_segment(data = edges, aes(x = 0, xend = 1, y = y_plant, yend = y_pol,
                                     colour = kind, alpha = prob),
                   linewidth = 0.45) +
      bip_nodes(nodes) +
      scale_colour_manual(values = pal_link[c("observed", "inferred")],
                          limits = c("observed", "inferred"), drop = FALSE,
                          guide = if (legend) "legend" else "none",
                          labels = c(observed = "recorded link",
                                     inferred = "inferred, never recorded")) +
      scale_alpha_continuous(range = c(0.35, 1), limits = c(0.5, 1), guide = "none") +
      labs(title = title) +
      theme_void(base_size = 10) +
      theme(plot.title = element_text(colour = ink, face = "bold", size = 10),
            legend.position = "bottom", legend.title = element_blank())
  }
  nw <- nwt |> filter(site_year == sy)
  panel(filter(e, n_detected > 0) |> mutate(prob = 1),
        sprintf("%s: recorded (%d links)", sy, nw$links_observed), legend = FALSE) +
    panel(filter(e, prob > threshold),
          sprintf("%s: inferred, P > %.1f (%d links)", sy, threshold,
                  sum(e$prob > threshold)))
}

# `pr` needs model 4's `rate` and the recorded `specimens` and `obs_rate`
# (specimens per sampling date) of each pair; `smax` sets the largest dot.
# viridis = TRUE shades the cells with rate_viridis instead of the blue ramp.
plot_rate <- function(sy, pr = m4_pairs, smax = NULL, viridis = FALSE) {
  d <- pr |> filter(site_year == sy)
  if (is.null(smax)) smax <- max(d$specimens)
  plant_ord <- d |> group_by(plant) |> summarise(k = sum(rate)) |> arrange(k) |> pull(plant)
  pol_ord <- d |> group_by(pollinator) |> summarise(k = sum(rate)) |> arrange(-k) |> pull(pollinator)
  d |>
    mutate(plant = factor(plant, levels = plant_ord), pollinator = factor(pollinator, levels = pol_ord)) |>
    ggplot(aes(pollinator, plant)) +
    geom_tile(aes(fill = pmax(rate, 1e-3)), colour = "white", linewidth = 0.4) +
    # white dots with a dark rim stay visible on both ends of viridis
    (if (viridis) geom_point(data = ~ filter(.x, n_detected > 0), aes(size = specimens),
                             shape = 21, fill = "white", colour = ink, stroke = 0.25)
     else geom_point(data = ~ filter(.x, n_detected > 0), aes(size = specimens), colour = ink, stroke = 0)) +
    scale_fill_gradientn(colours = if (viridis) rate_viridis else ramp_blue, trans = "log10",
                         limits = c(1e-3, 10), oob = scales::squish,
                         labels = scales::label_number(drop0trailing = TRUE),
                         name = "Expected specimens\nper date") +
    scale_size_area(max_size = 2.6, limits = c(0, smax), name = "Specimens recorded") +
    labs(x = NULL, y = NULL, title = sy,
         subtitle = sprintf("%.1f expected specimens per date, %.1f recorded",
                            sum(d$rate), sum(d$obs_rate))) +
    theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 6.5),
          axis.text.y = element_text(size = 7), panel.grid = element_blank(),
          legend.position = "right", legend.title = element_text(size = 9))
}

# the weighted networks of model 4: on the left the recorded pairs, weighted by
# the specimens netted per sampling date; on the right the inferred network,
# every pair with link probability above `threshold`, weighted by the
# expected specimens per date E[A lambda]. Both on one log viridis scale;
# `pr` as for plot_rate()
plot_bipartite_weighted <- function(sy, threshold = 0.5, pr = m4_pairs, nwt = m4_networks) {
  lay <- bip_layout(pr |> filter(site_year == sy), k = (pr |> filter(site_year == sy))$rate)
  e <- lay$edges; nodes <- lay$nodes
  panel <- function(edges, title, legend = TRUE) {
    ggplot() +
      # strongest links drawn last, on top
      geom_segment(data = arrange(edges, w), aes(x = 0, xend = 1, y = y_plant, yend = y_pol,
                                                  colour = w, linewidth = pmin(pmax(w, 1e-3), 10))) +
      bip_nodes(nodes) +
      # the scale of plot_rate(viridis = TRUE)
      scale_colour_gradientn(colours = rate_viridis, trans = "log10", limits = c(1e-3, 10),
                             oob = scales::squish, labels = scales::label_number(drop0trailing = TRUE),
                             name = "Specimens per date", guide = if (legend) "colourbar" else "none") +
      scale_linewidth_continuous(range = c(0.2, 1.4), trans = "log10", limits = c(1e-3, 10),
                                 guide = "none") +
      labs(title = title) +
      theme_void(base_size = 10) +
      theme(plot.title = element_text(colour = ink, face = "bold", size = 10),
            legend.position = "bottom", legend.title = element_text(size = 9, vjust = 0.8),
            legend.key.width = unit(1.6, "cm"), legend.key.height = unit(0.3, "cm"))
  }
  inf <- filter(e, prob > threshold)
  panel(filter(e, n_detected > 0) |> mutate(w = obs_rate),
        sprintf("%s: recorded (%d links, %.1f specimens per date)", sy, sum(e$n_detected > 0),
                sum(e$obs_rate)), legend = FALSE) +
    panel(mutate(inf, w = rate),
          sprintf("%s: inferred, P > %.1f (%d links, %.1f expected specimens per date)", sy,
                  threshold, nrow(inf), sum(e$rate)))
}
