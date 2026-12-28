# Expected and recorded interactions of one bee, with their weights, under a
# counts model (model 6 by default, or model 4).
#
# For every plant the bee co-occurs with, pooled over the bee's site-years:
#   recorded  the specimens netted on the plant
#   expected  the specimens the model expects over the same sampling dates,
#             sum over site-years of E[A lambda] per date x the dates sampled
#             (`rate` x `n_dates` in the pairs table of read_model())
#   link      the posterior probability of a link, mean over the site-years
# Both weights are in specimens, so they can be read against each other.
#
#   Rscript R/bee_interactions.R "<bee>" [model] [output dir]
#
# Output in figures/ (or `output dir`):
#   bee_interactions_<bee>_<model>.pdf and .png

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source("R/results.R")
source("R/network_plots.R")
theme_set(theme_report())

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop('usage: Rscript R/bee_interactions.R "<bee>" [model] [output dir]')
bee <- args[1]
name <- if (length(args) >= 2) args[2] else "model_6"
out_dir <- if (length(args) >= 3) args[3] else "figures"

r <- read_model(name)
if (is.null(r$pairs$rate)) stop(name, " has no rates")
if (!bee %in% r$pairs$pollinator) stop(bee, " is not a bee of ", name)
n_dyad <- r$dates |> group_by(dyad) |> summarise(n = sum(n), .groups = "drop")
pairs <- r$pairs |> filter(pollinator == bee) |> left_join(n_dyad, by = "dyad")
tab <- pairs |>
  group_by(plant) |>
  summarise(site_years = n(), recorded = sum(n), expected = sum(rate * n_dates),
            prob = mean(prob), .groups = "drop") |>
  arrange(expected) |>
  mutate(plant = factor(plant, levels = plant))

pal <- c(expected = unname(pal_link["inferred"]), recorded = unname(pal_link["observed"]))
weights <- ggplot(tab, aes(y = plant)) +
  geom_col(aes(x = expected, fill = "expected"), width = 0.7, alpha = 0.75) +
  geom_point(data = ~ filter(.x, recorded > 0), aes(x = recorded, colour = "recorded"), size = 2.6) +
  geom_text(data = ~ filter(.x, recorded > 0), aes(x = recorded, label = recorded),
            colour = pal[["recorded"]], hjust = -1, size = 3.2) +
  scale_fill_manual(values = pal["expected"], labels = "expected (model)") +
  scale_colour_manual(values = pal["recorded"], labels = "recorded") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Specimens over the sampling dates", y = NULL) +
  theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(face = "italic", colour = ink))
links <- ggplot(tab, aes(prob, plant)) +
  geom_segment(aes(x = 0, xend = prob, yend = plant), colour = grid_col, linewidth = 0.6) +
  geom_point(aes(colour = recorded > 0), size = 2.2, show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = pal[["recorded"]], `FALSE` = pal[["expected"]])) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
  labs(x = "P(link)", y = NULL) +
  theme(panel.grid.major.y = element_blank(), axis.text.y = element_blank())

p <- weights + links + plot_layout(widths = c(3, 1)) +
  plot_annotation(
    title = sprintf("%s: expected and recorded interactions (%s)", bee, sub("_", " ", name)),
    subtitle = sprintf("%d specimens recorded on %d plants, %.1f expected over %d co-occurring plants in %d site-years",
                       sum(tab$recorded), sum(tab$recorded > 0), sum(tab$expected), nrow(tab),
                       n_distinct(pairs$site_year)),
    theme = theme(plot.title = element_text(colour = ink, face = "bold"),
                  plot.subtitle = element_text(colour = ink_2)))

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out <- file.path(out_dir, sprintf("bee_interactions_%s_%s", gsub("[^A-Za-z0-9]+", "_", bee), name))
h <- 2 + 0.22 * nrow(tab)
ggsave(paste0(out, ".pdf"), p, width = 9, height = h)
ggsave(paste0(out, ".png"), p, width = 9, height = h, dpi = 300, bg = "white")
cat("wrote", paste0(out, ".pdf"), "and .png\n")
