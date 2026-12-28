# Histogram of the interaction weights of a counts model (model 6 by
# default, or model 4), for the pairs recorded at least once in their
# site-year and for the pairs never recorded.
#
# The weight of a plant x bee pair of a site-year is the one of the weighted
# networks (R/network_plots.R): the expected specimens per sampling date,
# E[A lambda], posterior mean, averaged over the site-year's dates (`rate` in
# the pairs table of read_model()). A pair is recorded if it was netted on at
# least one date (n_detected > 0).
#
#   Rscript R/interaction_weights.R [model] [output dir]
#
# Output in figures/ (or `output dir`), suffix _<model> dropped for model_4:
#   interaction_weights[_<model>].pdf

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})
source("R/results.R")
source("R/network_plots.R")
theme_set(theme_report())

args <- commandArgs(trailingOnly = TRUE)
name <- if (length(args) >= 1) args[1] else "model_6"
out_dir <- if (length(args) >= 2) args[2] else "figures"
out <- file.path(out_dir, paste0("interaction_weights", if (name != "model_4") paste0("_", name), ".pdf"))

pairs <- read_model(name)$pairs
if (is.null(pairs$rate)) stop(name, " has no rates")
levs <- c("recorded", "not recorded")
pairs <- pairs |>
  mutate(group = factor(ifelse(n_detected > 0, levs[1], levs[2]), levels = levs))
summ <- pairs |>
  group_by(group) |>
  summarise(n = n(), median = median(rate), total = sum(rate), .groups = "drop") |>
  mutate(label = sprintf("%s: %s pairs, median %s, %.0f%% of the expected specimens",
                         group, format(n, big.mark = ","), signif(median, 2),
                         100 * total / sum(total)))
pal <- setNames(unname(pal_link[c("observed", "inferred")]), levs)

p <- ggplot(pairs, aes(rate, fill = group, colour = group)) +
  geom_histogram(binwidth = 0.1, boundary = 0, position = "identity", alpha = 0.45, linewidth = 0.25) +
  geom_vline(data = summ, aes(xintercept = median, colour = group), linetype = "dashed",
             linewidth = 0.5, show.legend = FALSE) +
  scale_x_log10(breaks = 10^(-4:1), labels = scales::label_number(drop0trailing = TRUE)) +
  scale_fill_manual(values = pal, labels = setNames(summ$label, summ$group)) +
  scale_colour_manual(values = pal, labels = setNames(summ$label, summ$group)) +
  guides(fill = guide_legend(ncol = 1), colour = guide_legend(ncol = 1)) +
  labs(x = "Interaction weight (expected specimens per sampling date, log scale)",
       y = "Plant x bee pairs of a site-year",
       title = sprintf("Interaction weights of recorded and unrecorded pairs (%s)",
                       sub("_", " ", name)),
       subtitle = "Posterior mean of E[A lambda] per pair and site-year. Dashed lines: medians")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
ggsave(out, p, width = 8, height = 5)
cat("wrote", out, "\n")
print(as.data.frame(summ[c("group", "n", "median", "total")]))
