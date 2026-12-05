# The prediction figures of the report's four example networks, drawn for
# every site-year: one PDF per model, one page per site-year, sorted by
# status, site and year. Each page has the link-probability matrix on top
# and the recorded and inferred networks below. Model 4 adds its
# interaction-rate matrix beside the first, and its networks are weighted:
# links coloured by specimens per date (viridis).
#
#   Rscript R/network_figures.R            models 1 to 4
#   Rscript R/network_figures.R 3 4        some of them
#
# Output: figures/networks/model_<n>.pdf. Needs the fits (results.rds) and
# pdfunite (poppler) to join the pages. Source from the repo root.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source("R/results.R")
source("R/network_plots.R")
theme_set(theme_report())

models <- commandArgs(trailingOnly = TRUE)
if (length(models) == 0) models <- as.character(1:4)
out_dir <- "figures/networks"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (!nzchar(Sys.which("pdfunite"))) stop("pdfunite (poppler) is needed to join the pages")

model_name <- c(`1` = "Model 1: pooled Beta", `2` = "Model 2: metaweb",
                `3` = "Model 3: metaweb + abundance", `4` = "Model 4: interaction rates")
spec <- load_spec()
specimens <- count(spec, site_year = SiteYear, plant = PlantGenusSpecies, pollinator = GenusSpecies,
                   name = "specimens")

draw_page <- function(sy, m, pr, nwt) {
  nw <- filter(nwt, site_year == sy)
  # sizes in inches, following the number of species: cells of 0.28 in, and
  # panels no smaller than the legends beside them
  pw <- max(0.28 * nw$n_pollinators, 1.8); ph <- max(0.28 * nw$n_plants, 1.8)
  leg <- theme(legend.box = "horizontal", legend.justification = "top")
  mats <- list(plot_matrix(sy, pr, nwt) + leg)
  if (m == "4") mats <- c(mats, list(plot_rate(sy, pr, viridis = TRUE) + leg + labs(title = "Interaction rate")))
  top <- wrap_plots(c(mats, list(plot_spacer()))) +
    plot_layout(widths = unit(c(rep(pw, length(mats)), 1), c(rep("in", length(mats)), "null")),
                heights = unit(ph, "in"))
  bip <- if (m == "4") plot_bipartite_weighted(sy, pr = pr, nwt = nwt) else
    plot_bipartite_pair(sy, pr = pr, nwt = nwt)
  bottom <- bip + plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
  # the matrix also needs room for its title and the angled bee names
  h_top <- ph + 2.6
  h_bottom <- 1.2 + 0.2 * max(nw$n_plants, nw$n_pollinators)
  w <- max(10, length(mats) * (pw + 5) + 0.5)
  page <- wrap_elements(top) / wrap_elements(bottom) +
    plot_layout(heights = c(h_top, h_bottom)) +
    plot_annotation(title = model_name[[m]],
                    theme = theme(plot.title = element_text(colour = ink_2, size = 10)))
  list(plot = page, width = w, height = h_top + h_bottom + 0.4)
}

for (m in models) {
  f <- read_model(paste0("model_", m))
  pr <- f$pairs
  if (m == "4") {
    pr <- pr |>
      left_join(specimens, by = c("site_year", "plant", "pollinator")) |>
      mutate(specimens = coalesce(specimens, 0L), obs_rate = specimens / n_dates)
  }
  nwt <- f$networks |>
    mutate(status = factor(status, levels = c("assembling", "mature", "unrestored"))) |>
    arrange(status, site, year)
  tmp <- tempfile("pages_"); dir.create(tmp)
  files <- character(nrow(nwt))
  for (i in seq_len(nrow(nwt))) {
    p <- draw_page(nwt$site_year[i], m, pr, nwt)
    files[i] <- file.path(tmp, sprintf("%03d.pdf", i))
    ggsave(files[i], p$plot, width = p$width, height = p$height, device = cairo_pdf)
  }
  out <- file.path(out_dir, sprintf("model_%s.pdf", m))
  if (system2("pdfunite", c(shQuote(files), shQuote(out))) != 0) stop("pdfunite failed for model ", m)
  unlink(tmp, recursive = TRUE)
  message(sprintf("model %s: %d site-years -> %s", m, nrow(nwt), out))
}
