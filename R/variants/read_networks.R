# Build one bipartite plant--pollinator graph per site-year with rgraphtool.
#
# Source: data/spec.Rdata (one row per net-collected bee specimen, already
# filtered to the 129 site-years used in Palumbo Gaiarsa et al. 2025). The
# topology of every graph matches data/all_networks_years_2020.Rdata exactly.
#
# Graph layout (rgraphtool bipartite convention):
#   vertex "type": FALSE = plant, TRUE = pollinator; vertex "name": species
#   graph  "dim_labels" = c("plant", "pollinator")
#
# Edge properties (one edge per observed plant--pollinator pair):
#   visits      total specimens of the pair in the site-year (integer)
#   n_detected  number of sampling dates on which the pair was seen (integer)
#   mean_visits the weight used in the paper: mean visits per SampleRound,
#               over rounds where the pair was seen (see note below)
#
# Graph properties: site_year, site, year, status, ypr, n_dates
#   status  paper naming: assembling / mature / unrestored
#   ypr     years post restoration as coded in spec (assembling sites only,
#           NA otherwise). Caveats: Barger.2006 predates planting but is coded
#           0 like Barger.2007; Johnston and RLong have no ypr.
#   n_dates number of sampling dates in that site-year (measurement effort)
#
# Note: SampleRound is 1 for most site-years even with several sampling dates,
# so mean_visits is a mean for some networks and a total for others. Prefer
# visits / n_detected / n_dates.
#
# With ECO_HOLDOUT=1 the networks are built without the held-out dates
# (R/variants/holdout.R) and the check against the published topology is skipped.
#
# Usage: source("R/variants/read_networks.R") gives `nets_rgt` (named list of graphs)
# and `net_meta` (one row per site-year). Run as a script to also write
# data/gt/<Site.Year>.gt.gz and data/gt/net_meta.csv.

suppressPackageStartupMessages({
  library(dplyr)
  library(rgraphtool)
})

status_labels <- c(maturing = "assembling", mature = "mature",
                   control = "unrestored")

source("R/variants/holdout.R")
spec <- load_spec()   # without the held-out dates if ECO_HOLDOUT=1
load("data/all_networks_years_2020.Rdata")   # nets (published weights)
# plant synonyms merged as in the specimen table (R/plant_names.R)
published_nets <- lapply(nets, function(m) rowsum(m, canon_plant(rownames(m))))
rm(nets)

spec <- spec |>
  mutate(status = unname(status_labels[SiteStatus]))

net_meta <- spec |>
  group_by(site_year = SiteYear) |>
  summarise(site = first(Site),
            year = as.integer(first(Year)),
            status = first(status),
            ypr = if (first(status) == "assembling") as.integer(first(ypr)) else NA_integer_,
            n_dates = n_distinct(Date),
            n_specimens = n(),
            .groups = "drop")

pair_counts <- spec |>
  count(SiteYear, PlantGenusSpecies, GenusSpecies, Date, name = "visits") |>
  group_by(SiteYear, PlantGenusSpecies, GenusSpecies) |>
  summarise(visits = sum(visits), n_detected = n(), .groups = "drop")

build_site_year_graph <- function(sy) {
  pc <- pair_counts[pair_counts$SiteYear == sy, ]
  plants <- sort(unique(pc$PlantGenusSpecies))
  pols <- sort(unique(pc$GenusSpecies))

  edge_matrix <- function(values) {
    m <- matrix(0, length(plants), length(pols),
                dimnames = list(plant = plants, pollinator = pols))
    m[cbind(match(pc$PlantGenusSpecies, plants), match(pc$GenusSpecies, pols))] <- values
    m
  }
  visits <- edge_matrix(pc$visits)
  published <- published_nets[[sy]][plants, pols]

  # bipartite_graph() adds edges for nonzero cells in row-major order, so
  # every covariate below lines up with the edges of `visits`.
  g <- bipartite_graph(visits, weight_mode = "weight", weight_name = "visits",
                       covariates = list(n_detected = edge_matrix(pc$n_detected),
                                         mean_visits = published))

  meta <- net_meta[net_meta$site_year == sy, ]
  for (p in c("site_year", "site", "year", "status", "ypr", "n_dates")) {
    graph_set_graph_property(g, p, meta[[p]])
  }
  g
}

nets_rgt <- lapply(setNames(nm = net_meta$site_year), build_site_year_graph)

net_meta <- net_meta |>
  mutate(n_plants = vapply(nets_rgt, function(g) sum(!graph_vertex_property(g, "type")), 0L),
         n_pollinators = vapply(nets_rgt, function(g) sum(graph_vertex_property(g, "type")), 0L),
         n_links = vapply(nets_rgt, graph_num_edges, 0))

# Sanity checks against the published networks.
stopifnot(
  setequal(names(nets_rgt), names(published_nets)),
  all(vapply(nets_rgt, is_bipartite, TRUE)),
  holdout_on() || all(mapply(function(g, m) {
    inc <- as_incidence_matrix(g)
    identical(dim(inc), dim(m)) && all((inc > 0) == (m[rownames(inc), colnames(inc)] > 0))
  }, nets_rgt, published_nets[names(nets_rgt)])),
  all(vapply(nets_rgt, function(g) {
    all(graph_edge_property(g, "n_detected") <= graph_graph_property(g, "n_dates"))
  }, TRUE))
)

if (sys.nframe() == 0L) {
  out_dir <- "data/gt"
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  for (sy in names(nets_rgt)) {
    write_gt(nets_rgt[[sy]], file.path(out_dir, paste0(sy, ".gt.gz")))
  }
  write.csv(net_meta, file.path(out_dir, "net_meta.csv"), row.names = FALSE)

  cat(sprintf("Wrote %d networks to %s/\n", length(nets_rgt), out_dir))
  print(count(net_meta, status))
  print(summary(select(net_meta, n_dates, n_plants, n_pollinators, n_links)))
}
