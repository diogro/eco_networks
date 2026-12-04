# Read the fits back for the reports, with the names of this study: a
# network is a site-year and a pollinator is a bee.
#
#   read_model("model_3")   the tables of a fit (R/run_model.R):
#       pairs     one row per plant x bee pair of a site-year: n_dates,
#                 n_detected, prob (of a link), prob_chain_range, and where
#                 the model has them overlap, prob_metaweb, rate
#       networks  one row per site-year: links observed and expected, with
#                 the columns of site_years()
#       metaweb   one row per plant x bee pair of the study (models 2 to 5)
#       params    posterior draws (chain, iter, kept)
#       dates     one row per pair and sampling date: n, det, za, zb and the
#                 activities (models 3 to 5)
#   read_activity()         the activity tables and model summaries
# Source from the repo root.

source("R/data.R")

read_model <- function(name, holdout = FALSE) {
  f <- file.path(model_dir(name, holdout), "results.rds")
  if (!file.exists(f)) stop(f, " is missing: fit the model first (R/", name, ".R)")
  r <- readRDS(f)
  pairs <- r$local
  names(pairs)[names(pairs) == "network"] <- "site_year"
  pairs <- cbind(pairs["site_year"], dyad = seq_len(nrow(pairs)), pairs[names(pairs) != "site_year"])
  networks <- r$networks
  names(networks)[names(networks) == "network"] <- "site_year"
  networks$max_prob_chain_range <- as.numeric(tapply(pairs$prob_chain_range, pairs$site_year, max)[networks$site_year])
  networks <- merge(networks, site_years(), by = "site_year", sort = FALSE)
  params <- r$params
  if (is.null(r$metaweb)) params$latent_links <- params$local_links
  dates <- r$dates
  if (!is.null(dates)) {
    dates <- cbind(pairs[dates$dyad, c("site_year", "plant", "pollinator")], Date = dates$date,
                   dates[c("dyad", "n", "det", "za", "zb")])
    dates$bee_act <- exp(dates$za + r$centre[["pollinator"]])
    dates$plant_act <- exp(dates$zb + r$centre[["plant"]])
    rownames(dates) <- NULL
  }
  list(pairs = pairs, networks = networks, metaweb = r$metaweb, params = params, dates = dates,
       score = r$score, observed = r$observed, minutes = r$minutes)
}

read_activity <- function(holdout = FALSE) {
  act <- read_inputs(holdout)$activity
  tab <- function(d) data.frame(site_year = d$network, site = d$site, Date = d$date, doy = d$doy,
                                species = d$species, count = d$count, activity = d$activity,
                                held_out = d$predicted_only, stringsAsFactors = FALSE)
  # site-year totals per species, recorded and expected, over the fitted dates
  totals <- function(d) {
    d <- d[!d$held_out, ]
    out <- aggregate(cbind(observed = count, fitted = activity) ~ site_year + species, d, sum)
    out[order(out$site_year, out$species), ]
  }
  bee <- tab(act$pollinator); plant <- tab(act$plant)
  list(bee = bee, plant = plant,
       fits = list(bee = c(act$fits$pollinator, list(totals = totals(bee))),
                   plant = c(act$fits$plant, list(totals = totals(plant)))))
}
