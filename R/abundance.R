# Activity of bees and plants per site-year and sampling date, from the
# specimen table, for the abundance-driven detection model.
#
# Bee activity: number of specimens of a bee species netted on a sampling
#   date (all plants). Netting was standardised (1 h per transect, dates in
#   random order), so counts per date estimate how active a species was on
#   flowers that day, i.e. relative abundance x catchability.
# Plant visitation: number of bee specimens netted on a plant species on a
#   date. This mixes floral abundance and attractiveness and comes from the
#   same records as the links (no floral surveys per species are available).
#
# Both are fitted with the same Poisson-lognormal GLMM (lme4), over every
#   species of the site pool (recorded at the site in any year) x every date
#   the site-year was sampled, zeros included (doy scaled: (doy - 160) / 30):
#   count ~ doy + doy^2 + (1 + doy + doy^2 | species)   seasonal activity
#         + (1 | site_year) + (1 | species:site) + (1 | species:site_year)
#         + (1 | observation)                          overdispersion
# Activity = expected count on a date leaving out the observation-level
# effect (its variance enters as exp(sigma^2 / 2)), so it is a shrunk
# estimate rather than the raw count. (A negative binomial GAMM in mgcv did
# not finish in 15 min; this fits in under a minute.)
#
# Output (data/abundance/): bee_activity.csv, plant_activity.csv (one row per
#   species x site-year x date of the pool), fits.rds (model summaries).
# With ECO_HOLDOUT=1 the held-out dates (R/holdout.R) are left out of the fit
#   and of the species pools, but their activity is still predicted (held_out
#   column), into data/abundance_holdout/.
# Usage: Rscript R/abundance.R

suppressPackageStartupMessages({
  library(dplyr)
  library(lme4)
})

source("R/holdout.R")
load("data/spec.Rdata")              # spec: all dates, for prediction
spec_fit <- load_spec()              # without held-out dates if ECO_HOLDOUT=1

dates <- spec |>
  distinct(site_year = SiteYear, site = Site, Date, doy = JulianDate) |>
  arrange(site_year, doy)

# counts per species x site-year x date over the site pool, zeros included
pool_counts <- function(sp_col) {
  rec <- spec_fit |>
    transmute(site_year = SiteYear, site = Site, Date, species = .data[[sp_col]]) |>
    count(site_year, site, Date, species, name = "count")
  pool <- rec |> distinct(site, species)
  dates |>
    inner_join(pool, by = "site", relationship = "many-to-many") |>
    left_join(rec, by = c("site_year", "site", "Date", "species")) |>
    mutate(count = coalesce(count, 0L),
           species = factor(species),
           site_year = factor(site_year),
           sp_site = factor(paste(species, site)),
           sp_site_year = factor(paste(species, site_year)),
           doy_s = (doy - 160) / 30,
           held_out = !paste(site_year, Date) %in% paste(spec_fit$SiteYear, spec_fit$Date),
           count = if_else(held_out, NA_integer_, count))
}

fit_activity <- function(d) {
  d$obs <- factor(seq_len(nrow(d)))
  d$doy_s2 <- d$doy_s^2
  glmer(count ~ doy_s + doy_s2 + (1 + doy_s + doy_s2 | species) +
          (1 | site_year) + (1 | sp_site) + (1 | sp_site_year) + (1 | obs),
        family = poisson, data = d, nAGQ = 0,
        control = glmerControl(optimizer = "bobyqa", calc.derivs = FALSE))
}

# expected count per row, leaving out the observation-level effect
predict_activity <- function(fit, d) {
  d$doy_s2 <- d$doy_s^2
  s2_obs <- as.numeric(VarCorr(fit)$obs)
  eta <- predict(fit, newdata = d, type = "link",
                 re.form = ~ (1 + doy_s + doy_s2 | species) + (1 | site_year) +
                   (1 | sp_site) + (1 | sp_site_year),
                 allow.new.levels = TRUE)
  exp(eta + s2_obs / 2)
}

summarise_fit <- function(fit, d) {
  list(varcorr = as.data.frame(VarCorr(fit)),
       fixef = fixef(fit),
       species_coef = coef(fit)$species,   # seasonal curve per species
       s2_obs = as.numeric(VarCorr(fit)$obs),
       n = nrow(d),
       # site-year totals per species: observed vs fitted
       totals = d |> group_by(site_year, species) |>
         summarise(observed = sum(count), fitted = sum(activity), .groups = "drop"))
}

if (sys.nframe() == 0L) {
  out_dir <- out_path("data/abundance")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  fits <- list()
  for (what in c("bee", "plant")) {
    t0 <- Sys.time()
    d <- pool_counts(if (what == "bee") "GenusSpecies" else "PlantGenusSpecies")
    fit <- fit_activity(d[!d$held_out, ])
    d$activity <- predict_activity(fit, d)
    write.csv(select(d, site_year, site, Date, doy, species, count, activity, held_out),
              file.path(out_dir, sprintf("%s_activity.csv", what)), row.names = FALSE)
    fits[[what]] <- summarise_fit(fit, d[!d$held_out, ])
    tot <- fits[[what]]$totals
    cat(sprintf("%s: %d rows, %d species, site-year totals: cor(log1p obs, log1p fitted) = %.3f (%.1f min)\n",
                what, nrow(d), nlevels(d$species),
                cor(log1p(tot$observed), log1p(tot$fitted)),
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  saveRDS(fits, file.path(out_dir, "fits.rds"))
}
