# The hedgerow data as the objects the models take.
#
# data/spec.Rdata holds `spec`, one row per netted bee specimen of the 129
# site-years of Palumbo Gaiarsa et al. 2025 (SiteYear, Site, Date,
# JulianDate, GenusSpecies = bee, PlantGenusSpecies). Plant synonyms are
# merged first (R/plant_names.R).
#
#   load_spec()         the specimen table
#   hedgerow_visits()   the same as a latentweb `visits` object
#   site_years()        one row per site-year: status, years since planting,
#                       dates, specimens, species and recorded links
#   prepare_inputs()    records and activities of a fit, on all dates or
#                       without the held-out ones; read_inputs() reads them
#   model_dir()         where the fits of a model are kept
# Source from the repo root.

source("R/plant_names.R")

load_spec <- function() {
  e <- new.env()
  load("data/spec.Rdata", envir = e)
  spec <- e$spec
  spec$PlantGenusSpecies <- canon_plant(spec$PlantGenusSpecies)
  spec
}

hedgerow_visits <- function(spec = load_spec()) {
  latentweb::visits(spec, network = "SiteYear", date = "Date", plant = "PlantGenusSpecies",
                    pollinator = "GenusSpecies", site = "Site", doy = "JulianDate")
}

site_years <- function(spec = load_spec()) {
  status <- c(maturing = "assembling", mature = "mature", control = "unrestored")
  n_unique <- function(x) tapply(x, spec$SiteYear, function(v) length(unique(v)))
  first <- !duplicated(spec$SiteYear)
  out <- data.frame(site_year = spec$SiteYear[first], site = spec$Site[first],
                    year = as.integer(spec$Year[first]), status = unname(status[spec$SiteStatus[first]]),
                    ypr = as.integer(spec$ypr[first]), stringsAsFactors = FALSE)
  out$ypr[out$status != "assembling"] <- NA_integer_
  out <- out[order(out$site_year), ]
  sy <- out$site_year
  out$n_dates <- as.integer(n_unique(spec$Date)[sy])
  out$n_specimens <- as.integer(table(spec$SiteYear)[sy])
  out$n_plants <- as.integer(n_unique(spec$PlantGenusSpecies)[sy])
  out$n_pollinators <- as.integer(n_unique(spec$GenusSpecies)[sy])
  out$n_links <- as.integer(n_unique(paste(spec$PlantGenusSpecies, spec$GenusSpecies))[sy])
  rownames(out) <- NULL
  out
}

# Records and activities of a fit. On the held-out design one random date is
# dropped from every site-year with at least four, and the activities are
# fitted to the remaining dates and predicted on all of them.
# Saved by R/activity.R in data/activity/, and read from there afterwards.
input_file <- function(holdout) file.path("data/activity", if (holdout) "holdout.rds" else "all.rds")

prepare_inputs <- function(holdout = FALSE) {
  v <- hedgerow_visits()
  ho <- latentweb::hold_out_dates(v)
  train <- if (holdout) ho$train else v
  list(train = train, test = if (holdout) ho$test, held = ho$held,
       activity = latentweb::fit_activity(train, dates = v$dates))
}

read_inputs <- function(holdout = FALSE) {
  f <- input_file(holdout)
  if (!file.exists(f)) stop(f, " is missing: run `Rscript R/activity.R` first")
  readRDS(f)
}

model_dir <- function(name, holdout = FALSE) file.path("data", paste0(name, if (holdout) "_holdout"))
