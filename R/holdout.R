# Held-out-date validation.
#
# With ECO_HOLDOUT=1 in the environment, every script in the pipeline drops
# one sampling date, chosen at random with a fixed seed, from each site-year
# with >= 4 dates (so >= 3 remain), and writes to "<out_dir>_holdout". The
# activity model still predicts activity on the held-out dates (from the
# seasonal curves, without their counts), so R/holdout_check.R can ask each
# model which pairs should be recorded on them.
#
#   ECO_HOLDOUT=1 Rscript R/abundance.R
#   ECO_HOLDOUT=1 Rscript R/reconstruct_pooled.R chain <k>     (etc.)
#   Rscript R/holdout_check.R

source("R/plant_names.R")

holdout_on <- function() identical(Sys.getenv("ECO_HOLDOUT"), "1")

# site-year x date pairs held out (computed from the full specimen table)
holdout_dates <- function(spec, min_dates = 4L, seed = 20261204L) {
  d <- unique(spec[, c("SiteYear", "Date")])
  d <- d[order(d$SiteYear, d$Date), ]
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv()))
  set.seed(seed)
  out <- lapply(split(d, d$SiteYear), function(x) {
    if (nrow(x) >= min_dates) x[sample.int(nrow(x), 1L), ] else NULL
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}

# the specimen table the models see, with plant synonyms merged
# (R/plant_names.R): full, or without the held-out dates
load_spec <- function(holdout = holdout_on()) {
  e <- new.env()
  load("data/spec.Rdata", envir = e)
  spec <- e$spec
  spec$PlantGenusSpecies <- canon_plant(spec$PlantGenusSpecies)
  if (holdout) {
    h <- holdout_dates(spec)
    spec <- spec[!paste(spec$SiteYear, spec$Date) %in% paste(h$SiteYear, h$Date), ]
  }
  spec
}

# With ECO_FLORAL=1 the plant activity model also uses the floral quadrat
# surveys (R/abundance.R), and every script reads and writes "<dir>_floral",
# so the fits without the surveys stay in place.
floral_on <- function() identical(Sys.getenv("ECO_FLORAL"), "1")

out_path <- function(dir) paste0(dir, if (floral_on()) "_floral", if (holdout_on()) "_holdout")
