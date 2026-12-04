# Held-out-date validation.
#
# With ECO_HOLDOUT=1 in the environment, every script in the pipeline drops
# one sampling date, chosen at random with a fixed seed, from each site-year
# with >= 4 dates (so >= 3 remain), and writes to "<out_dir>_holdout". The
# activity model still predicts activity on the held-out dates (from the
# seasonal curves, without their counts), so R/variants/holdout_check.R can ask each
# model which pairs should be recorded on them.
#
#   ECO_HOLDOUT=1 Rscript R/variants/abundance.R
#   ECO_HOLDOUT=1 Rscript R/variants/reconstruct_abundance.R chain <k>     (etc.)
#   Rscript R/variants/holdout_check.R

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
# surveys (R/variants/abundance.R), and every script reads and writes "<dir>_floral",
# so the fits without the surveys stay in place.
floral_on <- function() identical(Sys.getenv("ECO_FLORAL"), "1")

out_path <- function(dir) paste0(dir, if (floral_on()) "_floral", if (holdout_on()) "_holdout")

# Prediction for a pair given that its plant and its bee were both netted on
# the held-out date (R/variants/holdout_check.R): p / (p + (1 - p) A B), A (B) the
# chance that the bee (plant) is recorded with another of its partners in
# `d`, pairs treated as independent. `d`: one row per pair of a held-out
# date with site_year, plant, pollinator, p_rec and both_caught, grouped by
# whatever separates models (dplyr groups); NA where not both caught.
p_given_caught <- function(d) {
  g <- dplyr::group_vars(d)
  l0 <- log1p(-d$p_rec)
  key_b <- interaction(d[c(g, "site_year", "pollinator")], drop = TRUE)
  key_p <- interaction(d[c(g, "site_year", "plant")], drop = TRUE)
  lA <- ave(l0, key_b, FUN = sum) - l0
  lB <- ave(l0, key_p, FUN = sum) - l0
  AB <- -expm1(lA) * -expm1(lB)
  ifelse(d$both_caught, d$p_rec / (d$p_rec + (1 - d$p_rec) * AB), NA_real_)
}
