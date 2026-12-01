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

# the specimen table the models see: full, or without the held-out dates
load_spec <- function() {
  e <- new.env()
  load("data/spec.Rdata", envir = e)
  spec <- e$spec
  if (holdout_on()) {
    h <- holdout_dates(spec)
    spec <- spec[!paste(spec$SiteYear, spec$Date) %in% paste(h$SiteYear, h$Date), ]
  }
  spec
}

out_path <- function(dir) if (holdout_on()) paste0(dir, "_holdout") else dir
