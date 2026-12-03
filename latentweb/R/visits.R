#' Visitation records on repeated sampling dates
#'
#' Collects the records of several networks (e.g. site-years), each sampled
#' on several dates, in the form every other function of the package takes.
#'
#' @param data A data frame with one row per specimen, or per
#'   network x date x plant x pollinator with a `count` column.
#' @param network,date,plant,pollinator Column names (strings).
#' @param site Column naming the place a network belongs to. Networks of the
#'   same site share a species pool in [fit_activity()]. Defaults to `network`.
#' @param doy Column with the day of year of the date. Computed from `date`
#'   when `NULL`.
#' @param count Column with the number of specimens of a row (`NULL`: 1).
#' @param dates Optional data frame of every sampling date (columns named as
#'   `network`, `date`, and `site`, `doy` if used), for dates on which nothing
#'   was recorded. By default the dates are those with records.
#' @return An object of class `visits`: a list with `records` (network, date,
#'   plant, pollinator, n) and `dates` (network, site, date, doy).
#' @export
visits <- function(data, network, date, plant, pollinator, site = network,
                   doy = NULL, count = NULL, dates = NULL) {
  data <- as.data.frame(data)
  get_dates <- function(d) {
    out <- data.frame(network = as.character(d[[network]]), site = as.character(d[[site]]),
                      date = as.character(d[[date]]), stringsAsFactors = FALSE)
    out$doy <- if (is.null(doy)) as.numeric(format(as.Date(out$date), "%j")) else as.numeric(d[[doy]])
    out <- unique(out)
    out <- out[order(out$network, out$date), ]
    rownames(out) <- NULL
    out
  }
  rec <- data.frame(network = as.character(data[[network]]), date = as.character(data[[date]]),
                    plant = as.character(data[[plant]]), pollinator = as.character(data[[pollinator]]),
                    stringsAsFactors = FALSE)
  if (anyNA(rec)) stop("missing values in network, date, plant or pollinator")
  n <- if (is.null(count)) rep(1L, nrow(rec)) else as.integer(data[[count]])
  k <- key(rec$network, rec$date, rec$plant, rec$pollinator)
  first <- !duplicated(k)
  rec <- rec[first, ]
  rec$n <- as.integer(rowsum(n, k, reorder = FALSE)[, 1])
  rec <- rec[rec$n > 0L, ]
  rec <- rec[order(rec$network, rec$date, rec$plant, rec$pollinator), ]
  rownames(rec) <- NULL
  dts <- get_dates(if (is.null(dates)) data else dates)
  if (anyDuplicated(key(dts$network, dts$date))) stop("a network x date has more than one site or day of year")
  if (!all(key(rec$network, rec$date) %in% key(dts$network, dts$date))) stop("records on dates missing from `dates`")
  structure(list(records = rec, dates = dts), class = "visits")
}

#' @export
print.visits <- function(x, ...) {
  cat(sprintf("<visits> %d networks, %d sampling dates, %d plants, %d pollinators, %d specimens\n",
              length(unique(x$dates$network)), nrow(x$dates), length(unique(x$records$plant)),
              length(unique(x$records$pollinator)), sum(x$records$n)))
  invisible(x)
}

#' Hold one sampling date out of every network
#'
#' One date, chosen at random, is removed from every network with at least
#' `min_dates` dates. Fit on `train`, with activities predicted on every date
#' (`fit_activity(train, dates = v$dates)`), then [score_heldout()] on `test`.
#'
#' @param v A [visits()] object.
#' @param min_dates Networks with fewer dates keep all of them.
#' @param seed Seed of the draw (the global random stream is left untouched).
#' @return A list with `train` and `test` ([visits()] objects) and `held`
#'   (the held-out network x date rows).
#' @export
hold_out_dates <- function(v, min_dates = 4L, seed = 20261204L) {
  stopifnot(inherits(v, "visits"))
  d <- v$dates
  old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = globalenv()))
  set.seed(seed)
  held <- do.call(rbind, lapply(split(d, d$network), function(x) {
    if (nrow(x) >= min_dates) x[sample.int(nrow(x), 1L), ] else NULL
  }))
  rownames(held) <- NULL
  hk <- key(held$network, held$date)
  sub <- function(keep_held) {
    r <- v$records[(key(v$records$network, v$records$date) %in% hk) == keep_held, ]
    dd <- d[(key(d$network, d$date) %in% hk) == keep_held, ]
    rownames(r) <- rownames(dd) <- NULL
    structure(list(records = r, dates = dd), class = "visits")
  }
  list(train = sub(FALSE), test = sub(TRUE), held = held)
}
