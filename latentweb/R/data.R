# The tables the sampler works on, from a visits object (and activities):
#   loc  one row per local pair: a plant and a pollinator both recorded in a
#        network (k), with its dates sampled and recorded, its seasonal
#        overlap, and its index in the metaweb (full: P x B matrix, row-major;
#        mw: among the metaweb pairs that co-occur somewhere, cp)
#   dd   one row per local pair x sampling date: det (recorded), n
#        (specimens), za / zb (centred log pollinator / plant activity)
latent_data <- function(v, activity = NULL) {
  stopifnot(inherits(v, "visits"))
  rec <- v$records
  nets <- sort(unique(rec$network))
  plants <- sort(unique(rec$plant)); bees <- sort(unique(rec$pollinator))
  P <- length(plants); B <- length(bees)

  loc <- do.call(rbind, lapply(nets, function(nw) {
    r <- rec[rec$network == nw, ]
    g <- expand.grid(plant = sort(unique(r$plant)), pollinator = sort(unique(r$pollinator)),
                     stringsAsFactors = FALSE)
    data.frame(network = nw, g, stringsAsFactors = FALSE)
  }))
  loc$dyad <- seq_len(nrow(loc))
  loc$k <- match(loc$network, nets)
  loc$pi <- match(loc$plant, plants); loc$bj <- match(loc$pollinator, bees)
  loc$full <- (loc$pi - 1L) * B + loc$bj

  dates <- v$dates[v$dates$network %in% nets, ]
  by_net <- split(dates$date, dates$network)
  nd <- lengths(by_net)[loc$network]
  dd <- data.frame(dyad = rep(loc$dyad, nd), date = unlist(by_net[loc$network], use.names = FALSE),
                   stringsAsFactors = FALSE)
  i <- dd$dyad
  n <- rec$n[match(key(loc$network[i], dd$date, loc$plant[i], loc$pollinator[i]),
                   key(rec$network, rec$date, rec$plant, rec$pollinator))]
  dd$n <- ifelse(is.na(n), 0L, n)
  dd$det <- as.integer(dd$n > 0L)
  loc$n_dates <- as.integer(nd)
  loc$n_detected <- as.integer(rowsum(dd$det, dd$dyad)[, 1])

  centre <- NULL
  if (!is.null(activity)) {
    stopifnot(inherits(activity, "activity"))
    act <- function(tab, sp) {
      a <- tab$activity[match(key(loc$network[i], dd$date, sp[i]), key(tab$network, tab$date, tab$species))]
      if (anyNA(a)) stop("activity missing for some species x date of the networks")
      a
    }
    la <- log(act(activity$pollinator, loc$pollinator)); lb <- log(act(activity$plant, loc$plant))
    centre <- c(pollinator = mean(la), plant = mean(lb))
    dd$za <- la - centre[["pollinator"]]; dd$zb <- lb - centre[["plant"]]
    pa <- exp(la) / rowsum(exp(la), dd$dyad)[dd$dyad, 1]
    pb <- exp(lb) / rowsum(exp(lb), dd$dyad)[dd$dyad, 1]
    loc$overlap <- pmin(rowsum(sqrt(pa * pb), dd$dyad)[, 1], 1)   # Bhattacharyya coefficient
    loc$lov <- log(loc$overlap)
  }

  cp <- unique(loc[, c("full", "pi", "bj")])
  cp <- cp[order(cp$full), ]
  loc$mw <- match(loc$full, cp$full)
  inc <- matrix(0, P, B, dimnames = list(plants, bees))
  inc[cbind(loc$pi, loc$bj)[loc$n_detected > 0, , drop = FALSE]] <- 1
  rownames(loc) <- rownames(cp) <- NULL
  list(loc = loc, dd = dd, cp = cp, inc = inc, plants = plants, bees = bees, P = P, B = B,
       K = length(nets), networks = nets, centre = centre, dates = dates)
}

# metaweb state's current weights as a vector over the P x B matrix (row-major)
metaweb_weights <- function(st, P, B) {
  le <- st$latent_edges
  u <- pmin(le[, 1L], le[, 2L]); v <- pmax(le[, 1L], le[, 2L])
  w <- integer(P * B)
  w[(u - 1L) * B + (v - P)] <- as.integer(st$latent_weights)
  w
}
