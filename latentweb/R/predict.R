#' Predict records on new sampling dates
#'
#' The probability that each local pair is recorded on dates the model did
#' not see, averaged over stored posterior draws of the links, the pair
#' strengths and the detection parameters.
#'
#' @param fit A `latent_fit` (with stored draws: `store_every > 0`).
#' @param dates A data frame of dates to predict (columns network, date).
#' @param activity Activities covering those dates. Not needed after
#'   [detect_beta()].
#' @return One row per local pair x date with `p_rec`.
#' @export
predict_dates <- function(fit, dates, activity = NULL) {
  X <- fit$data; loc <- X$loc
  det <- build_detection(fit$model$detection, X, fit$control)
  dates <- dates[dates$network %in% X$networks, ]
  by_net <- split(as.character(dates$date), dates$network)
  nd <- lengths(by_net)[loc$network]; nd[is.na(nd)] <- 0L
  i <- rep(loc$dyad, nd)
  new <- data.frame(network = loc$network[i], date = unlist(by_net[loc$network], use.names = FALSE),
                    plant = loc$plant[i], pollinator = loc$pollinator[i],
                    n = loc$n_dates[i], x = loc$n_detected[i], stringsAsFactors = FALSE)
  if (fit$model$detection$type == "rate") {
    if (is.null(activity)) stop("`activity` on the new dates is needed")
    act <- function(tab, sp) {
      a <- tab$activity[match(key(new$network, new$date, sp), key(tab$network, tab$date, tab$species))]
      if (anyNA(a)) stop("activity missing for some species x date")
      log(a)
    }
    new$za <- act(activity$pollinator, new$pollinator) - X$centre[["pollinator"]]
    new$zb <- act(activity$plant, new$plant) - X$centre[["plant"]]
  }
  q <- fit$control$q
  p <- rowMeans(sapply(fit$chains, function(ch) {
    s <- seq_len(ch$store$i)
    if (!length(s)) stop("the fit has no stored draws (control$store_every = 0)")
    rowMeans(sapply(s, function(j) {
      pA <- ch$store$pA[i, j]
      x <- if (is.null(ch$store$node)) 0 else det$nodes$x[ch$store$node[loc$mw[i], j]]   # no pair strength
      d <- det$p_record(ch$store$nat[j, ], x, new)
      pA * d + (1 - pA) * q
    }))
  }))
  cbind(new[, c("network", "date", "plant", "pollinator")], p_rec = p)
}

#' Score predictions on held-out dates
#'
#' Compares [predict_dates()] with what was recorded on the held-out dates.
#' A model cannot be judged on a pair whose species were not there that day,
#' so the main score is conditional: among pairs whose plant and pollinator
#' were both netted on the date (with any partner), the probability
#' `p / (p + (1 - p) A B)`, where `A` (`B`) is the chance that the pollinator
#' (plant) is recorded with another of its partners, pairs taken as
#' independent.
#'
#' @param fit A `latent_fit` of the training records.
#' @param test The held-out records ([hold_out_dates()]`$test`).
#' @param activity Activities covering the held-out dates.
#' @return A list with `pairs` (one row per local pair x held-out date:
#'   `p_rec`, `recorded`, `both_caught`, `p_cond`) and `summary` (mean log
#'   score per pair-date, unconditional and given the species; records
#'   observed and expected).
#' @export
score_heldout <- function(fit, test, activity = NULL) {
  stopifnot(inherits(test, "visits"))
  d <- predict_dates(fit, test$dates, activity)
  r <- test$records
  d$recorded <- key(d$network, d$date, d$plant, d$pollinator) %in% key(r$network, r$date, r$plant, r$pollinator)
  d$both_caught <- key(d$network, d$date, d$plant) %in% key(r$network, r$date, r$plant) &
    key(d$network, d$date, d$pollinator) %in% key(r$network, r$date, r$pollinator)
  l0 <- log1p(-d$p_rec)
  lA <- stats::ave(l0, key(d$network, d$date, d$pollinator), FUN = sum) - l0
  lB <- stats::ave(l0, key(d$network, d$date, d$plant), FUN = sum) - l0
  AB <- -expm1(lA) * -expm1(lB)
  d$p_cond <- ifelse(d$both_caught, d$p_rec / (d$p_rec + (1 - d$p_rec) * AB), NA_real_)
  ls <- function(p, y) mean(ifelse(y, log(p), log1p(-p)))
  bc <- d$both_caught
  list(pairs = d, summary = data.frame(
    n_pair_dates = nrow(d), records = sum(d$recorded), expected = sum(d$p_rec), log_score = ls(d$p_rec, d$recorded),
    n_both_caught = sum(bc), expected_given_species = sum(d$p_cond[bc]),
    log_score_given_species = ls(d$p_cond[bc], d$recorded[bc])))
}

#' Stored posterior draws
#'
#' The links, pair strengths and parameters of the draws a fit stores for
#' prediction, with the rate the model gives a link on every pair-date it was
#' fitted to. What a posterior predictive check needs, computed by the
#' model's own detection module, so it holds for every detection model.
#'
#' @param fit A `latent_fit` with stored draws (`store_every > 0`).
#' @param chain,draw Vectors of the same length: the position of a chain in
#'   `fit$chains`, and the index of a stored draw in it (1 to
#'   `fit$chains[[chain]]$store$i`). By default every stored draw.
#' @param FUN Applied to each draw, to keep only what is needed of it.
#' @return A list with the value of `FUN` for every draw. A draw is a list
#'   with `chain`, `draw`, `par` (the parameters on their natural scale),
#'   `p_link` (per local pair, the probability of a link given the draw's pair
#'   strength, metaweb and parameters; the rows of [local_links()]), and, for
#'   rate models, `rate`: the expected specimens per date given a link, one
#'   per pair-date the model was fitted to (the rows of `fit$data$dd`: local
#'   pair `dyad`, `date`, specimens `n`).
#' @export
posterior_draws <- function(fit, chain = NULL, draw = NULL, FUN = identity) {
  if (is.null(chain)) {
    ns <- vapply(fit$chains, function(ch) ch$store$i, 0L)
    chain <- rep(seq_along(ns), ns); draw <- sequence(ns)
  }
  stopifnot(length(chain) == length(draw))
  X <- fit$data; loc <- X$loc; dd <- X$dd
  det <- build_detection(fit$model$detection, X, fit$control)
  new <- if (!is.null(det$rate)) data.frame(network = loc$network[dd$dyad], date = dd$date,
                                            plant = loc$plant[dd$dyad], za = dd$za, zb = dd$zb,
                                            stringsAsFactors = FALSE)
  mw <- loc$mw[dd$dyad]
  lapply(seq_along(chain), function(r) {
    s <- fit$chains[[chain[r]]]$store; j <- draw[r]
    if (j < 1L || j > s$i) stop("draw ", j, " is not stored in chain ", chain[r])
    out <- list(chain = chain[r], draw = j, par = s$nat[j, ], p_link = s$pA[, j])
    if (!is.null(new)) out$rate <- det$rate(out$par, if (is.null(s$node)) 0 else det$nodes$x[s$node[mw, j]], new)
    FUN(out)
  })
}
