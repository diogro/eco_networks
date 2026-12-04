#' Detection models
#'
#' How a real link produces records on a sampling date.
#'
#' `detect_beta()`: a link is missed on a date with a probability that varies
#' across pairs as Beta(alpha, beta), integrated out. Needs no activities.
#'
#' `detect_rate()`: a link yields specimens at rate
#' `log lambda = b0 + b1 z(log pollinator activity) + b2 z(log plant
#' activity) (+ tau * eta)`. With `pair_strength`, `eta ~ N(0, 1)` is a
#' strength of the species pair shared by all networks, summed out on
#' Gauss-Hermite nodes. With `counts`, the number of specimens on a date is
#' negative binomial (mean lambda, shape phi) and the latent networks are
#' weighted. Otherwise a date is recorded with probability `1 - exp(-lambda)`.
#'
#' With `weights`, the strength of a pair is the integer weight `w` of its
#' metaweb link, `log lambda = b0 + b1 z(...) + b2 z(...) + log w`, and the
#' metaweb is a weighted network: the nested block model is a prior on the
#' weights as well as on the links, so that the strength of a pair borrows
#' from the pairs of the same groups (rgraphtool's
#' `latent_poisson_block_state()`). It replaces `pair_strength`.
#'
#' @param pair_strength Give every species pair its own strength?
#' @param counts Fit specimen counts instead of recorded / not recorded?
#' @param nodes Gauss-Hermite nodes for the pair strength.
#' @param weights Make the metaweb weighted, with the weight as pair strength?
#' @param w_max The largest metaweb weight.
#' @return A detection specification for [latent_model()].
#' @export
detect_rate <- function(pair_strength = FALSE, counts = FALSE, nodes = 15L, weights = FALSE, w_max = 30L) {
  weights <- isTRUE(weights)
  if (weights && isTRUE(pair_strength)) stop("`weights` replaces `pair_strength`: choose one")
  structure(list(type = "rate", pair_strength = isTRUE(pair_strength), counts = isTRUE(counts),
                 nodes = if (isTRUE(pair_strength)) as.integer(nodes) else 1L,
                 weights = weights, w_max = as.integer(w_max)), class = "lw_detection")
}

#' @rdname detect_rate
#' @export
detect_beta <- function() structure(list(type = "beta", pair_strength = FALSE, counts = FALSE, nodes = 1L,
                                         weights = FALSE), class = "lw_detection")

#' A latent network model
#'
#' Combines the three choices that distinguish the models.
#'
#' @param detection [detect_beta()] or [detect_rate()].
#' @param cooccurrence How a metaweb link becomes a local link: `"density"`,
#'   with a probability per network (`logit rho_k = u_k`, `u_k ~ N(mu,
#'   sigma^2)`), or `"overlap"`, which adds the seasonal overlap of the two
#'   species (`+ r1 log O_kij`) and needs activities.
#' @param sharing `"metaweb"`: one network of possible interactions with a
#'   nested block model, shared by all networks. `"none"`: a separate nested
#'   block model per network, which is then the whole prior of a link, so
#'   `cooccurrence` is not used and pair strengths are not available.
#' @return An object of class `latent_model`.
#' @examples
#' # pooled Beta detection, a block model per network
#' latent_model(detect_beta(), sharing = "none")
#' # the same detection with a shared metaweb
#' latent_model(detect_beta(), "density")
#' # activity-driven detection and co-occurrence from seasonal overlap
#' latent_model(detect_rate(), "overlap")
#' # pair strengths fitted to specimen counts: weighted latent networks
#' latent_model(detect_rate(pair_strength = TRUE, counts = TRUE), "overlap")
#' # the pair strength as the weight of the metaweb link
#' latent_model(detect_rate(weights = TRUE, counts = TRUE), "overlap")
#' @export
latent_model <- function(detection = detect_rate(TRUE, TRUE), cooccurrence = c("overlap", "density"),
                         sharing = c("metaweb", "none")) {
  stopifnot(inherits(detection, "lw_detection"))
  m <- list(detection = detection, cooccurrence = match.arg(cooccurrence), sharing = match.arg(sharing))
  if (m$sharing == "none") {
    if (detection$pair_strength || isTRUE(detection$weights)) stop("pair strengths and metaweb weights need a metaweb")
    m$cooccurrence <- "density"
  }
  m$needs_activity <- detection$type == "rate" || m$cooccurrence == "overlap"
  structure(m, class = "latent_model")
}

#' @export
print.latent_model <- function(x, ...) {
  d <- x$detection
  det <- if (d$type == "beta") "pooled Beta missed-link rate" else
    paste0("activity-driven rate", if (d$pair_strength) sprintf(" + pair strength (%d nodes)", d$nodes),
           if (isTRUE(d$weights)) sprintf(" x metaweb weight (up to %d)", d$w_max),
           if (d$counts) ", specimen counts (negative binomial)" else ", recorded / not recorded")
  cat("<latent_model>\n  sharing:      ", if (x$sharing != "metaweb") "a block model per network" else
    if (isTRUE(d$weights)) "weighted metaweb with a nested block model" else "metaweb with a nested block model",
      "\n  co-occurrence:", if (x$sharing != "metaweb") "none (the block model is the prior of a link)" else
        if (x$cooccurrence == "overlap") "network density + seasonal overlap" else "network density",
      "\n  detection:    ", det, "\n")
  invisible(x)
}
