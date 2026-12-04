#' Fit a latent network model
#'
#' @param v A [visits()] object.
#' @param model A [latent_model()].
#' @param activity An `activity` object ([fit_activity()] or [as_activity()]).
#'   Needed by models with activity-driven detection or seasonal overlap.
#' @param chains Number of chains.
#' @param chain_ids The chain numbers to run, which set their seeds. Run e.g.
#'   `chain_ids = 3` alone in one process and combine the fits with `c()`.
#' @param warmup,iter Warm-up iterations (discarded, proposals adapt) and
#'   iterations kept, per chain.
#' @param cores Chains run in parallel (forked processes).
#' @param control A list overriding sampler settings: `sweeps` (block-model
#'   sweeps per iteration, 10), `init_sweeps` (2000), `h_steps` (rounds of
#'   detection updates per iteration, 5), `store_every` (kept iterations
#'   between stored draws for prediction, 20; 0 stores none), `q` (false
#'   record rate per date, 1e-4), `prior_sd` (2), `adapt_every` (200),
#'   `refresh` (progress message every so many iterations, 0 for none),
#'   `seed`, and `workers` (without a metaweb: forked processes that share
#'   the networks of one chain, 1).
#' @return An object of class `latent_fit`. See [local_links()],
#'   [metaweb_links()], [network_summary()], [parameters()],
#'   [predict_dates()].
#' @export
fit_latent <- function(v, model = latent_model(), activity = NULL, chains = 4L, warmup = 10000L,
                       iter = 10000L, chain_ids = seq_len(chains), cores = length(chain_ids),
                       control = list()) {
  stopifnot(inherits(model, "latent_model"))
  if (model$needs_activity && is.null(activity)) stop("this model needs `activity`: see fit_activity()")
  chain_ids <- as.integer(chain_ids)
  ctl <- utils::modifyList(list(sweeps = 10L, init_sweeps = 2000L, h_steps = 5L, store_every = 20L,
                                q = 1e-4, prior_sd = 2, adapt_every = 200L, refresh = 1000L,
                                seed = 20261206L, workers = 1L), control)
  ctl$warmup <- as.integer(warmup); ctl$iter <- as.integer(iter)
  X <- latent_data(v, activity)
  run <- function(k) if (model$sharing == "none") run_chain_none(k, X, model, ctl) else run_chain(k, X, model, ctl)
  ch <- if (cores > 1L && length(chain_ids) > 1L) {
    parallel::mclapply(chain_ids, run, mc.cores = min(cores, length(chain_ids)), mc.preschedule = FALSE)
  } else lapply(chain_ids, run)
  bad <- vapply(ch, inherits, TRUE, what = "try-error")
  if (any(bad)) stop("chain ", chain_ids[bad][1L], " failed: ", as.character(ch[bad][[1L]]))
  structure(list(chains = ch, data = X, model = model, control = ctl), class = "latent_fit")
}

#' @export
c.latent_fit <- function(...) {
  fits <- list(...)
  f <- fits[[1L]]
  for (g in fits[-1L]) {
    if (!identical(g$data$loc, f$data$loc) || !identical(g$model, f$model)) stop("fits of different data or models")
    f$chains <- c(f$chains, g$chains)
  }
  if (anyDuplicated(vapply(f$chains, `[[`, 0L, "chain"))) stop("the same chain number appears twice")
  f
}

#' @export
print.latent_fit <- function(x, ...) {
  print(x$model)
  cat(sprintf("%d chains, %d warm-up + %d iterations; %d networks, %d local pairs, %d plants x %d pollinators\n",
              length(x$chains), x$control$warmup, x$control$iter, x$data$K, nrow(x$data$loc), x$data$P, x$data$B))
  p <- parameters(x)
  p <- p[p$kept, ]
  cat("Posterior medians per chain:\n")
  print(round(stats::aggregate(p[setdiff(names(p), c("chain", "iter", "kept"))], p["chain"], stats::median), 3),
        row.names = FALSE)
  invisible(x)
}

#' Posterior draws of the parameters
#' @param fit A `latent_fit`.
#' @return A data frame with one row per chain and iteration (`kept`: after
#'   warm-up).
#' @export
parameters <- function(fit) {
  do.call(rbind, lapply(fit$chains, function(ch) {
    data.frame(chain = ch$chain, iter = seq_len(nrow(ch$trace)), kept = seq_len(nrow(ch$trace)) > fit$control$warmup,
               ch$trace)
  }))
}

#' Latent links of every network
#'
#' @param fit A `latent_fit`.
#' @return One row per plant x pollinator pair of each network: `prob`, the
#'   posterior probability that the pair is a link there, its range between
#'   chains, with a metaweb `prob_metaweb`, and for rate models `rate`, the
#'   expected specimens per sampling date (the weighted latent network).
#' @export
local_links <- function(fit) {
  loc <- fit$data$loc
  pl <- sapply(fit$chains, `[[`, "prob_local")
  out <- loc[, intersect(c("network", "plant", "pollinator", "overlap", "n_dates", "n_detected"), names(loc))]
  out$prob <- rowMeans(pl); out$prob_chain_range <- chain_range(pl)
  if (fit$model$sharing == "metaweb") out$prob_metaweb <- rowMeans(sapply(fit$chains, `[[`, "prob_metaweb"))[loc$full]
  if (!is.null(fit$chains[[1L]]$rate_local)) {
    rl <- sapply(fit$chains, `[[`, "rate_local")
    out$rate <- rowMeans(rl); out$rate_chain_range <- chain_range(rl)
  }
  out
}

#' The metaweb
#'
#' @param fit A `latent_fit`.
#' @return One row per plant x pollinator pair of the whole study: `prob`,
#'   the posterior probability that the two can interact, the number of
#'   networks in which both occur and in which the pair was recorded, and
#'   with pair strengths `strength`, the pair's rate relative to the rate its
#'   activities imply, given a link. With metaweb weights it is the
#'   posterior mean weight given a link.
#' @export
metaweb_links <- function(fit) {
  if (fit$model$sharing != "metaweb") stop("this model has no metaweb")
  X <- fit$data
  pm <- sapply(fit$chains, `[[`, "prob_metaweb")
  out <- expand.grid(pollinator = X$bees, plant = X$plants, stringsAsFactors = FALSE)[, 2:1]
  out$prob <- rowMeans(pm); out$prob_chain_range <- chain_range(pm)
  i <- match(seq_len(X$P * X$B), X$cp$full)
  out$n_networks <- as.integer(tabulate(X$loc$mw, nrow(X$cp))[i]); out$n_networks[is.na(i)] <- 0L
  out$n_recorded <- as.integer(rowsum(as.integer(X$loc$n_detected > 0), X$loc$mw)[i, 1]); out$n_recorded[is.na(i)] <- 0L
  if (fit$model$detection$pair_strength || isTRUE(fit$model$detection$weights)) out$strength <- rowMeans(sapply(fit$chains, `[[`, "strength_metaweb"))[i]
  out
}

#' Networks: observed and expected links
#' @param fit A `latent_fit`.
#' @return One row per network: pairs, links observed and expected, the
#'   between-chain sd of the expected number, and with a metaweb `u`, its
#'   logit density.
#' @export
network_summary <- function(fit) {
  loc <- fit$data$loc
  pl <- sapply(fit$chains, `[[`, "prob_local")
  tot <- rowsum(pl, loc$k)
  out <- data.frame(network = fit$data$networks, n_pairs = as.integer(tabulate(loc$k)),
                    links_observed = as.integer(rowsum(as.integer(loc$n_detected > 0), loc$k)[, 1]),
                    links_expected = rowMeans(tot), links_expected_chain_sd = apply(tot, 1L, stats::sd),
                    row.names = NULL)
  if (fit$model$sharing == "metaweb") out$u <- rowMeans(sapply(fit$chains, `[[`, "u"))
  out
}
