# Treat each observed site-year network as a noisy measurement of a latent
# plant--pollinator network and sample that latent network with rgraphtool's
# bipartite (Mixed)MeasuredBlockState (Peixoto 2018, PRX 8:041011).
#
# Superseded for results by R/reconstruct_pooled.R, which learns the Beta of
# the per-pair missed-link rate from all networks jointly: Beta(8.7, 1.5),
# mean 0.86 per date. That Beta reproduces how many dates recorded pairs
# were seen on (3 dates: 79/17/4% seen on 1/2/3 dates, predicted 78/20/3%);
# the fixed Beta(1, 1) used here by default predicts 33/33/33%, so this
# script's link counts (~1.3x observed) are too low; the pooled model gives
# ~2.5x. This script stays as the per-network model the pooled sampler
# builds on (measured_state()) and for quick per-network runs.
#
# Measurement model, per site-year:
#   - every plant x pollinator pair (and only those) is a dyad, measured once
#     per sampling date: n_ij = n_dates;
#   - x_ij = number of dates the pair was recorded (0 for unrecorded pairs);
#   - a true link is missed on a date with prob p_ij; an absent link is
#     recorded with prob q (spurious-record rate, fixed and tiny);
#   - detection = "pair": p_ij ~ Beta(fn_alpha, fn_beta) independently per
#     pair (integrated out), with the Beta fixed. One network cannot learn
#     alpha and beta (missed-but-real links look like absent ones).
#     detection = "shared": one p for all pairs, inferred (fills in networks
#     where most links were seen once, e.g. Barger.2013: 50 -> ~250 links);
#   - the latent network has a nested bipartite SBM prior (groups never mix
#     plants and pollinators).
# Species are those recorded in the site-year; species never recorded there
# are outside the model.
#
# Output (data/reconstruction/):
#   pairs.csv    one row per plant x pollinator pair per site-year: observed
#                counts, posterior link probability (mean over chains) and the
#                between-chain range of that probability
#   networks.csv one row per site-year: observed and expected latent links,
#                missed-link rate (shared detection only) and convergence
#                diagnostics
#
# Usage: Rscript R/reconstruct_networks.R

suppressPackageStartupMessages({
  library(dplyr)
  library(rgraphtool)
})
source("R/read_networks.R")

settings <- list(
  # Fixed log spurious-record rate per sampling date (NA infers q under a
  # Beta(1, 1) prior). Netted specimens are direct records, so false
  # positives are very rare; any small value gives practically the same
  # posterior, since q only sets how much a recorded pair could be spurious.
  lq = log(1e-4),
  detection = "pair",  # "pair" or "shared" (see header)
  # Beta prior of the per-pair missed-link rate (detection = "pair").
  # Beta(1, 1): uniform; Beta(0.5, 0.5) gives ~10% more links on Barger.*.
  fn_alpha = 1,
  fn_beta = 1,
  nchains = 4L,
  burnin = 200000L,  # MCMC sweeps discarded per chain
  nsamples = 2000L,  # samples kept per chain
  thin = 100L,       # sweeps between samples
  cores = max(1L, parallel::detectCores() - 2L),
  seed = 20261130L
)

measured_state <- function(g, settings) {
  nd <- graph_graph_property(g, "n_dates")
  n <- rep(nd, graph_num_edges(g))
  if (settings$detection == "pair") {
    mixed_measured_block_state(g, n = n, x = "n_detected",
                               n_default = nd, x_default = 0L,
                               fn_params = list(alpha = settings$fn_alpha,
                                                beta = settings$fn_beta),
                               lq = settings$lq, type = "type", nested = TRUE)
  } else {
    measured_block_state(g, n = n, x = "n_detected",
                         n_default = nd, x_default = 0L,
                         lq = settings$lq, type = "type", nested = TRUE)
  }
}

run_chain <- function(g, settings, chain_seed) {
  set.seed(chain_seed)
  # ph = 0: no hyperparameter moves, the detection Beta stays fixed
  rec <- reconstruct_network(measured_state(g, settings),
                             nsamples = settings$nsamples,
                             burnin = settings$burnin, thin = settings$thin,
                             ph = 0)
  list(edges = rec$edges[, c("from", "to", "prob")],
       p = if (length(rec$p_samples)) mean(rec$p_samples) else NA_real_,
       entropy = mean(rec$entropies))
}

reconstruct_site_year <- function(sy, settings) {
  g <- nets_rgt[[sy]]
  type <- graph_vertex_property(g, "type")
  name <- graph_vertex_property(g, "name")
  plants <- which(!type)
  pols <- which(type)

  # every plant x pollinator pair, with its observed detections
  pairs <- expand.grid(plant_id = plants, pol_id = pols)
  el <- graph_edges(g)
  el <- cbind(pmin(el[, 1L], el[, 2L]), pmax(el[, 1L], el[, 2L]))
  obs_idx <- match(paste(pairs$plant_id, pairs$pol_id), paste(el[, 1L], el[, 2L]))
  pairs$n_detected <- ifelse(is.na(obs_idx), 0, graph_edge_property(g, "n_detected")[obs_idx])
  pairs$visits <- ifelse(is.na(obs_idx), 0, graph_edge_property(g, "visits")[obs_idx])

  chains <- lapply(seq_len(settings$nchains), function(k) {
    run_chain(g, settings, settings$seed + 1000L * match(sy, names(nets_rgt)) + k)
  })
  prob_mat <- sapply(chains, function(ch) {
    e <- ch$edges
    v <- e$prob[match(paste(pairs$plant_id, pairs$pol_id),
                      paste(pmin(e$from, e$to), pmax(e$from, e$to)))]
    ifelse(is.na(v), 0, v)
  })

  pairs <- pairs |>
    mutate(site_year = sy,
           plant = name[plant_id],
           pollinator = name[pol_id],
           n_dates = graph_graph_property(g, "n_dates"),
           prob = rowMeans(prob_mat),
           prob_chain_range = apply(prob_mat, 1L, function(x) diff(range(x)))) |>
    select(site_year, plant, pollinator, n_dates, n_detected, visits,
           prob, prob_chain_range)

  network <- tibble(
    site_year = sy,
    n_pairs = nrow(pairs),
    links_observed = sum(pairs$n_detected > 0),
    links_expected = sum(pairs$prob),
    links_expected_chain_sd = sd(colSums(prob_mat)),
    p_missed = mean(sapply(chains, `[[`, "p")),
    max_prob_chain_range = max(pairs$prob_chain_range),
    entropy_chain_sd = sd(sapply(chains, `[[`, "entropy"))
  )
  list(pairs = pairs, network = network)
}

if (sys.nframe() == 0L) {
  t0 <- Sys.time()
  res <- parallel::mclapply(names(nets_rgt), reconstruct_site_year,
                            settings = settings, mc.cores = settings$cores,
                            mc.preschedule = FALSE)
  failed <- vapply(res, inherits, TRUE, what = "try-error")
  if (any(failed)) {
    stop("reconstruction failed for: ", paste(names(nets_rgt)[failed], collapse = ", "),
         "\n", as.character(res[failed][[1L]]))
  }

  pairs <- bind_rows(lapply(res, `[[`, "pairs"))
  networks <- bind_rows(lapply(res, `[[`, "network")) |>
    left_join(net_meta, by = "site_year")

  out_dir <- "data/reconstruction"
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  write.csv(pairs, file.path(out_dir, "pairs.csv"), row.names = FALSE)
  write.csv(networks, file.path(out_dir, "networks.csv"), row.names = FALSE)
  writeLines(capture.output(str(settings)), file.path(out_dir, "settings.txt"))

  cat(sprintf("Reconstructed %d networks in %.1f min\n", nrow(networks),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  print(summary(select(networks, links_observed, links_expected,
                       links_expected_chain_sd, max_prob_chain_range)))
}
