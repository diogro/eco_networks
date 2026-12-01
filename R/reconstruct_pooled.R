# Latent-network reconstruction with per-pair detection rates whose Beta
# distribution is learned jointly from all 129 site-year networks.
#
# Model (see R/reconstruct_networks.R for the per-network part):
#   - network k, plant--pollinator dyad ij: n = n_dates_k sampling dates,
#     x = dates on which the pair was recorded;
#   - a latent link is missed on a date with prob p_ij ~ Beta(alpha, beta),
#     independently per pair and network, integrated out; (alpha, beta) are
#     shared by all networks;
#   - no latent link: recorded with fixed prob q = 1e-4 per date;
#   - each latent network has its own nested bipartite SBM prior;
#   - (alpha, beta) ~ (alpha + beta)^(-5/2) (Gelman et al., BDA ch. 5).
#
# Sampler (Metropolis-within-Gibbs):
#   1. each network: `sweeps` MCMC sweeps of its latent network and SBM
#      partition at the current (alpha, beta) (rgraphtool reconstruct_network
#      with ph = 0, so the Beta stays fixed within the block);
#   2. (alpha, beta): `h_steps` random-walk Metropolis steps on
#      (logit(alpha / (alpha + beta)), log(alpha + beta)), given the latent
#      links of all networks. Only dyads holding a latent link depend on
#      (alpha, beta): each adds lbeta(n - x + alpha, x + beta) - lbeta(alpha, beta).
# Network states live in persistent fork workers; each iteration only sends
# (alpha, beta) and returns counts of latent links by (n - x, x).
#
# Usage:
#   Rscript R/reconstruct_pooled.R chain <k>   # run chain k (1..nchains)
#   Rscript R/reconstruct_pooled.R combine     # pool chains, write results
# Output (data/reconstruction_pooled/): chain_<k>.rds, pairs.csv,
#   networks.csv, hyper.csv (alpha, beta trace of every chain)
# ECO_HOLDOUT=1: without the held-out dates (R/holdout.R), into
#   data/reconstruction_pooled_holdout/. ECO_WORKERS: fork workers (100).

suppressPackageStartupMessages({
  library(dplyr)
  library(parallel)
  library(rgraphtool)
})
source("R/reconstruct_networks.R")   # nets_rgt, net_meta, measured_state()

pooled <- list(
  lq = log(1e-4),
  init_alpha = 1, init_beta = 1,
  init_sweeps = 20000L,   # per-network burn-in at the initial (alpha, beta)
  burnin_iter = 20000L,   # outer iterations discarded (4000 still trended)
  sample_iter = 10000L,   # outer iterations kept
  sweeps = 100L,          # network sweeps per outer iteration
  record = 2L,            # network samples recorded per kept iteration
  h_steps = 50L,          # (alpha, beta) Metropolis steps per iteration
  h_sd = 0.1,             # proposal sd on logit(mean) and log(concentration)
  nchains = 4L,
  workers = as.integer(Sys.getenv("ECO_WORKERS", "100")),
  seed = 20261201L,
  out_dir = out_path("data/reconstruction_pooled")
)

# ---------------------------------------------------------------------------
# (alpha, beta) update

# Latent links summarised as counts over (a = n - x, b = x) cells.
hyper_loglik <- function(alpha, beta, cells) {
  sum(cells$count * (lbeta(cells$a + alpha, cells$b + beta) - lbeta(alpha, beta)))
}

# log density on (u, v) = (logit m, log kappa), m = alpha / kappa,
# kappa = alpha + beta, prior (alpha + beta)^(-5/2) with Jacobian kappa^2 m (1 - m)
hyper_logpost <- function(u, v, cells) {
  m <- plogis(u); kappa <- exp(v)
  hyper_loglik(m * kappa, (1 - m) * kappa, cells) - 0.5 * v + log(m) + log1p(-m)
}

hyper_update <- function(alpha, beta, cells, steps, sd) {
  u <- qlogis(alpha / (alpha + beta)); v <- log(alpha + beta)
  lp <- hyper_logpost(u, v, cells)
  acc <- 0L
  for (i in seq_len(steps)) {
    u1 <- u + rnorm(1, 0, sd); v1 <- v + rnorm(1, 0, sd)
    lp1 <- hyper_logpost(u1, v1, cells)
    if (log(runif(1)) < lp1 - lp) { u <- u1; v <- v1; lp <- lp1; acc <- acc + 1L }
  }
  m <- plogis(u); kappa <- exp(v)
  list(alpha = m * kappa, beta = (1 - m) * kappa, accepted = acc)
}

# ---------------------------------------------------------------------------
# Worker side: each worker keeps the states of its networks in `.W`

worker_init <- function(site_years, seed, alpha, beta, opts) {
  set.seed(seed)
  .W <<- list(opts = opts, nets = list())
  for (sy in site_years) {
    g <- nets_rgt[[sy]]
    st <- measured_state(g, modifyList(settings, list(lq = opts$lq, detection = "pair",
                                                      fn_alpha = alpha, fn_beta = beta)))
    rec <- reconstruct_network(st, nsamples = 1L, burnin = opts$init_sweeps,
                               thin = 1L, ph = 0)
    # (n, x) of every observed dyad, keyed "u v" with u < v
    ok <- paste(pmin(st$obs_edges[, 1L], st$obs_edges[, 2L]),
                pmax(st$obs_edges[, 1L], st$obs_edges[, 2L]))
    # every plant x pollinator dyad (plants are vertices 1..n_plants)
    type <- graph_vertex_property(g, "type")
    pr <- expand.grid(u = which(!type), v = which(type))
    all_keys <- paste(pr$u, pr$v)
    .W$nets[[sy]] <<- list(state = rec$state,
                           obs = data.frame(key = ok, n = st$obs_v1, x = st$obs_v2),
                           n_default = st$def1,
                           prob_sum = setNames(numeric(length(all_keys)), all_keys),
                           n_rec = 0L)
  }
  TRUE
}

# Counts of latent links by (n - x, x) over this worker's networks.
worker_cells <- function() {
  out <- lapply(.W$nets, function(w) {
    le <- w$state$latent_edges[w$state$latent_weights > 0L, , drop = FALSE]
    key <- paste(pmin(le[, 1L], le[, 2L]), pmax(le[, 1L], le[, 2L]))
    i <- match(key, w$obs$key)
    n <- ifelse(is.na(i), w$n_default, w$obs$n[i])
    x <- ifelse(is.na(i), 0, w$obs$x[i])
    data.frame(a = n - x, b = x)
  })
  bind_rows(out) |> count(a, b, name = "count")
}

worker_step <- function(alpha, beta, record) {
  o <- .W$opts
  for (sy in names(.W$nets)) {
    w <- .W$nets[[sy]]
    w$state$hparams[1:2] <- c(alpha, beta)
    ns <- if (record) o$record else 1L
    rec <- reconstruct_network(w$state, nsamples = ns, burnin = 0L,
                               thin = max(1L, o$sweeps %/% ns), ph = 0,
                               init_sbm = FALSE)
    w$state <- rec$state
    if (record) {
      e <- rec$edges
      i <- match(paste(pmin(e$from, e$to), pmax(e$from, e$to)), names(w$prob_sum))
      w$prob_sum[i] <- w$prob_sum[i] + e$prob * ns
      w$n_rec <- w$n_rec + ns
    }
    .W$nets[[sy]] <<- w
  }
  worker_cells()
}

worker_results <- function() {
  lapply(.W$nets, function(w) list(prob_sum = w$prob_sum, n_rec = w$n_rec))
}

# ---------------------------------------------------------------------------
# One chain

run_pooled_chain <- function(k, opts = pooled) {
  t0 <- Sys.time()
  set.seed(opts$seed + k)
  sys <- names(nets_rgt)
  nw <- min(opts$workers, length(sys))
  # spread big networks: order by size, deal round-robin
  sz <- net_meta$n_plants[match(sys, net_meta$site_year)] *
        net_meta$n_pollinators[match(sys, net_meta$site_year)]
  groups <- split(sys[order(-sz)], rep_len(seq_len(nw), length(sys)))
  cl <- makeForkCluster(nw)
  on.exit(stopCluster(cl), add = TRUE)
  alpha <- opts$init_alpha; beta <- opts$init_beta
  clusterMap(cl, worker_init, groups,
             seed = opts$seed + 1000L * k + seq_len(nw),
             MoreArgs = list(alpha = alpha, beta = beta, opts = opts))

  n_iter <- opts$burnin_iter + opts$sample_iter
  trace <- data.frame(iter = seq_len(n_iter), alpha = NA_real_, beta = NA_real_,
                      latent_links = NA_integer_, accept = NA_real_)
  for (it in seq_len(n_iter)) {
    record <- it > opts$burnin_iter
    cells <- clusterCall(cl, worker_step, alpha = alpha, beta = beta, record = record) |>
      bind_rows() |> group_by(a, b) |> summarise(count = sum(count), .groups = "drop")
    h <- hyper_update(alpha, beta, cells, opts$h_steps, opts$h_sd)
    alpha <- h$alpha; beta <- h$beta
    trace[it, -1L] <- list(alpha, beta, sum(cells$count), h$accepted / opts$h_steps)
    if (it %% 1000L == 0L) {
      message(sprintf("chain %d iter %d/%d: alpha=%.3f beta=%.3f mean p=%.3f links=%d (%.1f min)",
                      k, it, n_iter, alpha, beta, alpha / (alpha + beta),
                      sum(cells$count), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    }
  }
  res <- do.call(c, clusterCall(cl, worker_results))
  list(trace = trace, nets = res, opts = opts)
}

# ---------------------------------------------------------------------------
# Combine chains into pair / network tables

combine_chains <- function(opts = pooled) {
  files <- file.path(opts$out_dir, sprintf("chain_%d.rds", seq_len(opts$nchains)))
  chains <- lapply(files, readRDS)
  hyper <- bind_rows(lapply(seq_along(chains), function(k) {
    mutate(chains[[k]]$trace, chain = k, kept = iter > opts$burnin_iter)
  }))

  pairs <- bind_rows(lapply(names(nets_rgt), function(sy) {
    g <- nets_rgt[[sy]]
    type <- graph_vertex_property(g, "type"); name <- graph_vertex_property(g, "name")
    pr <- expand.grid(plant_id = which(!type), pol_id = which(type))
    key <- paste(pr$plant_id, pr$pol_id)
    el <- graph_edges(g)
    oi <- match(key, paste(pmin(el[, 1L], el[, 2L]), pmax(el[, 1L], el[, 2L])))
    prob_mat <- sapply(chains, function(ch) {
      r <- ch$nets[[sy]]
      v <- r$prob_sum[key] / r$n_rec
      ifelse(is.na(v), 0, v)
    })
    tibble(site_year = sy, plant = name[pr$plant_id], pollinator = name[pr$pol_id],
           n_dates = graph_graph_property(g, "n_dates"),
           n_detected = ifelse(is.na(oi), 0, graph_edge_property(g, "n_detected")[oi]),
           visits = ifelse(is.na(oi), 0, graph_edge_property(g, "visits")[oi]),
           prob = rowMeans(prob_mat),
           prob_chain_range = apply(prob_mat, 1L, function(x) diff(range(x))),
           .chain_probs = I(lapply(seq_len(nrow(prob_mat)), function(i) prob_mat[i, ])))
  }))

  networks <- pairs |>
    group_by(site_year) |>
    summarise(n_pairs = n(),
              links_observed = sum(n_detected > 0),
              links_expected = sum(prob),
              links_expected_chain_sd = sd(Reduce(`+`, .chain_probs)),
              max_prob_chain_range = max(prob_chain_range), .groups = "drop") |>
    left_join(net_meta, by = "site_year")
  pairs <- select(pairs, -.chain_probs)

  write.csv(pairs, file.path(opts$out_dir, "pairs.csv"), row.names = FALSE)
  write.csv(networks, file.path(opts$out_dir, "networks.csv"), row.names = FALSE)
  write.csv(hyper, file.path(opts$out_dir, "hyper.csv"), row.names = FALSE)
  invisible(list(pairs = pairs, networks = networks, hyper = hyper))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  dir.create(pooled$out_dir, showWarnings = FALSE, recursive = TRUE)
  if (length(args) >= 2L && args[1L] == "chain") {
    k <- as.integer(args[2L])
    res <- run_pooled_chain(k)
    saveRDS(res, file.path(pooled$out_dir, sprintf("chain_%d.rds", k)))
  } else if (length(args) >= 1L && args[1L] == "combine") {
    out <- combine_chains()
    kept <- filter(out$hyper, kept)
    print(kept |> group_by(chain) |>
            summarise(alpha = median(alpha), beta = median(beta),
                      mean_p = median(alpha / (alpha + beta)),
                      kappa = median(alpha + beta), accept = mean(accept)))
    print(summary(select(out$networks, links_observed, links_expected,
                         links_expected_chain_sd, max_prob_chain_range)))
  } else {
    stop("usage: Rscript R/reconstruct_pooled.R chain <k> | combine")
  }
}
