# Latent-network reconstruction with detection driven by bee activity and
# plant visitation (R/variants/abundance.R), learned jointly from all networks.
#
# Model, network k, plant i, bee j, sampling date t of the site-year:
#   - latent link: recorded on date t with probability
#       d_ijt = 1 - exp(-lambda_ijt),
#       log lambda_ijt = b0 + b1 * z(log bee activity_jt) + b2 * z(log plant activity_it)
#     (z: centred over all dyad-dates); dates are independent given the link;
#   - no latent link: recorded with q = 1e-4 per date;
#   - (b0, b1, b2) ~ N(0, 2^2) each, shared by all 129 networks;
#   - each latent network has its own nested bipartite SBM prior.
# The measurement likelihood of a dyad is a product over its dates, given to
# rgraphtool as a per-dyad log-likelihood ratio (llr_block_state(), >= 0.7.2).
#
# Sampler (Metropolis-within-Gibbs):
#   1. each network: `sweeps` MCMC sweeps at the current (b0, b1, b2);
#   2. (b0, b1, b2): `h_steps` rounds of one-at-a-time random-walk Metropolis
#      given the latent links of all networks (proposal sds adapted during
#      burn-in towards 35% acceptance, then fixed).
#
# Usage:
#   Rscript R/variants/reconstruct_abundance.R chain <k>
#   Rscript R/variants/reconstruct_abundance.R combine
# Output (data/reconstruction_abundance/): chain_<k>.rds, pairs.csv,
#   networks.csv, theta.csv, dyad_dates.rds
# ECO_HOLDOUT=1: without the held-out dates (R/variants/holdout.R), into
#   data/reconstruction_abundance_holdout/. ECO_WORKERS: fork workers (100).

suppressPackageStartupMessages({
  library(dplyr)
  library(parallel)
  library(rgraphtool)
})
source("R/variants/read_networks.R")   # nets_rgt, net_meta

abund <- list(
  lq = log(1e-4),
  prior_sd = 2,
  penalty = 0,           # subtracted from every dyad's log-likelihood ratio (R/variants/reconstruct_penalty.R)
  init_theta = c(b0 = -2, b1 = 0.5, b2 = 0.5),
  init_sweeps = 20000L,
  burnin_iter = 20000L,
  sample_iter = 10000L,
  sweeps = 100L,
  record = 2L,
  h_steps = 5L,           # rounds over (b0, b1, b2) per iteration
  init_sd = c(0.02, 0.02, 0.02),
  nchains = 4L,
  workers = as.integer(Sys.getenv("ECO_WORKERS", "100")),
  seed = 20261202L,
  out_dir = out_path("data/reconstruction_abundance")
)

# ---------------------------------------------------------------------------
# Dyad x date table for all networks

build_dyad_dates <- function() {
  spec <- load_spec()   # R/variants/holdout.R, via R/variants/read_networks.R
  bee <- read.csv(file.path(out_path("data/abundance"), "bee_activity.csv"))
  plant <- read.csv(file.path(out_path("data/abundance"), "plant_activity.csv"))
  dates <- spec |> distinct(site_year = SiteYear, Date)
  detected <- spec |>
    distinct(site_year = SiteYear, plant = PlantGenusSpecies, pollinator = GenusSpecies, Date) |>
    mutate(det = 1L)
  dyads <- bind_rows(lapply(names(nets_rgt), function(sy) {
    g <- nets_rgt[[sy]]
    type <- graph_vertex_property(g, "type"); name <- graph_vertex_property(g, "name")
    d <- expand.grid(u = which(!type), v = which(type))
    tibble(site_year = sy, u = d$u, v = d$v, plant = name[d$u], pollinator = name[d$v])
  })) |> mutate(dyad = row_number())
  dd <- dyads |>
    inner_join(dates, by = "site_year", relationship = "many-to-many") |>
    left_join(detected, by = c("site_year", "plant", "pollinator", "Date")) |>
    mutate(det = coalesce(det, 0L)) |>
    left_join(select(bee, site_year, pollinator = species, Date, bee_act = activity),
              by = c("site_year", "pollinator", "Date")) |>
    left_join(select(plant, site_year, plant = species, Date, plant_act = activity),
              by = c("site_year", "plant", "Date"))
  stopifnot(!anyNA(dd$bee_act), !anyNA(dd$plant_act))
  dd <- dd |>
    mutate(za = log(bee_act) - mean(log(bee_act)),
           zb = log(plant_act) - mean(log(plant_act))) |>
    arrange(dyad, Date)
  list(dyads = dyads, dd = dd)
}

# log P(dates | link) per dyad-date row
row_loglik_link <- function(theta, za, zb, det) {
  lam <- exp(theta[1] + theta[2] * za + theta[3] * zb)
  ifelse(det == 1L, log(-expm1(-lam)), -lam)
}

row_loglik_nolink <- function(det, lq) {
  ifelse(det == 1L, lq, log1p(-exp(lq)))
}

# ---------------------------------------------------------------------------
# Worker side (states kept in .W)

worker_init <- function(site_years, seed, theta, opts) {
  set.seed(seed)
  .W <<- list(opts = opts, nets = list())
  for (sy in site_years) {
    g <- nets_rgt[[sy]]
    dy <- DD$dyads[DD$dyads$site_year == sy, ]
    rows <- DD$dd[DD$dd$site_year == sy, c("dyad", "za", "zb", "det")]
    rb <- rowsum(row_loglik_nolink(rows$det, opts$lq), rows$dyad)[, 1]
    ra <- rowsum(row_loglik_link(theta, rows$za, rows$zb, rows$det), rows$dyad)[, 1]
    ids <- as.integer(names(ra))
    st <- llr_block_state(g, cbind(dy$u, dy$v)[match(ids, dy$dyad), ], ra - rb - opts$penalty,
                          log_lik_const = sum(rb), type = "type", nested = TRUE)
    rec <- reconstruct_network(st, nsamples = 1L, burnin = opts$init_sweeps, thin = 1L)
    key_all <- paste(dy$u, dy$v)
    .W$nets[[sy]] <<- list(state = rec$state, rows = rows, rb = rb, ids = ids,
                           key_ids = setNames(dy$dyad, key_all),
                           prob_sum = setNames(numeric(nrow(dy)), key_all),
                           n_rec = 0L)
  }
  TRUE
}

worker_latent <- function(w) {
  le <- w$state$latent_edges[w$state$latent_weights > 0L, , drop = FALSE]
  unname(w$key_ids[paste(pmin(le[, 1L], le[, 2L]), pmax(le[, 1L], le[, 2L]))])
}

worker_step <- function(theta, record) {
  o <- .W$opts
  out <- vector("list", length(.W$nets))
  for (n in seq_along(.W$nets)) {
    w <- .W$nets[[n]]
    ra <- rowsum(row_loglik_link(theta, w$rows$za, w$rows$zb, w$rows$det), w$rows$dyad)[, 1]
    w$state <- set_dyad_llr(w$state, ra - w$rb - o$penalty)
    ns <- if (record) o$record else 1L
    rec <- reconstruct_network(w$state, nsamples = ns, burnin = 0L,
                               thin = max(1L, o$sweeps %/% ns), init_sbm = FALSE)
    w$state <- rec$state
    if (record) {
      e <- rec$edges
      i <- match(paste(pmin(e$from, e$to), pmax(e$from, e$to)), names(w$prob_sum))
      w$prob_sum[i] <- w$prob_sum[i] + e$prob * ns
      w$n_rec <- w$n_rec + ns
    }
    .W$nets[[n]] <<- w
    out[[n]] <- worker_latent(w)
  }
  unlist(out)
}

worker_results <- function() {
  lapply(.W$nets, function(w) list(prob_sum = w$prob_sum, n_rec = w$n_rec))
}

# ---------------------------------------------------------------------------
# theta update given the latent links of all networks

theta_logpost <- function(theta, rows, opts) {
  sum(row_loglik_link(theta, rows$za, rows$zb, rows$det)) +
    sum(dnorm(theta, 0, opts$prior_sd, log = TRUE))
}

theta_update <- function(theta, rows, sd, opts) {
  lp <- theta_logpost(theta, rows, opts)
  acc <- c(0, 0, 0)
  for (r in seq_len(opts$h_steps)) {
    for (p in 1:3) {
      th1 <- theta; th1[p] <- th1[p] + rnorm(1, 0, sd[p])
      lp1 <- theta_logpost(th1, rows, opts)
      if (log(runif(1)) < lp1 - lp) { theta <- th1; lp <- lp1; acc[p] <- acc[p] + 1 }
    }
  }
  list(theta = theta, acc = acc / opts$h_steps)
}

# ---------------------------------------------------------------------------
# One chain

run_abundance_chain <- function(k, opts = abund) {
  t0 <- Sys.time()
  set.seed(opts$seed + k)
  sys <- names(nets_rgt)
  nw <- min(opts$workers, length(sys))
  sz <- net_meta$n_plants[match(sys, net_meta$site_year)] *
        net_meta$n_pollinators[match(sys, net_meta$site_year)]
  groups <- split(sys[order(-sz)], rep_len(seq_len(nw), length(sys)))
  theta <- opts$init_theta
  cl <- makeForkCluster(nw)
  on.exit(stopCluster(cl), add = TRUE)
  clusterMap(cl, worker_init, groups, seed = opts$seed + 1000L * k + seq_len(nw),
             MoreArgs = list(theta = theta, opts = opts))

  rows_by_dyad <- split(seq_len(nrow(DD$dd)), DD$dd$dyad)
  dd_core <- DD$dd[, c("za", "zb", "det")]
  sd <- opts$init_sd; acc_win <- matrix(0, 0, 3)
  n_iter <- opts$burnin_iter + opts$sample_iter
  trace <- data.frame(iter = seq_len(n_iter), b0 = NA_real_, b1 = NA_real_, b2 = NA_real_,
                      latent_links = NA_integer_)
  for (it in seq_len(n_iter)) {
    record <- it > opts$burnin_iter
    latent <- unlist(clusterCall(cl, worker_step, theta = theta, record = record))
    rows <- dd_core[unlist(rows_by_dyad[as.character(latent)], use.names = FALSE), ]
    h <- theta_update(theta, rows, sd, opts)
    theta <- h$theta
    acc_win <- rbind(acc_win, h$acc)
    if (!record && it %% 200L == 0L) {   # adapt proposal sds during burn-in
      a <- colMeans(acc_win)
      sd <- sd * exp(a - 0.35)
      acc_win <- matrix(0, 0, 3)
    }
    trace[it, -1L] <- list(theta[1], theta[2], theta[3], length(latent))
    if (it %% 1000L == 0L) {
      message(sprintf("chain %d iter %d/%d: b0=%.3f b1=%.3f b2=%.3f links=%d sd=(%.3f %.3f %.3f) (%.1f min)",
                      k, it, n_iter, theta[1], theta[2], theta[3], length(latent),
                      sd[1], sd[2], sd[3], as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    }
  }
  res <- do.call(c, clusterCall(cl, worker_results))
  list(trace = trace, nets = res, opts = opts, sd = sd)
}

# ---------------------------------------------------------------------------
# Combine

combine_abundance <- function(opts = abund) {
  chains <- lapply(file.path(opts$out_dir, sprintf("chain_%d.rds", seq_len(opts$nchains))), readRDS)
  theta <- bind_rows(lapply(seq_along(chains), function(k) {
    mutate(chains[[k]]$trace, chain = k, kept = iter > opts$burnin_iter)
  }))
  pairs <- bind_rows(lapply(names(nets_rgt), function(sy) {
    dy <- DD$dyads[DD$dyads$site_year == sy, ]
    key <- paste(dy$u, dy$v)
    prob_mat <- sapply(chains, function(ch) {
      r <- ch$nets[[sy]]; v <- r$prob_sum[key] / r$n_rec; ifelse(is.na(v), 0, v)
    })
    det <- DD$dd |> filter(site_year == sy) |> group_by(dyad) |>
      summarise(n_dates = n(), n_detected = sum(det), .groups = "drop")
    tibble(site_year = sy, dyad = dy$dyad, plant = dy$plant, pollinator = dy$pollinator,
           prob = rowMeans(prob_mat),
           prob_chain_range = apply(prob_mat, 1L, function(x) diff(range(x))),
           chain_total = I(lapply(seq_len(nrow(prob_mat)), function(i) prob_mat[i, ]))) |>
      left_join(det, by = "dyad")
  }))
  networks <- pairs |>
    group_by(site_year) |>
    summarise(n_pairs = n(), links_observed = sum(n_detected > 0),
              links_expected = sum(prob),
              links_expected_chain_sd = sd(Reduce(`+`, chain_total)),
              max_prob_chain_range = max(prob_chain_range), .groups = "drop") |>
    left_join(net_meta, by = "site_year")
  pairs <- select(pairs, -chain_total)
  write.csv(pairs, file.path(opts$out_dir, "pairs.csv"), row.names = FALSE)
  write.csv(networks, file.path(opts$out_dir, "networks.csv"), row.names = FALSE)
  write.csv(theta, file.path(opts$out_dir, "theta.csv"), row.names = FALSE)
  saveRDS(DD$dd, file.path(opts$out_dir, "dyad_dates.rds"))
  invisible(list(pairs = pairs, networks = networks, theta = theta))
}

DD <- build_dyad_dates()

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  dir.create(abund$out_dir, showWarnings = FALSE, recursive = TRUE)
  if (length(args) >= 2L && args[1L] == "chain") {
    k <- as.integer(args[2L])
    saveRDS(run_abundance_chain(k), file.path(abund$out_dir, sprintf("chain_%d.rds", k)))
  } else if (length(args) >= 1L && args[1L] == "combine") {
    out <- combine_abundance()
    print(out$theta |> filter(kept) |> group_by(chain) |>
            summarise(across(c(b0, b1, b2, latent_links), median)))
    print(summary(select(out$networks, links_observed, links_expected,
                         links_expected_chain_sd, max_prob_chain_range)))
  } else {
    stop("usage: Rscript R/variants/reconstruct_abundance.R chain <k> | combine")
  }
}
