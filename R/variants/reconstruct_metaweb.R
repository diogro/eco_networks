# Latent plant-pollinator networks with a shared metaweb, co-occurrence and a
# learned density, on top of the activity-driven detection of
# R/variants/reconstruct_abundance.R.
#
# Model (plant i, bee j, site-year k, sampling date t):
#   1. Metaweb M_ij in {0, 1}: can i and j interact at all? One bipartite
#      graph over all 119 plants x 130 bees with a nested bipartite SBM prior
#      (rgraphtool llr_block_state()). Shared by every site-year, so pairs
#      recorded elsewhere are known to be possible and pairs never recorded
#      despite many good chances become unlikely.
#   2. Local link A_kij: zero if M_ij = 0; otherwise
#        A_kij ~ Bernoulli(rho_kij),  logit rho_kij = u_k + r1 * log(overlap_kij)
#      overlap_kij: Bhattacharyya coefficient between the seasonal activity
#      profiles of i and j over the dates sampled in k (1 = same timing,
#      0 = never active together), so co-occurrence is required rather than
#      read as low detectability; u_k: the density of network k, with
#      u_k ~ N(mu, sigma^2) pooled over networks.
#   3. Detection, as R/variants/reconstruct_abundance.R: a local link is recorded on
#      date t with d_kijt = 1 - exp(-exp(b0 + b1 z(log bee activity) +
#      b2 z(log plant visitation))); no local link: q = 1e-4 per date.
#   Priors: b, r1, mu ~ N(0, 2^2); sigma ~ half-N(0, 1).
#
# Sampler (blocked Gibbs):
#   a. M | theta, rho: the local links integrated out, each metaweb pair gets
#      log-likelihood ratio sum_k log(rho e^{l1 - l0} + 1 - rho) over the
#      site-years where both species occur (pairs never together: 0);
#      `sweeps` MCMC sweeps of the metaweb SBM;
#   b. A | M, theta, rho: independent Bernoulli per local pair;
#   c. (b0, b1, b2) | A: random-walk Metropolis (as before);
#   d. r1, u_k, mu, sigma | A, M: Metropolis (r1, u_k, log sigma), conjugate
#      normal (mu). Proposal sds adapted during burn-in, then fixed.
#   Local link probabilities are Rao-Blackwellised: P(A = 1 | M, ...).
#
# Usage:
#   Rscript R/variants/reconstruct_metaweb.R chain <k>
#   Rscript R/variants/reconstruct_metaweb.R combine
# Output (data/reconstruction_metaweb/): chain_<k>.rds, pairs.csv,
#   networks.csv, metaweb.csv, params.csv, dyad_dates.rds
# ECO_HOLDOUT=1: without the held-out dates (R/variants/holdout.R), into
#   data/reconstruction_metaweb_holdout/.
# ECO_FLORAL=1: plant activity with the floral surveys (R/variants/abundance.R), into
#   data/reconstruction_metaweb_floral/ (variant 3a; model 3 is without).
# ECO_ITER_SCALE=k: k times the default burn-in and sampling iterations.

suppressPackageStartupMessages({
  library(dplyr)
  library(rgraphtool)
})
source("R/variants/reconstruct_abundance.R")   # DD, row_loglik_*, theta_update, nets_rgt, net_meta

iter_scale <- function() as.integer(Sys.getenv("ECO_ITER_SCALE", "1"))

mweb <- list(
  lq = log(1e-4),
  prior_sd = 2,
  init_theta = c(b0 = -2, b1 = 0.5, b2 = 0.5),
  init_r1 = 1, init_mu = 0, init_log_sigma = 0,
  init_sweeps = 2000L,
  burnin_iter = 10000L * iter_scale(),
  sample_iter = 10000L * iter_scale(),
  sweeps = 10L,
  h_steps = 5L,
  init_sd = c(b0 = 0.02, b1 = 0.02, b2 = 0.02, r1 = 0.05, u = 0.2, log_sigma = 0.1),
  nchains = 4L,
  seed = 20261203L,
  out_dir = out_path("data/reconstruction_metaweb")
)

logaddexp <- function(a, b) pmax(a, b) + log1p(exp(-abs(a - b)))

# ---------------------------------------------------------------------------
# Data: local pairs, their overlap, and the metaweb graph

build_metaweb_data <- function(opts = mweb) {
  dd <- DD$dd
  sys <- names(nets_rgt)
  plants <- sort(unique(DD$dyads$plant))
  bees <- sort(unique(DD$dyads$pollinator))
  P <- length(plants); B <- length(bees)

  per_dyad <- dd |>
    group_by(dyad) |>
    mutate(pa = exp(za) / sum(exp(za)), pb = exp(zb) / sum(exp(zb))) |>
    summarise(overlap = sum(sqrt(pa * pb)), n_dates = n(), n_detected = sum(det),
              .groups = "drop")
  stopifnot(identical(per_dyad$dyad, DD$dyads$dyad))

  loc <- DD$dyads |>
    mutate(k = match(site_year, sys),
           pi = match(plant, plants), bj = match(pollinator, bees),
           full = (pi - 1L) * B + bj,               # index in the P x B metaweb
           overlap = pmin(per_dyad$overlap, 1),
           lov = log(overlap),
           n_dates = per_dyad$n_dates, n_detected = per_dyad$n_detected,
           l0 = rowsum(row_loglik_nolink(dd$det, opts$lq), dd$dyad)[, 1])

  # metaweb pairs that co-occur in at least one site-year: the ones with data
  cp <- loc |> distinct(full, pi, bj) |> arrange(full)
  loc$mw <- match(loc$full, cp$full)

  inc <- matrix(0, P, B, dimnames = list(plants, bees))
  inc[cbind(loc$pi, loc$bj)[loc$n_detected > 0, , drop = FALSE]] <- 1
  g <- bipartite_graph(inc, weight_mode = "binary")

  list(dd = dd, loc = loc, cp = cp, g = g, plants = plants, bees = bees,
       P = P, B = B, K = length(sys), sys = sys,
       cp_dyads = cbind(cp$pi, P + cp$bj))
}

# metaweb state's current edges as indices into the P x B matrix
metaweb_edges <- function(st, P, B) {
  le <- st$latent_edges[st$latent_weights > 0L, , drop = FALSE]
  u <- pmin(le[, 1L], le[, 2L]); v <- pmax(le[, 1L], le[, 2L])
  (u - 1L) * B + (v - P)
}

# ---------------------------------------------------------------------------
# One chain

run_metaweb_chain <- function(k, opts = mweb, X = MW) {
  t0 <- Sys.time()
  set.seed(opts$seed + k)
  loc <- X$loc; dd <- X$dd; P <- X$P; B <- X$B; K <- X$K
  dd_core <- dd[, c("za", "zb", "det")]

  theta <- opts$init_theta
  r1 <- opts$init_r1; mu <- opts$init_mu; log_sigma <- opts$init_log_sigma
  u <- rep(mu, K)
  sd <- opts$init_sd
  acc <- setNames(numeric(length(sd)), names(sd)); n_acc <- 0L

  local_terms <- function(theta, u, r1) {
    l1 <- rowsum(row_loglik_link(theta, dd$za, dd$zb, dd$det), dd$dyad)[, 1]
    eta <- u[loc$k] + r1 * loc$lov
    a <- plogis(eta, log.p = TRUE) + l1 - loc$l0     # log rho + l1 - l0
    b <- plogis(-eta, log.p = TRUE)                  # log (1 - rho)
    list(a = a, b = b)
  }
  dens_loglik <- function(A, S, u, r1) {             # per local pair in S (M = 1)
    eta <- u[loc$k[S]] + r1 * loc$lov[S]
    ifelse(A[S], plogis(eta, log.p = TRUE), plogis(-eta, log.p = TRUE))
  }

  lt <- local_terms(theta, u, r1)
  st <- llr_block_state(X$g, X$cp_dyads, rowsum(logaddexp(lt$a, lt$b), loc$mw)[, 1],
                        llr_default = 0, type = "type", nested = TRUE)
  st <- reconstruct_network(st, nsamples = 1L, burnin = opts$init_sweeps, thin = 1L)$state

  n_iter <- opts$burnin_iter + opts$sample_iter
  trace <- data.frame(iter = seq_len(n_iter), b0 = NA_real_, b1 = NA_real_, b2 = NA_real_,
                      r1 = NA_real_, mu = NA_real_, sigma = NA_real_,
                      metaweb_links = NA_integer_, metaweb_links_cooccurring = NA_integer_,
                      local_links = NA_integer_)
  sum_pA <- numeric(nrow(loc)); sum_M <- numeric(P * B); sum_u <- numeric(K); n_rec <- 0L

  for (it in seq_len(n_iter)) {
    record <- it > opts$burnin_iter

    # a. metaweb | theta, rho (local links integrated out)
    lt <- local_terms(theta, u, r1)
    st <- set_dyad_llr(st, rowsum(logaddexp(lt$a, lt$b), loc$mw)[, 1])
    st <- reconstruct_network(st, nsamples = 1L, burnin = 0L, thin = opts$sweeps,
                              init_sbm = FALSE)$state
    M_full <- logical(P * B); M_full[metaweb_edges(st, P, B)] <- TRUE
    M <- M_full[loc$full]

    # b. local links | metaweb
    pA <- ifelse(M, plogis(lt$a - lt$b), 0)
    A <- runif(nrow(loc)) < pA

    # c. detection | local links
    h <- theta_update(theta, dd_core[A[dd$dyad], ], sd[1:3], opts)
    theta <- h$theta

    # d. density and co-occurrence | local links, metaweb
    S <- which(M)
    ll <- sum(dens_loglik(A, S, u, r1)) + dnorm(r1, 0, opts$prior_sd, log = TRUE)
    r1_new <- r1 + rnorm(1, 0, sd["r1"])
    ll_new <- sum(dens_loglik(A, S, u, r1_new)) + dnorm(r1_new, 0, opts$prior_sd, log = TRUE)
    a_r1 <- log(runif(1)) < ll_new - ll
    if (a_r1) r1 <- r1_new

    sigma <- exp(log_sigma)
    u_new <- u + rnorm(K, 0, sd["u"])
    lk <- rowsum(dens_loglik(A, S, u, r1), loc$k[S])
    lk_new <- rowsum(dens_loglik(A, S, u_new, r1), loc$k[S])
    d_ll <- numeric(K); kk <- as.integer(rownames(lk)); d_ll[kk] <- lk_new[, 1] - lk[, 1]
    d_ll <- d_ll + dnorm(u_new, mu, sigma, log = TRUE) - dnorm(u, mu, sigma, log = TRUE)
    a_u <- log(runif(K)) < d_ll
    u[a_u] <- u_new[a_u]

    prec <- K / sigma^2 + 1 / opts$prior_sd^2
    mu <- rnorm(1, (sum(u) / sigma^2) / prec, sqrt(1 / prec))

    ls_new <- log_sigma + rnorm(1, 0, sd["log_sigma"])
    lp_s <- function(ls) sum(dnorm(u, mu, exp(ls), log = TRUE)) + dnorm(exp(ls), 0, 1, log = TRUE) + ls
    a_s <- log(runif(1)) < lp_s(ls_new) - lp_s(log_sigma)
    if (a_s) log_sigma <- ls_new

    acc <- acc + c(h$acc, a_r1, mean(a_u), a_s); n_acc <- n_acc + 1L
    if (!record && it %% 200L == 0L) {          # adapt towards 35% acceptance
      sd <- sd * exp(acc / n_acc - 0.35)
      acc[] <- 0; n_acc <- 0L
    }

    trace[it, -1L] <- list(theta[1], theta[2], theta[3], r1, mu, exp(log_sigma),
                           sum(M_full), sum(M_full[X$cp$full]), sum(A))
    if (record) {
      sum_pA <- sum_pA + pA; sum_M <- sum_M + M_full; sum_u <- sum_u + u
      n_rec <- n_rec + 1L
    }
    if (it %% 1000L == 0L) {
      message(sprintf("chain %d iter %d/%d: b=(%.2f %.2f %.2f) r1=%.2f mu=%.2f sigma=%.2f metaweb=%d/%d local=%d (%.1f min)",
                      k, it, n_iter, theta[1], theta[2], theta[3], r1, mu, exp(log_sigma),
                      sum(M_full[X$cp$full]), sum(M_full), sum(A),
                      as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    }
  }
  list(trace = trace, prob_local = sum_pA / n_rec, prob_metaweb = sum_M / n_rec,
       u = sum_u / n_rec, sd = sd, opts = opts)
}

# ---------------------------------------------------------------------------
# Combine

combine_metaweb <- function(opts = mweb, X = MW) {
  chains <- lapply(file.path(opts$out_dir, sprintf("chain_%d.rds", seq_len(opts$nchains))), readRDS)
  params <- bind_rows(lapply(seq_along(chains), function(k) {
    mutate(chains[[k]]$trace, chain = k, kept = iter > opts$burnin_iter)
  }))
  pl <- sapply(chains, `[[`, "prob_local")
  pm <- sapply(chains, `[[`, "prob_metaweb")
  pairs <- X$loc |>
    transmute(site_year, dyad, plant, pollinator, overlap, n_dates, n_detected,
              prob = rowMeans(pl),
              prob_chain_range = apply(pl, 1L, function(x) diff(range(x))),
              prob_metaweb = rowMeans(pm)[full])
  networks <- pairs |>
    group_by(site_year) |>
    summarise(n_pairs = n(), links_observed = sum(n_detected > 0),
              links_expected = sum(prob),
              links_expected_chain_sd = sd(colSums(pl[X$loc$site_year == first(site_year), , drop = FALSE])),
              max_prob_chain_range = max(prob_chain_range), .groups = "drop") |>
    mutate(u = rowMeans(sapply(chains, `[[`, "u"))[match(site_year, X$sys)]) |>
    left_join(net_meta, by = "site_year")
  co <- X$loc |> group_by(full) |>
    summarise(n_networks = n(), n_recorded = sum(n_detected > 0), .groups = "drop")
  metaweb <- expand.grid(bj = seq_len(X$B), pi = seq_len(X$P)) |>
    transmute(full = (pi - 1L) * X$B + bj, plant = X$plants[pi], pollinator = X$bees[bj]) |>
    mutate(prob = rowMeans(pm)[full],
           prob_chain_range = apply(pm, 1L, function(x) diff(range(x)))[full]) |>
    left_join(co, by = "full") |>
    mutate(n_networks = coalesce(n_networks, 0L), n_recorded = coalesce(n_recorded, 0L)) |>
    select(-full)
  write.csv(pairs, file.path(opts$out_dir, "pairs.csv"), row.names = FALSE)
  write.csv(networks, file.path(opts$out_dir, "networks.csv"), row.names = FALSE)
  write.csv(metaweb, file.path(opts$out_dir, "metaweb.csv"), row.names = FALSE)
  write.csv(params, file.path(opts$out_dir, "params.csv"), row.names = FALSE)
  saveRDS(DD$dd, file.path(opts$out_dir, "dyad_dates.rds"))   # activities per dyad x date
  invisible(list(pairs = pairs, networks = networks, metaweb = metaweb, params = params))
}

MW <- build_metaweb_data()

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  dir.create(mweb$out_dir, showWarnings = FALSE, recursive = TRUE)
  if (length(args) >= 2L && args[1L] == "chain") {
    k <- as.integer(args[2L])
    saveRDS(run_metaweb_chain(k), file.path(mweb$out_dir, sprintf("chain_%d.rds", k)))
  } else if (length(args) >= 1L && args[1L] == "combine") {
    out <- combine_metaweb()
    print(out$params |> filter(kept) |> group_by(chain) |>
            summarise(across(c(b0, b1, b2, r1, mu, sigma, metaweb_links_cooccurring, local_links), median)))
    print(summary(select(out$networks, links_observed, links_expected,
                         links_expected_chain_sd, max_prob_chain_range)))
  } else {
    stop("usage: Rscript R/variants/reconstruct_metaweb.R chain <k> | combine")
  }
}
