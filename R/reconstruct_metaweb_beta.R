# Shared metaweb with pooled Beta detection: the metaweb of
# R/reconstruct_metaweb.R on top of the detection model of
# R/reconstruct_pooled.R. No activity models: nothing in it depends on
# estimated abundances or phenology.
#
# Model (plant i, bee j, site-year k with n sampling dates):
#   1. Metaweb M_ij in {0, 1}: can i and j interact at all? One bipartite
#      graph over all plants x bees with a nested bipartite SBM prior, shared
#      by every site-year.
#   2. Local link A_kij: zero if M_ij = 0; otherwise Bernoulli(rho_k),
#      logit rho_k = u_k, u_k ~ N(mu, sigma^2): the density of network k.
#   3. Detection: a local link is missed on each date with probability
#      p_kij ~ Beta(alpha, beta), integrated out, so it is recorded on x of n
#      dates with a Beta-binomial probability; (alpha, beta) shared by all
#      networks. No local link: recorded with q = 1e-4 per date.
#   Priors: (alpha, beta) ~ (alpha + beta)^(-5/2); mu ~ N(0, 2^2);
#   sigma ~ half-N(0, 1).
#
# Sampler (blocked Gibbs), per iteration:
#   a. M | alpha, beta, u: local links integrated out;
#   b. A | M: independent Bernoulli per local pair;
#   c. (alpha, beta) | A: random-walk Metropolis (hyper_update() of
#      R/reconstruct_pooled.R);
#   d. u_k, mu, sigma | A, M as R/reconstruct_metaweb.R.
#
# Usage:
#   Rscript R/reconstruct_metaweb_beta.R chain <k>
#   Rscript R/reconstruct_metaweb_beta.R combine
# Output (data/reconstruction_metaweb_beta/, or ..._holdout with
#   ECO_HOLDOUT=1): chain_<k>.rds, pairs.csv, networks.csv, metaweb.csv,
#   params.csv
# The table of local pairs (MW) is taken from R/reconstruct_metaweb.R, which
# reads data/abundance/; only its pair list and (n, x) counts are used here.

source("R/reconstruct_metaweb.R")   # MW, mweb, logaddexp, metaweb_edges, combine_metaweb
source("R/reconstruct_pooled.R")    # hyper_update

mbeta <- modifyList(mweb, list(
  init_alpha = 1, init_beta = 1,
  hyper_steps = 50L, hyper_sd = 0.1,
  init_sd = c(u = 0.2, log_sigma = 0.1),
  seed = 20261210L,
  out_dir = out_path("data/reconstruction_metaweb_beta")
))

run_beta_chain <- function(k, opts = mbeta, X = MW) {
  t0 <- Sys.time()
  set.seed(opts$seed + k)
  loc <- X$loc; P <- X$P; B <- X$B; K <- X$K
  n <- loc$n_dates; x <- loc$n_detected
  l0 <- dbinom(x, n, exp(opts$lq), log = TRUE)
  lch <- lchoose(n, x)

  alpha <- opts$init_alpha; beta <- opts$init_beta
  mu <- opts$init_mu; log_sigma <- opts$init_log_sigma
  u <- rep(mu, K)
  sd <- opts$init_sd
  acc <- setNames(numeric(length(sd)), names(sd)); n_acc <- 0L

  local_terms <- function(alpha, beta, u) {
    l1 <- lch + lbeta(n - x + alpha, x + beta) - lbeta(alpha, beta)
    eta <- u[loc$k]
    list(a = plogis(eta, log.p = TRUE) + l1 - l0, b = plogis(-eta, log.p = TRUE))
  }
  dens_loglik <- function(A, S, u) {
    eta <- u[loc$k[S]]
    ifelse(A[S], plogis(eta, log.p = TRUE), plogis(-eta, log.p = TRUE))
  }

  lt <- local_terms(alpha, beta, u)
  st <- llr_block_state(X$g, X$cp_dyads, rowsum(logaddexp(lt$a, lt$b), loc$mw)[, 1],
                        llr_default = 0, type = "type", nested = TRUE)
  st <- reconstruct_network(st, nsamples = 1L, burnin = opts$init_sweeps, thin = 1L)$state

  n_iter <- opts$burnin_iter + opts$sample_iter
  trace <- data.frame(iter = seq_len(n_iter), alpha = NA_real_, beta = NA_real_,
                      mu = NA_real_, sigma = NA_real_,
                      metaweb_links = NA_integer_, metaweb_links_cooccurring = NA_integer_,
                      local_links = NA_integer_)
  sum_pA <- numeric(nrow(loc)); sum_M <- numeric(P * B); sum_u <- numeric(K); n_rec <- 0L

  for (it in seq_len(n_iter)) {
    record <- it > opts$burnin_iter

    # a. metaweb (local links integrated out)
    lt <- local_terms(alpha, beta, u)
    st <- set_dyad_llr(st, rowsum(logaddexp(lt$a, lt$b), loc$mw)[, 1])
    st <- reconstruct_network(st, nsamples = 1L, burnin = 0L, thin = opts$sweeps,
                              init_sbm = FALSE)$state
    M_full <- logical(P * B); M_full[metaweb_edges(st, P, B)] <- TRUE
    M <- M_full[loc$full]

    # b. local links | metaweb
    pA <- ifelse(M, plogis(lt$a - lt$b), 0)
    A <- runif(nrow(loc)) < pA

    # c. detection | local links
    cells <- data.frame(a = (n - x)[A], b = x[A]) |> count(a, b, name = "count")
    h <- hyper_update(alpha, beta, cells, opts$hyper_steps, opts$hyper_sd)
    alpha <- h$alpha; beta <- h$beta

    # d. density | local links, metaweb
    S <- which(M)
    sigma <- exp(log_sigma)
    u_new <- u + rnorm(K, 0, sd["u"])
    lk <- rowsum(dens_loglik(A, S, u), loc$k[S])
    lk_new <- rowsum(dens_loglik(A, S, u_new), loc$k[S])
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

    acc <- acc + c(mean(a_u), a_s); n_acc <- n_acc + 1L
    if (!record && it %% 200L == 0L) {          # adapt towards 35% acceptance
      sd <- sd * exp(acc / n_acc - 0.35)
      acc[] <- 0; n_acc <- 0L
    }

    trace[it, -1L] <- list(alpha, beta, mu, exp(log_sigma),
                           sum(M_full), sum(M_full[X$cp$full]), sum(A))
    if (record) {
      sum_pA <- sum_pA + pA; sum_M <- sum_M + M_full; sum_u <- sum_u + u
      n_rec <- n_rec + 1L
    }
    if (it %% 1000L == 0L) {
      message(sprintf("chain %d iter %d/%d: alpha=%.2f beta=%.2f missed=%.3f mu=%.2f sigma=%.2f metaweb=%d/%d local=%d (%.1f min)",
                      k, it, n_iter, alpha, beta, alpha / (alpha + beta), mu, exp(log_sigma),
                      sum(M_full[X$cp$full]), sum(M_full), sum(A),
                      as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    }
  }
  list(trace = trace, prob_local = sum_pA / n_rec, prob_metaweb = sum_M / n_rec,
       u = sum_u / n_rec, sd = sd, opts = opts)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  dir.create(mbeta$out_dir, showWarnings = FALSE, recursive = TRUE)
  if (length(args) >= 2L && args[1L] == "chain") {
    k <- as.integer(args[2L])
    saveRDS(run_beta_chain(k), file.path(mbeta$out_dir, sprintf("chain_%d.rds", k)))
  } else if (length(args) >= 1L && args[1L] == "combine") {
    out <- combine_metaweb(mbeta)
    print(out$params |> filter(kept) |> group_by(chain) |>
            summarise(across(c(alpha, beta, mu, sigma, metaweb_links_cooccurring, local_links), median)))
    print(summary(select(out$networks, links_observed, links_expected,
                         links_expected_chain_sd, max_prob_chain_range)))
  } else {
    stop("usage: Rscript R/reconstruct_metaweb_beta.R chain <k> | combine")
  }
}
